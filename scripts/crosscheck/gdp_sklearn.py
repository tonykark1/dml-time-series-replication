"""Rerun the Italian GDP first stage with scikit-learn's Lasso, the solver used by the original archive.

Run from the repository root:
    Rscript --vanilla scripts/crosscheck/export_gdp.R
    python scripts/crosscheck/gdp_sklearn.py
Needs numpy, pandas and scikit-learn. Uses the archive-mode folds and penalty grid from R, replaces
glmnet with sklearn.linear_model.Lasso for tuning and cross-fitting, and applies the same
second-stage slope (R/score.R). It runs twice: with a tight tolerance, and with the archive's own
settings (tol=1e-4 default, max_iter=100000). Writes results/crosscheck_sklearn_gdp.csv with raw coefficients.
"""
import json
import warnings

import numpy as np
import pandas as pd
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import Lasso

warnings.filterwarnings("ignore", category=ConvergenceWarning)
D = json.load(open("scripts/crosscheck/tmp/gdp_design.json"))
X, leads, d = np.array(D["X"]), np.array(D["leads"]), np.array(D["d"])
lam, S, H = np.array(D["lambda"]), D["S"], D["H"]
ix = lambda v: np.atleast_1d(np.array(v, dtype=int))
folds = [{k: ix(f[k]) for k in ("main", "tune_train", "tune_val")} | {"groups": [ix(g) for g in f["groups"]]}
         for f in D["folds"]]


SETTINGS = {"tight": dict(tol=1e-10, max_iter=1_000_000), "archive": dict(max_iter=100_000, random_state=42)}
setting = None


def lasso(target, train, test, alpha):
    # Same objective as glmnet(standardize = FALSE): SSE / (2n) + alpha * |b|_1, with an intercept.
    m = Lasso(alpha=alpha, fit_intercept=True, **SETTINGS[setting])
    return m.fit(X[train], target[train]).predict(X[test])


def goldilocks(rmse):  # R/nuisance.R goldilocks_select
    starts = range(len(rmse) - S + 1)
    means = np.array([rmse[i:i + S].mean() for i in starts])
    var = np.array([((rmse[i:i + S] - means[i]) ** 2).mean() for i in starts])
    norm = lambda x: (x - x.min()) / np.ptp(x) if np.ptp(x) > 1e-10 else np.zeros_like(x)
    first = int(np.argmin(norm(var) + norm(means)))
    return first + int(np.argmin(rmse[first:first + S]))


def estimate():
    rows = []
    penalty = []
    for f in folds:
        chosen = []
        for target in (leads[:, 0], d):
            rmse = np.array([np.sqrt(np.mean((lasso(target, f["tune_train"], f["tune_val"], a)
                                              - target[f["tune_val"]]) ** 2)) for a in lam])
            chosen.append(lam[goldilocks(rmse)])
        penalty.append(chosen)

    def crossfit(target, j):
        r = np.full(len(target), np.nan)
        for f, p in zip(folds, penalty):
            pred = np.mean([lasso(target, g, f["main"], p[j]) for g in f["groups"]], axis=0)
            r[f["main"]] = target[f["main"]] - pred
        return r

    rd = crossfit(d, 1)
    cumulative = np.zeros(len(d))
    for h in range(H + 1):
        cumulative += crossfit(leads[:, h], 0)
        ry = cumulative if D["code"] in (2, 3, 5, 7, 9) else crossfit(leads[:, h], 0)
        slopes = []
        for f in folds:
            v, u = rd[f["main"]] - rd[f["main"]].mean(), ry[f["main"]] - ry[f["main"]].mean()
            slopes.append((v * u).sum() / (v * v).sum())
        rows.append(np.mean(slopes))
    return rows


results = {}
for setting in SETTINGS:
    results[setting] = estimate()
out = pd.DataFrame({"horizon": range(H + 1), "sklearn_tight_raw": results["tight"],
                    "sklearn_archive_settings_raw": results["archive"], "glmnet_raw": D["glmnet_raw"]})
pub = pd.read_csv("results/archive_residual_replay.csv")
pub = pub[pub.outcome == "GDP_K2020"].set_index("horizon")["published"]
out["published_raw"] = out.horizon.map(pub)
for col in ("sklearn_tight", "sklearn_archive_settings", "glmnet"):
    out[col + "_minus_published"] = out[col + "_raw"] - out.published_raw
out.to_csv("results/crosscheck_sklearn_gdp.csv", index=False)
print(out.to_string(index=False, float_format=lambda v: f"{v:.4f}"))
