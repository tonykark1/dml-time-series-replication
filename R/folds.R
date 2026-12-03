# All indices are one-based time indices; omitted tail observations are explicit.
make_folds <- function(n, K, design = c("rcf", "nlo", "random", "blocked", "forward"),
                       seed = 42L, odd = c("archive", "pooled"), purge = 0L) {
  design <- match.arg(design); odd <- match.arg(odd)
  stopifnot(K >= 4L, n >= 2L * K, purge >= 0L)
  L <- n %/% K; used <- seq_len(L * K)
  if (design == "random") {
    old <- if (exists(".Random.seed", .GlobalEnv)) get(".Random.seed", .GlobalEnv) else NULL
    on.exit(if (!is.null(old)) assign(".Random.seed", old, .GlobalEnv) else
      if (exists(".Random.seed", .GlobalEnv)) rm(".Random.seed", envir = .GlobalEnv))
    set.seed(seed); assignment <- sample(rep(seq_len(K), each = L))
    blocks <- lapply(seq_len(K), function(k) which(assignment == k))
  } else blocks <- lapply(seq_len(K), function(k) ((k-1L)*L+1L):(k*L))
  folds <- lapply(seq_len(K), function(k) {
    main <- blocks[[k]]; left <- used[used < min(main)]; right <- used[used > max(main)]
    if (design == "rcf") {
      if (length(left) < length(right)) {
        groups <- list(rev(right)); val <- head(right, L); train <- setdiff(right, val)
      } else if (length(left) > length(right)) {
        groups <- list(left); val <- tail(left, L); train <- setdiff(left, val)
      } else {
        groups <- if (odd == "archive") list(rev(right), left) else list(c(left, right))
        val <- head(right, L); train <- c(setdiff(right, val), left)
      }
    } else {
      aux <- switch(design,
        nlo = unlist(blocks[abs(seq_len(K)-k) > 1L], use.names = FALSE),
        blocked = setdiff(used, main), random = setdiff(used, main), forward = left)
      # Forward-only evaluation needs at least two full prior blocks: one for tuning.
      if (design == "forward" && length(aux) < 2L*L) return(NULL)
      groups <- list(aux)
      if (design == "random") val <- head(aux, min(L, length(aux)%/%2L)) else {
        distances <- vapply(aux, function(i) min(abs(i-main)), numeric(1))
        val <- aux[order(distances, aux)][seq_len(min(L, length(aux)%/%2L))]
      }
      train <- setdiff(aux, val)
    }
    # Purge labels whose [t,t+purge] horizon overlaps the main block.
    if (purge > 0L && design != "random") {
      safe <- function(ix) ix[ix + purge < min(main) | ix > max(main) + purge]
      groups <- lapply(groups, safe); val <- safe(val); train <- safe(train)
      if (length(val)) train <- train[vapply(train, function(i)
        all(abs(i-val) > purge), logical(1))]
    }
    list(k=k, main=main, groups=groups, tune_train=train, tune_val=val,
         aux=sort(unique(unlist(groups))))
  })
  folds <- Filter(Negate(is.null), folds)
  attr(folds, "n_used") <- L*K
  attr(folds, "dropped_tail") <- setdiff(seq_len(n), used)
  attr(folds, "design") <- design
  folds
}

audit_folds <- function(folds, n) {
  do.call(rbind, lapply(folds, function(f) {
    stopifnot(!length(intersect(f$main, f$aux)),
              !length(intersect(f$main, c(f$tune_train, f$tune_val))),
              !length(intersect(f$tune_train, f$tune_val)))
    data.frame(fold=f$k, n_main=length(f$main), n_aux=length(f$aux),
               n_tune_train=length(f$tune_train), n_tune_val=length(f$tune_val),
               auxiliary_share=length(f$aux)/n,
               future_auxiliary=any(f$aux > max(f$main)))
  }))
}
