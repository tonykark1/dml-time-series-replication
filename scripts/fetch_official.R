# Downloads the authors' replication archive (CC BY 4.0) from Zenodo and
# checks it against the MD5 used for every result in this repository.
# Ciganovic, D'Amario and Tancioni (2026), doi:10.5281/zenodo.21030557
fetch_official <- function(dest = "sources/official") {
  if (dir.exists(file.path(dest, "replication-package"))) return(invisible(dest))
  url <- "https://zenodo.org/records/21030557/files/3-replication-package.zip?download=1"
  zip <- file.path(dirname(dest), "official.zip")
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  if (!file.exists(zip)) {
    old <- options(timeout = max(600, getOption("timeout"))); on.exit(options(old))
    utils::download.file(url, zip, mode = "wb")
  }
  md5 <- unname(tools::md5sum(zip))
  if (!identical(md5, "998ec4f7e5362229536e8cbd88adb466"))
    stop("Zenodo archive MD5 mismatch: ", md5)
  utils::unzip(zip, exdir = dest)
  unlink(file.path(dest, "__MACOSX"), recursive = TRUE)
  invisible(dest)
}
