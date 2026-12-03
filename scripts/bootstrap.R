options(repos=c(CRAN="https://cloud.r-project.org"))
dir.create(".library",showWarnings=FALSE)
.libPaths(c(normalizePath(".library"),.libPaths()))
needed <- c("glmnet","renv")
missing <- needed[!vapply(needed,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) install.packages(missing,lib=".library")
if(file.exists("renv.lock")) renv::restore(project=getwd(),library=normalizePath(".library"),prompt=FALSE)
cat("Environment ready. Run source('scripts/run_all.R').\n")
