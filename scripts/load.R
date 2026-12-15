if(dir.exists(".library")) .libPaths(c(normalizePath(".library"),.libPaths()))
stopifnot(requireNamespace("glmnet",quietly=TRUE))
# scripts/coverage.R loads instrumented copies of R/ and sets DML_SKIP_SOURCE so they are not replaced here.
if(!nzchar(Sys.getenv("DML_SKIP_SOURCE"))) for(f in c("folds","nuisance","score","data","local_projections","dgp")) source(paste0("R/",f,".R"))
for(d in c("results","figures")) dir.create(d,showWarnings=FALSE)
source("scripts/fetch_official.R"); fetch_official()
