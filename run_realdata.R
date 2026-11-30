# Run from the release root. Each fit stage starts in a fresh R process.
args <- commandArgs(TRUE)
mode <- if (length(args)) args[1] else "example"
stopifnot(length(args) <= 1L, mode %in% c("example","all"))
Sys.setenv(OPENBLAS_NUM_THREADS=1, MKL_NUM_THREADS=1, OMP_NUM_THREADS=1)
if (!nzchar(Sys.getenv("SPT_RESULTS")))
  Sys.setenv(SPT_RESULTS=file.path("output", if (mode=="example") "example" else "clinical"))
run <- function(stage, task=NULL, index=NULL) {
  status <- system2(file.path(R.home("bin"),"Rscript"),
                    c("--vanilla",file.path("clinical",paste0(stage,".R")),task,index))
  if (status!=0L) stop("Failed stage ",stage," task ",task)
}
for (i in 1:4) run("sources",i)
if (mode=="example") {
  # The second nested draw size in fold 1, repeat 1, is n=250.
  run("reference",1,2)
  run("target",1,2)
  run("transfer",2,2)
  Sys.setenv(SCANB_TEST_FOLD=1, SCANB_H=36)
  source("clinical/common.R")
  obj <- readRDS(file.path(dest,"private","transfer_f1_r001_n250.rds"))
  ref <- readRDS(file.path(dest,"private","reference_f1_r001_n250.rds"))
  for (j in seq_along(hs)) {
    fits <- c(obj$horizons[[j]]$common["SPT-GAM"], ref$horizons[[j]][c("T-GAM","KM")])
    used <- which(vapply(fits, function(x) is.null(x[["error"]]), logical(1)))[1]
    p <- fits[[used]]$p
    stopifnot(length(p)==nrow(test),all(is.finite(p)))
    cat("SPT-GAM: fold 1, draw 1, n=250,",hs[j],"months, using",names(fits)[used],", mean test risk",mean(p),"\n")
  }
} else {
  for (stage in c("reference","target")) for (i in 1:33) run(stage,i)
  for (i in 1:243) run("transfer",i)
  for (i in 1:45) run("score",i)
  run("combine")
  for (i in 1:3) run("nodal_bootstrap",i)
  run("nodal_summary")
}
