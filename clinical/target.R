source("clinical/common.R")
task <- as.integer(commandArgs(TRUE)[1])
stopifnot(task %in% 1:33)
test_fold <- (task-1L)%/%11L+1L
chunk <- (task-1L)%%11L
test_index <- which(outer_fold==test_fold)
old_pool <- which(old_folds!=test_fold)
pool <- which(outer_fold!=test_fold)
te <- target[test_index,]
for(r in if(chunk==10L)101L else seq(10L*chunk+1L,10L*chunk+10L)){
 for(n in if(r==101L) length(pool) else c(100L,250L,500L,1000L)){
  if(length(commandArgs(TRUE))==2L && (if(r==101L)401L else 4L*(r-1L)+match(n,sizes[1:4]))!=as.integer(commandArgs(TRUE)[2]))next
  idx <- training_ids(r,n)
  stopifnot(length(idx)==n,!anyDuplicated(idx),all(idx %in% pool))
  path <- file.path(dest,"private",sprintf("target_full_f%d_r%03d_n%d.rds",test_fold,r,n))
  if(file.exists(path)){
   old <- readRDS(path)
   stopifnot(identical(old$idx,idx),identical(old$test,test_index))
   next
  }
  tr <- target[idx,]
  models <- lapply(setNames(c(FALSE,TRUE),c("Target Cox","Cox-RCS")),function(spline){
    tryCatch(cox_predictions(tr,te,spline),error=function(e)list(error=conditionMessage(e)))
  })
  tmp <- tempfile(tmpdir=dirname(path))
  saveRDS(list(idx=idx,test=test_index,models=models),tmp)
  stopifnot(file.rename(tmp,path))
 }
}
