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
  raw_train <- target[idx,]

  path <- file.path(dest,"private",sprintf("reference_f%d_r%03d_n%d.rds",test_fold,r,n))
  if(file.exists(path))next
  km <- summary(survfit(Surv(Y,delta)~1,data=raw_train),times=hs,extend=TRUE)
  res <- lapply(seq_along(hs),function(j){
   h <- hs[j]; a <- make_Dt_weights(raw_train,h)
   tgam <- tryCatch({
     obj <- paper_gam(raw_train,h,k=5,clinical=TRUE)
     p <- clip(plogis(paper_source_lp(obj,te,h)))
     stopifnot(length(p)==nrow(te),all(is.finite(p)))
     list(p=p)
   },error=function(e)list(error=conditionMessage(e)))
   list("T-GAM"=tgam,KM=list(p=rep(1-km$surv[j],nrow(te))))
  })
  tmp <- tempfile(tmpdir=dirname(path))
  saveRDS(list(idx=idx,test=test_index,horizons=res),tmp)
  stopifnot(file.rename(tmp,path))
 }
}
