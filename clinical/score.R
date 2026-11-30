i<-as.integer(commandArgs(TRUE)[1])-1L
stopifnot(i %in% 0:44)
size_id<-1L+i%%5L
Sys.setenv(SCANB_TEST_FOLD=1L+(i%/%5L)%%3L,SCANB_H=36L+12L*((i%/%15L)%%3L))
source("clinical/common.R")
folder<-file.path(dest,"full_followup")
runs<-if(size_id==5L)101L else 1:100
n<-sizes[size_id];j<-match(h,hs)
first_backup <- c("Target Cox"="KM","Cox-RCS"="Target Cox","CoxKL"="Target Cox","Trans-Cox"="Target Cox",
 "T-GAM"="KM","SPT-GAM"="T-GAM","SPT-Cox"="T-GAM","SPT-NN"="T-GAM",
 "Pooled-GAM"="T-GAM","Stratified-GAM"="T-GAM","Direct-GAM"="T-GAM","Direct-Cox"="Target Cox","Direct-NN"="T-GAM")
dir.create(file.path(folder,"private"),recursive=TRUE,showWarnings=FALSE)
tag <- sprintf("h%d_f%d_s%d",h,test_fold,size_id)
boot_path<-file.path(folder,"private",paste0("boot_",tag,".rds"))
if(file.exists(boot_path)){
 cache<-readRDS(boot_path)
 stopifnot(length(cache$points)==14L,length(cache$paired)==13L,
           all(vapply(cache$points,function(m)identical(dim(m),c(2L,2001L)),logical(1))),
           file.exists(file.path(folder,"private",paste0("status_",tag,".csv"))),
           file.exists(file.path(folder,"private",paste0("tuning_",tag,".csv"))))
 quit(status=0)
}
fit_log<-list(); tuning<-list()
pred<-lapply(seq_along(runs),function(ii){
 r<-runs[ii];idx<-training_ids(r,n)
 suffix<-sprintf("f%d_r%03d_n%d.rds",test_fold,r,n)
 load<-function(key){
  z<-readRDS(file.path(dest,"private",paste0(key,"_",suffix)))
  stopifnot(identical(z$idx,idx),identical(z$test,test_index));z
 }
 transfer<-load("transfer"); ref<-load("reference"); target_fits<-load("target_full")
 by_h<-transfer$horizons[[j]]
 models<-c(ref$horizons[[j]],by_h$common,by_h$windows$full,target_fits$models,transfer$cox$full)
 roster<-names(models)
 stopifnot(length(roster)==14L,!anyDuplicated(roster),setequal(roster,c(names(first_backup),"KM")))
 P<-matrix(NA_real_,nrow(test),length(models),dimnames=list(NULL,roster))
 err<-warnings<-used<-setNames(rep("",length(roster)),roster)
 for(m in roster){
  o<-models[[m]]
  warnings[m]<-paste(o$warnings,collapse=" / ")
  if(!is.null(o[["error"]])){err[m]<-o[["error"]];next}
  p<-if(is.matrix(o$p))o$p[,j] else o$p
  stopifnot(length(p)==nrow(test),all(is.finite(p)),all(p>=0 & p<=1));P[,m]<-p
 }
 native<-err==""
 for(m in roster){
  k<-m
  while(!native[k])k<-first_backup[[k]]
  P[,m]<-P[,k];used[m]<-k
 }
 stopifnot(all(is.finite(P)),native["KM"])
 fit_log[[ii]]<<-data.frame(method=roster,h,fold=test_fold,size=if(size_id==5L)"all" else as.character(n),r,native_ok=unname(native),used=unname(used),warning=unname(warnings),error=unname(err))
 tuning[[ii]]<<-do.call(rbind,lapply(c("CoxKL","SPT-GAM","SPT-Cox","SPT-NN"),function(m){
  o<-models[[m]]
  number<-function(v)if(length(v)==1)as.numeric(v)else NA_real_
  data.frame(method=m,fold=test_fold,r,h,size=if(size_id==5L)"all" else as.character(n),selected=number(o$selected),tau=number(o$tau),rho=number(o$rho),finite_candidates=if(length(o$loss))sum(is.finite(o$loss))else NA_integer_,path_retried=length(o$path_error)>0 && nzchar(o$path_error),error=err[m],row.names=NULL)
 }))
 P
})
write.csv(do.call(rbind,fit_log),file.path(folder,"private",paste0("status_",tag,".csv")),row.names=FALSE)
write.csv(do.call(rbind,tuning),file.path(folder,"private",paste0("tuning_",tag,".csv")),row.names=FALSE)
roster <- colnames(pred[[1]])
baseline <- "SPT-GAM"
# Separate random patient resamples across disjoint folds. Reuse within fold across
# methods, sizes and horizons for matched inference. First column is the point estimate.
set.seed(202611223L+test_fold)
W <- cbind(w,replicate(2000,{
  count <- tabulate(sample.int(nrow(test),replace=TRUE),nrow(test))
  count*.frozen_km_weights(test$Y,test$delta,h,multiplicity=count)
}))
ev <- which(y==1L)
ctrl <- which(test$Y>h)
wc <- W[ctrl,,drop=FALSE]
we <- W[ev,,drop=FALSE]
stopifnot(all(colSums(we)>0),all(colSums(wc)>0))
wc <- sweep(wc,2,colSums(wc),"/")
we <- sweep(we,2,colSums(we),"/")
cache <- new.env(parent=emptyenv())
evaluate <- function(method,keep){
  if(!any(keep))return(matrix(NA_real_,2,ncol(W),dimnames=list(c("brier","auc"),NULL)))
  key <- paste0(method,":",paste(which(keep),collapse=","))
  if(exists(key,cache,inherits=FALSE)) return(get(key,cache))
  pp <- do.call(cbind,lapply(pred[keep],function(P)P[,method]))
  stopifnot(ncol(pp)>0)
  brier <- drop(crossprod(rowMeans((pp-y)^2),W))/nrow(test)
  stopifnot(abs(brier[1]-mean(colMeans(w*(pp-y)^2)))<1e-12)
  auc <- rep(NA_real_,ncol(W))
  if(method!="KM"){
    A <- matrix(0,length(ev),length(ctrl))
    for(i in seq_len(ncol(pp))){
      diff <- outer(pp[ev,i],pp[ctrl,i],"-")
      A <- A+(diff>0)+.5*(diff==0)
    }
    auc <- colSums(we*((A/ncol(pp))%*%wc))
    direct_auc <- apply(pp,2,function(p).usim_auc(p,w*y,w*(test$Y>h)))
    stopifnot(abs(auc[1]-mean(direct_auc))<1e-12)
  }
  ans <- rbind(brier=brier,auc=auc)
  assign(key,ans,cache)
  ans
}

points <- lapply(setNames(roster,roster),evaluate,keep=rep(TRUE,length(pred)))
paired <- lapply(points[roster!=baseline],function(m)points[[baseline]]-m)
counts <- lapply(points,function(p)c(valid=length(pred),pairs=length(pred)))
tmp<-tempfile(tmpdir=dirname(boot_path))
saveRDS(list(points=points,paired=paired,counts=counts),tmp)
stopifnot(file.rename(tmp,boot_path))
