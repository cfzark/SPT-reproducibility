source("clinical/common.R")
out <- file.path(dest,"calibration_n250")
dir.create(file.path(out,"private"),recursive=TRUE,showWarnings=FALSE)
f <- as.integer(commandArgs(TRUE)[1])
ix <- which(outer_fold==f)
te <- target[ix,]
methods <- c("Pooled-GAM","Stratified-GAM","T-GAM","SPT-GAM")
pred <- array(NA_real_,c(nrow(te),100,length(hs),length(methods)))
for(r in 1:100){
 tag <- sprintf("_f%d_r%03d_n250.rds",f,r)
 load_bank <- function(name)readRDS(file.path(dest,"private",paste0(name,tag)))
 tr <- load_bank("transfer"); ref <- load_bank("reference")
 stopifnot(identical(tr$test,ix),identical(ref$test,ix),identical(tr$idx,ref$idx),
           length(tr$idx)==250,!any(tr$idx %in% ix))
 for(j in seq_along(hs))for(m in seq_along(methods)){
  backup <- ref$horizons[[j]][["T-GAM"]]
  obj <- if(methods[m]=="T-GAM")backup else tr$horizons[[j]]$common[[methods[m]]]
  if(!is.null(obj[["error"]]))obj<-backup
  if(!is.null(obj[["error"]]))obj<-ref$horizons[[j]][["KM"]]
  stopifnot(length(obj$p)==nrow(te),all(is.finite(obj$p)),all(obj$p>=0 & obj$p<=1))
  pred[,r,j,m]<-obj$p
 }
}
groups <- list("All patients"=rep(TRUE,nrow(te)),"0 nodes"=te$node=="0","1-3 nodes"=te$node=="1-3",
 "4+ nodes"=te$node=="4+","Grade I"=te$grade==1,"Grade II"=te$grade==2,"Grade III"=te$grade==3,
 "ER negative"=te$er==0,"ER positive"=te$er==1,"HER2 negative"=te$her2==0,"HER2 positive"=te$her2==1)
results <- list()
for(g in seq_along(groups)){
 use<-which(groups[[g]]);sub<-te[use,];n<-length(use)
 set.seed(202611261L+10L*f+g-1L)
 ct<-cbind(rep(1L,n),replicate(2000,tabulate(sample.int(n,replace=TRUE),n)))
 tt<-sort(unique(sub$Y));id<-match(sub$Y,tt)
 totals<-rowsum(ct,id);deaths<-rowsum(ct*sub$delta,id)
 for(j in seq_along(hs)){
  risk<-colSums(ct);surv<-rep(1,ncol(ct))
  for(t in which(tt<=hs[j])){
   stopifnot(all(risk>0));surv<-surv*(1-deaths[t,]/risk);risk<-risk-totals[t,]
  }
  km<-1-surv
  for(b in c(1L,501L)){
   refkm<-summary(survfit(Surv(Y,delta)~1,data=sub,weights=ct[,b]),times=hs[j],extend=TRUE)$surv
   stopifnot(abs(km[b]-(1-refkm))<1e-10)
  }
  for(m in seq_along(methods)){
   draws<-crossprod(pred[use,,j,m],ct)/n
   err<-sweep(draws,2,km,"-")
   key<-paste(names(groups)[g],hs[j],methods[m],sep="|")
   results[[key]]<-list(n=n,events=sum(sub$delta==1 & sub$Y<=hs[j]),km=km,pred=colMeans(draws),
                        bias=colMeans(err),mse=colMeans(err^2))
  }
 }
}
saveRDS(results,file.path(out,"private",sprintf("fold%d.rds",f)))
