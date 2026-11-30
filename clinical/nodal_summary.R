source("clinical/common.R")
out <- file.path(dest,"calibration_n250","draw_boxplots")
methods <- c("Pooled-GAM","Stratified-GAM","SPT-GAM","T-GAM")
draws <- counts <- list()
for(f in 1:3){
 ix<-which(outer_fold==f);te<-target[ix,]
 group<-list("All patients"=seq_along(ix),"0 nodes"=which(te$node=="0"),
             "1-3 nodes"=which(te$node=="1-3"),"4+ nodes"=which(te$node=="4+"))
 for(g in names(group)){
  sub<-te[group[[g]],];km<-1-summary(survfit(Surv(Y,delta)~1,data=sub),times=hs,extend=TRUE)$surv
  deaths<-sapply(hs,function(h)sum(sub$Y<=h & sub$delta==1))
  lost<-sapply(hs,function(h)sum(sub$Y<h & sub$delta==0))
  counts[[length(counts)+1L]]<-data.frame(fold=f,group=g,h=hs,n=nrow(sub),deaths,early_censored=lost,km,
                                lower=deaths/nrow(sub),upper=(deaths+lost)/nrow(sub))
 }
 weights<-sapply(group,function(i)as.integer(seq_along(ix)%in%i)/length(i))
 for(r in 1:100){
  suffix<-sprintf("_f%d_r%03d_n250.rds",f,r)
  tr<-readRDS(file.path(dest,"private",paste0("transfer",suffix)))
  ref<-readRDS(file.path(dest,"private",paste0("reference",suffix)))
  stopifnot(identical(tr$test,ix),identical(ref$test,ix),identical(tr$idx,ref$idx),!any(ix %in% tr$idx),length(tr$idx)==250)
  for(j in seq_along(hs)){
   prob<-sapply(methods,function(m){
    backup<-ref$horizons[[j]][["T-GAM"]]
    a<-if(m=="T-GAM")backup else tr$horizons[[j]]$common[[m]]
    if(!is.null(a[["error"]]))a<-backup
    if(!is.null(a[["error"]]))a<-ref$horizons[[j]][["KM"]]
    stopifnot(length(a$p)==length(ix),all(is.finite(a$p)));a$p
   })
   pred<-as.data.frame(as.table(crossprod(weights,prob)),stringsAsFactors=FALSE)
   names(pred)<-c("group","method","predicted")
   draws[[length(draws)+1L]]<-data.frame(fold=f,draw=r,h=hs[j],pred)
  }
 }
}
bounds<-do.call(rbind,counts)
tab<-merge(do.call(rbind,draws),bounds[c("fold","group","h","km")],by=c("fold","group","h"))
tab$error_pp<-100*(tab$predicted-tab$km)
stopifnot(nrow(tab)==14400L,all(bounds$lower<=bounds$km+1e-12 & bounds$km<=bounds$upper+1e-12))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
write.csv(tab,file.path(out,"draw_errors.csv"),row.names=FALSE)

# Summarize calibration at n=250 from the saved fold bootstrap results and draw-level errors.
out <- file.path(dest,"calibration_n250")

folds <- lapply(1:3,function(f)readRDS(file.path(out,"private",sprintf("fold%d.rds",f))))
methods <- c("Pooled-GAM","Stratified-GAM","T-GAM","SPT-GAM")
groups <- unique(sub("\\|.*","",names(folds[[1]])))
hs <- c(36L,48L,60L)
summ <- function(x){
 stopifnot(length(x)==2001L,all(is.finite(x)))
 c(x[1],quantile(x[-1],c(.025,.975),names=FALSE))
}
get <- function(g,h,m,k)lapply(folds,function(f)f[[paste(g,h,m,sep="|")]][[k]])
avg <- function(v)Reduce("+",v)/length(v)

# Node gradient: risk difference between node groups, observed (test KM) and predicted.
# Groups are disjoint and resampled independently, so combining bootstrap columns is a stratified bootstrap.
dr <- read.csv(file.path(out,"draw_boxplots","draw_errors.csv"))
contrasts <- list("1-3 vs 0"=c("1-3 nodes","0 nodes"),"4+ vs 0"=c("4+ nodes","0 nodes"))
grad <- list()
for(cn in names(contrasts))for(h in hs){
 hi <- contrasts[[cn]][1]; lo <- contrasts[[cn]][2]
 obs <- avg(Map("-",get(hi,h,methods[1],"km"),get(lo,h,methods[1],"km")))
 for(m in methods){
  pr <- avg(Map("-",get(hi,h,m,"pred"),get(lo,h,m,"pred")))
  w <- dr[dr$h==h & dr$method==m & dr$group %in% c(hi,lo),]
  w <- reshape(w[c("fold","draw","group","predicted","km")],idvar=c("fold","draw"),timevar="group",direction="wide")
  d <- w[[paste0("predicted.",hi)]]-w[[paste0("predicted.",lo)]]
  e <- d-(w[[paste0("km.",hi)]]-w[[paste0("km.",lo)]])
  stopifnot(nrow(w)==300L,abs(mean(d)-pr[1])<1e-12)
  sdv <- sqrt(mean(tapply(d,w$fold,function(x)mean((x-mean(x))^2))))
  row <- data.frame(contrast=cn,h=h,method=m,draw_sd=sdv,rmse=sqrt(mean(e^2)))
  for(k in c("obs","pr","err","ratio")){
   v <- summ(switch(k,obs=obs,pr=pr,err=pr-obs,ratio=pr/obs))
   row[[k]]<-v[1];row[[paste0(k,"_lo")]]<-v[2];row[[paste0(k,"_hi")]]<-v[3]
  }
  grad[[length(grad)+1]] <- row
 }
}
write.csv(do.call(rbind,grad),file.path(dest,"node_gradient.csv"),row.names=FALSE)
