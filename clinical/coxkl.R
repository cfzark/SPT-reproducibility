# Fit CoxKL with its original loss and folds and track convergence warnings.
fit_kl <- function(train,source,seed){
 x <- .score_x(train); scales <- apply(x,2,sd)
 stopifnot(all(is.finite(scales)),all(scales>0))
 z <- scale(x); rs <- drop(x%*%source$beta)
 etas <- survkl::generate_eta(n=cfg$coxkl_eta_n,max_eta=cfg$coxkl_eta_max)
 cv <- tryCatch(survkl::cv.coxkl(z,train$delta,train$Y,rep(1,nrow(train)),RS=rs,etas=etas,nfolds=cfg$inner_folds,criteria=cfg$coxkl_criterion,seed=seed,tol=cfg$coxkl_tol,Mstop=cfg$coxkl_maxit,backtrack=TRUE),error=identity)
 path_error <- ""; retries<-list()
 if(!inherits(cv,"error") && all(is.finite(cv$internal_stat$VVH_Loss))){
  loss <- cv$internal_stat$VVH_Loss
  stopifnot(identical(etas,cv$internal_stat$eta))
 }else{
  path_error<-if(inherits(cv,"error")) conditionMessage(cv) else "nonfinite path loss"
  # Match cv.coxkl's sorting, get_fold, V&VH loss and warm-start ordering.
  ix<-order(train$Y); zz<-z[ix,,drop=FALSE]; tt<-train$Y[ix]; dd<-train$delta[ix]; ss<-rs[ix]
  set.seed(seed); fold<-survkl:::get_fold(nfolds=cfg$inner_folds,delta=dd,stratum=rep(1,length(dd)))
  pl<-survkl:::pl_cal_theta
  mat<-matrix(Inf,cfg$inner_folds,length(etas))
  for(k in seq_len(cfg$inner_folds)){
   tr<-which(fold!=k); initial<-rep(0,ncol(z))
   for(i in seq_along(etas)){
    fit<-function(b)survkl::coxkl(zz[tr,,drop=FALSE],dd[tr],tt[tr],rep(1,length(tr)),RS=ss[tr],etas=etas[i],tol=cfg$coxkl_tol,Mstop=cfg$coxkl_maxit,backtrack=TRUE,data_sorted=TRUE,beta_initial=b)
    calc<-function(b){
     est<-fit(b); bb<-as.numeric(est$beta); lp<-drop(zz%*%bb)
     val<- -2*(pl(lp,dd,length(dd))-pl(lp[tr],dd[tr],length(tr)))/length(dd)
     stopifnot(all(is.finite(c(bb,val))))
     list(beta=bb,value=val)
    }
    ans<-tryCatch(calc(initial),error=identity)
    if(inherits(ans,"error")){
      reason<-conditionMessage(ans)
      if(any(initial!=0))ans<-tryCatch(calc(rep(0,ncol(z))),error=identity)
      retries[[length(retries)+1L]]<-list(fold=k,eta=etas[i],reason=reason,recovered=!inherits(ans,"error"))
    }
    if(!inherits(ans,"error")){initial<-ans$beta;mat[k,i]<-ans$value}
   }
  }
  loss<-colSums(mat)
 }
 final_errors<-list()
 for(i in order(loss)){
  if(!is.finite(loss[i]))next
  fit<-function(b=NULL)survkl::coxkl(z,train$delta,train$Y,rep(1,nrow(z)),RS=rs,etas=etas[i],tol=cfg$coxkl_tol,Mstop=cfg$coxkl_maxit,backtrack=TRUE,beta_initial=b)
  a<-tryCatch({
   o<-fit(); ref<-fit(as.numeric(o$beta)); stopifnot(max(abs(o$beta-ref$beta))<1e-5)
   beta<-as.numeric(o$beta)/scales
   obj<-list(beta=beta,baseline=.score_baseline(train$Y,train$delta,drop(x%*%beta)))
   p<-clip(.score_predict(obj,.score_x(score_data(test)),hs))
   stopifnot(all(p[,1:2]<=p[,2:3]))
   list(p=p,selected=etas[i],loss=loss,retries=retries,path_error=path_error,final_errors=final_errors)
  },error=identity)
  if(!inherits(a,"error"))return(a)
  final_errors[[as.character(etas[i])]]<-conditionMessage(a)
 }
 stop("CoxKL exhausted eligible eta candidates: ",path_error,"; ",paste(unlist(final_errors),collapse=" / "))
}
