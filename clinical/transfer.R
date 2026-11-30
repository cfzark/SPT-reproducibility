source("clinical/common.R")
source("clinical/coxkl.R")
load_transcox_sources()
stopifnot(requireNamespace("RcppArmadillo",quietly=TRUE),requireNamespace("survkl",quietly=TRUE))
task<-as.integer(commandArgs(TRUE)[1])
stopifnot(task %in% 1:243)
test_fold<-(task-1L)%/%81L+1L; group<-1L+(task-1L)%%81L
test_index<-which(outer_fold==test_fold);old_pool<-which(old_folds!=test_fold);pool<-which(outer_fold!=test_fold)
test<-target[test_index,]
sources<-list()
for(kind in c("gam","nn"))for(hh in hs)
 sources[[paste(kind,hh)]]<-readRDS(file.path(dest,"private",sprintf("source_%s_%d.rds",kind,hh)))
sources$full<-readRDS(file.path(dest,"private","source_cox_full.rds"))
stopifnot(all(vapply(sources,function(v)identical(v$ids,target$id),logical(1))))
original_lp<-paper_source_lp
paper_source_lp<-function(o,d,h=NULL){
 if(o$kind!="stored")return(original_lp(o,d,h))
 id<-match(d$id,target$id);stopifnot(!anyNA(id),h==o$h)
 o$lp[id]
}
base_gam<-paper_gam
paper_gam<-function(d,h,k=5,interaction=FALSE,source=FALSE,clinical=FALSE,choose=FALSE){
 key<-digest::digest(list(d$id,h,k,interaction,source,clinical,choose))
 if(!exists(key,anchors,inherits=FALSE)){
  ans<-tryCatch(base_gam(d,h,k,interaction,source,clinical,choose),error=identity)
  assign(key,ans,anchors)
 }
 ans<-get(key,anchors);if(inherits(ans,"error"))stop(ans)
 ans
}
base_context3<-paper_context
paper_context<-function(src,d,h,interaction=FALSE,choose=FALSE,clinical=FALSE){
 key<-digest::digest(list(src$label,d$id,h))
 if(!exists(key,contexts,inherits=FALSE))assign(key,tryCatch(base_context3(src,d,h,interaction,choose,clinical),error=identity),contexts)
 ans<-get(key,contexts);if(inherits(ans,"error"))stop(ans)
 ans
}
original_predict<-paper_predict
paper_predict<-function(fit,ctx,d){
 for(v in c("node","grade"))if(any(!as.character(d[[v]]) %in% ctx$anchor$fit$xlevels[[v]]))stop("Missing training level for ",v)
 original_predict(fit,ctx,d)
}
repair<-function(d,folds){
 state<-.state_36m(d,36)
 # Adjust inner splits when a training partition lacks a factor level.
 violations<-function(ff)unlist(lapply(c("grade","node"),function(v){
  sapply(split(ff,d[[v]],drop=TRUE),function(x)length(unique(x))<2L)
 }))
 for(it in seq_len(6)){
  bad<-sum(violations(folds));if(!bad)return(folds)
  success<-FALSE
  for(v in c("grade","node")){
   for(ix in split(seq_len(nrow(d)),d[[v]],drop=TRUE)){
    if(length(unique(folds[ix]))!=1L)next
    for(a in ix){
     for(b in which(folds!=folds[a] & state==state[a])){
      trial<-folds;trial[c(a,b)]<-folds[c(b,a)]
      if(sum(violations(trial))<bad){folds<-trial;success<-TRUE;break}
     }
     if(success)break
    }
    if(success)break
   }
   if(success)break
  }
  if(!success)stop("Cannot preserve training support for grade and nodal group")
 }
 stopifnot(!any(violations(folds)));folds
}
attempt<-function(expr){
 warns<-character()
 obj<-tryCatch(withCallingHandlers(expr,warning=function(w){warns<<-unique(c(warns,conditionMessage(w)));invokeRestart("muffleWarning")}),error=function(e)list(error=conditionMessage(e)))
 obj$warnings<-warns
 obj
}
pack<-function(p){
 stopifnot(length(p)==nrow(test),all(is.finite(p)),all(p>=0 & p<=1))
 list(p=as.numeric(p))
}
indices<-seq(group,401L,by=81L)
if(length(commandArgs(TRUE))==2L)indices<-intersect(indices,as.integer(commandArgs(TRUE)[2]))
for(i in indices){
 r<-if(i==401L)101L else 1L+(i-1L)%/%4L
 n<-if(i==401L)length(pool) else c(100L,250L,500L,1000L)[1L+(i-1L)%%4L]
 idx<-training_ids(r,n);raw<-target[idx,]
 outfile<-file.path(dest,"private",sprintf("transfer_f%d_r%03d_n%d.rds",test_fold,r,n))
 if(file.exists(outfile))next
 seed<-800000L+10000L*r+n
 spts<-list();anchors<-new.env(parent=emptyenv());contexts<-new.env(parent=emptyenv())
 s<-score_data(source_data);tr<-score_data(raw);tr$row_id<-idx
 cx<-list(full=list(CoxKL=attempt(fit_kl(tr,sources$full$breslow,seed)),
  "Trans-Cox"=attempt({
   nm<-paste0("X",seq_len(.ext_p))
   o<-fit_transcox_model(s,tr,nm,nm,select_bic=TRUE,backend="r")
   stopifnot(all(is.finite(c(o$fit$new_beta,o$fit$new_IntH))),length(o$fit$new_IntH)==length(o$fit$time))
   p<-sapply(hs,function(hh)predict_transcox_risk_t(o,score_data(test),hh)$p_event_t)
   stopifnot(all(is.finite(p)),all(p>=0 & p<=1),all(p[,1:2]<=p[,2:3]+1e-10))
   list(p=clip(p),lambda=c(o$lambda1,o$lambda2))
  })))
 for(j in seq_along(hs)){
  hh<-hs[j];common<-list();branches<-list()
  ff<-clinical_inner_folds(raw,36,3,seed);adj<-tryCatch(repair(raw,ff),error=identity)
  for(m in c("Pooled-GAM","Stratified-GAM"))common[[m]]<-attempt(pack(paper_pool(source_data,raw,test,hh,group=m=="Stratified-GAM",clinical=TRUE)))
  for(k in c("gam","nn","full")){
   is_cox<-k=="full"
   lp<-if(is_cox)sources[[k]]$lp[,j] else sources[[paste(k,hh)]]$lp
   src<-list(kind="stored",h=hh,lp=lp,label=k)
   suffix<-if(is_cox)"Cox" else toupper(k)
   tmp<-list()
   tmp[[paste0("Direct-",suffix)]]<-pack(plogis(lp[test_index]))
   
   tmp[[paste0("SPT-",suffix)]]<-attempt({
    if(inherits(adj,"error"))stop(adj)
    fit<-paper_transfer(src,raw,test,hh,adj,"SPT",clinical=TRUE)
    obj<-pack(fit$predictions[,"SPT"])
    obj$tau<-fit$fits[["SPT"]]$tau
    obj$rho<-fit$fits[["SPT"]]$rho
    obj
   })
   if(is_cox)branches[[k]]<-tmp else common<-c(common,tmp)
  }
  spts[[j]]<-list(common=common,windows=branches)
 }
 temp<-tempfile(tmpdir=dirname(outfile))
 saveRDS(list(idx=idx,test=test_index,cox=cx,horizons=spts),temp);stopifnot(file.rename(temp,outfile))
}
