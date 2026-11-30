source("clinical/common.R")
task <- as.integer(commandArgs(TRUE)[1])
stopifnot(task %in% 1:4)
if(task<=3L){
 hh <- hs[task]
 gm <- paper_gam(source_data,hh,k=10,source=TRUE,clinical=TRUE)
 nn <- paper_nn(source_data,hh,dest)
 stopifnot(identical(nn$covariates,names(.clean_map)),ncol(.score_x(score_data(source_data)))==9L)
 for(kind in c("gam","nn")){
  model <- if(kind=="gam") gm else nn
  lp <- paper_source_lp(model,target,hh)
  stopifnot(length(lp)==nrow(target),all(is.finite(lp)))
  saveRDS(list(model=model,lp=lp,ids=target$id),file.path(dest,"private",sprintf("source_%s_%d.rds",kind,hh)))
 }
} else {
 s <- source_data
 sc <- make_scaler(s,c("age","size")); z <- apply_scaler(s,sc)
 o<-coxph(Surv(Y,delta)~age_sc+size_sc+node13+node4+grade2+grade3+er+pr+her2,data=z,ties="efron",singular.ok=FALSE,x=TRUE,y=TRUE,model=TRUE,control=coxph.control(iter.max=100,eps=1e-9))
 stopifnot(o$iter<100L,all(is.finite(coef(o))),length(coef(o))==9L)
 model<-list(kind="cox",fit=o,scaler=sc,baseline=basehaz(o,centered=FALSE))
 lp<-sapply(hs,function(hh)paper_source_lp(model,target,hh))
 for(ix in split(seq_len(nrow(target)),ceiling(seq_len(nrow(target))/175))){
  ref<-clip(1-summary(survfit(o,newdata=apply_scaler(target[ix,],sc),se.fit=FALSE),times=hs,extend=TRUE)$surv)
  stopifnot(max(abs(t(ref)-plogis(lp[ix,])))<1e-10)
 }
 saveRDS(list(model=model,lp=lp,ids=target$id,breslow=.score_source(score_data(s))),file.path(dest,"private","source_cox_full.rds"))
}
