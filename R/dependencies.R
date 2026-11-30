# Load third-party implementations when needed for a comparison.
load_transcox_sources<-function() {if(!exists('TransCox_R',mode='function'))source('R/transcox.R');invisible(TRUE)}
.score_load<-function(kind) {
 if(kind=='coxkl')stopifnot(requireNamespace('survkl',quietly=TRUE))
 if(kind=='potl' && !exists('.potl_api',inherits=TRUE)) {
  .potl_api<<-new.env(parent=globalenv())
  Rcpp::sourceCpp('external/POTL/EM.cpp',env=.potl_api,cacheDir=file.path(tempdir(),'spt_potl'),rebuild=FALSE)
 }
}
.nc_load<-function(kind) {
 if(kind=='discretekl')stopifnot(requireNamespace('DiscreteKL',quietly=TRUE)) else if(!exists('.aft_api',inherits=TRUE)) {
  suppressPackageStartupMessages(library(glmnet))
  .aft_api<<-new.env(parent=globalenv());sys.source('external/Trans-AFT/Simulation-Functions.R',.aft_api)
  .aft_api$cv.glmnet<-function(...) {
   args<-list(...);args$foldid<-sample(rep(seq_len(args$nfolds),length.out=nrow(args[[1]])))
   fit<-do.call(glmnet::cv.glmnet,args);.aft_api$last_cv<-fit;.aft_api$last_foldid<-args$foldid;fit
  }
 }
}
paper_load_coxtl<-function() {
 if(exists('.suite_coxtl_env',inherits=TRUE))return(invisible(NULL))
 .suite_coxtl_env<<-new.env(parent=globalenv())
 sys.source('external/CoxTL/run_CoxTL.R',.suite_coxtl_env);sys.source('external/CoxTL/density_opt.R',.suite_coxtl_env)
 .suite_coxtl_env$rcorr.cens<-Hmisc::rcorr.cens;.suite_coxtl_env$Surv<-survival::Surv;.suite_coxtl_env$strat<-rms::strat
 f<-.suite_coxtl_env$run_CoxTL;b<-body(f);stopifnot(identical(b[[length(b)]],quote(return(cox_final))))
 b[[length(b)]]<-quote({attr(cox_final,'native_tuning')<-list(scores=cv_record,folds=split_set,grid=lam_set,selected=lam_best,size_ratio=size_ratio);return(cox_final)})
 body(f)<-b;.suite_coxtl_env$run_CoxTL<-f
}
paper_log<-function(out,prefix) {
 e<-new.env();e$stage<-'init';e$write<-function(x,name)write.csv(x,file.path(out,paste0(prefix,'_',name,'.csv')),row.names=FALSE);e
}
paper_comparator<-function(method,s,t,te,hs,seed,out) {
 oldopt<-options(spt.paper.clinical=FALSE);on.exit(options(oldopt),add=TRUE)
 if(method=='Cox-RCS')return(predict_spline_cox(t,te,hs))
 if(method=='CoxTL')paper_load_coxtl()
 if(method %in% c('Target-Cox','CoxKL','POTL-Cox')) {
  cfg<-jsonlite::fromJSON('config/score_transfer.json');cfg$horizons<-hs
  if(method=='Target-Cox')o<-.score_source(t) else {
   sc<-.score_source(s)
   if(method=='CoxKL') {.score_load('coxkl');o<-.usim_coxkl_extended(t,sc,seed,cfg)}
   else {.score_load('potl');o<-.score_potl(t,sc,seed,cfg)}
   write.csv(o$trace,file.path(out,paste0(method,'_tuning.csv')),row.names=FALSE)
  }
  return(clip(.score_predict(o,.score_x(te),hs)))
 }
 .r100_extra_fit(method,s,t,te,hs,seed,paper_log(out,method))
}

predict_spline_cox <- function(train, test, horizons) {
    for (variable in paste0("X", 3:7)) {
        knots <- quantile(train[[variable]], c(.1, .5, .9), names = FALSE)
        basis <- splines::ns(train[[variable]], knots = knots[2],
                             Boundary.knots = knots[c(1, 3)])
        test[[variable]] <- predict(basis, test[[variable]])
        train[[variable]] <- basis
    }
    formula <- reformulate(paste0("X", 1:7), response = "Surv(Y, delta)")
    fit <- coxph(formula, data = train, ties = "efron", singular.ok = FALSE,
                 control = coxph.control(iter.max = 100))
    stopifnot(fit$iter < 100, all(is.finite(c(coef(fit), fit$loglik))))
    bh <- basehaz(fit, centered = TRUE)
    H <- c(0, bh$hazard)[1L + findInterval(horizons, bh$time)]
    lp <- predict(fit, test, type = "lp", reference = "sample")
    risks <- -expm1(-outer(exp(lp), H))
    check <- summary(survfit(fit, newdata = test[1:3, ], se.fit = FALSE),
                     times = horizons, extend = TRUE)$cumhaz
    stopifnot(all(is.finite(risks)), all(risks >= 0 & risks <= 1),
              max(abs(risks[1:3, ] + expm1(-t(check)))) < 1e-8)
    risks
}

