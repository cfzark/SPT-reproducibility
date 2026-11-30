# Simulation methods by design.
.table_methods<-c('T-GAM','Source-GAM','Pooled-GAM','Stratified-GAM','SPT','Target-Cox','CoxTL','POTL-Cox',
 'CoxKL','TransCox-BIC','DiscreteKL','Trans-AFT','Cox-RCS','Oracle')
paper_scope<-function(design,setting=NULL) {
 if(design=='G2')return(.table_methods)
 if(design %in% c('G3','G5'))return(c('T-GAM','SPT'))
 if(design %in% c('level','shape','reverse','structural_D'))return(c('T-GAM','SPT','PR-GAM','Fixed-center','Uncalibrated','SPT-tau0','DST'))
 if(design=='large_n')return(c('T-GAM','SPT-tau0','DST-tau0','SPT','DST'))
 stop('Unknown simulation design: ',design)
}
paper_check_methods<-function(design,methods,setting=NULL) {
 bad<-setdiff(methods,paper_scope(design,setting));if(length(bad))stop('Methods unavailable for this design: ',paste(bad,collapse=', '))
 stopifnot(!anyDuplicated(methods));invisible(TRUE)
}
