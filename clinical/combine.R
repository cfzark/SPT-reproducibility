source("clinical/common.R")
root <- file.path(dest,"full_followup")
fold_counts <- do.call(rbind, lapply(1:3, function(f) {
  d <- target[outer_fold == f, ]
  data.frame(fold=f, h=hs, test=nrow(d), train=nrow(target)-nrow(d),
             deaths=sapply(hs, function(h) sum(d$Y<=h & d$delta==1)),
             early_censored=sapply(hs, function(h) sum(d$Y<=h & d$delta==0)),
             follow_past=sapply(hs, function(h) sum(d$Y>h)))
}))
write.csv(fold_counts,file.path(root,"folds.csv"),row.names=FALSE)
rows <- list()
for(h in c(36,48,60)) for(s in 1:5){
  folds <- lapply(1:3,function(f)readRDS(file.path(root,"private",sprintf("boot_h%d_f%d_s%d.rds",h,f,s))))
  for(type in c("points","paired")) for(m in names(folds[[1]][[type]])){
    samples <- Reduce("+",lapply(folds,function(f)f[[type]][[m]]))/3
    count <- sum(vapply(folds,function(f)f$counts[[m]][if(type=="points") "valid" else "pairs"],integer(1)))
    row <- data.frame(type,h,size=c("100","250","500","1000","all")[s],method=m,count,attempted=if(s==5L)3L else 300L)
    for(metric in c("brier","auc")){
      values <- samples[metric,]
      stopifnot(all(is.finite(values)) || (all(is.na(values))))
      est <- values[1]; reps <- values[-1]
      row[[metric]] <- est
      row[[paste0(metric,"_se")]] <- sd(reps)
      if(type=="paired"){
        ci <- quantile(reps,c(.025,.975),na.rm=TRUE,names=FALSE)
        row[[paste0(metric,"_lo")]] <- ci[1]
        row[[paste0(metric,"_hi")]] <- ci[2]
      }
    }
    rows[[length(rows)+1L]] <- row
  }
}
for(type in c("points","paired")){
  tab <- do.call(rbind,Filter(function(r)r$type==type,rows))
  tab$type <- NULL
  if(type=="paired")names(tab)[names(tab)=="method"] <- "comparator"
  file <- if(type=="points") "mean_se.csv" else "paired_differences.csv"
  stopifnot(nrow(tab)==if(type=="points")210 else 195)
  write.csv(tab,file.path(root,file),row.names=FALSE,na="")
}
logs <- list.files(file.path(root,"private"),pattern="^status_h.*csv$",full.names=TRUE)
stopifnot(length(logs)==45L)
audit <- do.call(rbind,lapply(logs,read.csv,stringsAsFactors=FALSE))
stopifnot(nrow(audit)==3609L*14L,!anyDuplicated(audit[c("method","fold","h","r","size")]))
audit$km <- as.integer(audit$used=="KM" & audit$used!=audit$method)
audit$gam <- as.integer(audit$used=="T-GAM" & audit$used!=audit$method)
audit$cox <- as.integer(audit$used=="Target Cox" & audit$used!=audit$method)
audit$attempts <- 1L
agg <- aggregate(cbind(attempts,native_ok,gam,cox,km)~method+size+h,audit,sum)
stopifnot(all(agg$attempts==agg$native_ok+agg$gam+agg$cox+agg$km))
write.csv(agg,file.path(root,"fallback_counts.csv"),row.names=FALSE)
write.csv(audit[!audit$native_ok,],file.path(root,"fallback_log.csv"),row.names=FALSE)


diagnostics <- list.files(file.path(root,"private"),pattern="^tuning_h.*csv$",full.names=TRUE)
stopifnot(length(diagnostics)==45L)
write.csv(do.call(rbind,lapply(diagnostics,read.csv)),file.path(root,"tuning.csv"),row.names=FALSE)
warn <- audit[nzchar(audit$warning) & audit$method %in% c("Target Cox","Cox-RCS"),]
write.csv(warn,file.path(root,"cox_warnings.csv"),row.names=FALSE)

