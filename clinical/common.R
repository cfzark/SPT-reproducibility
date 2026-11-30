source("R/init.R")
source("R/clinical.R")
dest <- Sys.getenv("SPT_RESULTS", "output/clinical")
dir.create(file.path(dest,"private"), recursive=TRUE, showWarnings=FALSE)
hs <- c(36,48,60)
h <- as.integer(Sys.getenv("SCANB_H","36"))
test_fold <- as.integer(Sys.getenv("SCANB_TEST_FOLD","1"))
clinical_input_dir <- Sys.getenv("SPT_CLINICAL_DATA", file.path("output", "clinical_inputs"))
read_cohort <- function(name) {
  path <- file.path(clinical_input_dir, paste0(name, ".csv"))
  if (!file.exists(path)) stop("Missing clinical input: ", path, ". See data/README.md to rebuild the cohort tables.")
  d <- read.csv(path, colClasses=c(id="character"))
  d$node <- factor(d$node, levels=c("0","1-3","4+"))
  d$grade <- factor(d$grade, levels=1:3)
  stopifnot(!anyNA(d), !anyDuplicated(d$id))
  d$grade2 <- as.numeric(d$grade=="2")
  d$grade3 <- as.numeric(d$grade=="3")
  d$node13 <- as.integer(d$node=="1-3")
  d$node4 <- as.integer(d$node=="4+")
  d
}
source_data <- read_cohort("SCAN-B")
target <- read_cohort("METABRIC")
split <- read.csv("data/outer_split.csv")
old_folds <- split$fold
row_map <- split$target_row
outer_fold <- old_folds[!is.na(row_map)]
stopifnot(identical(row_map[!is.na(row_map)],seq_len(nrow(target))),
          nrow(target)==1815, nrow(source_data)==2648, h %in% hs, test_fold %in% 1:3)
pool <- which(outer_fold!=test_fold)
old_pool <- which(old_folds!=test_fold)
test_index <- which(outer_fold==test_fold)
test <- target[test_index,]
sizes <- c(100L,250L,500L,1000L,length(pool))
training_ids <- function(r,n){
 if(n==length(pool))return(pool)
 set.seed(202611222+r)
 ids <- row_map[sample(old_pool)]
 head(ids[!is.na(ids)],n)
}
estimate_weights <- function(data,t,Y_col="Y",delta_col="delta",eps_G=.001,w_cap=Inf)
 pmin(.frozen_km_weights(data[[Y_col]],data[[delta_col]],t,eps=eps_G),w_cap)
.cur_retry_gam <- function(fit) {
 if(isTRUE(fit$converged))return(fit)
 .cens_initial_retry(fit)
}
y <- as.integer(test$Y<=h & test$delta==1)
w <- estimate_weights(test,h)
clinical_inner_folds <- function(data,t,k,seed){
  state <- .state_36m(data,t)
  if(all(table(state)>=k)) return(.paper_folds(data,t,k,seed))
  set.seed(seed)
  fold <- integer(nrow(data))
  for(level in levels(state)){
    ids <- which(state==level)
    if(length(ids)) fold[ids[sample.int(length(ids))]] <- rep(seq_len(k),length.out=length(ids))
  }
  stopifnot(all(fold %in% seq_len(k)),all(tabulate(fold,k)>0))
  fold
}


cox_predictions <- function(train,test,spline) {
  if(spline){
    for(v in c("age","size")){
      knots <- quantile(train[[v]],c(.1,.5,.9),names=FALSE)
      stopifnot(all(diff(knots)>0))
      basis <- function(x)splines::ns(x,knots=knots[2],Boundary.knots=knots[c(1,3)])
      train[[v]] <- basis(train[[v]])
      test[[v]] <- basis(test[[v]])
    }
  }
  limit <- if(spline)100L else 20L
  messages <- character()
  p <- withCallingHandlers({
    o <- coxph(Surv(Y,delta)~age+size+node+grade+er+pr+her2,data=train,ties="efron",singular.ok=FALSE,
               control=coxph.control(iter.max=limit))
    stopifnot(all(is.finite(c(o$loglik,coef(o)))),o$iter<limit)
    bh <- basehaz(o,centered=TRUE)
    H <- c(0,bh$hazard)[1L+findInterval(hs,bh$time)]
    lp <- predict(o,test,type="lp",reference="sample")
    risk <- -expm1(-outer(exp(lp),H))
    stopifnot(all(is.finite(risk)),all(risk>=0 & risk<=1),all(risk[,1:2]<=risk[,2:3]))
    ref <- -expm1(-summary(survfit(o,newdata=test[1:5,],se.fit=FALSE),times=hs,extend=TRUE)$cumhaz)
    stopifnot(max(abs(t(ref)-risk[1:5,]))<1e-8)
    risk
  },warning=function(w){
    msg <- conditionMessage(w)
    if(!grepl("^Loglik converged before variable .*coefficient may be infinite",msg))stop(msg)
    messages <<- unique(c(messages,msg))
    invokeRestart("muffleWarning")
  })
  list(p=p,warnings=messages)
}

.clean_map <- setNames(c("age","size","node13","node4","grade2","grade3","er","pr","her2"),c("age","size","node13","node4","grade2","grade3","er","pr","her2"))
.ext_p <- length(.clean_map)
score_data <- function(d) {
 x<-d[names(.clean_map)]
 names(x)<-paste0("X",seq_len(.ext_p))
 cbind(d[c("Y","delta")],x)
}
cfg <- jsonlite::fromJSON("config/score_transfer.json"); cfg$horizons <- hs
