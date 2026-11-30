source('R/nn.R')
paper_nn<-function(d,h,out) {
 ff<-.paper_folds(d,36,5,2026092601L);grid<-expand.grid(size=c(4L,8L),decay=c(.1,1,10));L<-matrix(NA_real_,nrow(d),nrow(grid))
 for(g in seq_len(nrow(grid)))for(k in 1:5) {
  tr<-d[ff!=k,];va<-d[ff==k,];o<-.inn_fit(tr,h,grid$size[g],grid$decay[g],20261012L+h*1000L+k*10L+1:3)
  L[ff==k,g]<-ucv_validation(va,h,matrix(.inn_prob(o,va),ncol=1),.guard_km_fit(tr))$loss
 }
 grid$loss<-colMeans(L);g<-which.min(grid$loss);grid$selected<-seq_len(nrow(grid))==g
 write.csv(grid,file.path(out,paste0('NN_grid_',h,'.csv')),row.names=FALSE)
 o<-.inn_fit(d,h,grid$size[g],grid$decay[g],20261012L+h*1000L+1:3);o$kind<-'nn';o
}
