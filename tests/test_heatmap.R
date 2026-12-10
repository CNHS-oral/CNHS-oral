source('r_scripts_library/common.R')
observed<-NULL
image<-function(...){args<-list(...);observed<<-args$zlim;graphics::image(...)}
cases<-list(mixed=matrix(c(-2,0,8,1),2),positive=matrix(1:4,2),negative=matrix(-1:-4,2),zero=matrix(0,2,2),single=matrix(1,1,1))
for(name in names(cases)){
 z<-cases[[name]];heat_plot(z,paste0('test_heatmap_',name),'Association')
 limit<-max(abs(z));if(limit==0)limit<-1
 stopifnot(identical(observed,c(-limit,limit)))
}
heat_plot(matrix(NA_real_,2,2),'test_heatmap_missing','Association')
cat('PASS: symmetric color limits, single-cell, zero and missing-value plots.\n')
