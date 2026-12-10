source('r_scripts_library/common.R')
d<-read_metadata()
vars<-c('pickled_food','smoking','smoking_amount','alcohol','drinking_amount','tea_habit','tea_amount','high_salt_fat','light_diet','mixed_diet','high_protein','high_fiber','exercise','physical_labor')
complete<-complete.cases(d[,c(vars,'sex')]);thresholds<-list();retained<-list()
# Apply sex-specific 1st and 99th percentile limits before scaling.
for(sex in c('male','female')){
 ids<-rownames(d)[complete & d$sex==sex]
 selected<-if(sex=='male')c('smoking_amount','drinking_amount','tea_amount') else c('smoking_amount','drinking_amount')
 keep<-rep(TRUE,length(ids))
 for(v in selected){
  q<-quantile(d[ids,v],c(.01,.99))
  thresholds[[length(thresholds)+1L]]<-data.frame(sex,variable=v,lower=q[1],upper=q[2],row.names=NULL)
  keep<-keep & d[ids,v]>=q[1] & d[ids,v]<=q[2]
 }
 retained[[sex]]<-ids[keep]
}
ids<-unlist(retained,use.names=FALSE);x<-scale(d[ids,vars])
if(any(!is.finite(x)))stop('Lifestyle variables must have nonzero variance.')
set.seed(123);fits<-lapply(2:10,function(k)kmeans(x,k,nstart=25,iter.max=50))
write_result(data.frame(k=2:10,CH=sapply(fits,function(f)ch_index(x,f$cluster))),'lifestyle_CH')
set.seed(123);f<-kmeans(x,3,nstart=25,iter.max=50)
# Map numeric clusters to the fixed lifestyle labels.
labels<-c('LC3','LC2','LC1');groups<-labels[f$cluster]
write_result(data.frame(sample_id=ids,LC=groups),'lifestyle_clusters')
write_result(do.call(rbind,thresholds),'lifestyle_filter_thresholds')
write_result(data.frame(sample_id=rownames(d),retained=rownames(d)%in%ids),'lifestyle_sample_selection')
centres<-aggregate(d[ids,vars],list(cluster=f$cluster),mean);centres$LC<-labels[centres$cluster]
write_result(centres,'lifestyle_centres')
z<-t(as.matrix(centres[,vars]));colnames(z)<-centres$LC;heat_plot(z,'Figure2a_S14_lifestyle','Lifestyle clusters')
ch<-read.csv('results/lifestyle_CH.csv');pdf('plots/FigureS14_CH.pdf',7,5);plot(ch$k,ch$CH,type='b',xlab='Number of clusters',ylab='CH index',main='Lifestyle clustering (synthetic data)');dev.off()
