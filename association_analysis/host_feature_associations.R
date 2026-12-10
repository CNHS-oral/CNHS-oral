source('r_scripts_library/common.R')
d<-read_metadata();traits<-c('age','sex','province','high_salt_fat','smoking','alcohol','pm25','bmi','fpg','tg','hdl','ldl','tc','sbp','dbp')
out<-list();idx<-0
for(pair in list(c('genus_relative.csv','genus'),c('pathway_counts.csv','pathway'),c('species_relative.csv','species'))){
 x<-clr(read_matrix(pair[1]))
 for(s in seq_len(config$matching_repeats)){
  pairs<-read.csv(sprintf('results/matched/MetS_%02d.csv',s));pairs<-pairs[pairs$case%in%rownames(x)&pairs$control%in%rownames(x),,drop=FALSE];ids<-c(pairs$case,pairs$control);dd<-d[ids,]
  for(trait in traits){
   adjust<-setdiff(c('age','sex','province'),trait)
   if(is.numeric(dd[[trait]]) && length(unique(dd[[trait]]))>2)dd[[trait]]<-as.numeric(scale(dd[[trait]]))
   for(feature in colnames(x)){
    dd$abundance<-x[ids,feature];fit<-lm(reformulate(c(trait,adjust),'abundance'),dd);b<-coef(summary(fit));terms<-grep(paste0('^',trait),rownames(b),value=TRUE)
    for(term in terms){idx<-idx+1;p<-b[term,4];out[[idx]]<-data.frame(level=pair[2],trait,term,feature,repeat_id=s,n=nrow(dd),beta=b[term,1],p=p,z=sign(b[term,3])*qnorm(pmax(p/2,1e-300),lower.tail=FALSE))}
   }
  }
 }
}
r<-do.call(rbind,out);r$FDR<-ave(r$p,r$level,r$repeat_id,FUN=function(p)p.adjust(p,'BH'));write_result(r,'host_feature_associations_all_repeats')
s<-aggregate(cbind(beta,z,FDR)~level+trait+term+feature,r,median);write_result(s,'host_feature_association_summary')
for(level in unique(s$level)){a<-s[s$level==level,];z<-xtabs(z~feature+term,a);heat_plot(z,paste0('Figure3_4b_S21_host_',level),'Host-feature associations')}
