source('r_scripts_library/common.R')
d<-read_metadata();g<-read.csv('results/stomatotypes.csv',row.names=1)
d$stomatotype<-as.integer(g[rownames(d),'stomatotype']=='Prevotella_Veillonella')
out<-list()
for(y in c('MetS','OB','HTN','T2DM','DLD')){
  f<-glm(reformulate(c('stomatotype',config$covariates),y),data=d,family=binomial())
  b<-coef(summary(f))['stomatotype',];out[[y]]<-data.frame(outcome=y,beta=b[1],se=b[2],z=b[3],p=b[4],OR=exp(b[1]),lower=exp(b[1]-1.96*b[2]),upper=exp(b[1]+1.96*b[2]))
}
r<-do.call(rbind,out);r$FDR<-p.adjust(r$p,'BH');write_result(r,'Figure2c_disease_OR')
pdf('plots/Figure2c_forest.pdf',7,5);par(mar=c(5,7,3,2));plot(r$OR,seq_len(nrow(r)),xlim=range(c(r$lower,r$upper)),yaxt='n',xlab='Odds ratio',ylab='',main='Disease associations (synthetic data)',pch=16);segments(r$lower,seq_len(nrow(r)),r$upper,seq_len(nrow(r)));axis(2,seq_len(nrow(r)),r$outcome,las=2);abline(v=1,lty=2);dev.off()
out<-list()
for(v in config$covariates){
  dd<-d
  continuous<-is.numeric(dd[[v]]) && length(unique(dd[[v]]))>2
  if(continuous){
    dd[[v]]<-as.numeric(scale(dd[[v]]))
    f<-lm(reformulate('stomatotype',v),data=dd);b<-coef(summary(f))['stomatotype',,drop=FALSE]
    rownames(b)<-v
  }else{f<-glm(reformulate(v,'stomatotype'),data=dd,family=binomial());b<-coef(summary(f))[-1,,drop=FALSE]}
  out[[v]]<-data.frame(variable=v,term=rownames(b),beta=b[,1],se=b[,2],z=b[,3],p=b[,4],model=if(continuous)'standardized_linear' else 'logistic')
}
r<-do.call(rbind,out);r$FDR<-p.adjust(r$p,'BH');write_result(r,'Figure2b_host_associations')
