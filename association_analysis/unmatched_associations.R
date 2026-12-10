source('r_scripts_library/common.R')
d<-read_metadata();x<-clr(read_matrix('genus_relative.csv'));out<-list();idx<-0
for(y in c('MetS','OB','HTN','T2DM','DLD'))for(feature in colnames(x)){
  dd<-d;dd$abundance<-x[rownames(dd),feature]
  fit<-lm(reformulate(c(y,config$covariates),'abundance'),dd);b<-coef(summary(fit))[y,]
  idx<-idx+1;out[[idx]]<-data.frame(feature,outcome=y,beta=b[1],se=b[2],p=b[4],z=sign(b[3])*qnorm(pmax(b[4]/2,1e-300),lower.tail=FALSE))
}
r<-do.call(rbind,out);r$FDR<-ave(r$p,r$outcome,FUN=function(p)p.adjust(p,'BH'));write_result(r,'unmatched_associations')
heat_plot(xtabs(z~feature+outcome,r),'FigureS17_unmatched','Covariate-adjusted associations')
matched<-read.csv('results/matched_associations_formal.csv');matched<-matched[matched$level=='genus',]
rel<-read_matrix('genus_relative.csv')
sets<-list(matched=unique(matched$feature[matched$formal_FDR<.05]),unmatched=unique(r$feature[r$FDR<.05]))
q<-do.call(rbind,lapply(names(sets),function(k){f<-sets[[k]];data.frame(method=rep(k,length(f)),feature=f,abundance=colMeans(rel[,f,drop=FALSE]),prevalence=colMeans(rel[,f,drop=FALSE]>0))}))
write_result(q,'FigureS16_S17_method_comparison')
