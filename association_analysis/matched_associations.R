source('r_scripts_library/common.R')
filter_vif_repeats <- function(designs,limit=5) {
  selected<-colnames(designs[[1]])
  selected<-selected[vapply(selected,function(v)all(vapply(designs,function(x)sd(x[,v])>0,logical(1))),logical(1))]
  history<-list();step<-0L
  while(length(selected)>1){
    values<-sapply(designs,function(x)vapply(selected,function(v){
      other<-setdiff(selected,v)
      r<-summary(lm(x[,v]~x[,other,drop=FALSE]))$r.squared
      1/(1-r)
    },numeric(1)))
    worst<-apply(values,1,max);step<-step+1L
    history[[step]]<-data.frame(step,variable=selected,max_VIF=worst)
    removable<-setdiff(selected,'outcome')
    if(!length(removable))break
    if(all(is.finite(worst[removable]))&&max(worst[removable])<=limit)break
    selected<-setdiff(selected,removable[which.max(worst[removable])])
  }
  list(columns=setdiff(selected,'outcome'),history=if(length(history))do.call(rbind,history) else data.frame())
}
d<-read_metadata();out<-list();counter<-0
for(pair in list(c('genus_relative.csv','genus'),c('species_relative.csv','species'),c('pathway_counts.csv','pathway'))){
  x<-clr(read_matrix(pair[1]))
  for(y in c('MetS','OB','HTN','T2DM','DLD')){
    cohorts<-lapply(seq_len(config$matching_repeats),function(s){
      p<-read.csv(sprintf('results/matched/%s_%02d.csv',y,s))
      p<-p[p$case%in%rownames(x)&p$control%in%rownames(x),,drop=FALSE]
      d[c(p$case,p$control),,drop=FALSE]
    })
    # Retain residual imbalances identified across matched repeats.
    balance<-do.call(rbind,lapply(seq_len(config$matching_repeats),function(s)read.csv(sprintf('results/matched/%s_%02d_balance.csv',y,s))))
    residual<-aggregate(p~variable,balance,function(p)median(p.adjust(p,'BH')))
    covariates<-residual$variable[residual$p<.05]
    designs<-lapply(cohorts,function(dd){
      cv<-if(length(covariates))model.matrix(reformulate(covariates),dd)[,-1,drop=FALSE] else matrix(numeric(),nrow(dd),0)
      cbind(outcome=dd[[y]],cv)
    })
    selection<-filter_vif_repeats(designs,config$vif_limit)
    if(nrow(selection$history))write_result(selection$history,paste0('VIF_',pair[2],'_',y))
    write_result(data.frame(variable=selection$columns),paste0('adjustment_',pair[2],'_',y))
    for(s in seq_len(config$matching_repeats)){
    dd<-cohorts[[s]];ids<-rownames(dd)
    if(length(unique(dd[[y]]))<2)next
    cv<-designs[[s]][,selection$columns,drop=FALSE]
    design<-cbind(intercept=1,outcome=dd[[y]],cv)
    for(j in seq_len(ncol(x))){
      fit<-lm.fit(design,x[ids,j]);df<-length(ids)-fit$rank
      if(df<=0 || is.na(fit$coefficients[2]))next
      q<-qr.R(fit$qr);keep<-seq_len(fit$rank)
      var<-sum(fit$residuals^2)/df
      se_pivot<-sqrt(diag(chol2inv(q[keep,keep,drop=FALSE]))*var)
      se<-rep(NA_real_,ncol(design));se[fit$qr$pivot[keep]]<-se_pivot
      t<-fit$coefficients[2]/se[2];pv<-2*pt(-abs(t),df)
      counter<-counter+1;out[[counter]]<-data.frame(level=pair[2],outcome=y,repeat_id=s,feature=colnames(x)[j],n=length(ids),beta=fit$coefficients[2],se=se[2],statistic=t,p=pv,z=sign(t)*qnorm(pmax(pv/2,1e-300),lower.tail=FALSE))
    }
  }
}
}
r<-do.call(rbind,out)
r$FDR<-ave(r$p,interaction(r$level,r$outcome,r$repeat_id),FUN=function(p)p.adjust(p,'BH'))
write_result(r,'matched_associations_all_repeats')
# Summarize effects and adjusted p-values across matching repeats.
s<-aggregate(cbind(beta,z,FDR)~level+outcome+feature,r,median)
sig<-aggregate(I(FDR<config$fdr)~level+outcome+feature,r,mean);names(sig)[4]<-'significant_fraction'
s<-merge(s,sig);names(s)[names(s)=='FDR']<-'median_FDR_descriptive'
s$exploratory_stable<-s$median_FDR_descriptive<config$fdr
write_result(s,'matched_association_summary')
source('association_analysis/combine_repeats.R')
for(level in unique(s$level)){
  q<-s[s$level==level,];z<-xtabs(z~feature+outcome,q)
  heat_plot(z,paste0('Figure3_4b_S21_',level),'Matched associations')
}
