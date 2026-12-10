source('r_scripts_library/common.R')
sp<-read_matrix('species_relative.csv');strat<-read_matrix('species_pathway_stratified.csv');paths<-read_matrix('pathway_counts.csv');tax<-read.csv('Mock_data/taxonomy.csv')
out<-list();idx<-0
assoc<-read.csv('results/matched_associations_formal.csv')
selected<-unique(assoc$feature[assoc$level=='pathway'&assoc$formal_FDR<.05])
for(s in colnames(sp)){
  genus<-tax$genus[match(s,tax$feature)]
  cols<-endsWith(colnames(strat),paste0('|',s));contribution<-strat[rownames(sp),cols,drop=FALSE]
  if(!any(cols))stop('Missing species pathway columns: ',s)
  ids<-vapply(strsplit(colnames(contribution),'|',fixed=TRUE),'[',character(1),1)
  selected_cols<-ids%in%selected
  participation<-if(any(selected_cols))rowSums(contribution[,selected_cols,drop=FALSE])/rowSums(paths)/pmax(sp[,s],1e-12) else rep(0,nrow(sp))
  idx<-idx+1;out[[idx]]<-data.frame(sample_id=rownames(sp),species=s,genus=genus,participation=participation,disease_associated=s%in%assoc$feature[assoc$level=='species'&assoc$formal_FDR<.05])
}
r<-do.call(rbind,out);write_result(r,'FigureS22_species_participation')
require_packages('ggplot2');p<-ggplot2::ggplot(r,ggplot2::aes(disease_associated,participation,fill=disease_associated))+ggplot2::geom_boxplot(outlier.shape=NA)+ggplot2::facet_wrap(~genus,scales='free_y')+ggplot2::theme_bw()+ggplot2::labs(title='Species pathway participation (synthetic data)')
ggplot2::ggsave('plots/FigureS22_species_participation.pdf',p,width=12,height=8)
