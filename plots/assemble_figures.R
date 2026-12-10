source('r_scripts_library/common.R');require_packages('ggplot2')
library(ggplot2)
save_plot<-function(p,name,w=9,h=6)ggsave(file.path('plots',paste0(name,'.pdf')),p,width=w,height=h)
g<-read.csv('results/stomatotypes.csv',row.names=1);d<-read_metadata();x<-read_matrix('genus_relative.csv');lc<-read.csv('results/lifestyle_clusters.csv',row.names=1)
# Render the cohort workflow.
pdf('plots/Figure1a_workflow.pdf',9,5);plot.new();title('Cohort workflow (synthetic data)');text(.2,.65,paste(nrow(d),'16S samples'));text(.75,.65,paste(sum(d$shotgun),'shotgun samples'));arrows(.35,.65,.6,.65,length=.1);text(.5,.25,'Clustering -> Matching -> Associations -> Functional analysis');dev.off()
b<-read.csv('results/Figure2b_host_associations.csv');save_plot(ggplot(b,aes(term,variable,size=abs(z),colour=beta))+geom_point()+scale_colour_gradient2()+theme_bw()+theme(axis.text.x=element_text(angle=90,hjust=1))+labs(title='Host associations (synthetic data)'),'Figure2b_bubble',11,6)
ch<-read.csv('results/clustering_CH.csv');save_plot(ggplot(ch,aes(k,CH))+geom_line()+geom_point()+theme_bw()+labs(title='Cluster selection (synthetic data)'),'FigureS4_CH')
rel<-data.frame(sample_id=rep(rownames(x),ncol(x)),feature=rep(colnames(x),each=nrow(x)),abundance=as.vector(x));rel$stomatotype<-g[rel$sample_id,'stomatotype']
save_plot(ggplot(rel,aes(feature,abundance,fill=stomatotype))+geom_boxplot(outlier.shape=NA)+theme_bw()+theme(axis.text.x=element_text(angle=90,hjust=1))+labs(title='Taxonomic distributions (synthetic data)'),'FigureS5_S6_taxa')
z<-t(x);z<-z[order(rowMeans(z),decreasing=TRUE),order(g[rownames(x),'stomatotype'])];heat_plot(z,'FigureS5_abundance_heatmap','Genus abundance')
cc<-read.csv('results/cross_platform_concordance.csv');save_plot(ggplot(cc,aes(amplicon,shotgun,fill=Freq))+geom_tile()+geom_text(aes(label=Freq))+theme_bw()+labs(title='Cross-platform concordance (synthetic data)'),'FigureS8_concordance')
for(level in c('genus','shotgun_genus','species')){
  modules<-read.csv(paste0('results/network_modules_',level,'.csv'))
  xx<-read_matrix(switch(level,genus='genus_relative.csv',shotgun_genus='shotgun_genus_relative.csv',species='species_relative.csv'))
  if(!any(modules$module!=0))next
  zz<-do.call(rbind,lapply(setdiff(unique(modules$module),0),function(m){f<-intersect(modules$feature[modules$module==m],colnames(xx));data.frame(sample_id=rownames(xx),module=paste0('Module_',m),abundance=rowSums(xx[,f,drop=FALSE]))}))
  zz$province<-d[zz$sample_id,'province'];zz$LC<-lc[zz$sample_id,'LC'];zz$stomatotype<-g[zz$sample_id,'stomatotype']
  write_result(aggregate(abundance~module+province+LC,zz,mean),paste0('module_abundance_',level))
  save_plot(ggplot(zz,aes(LC,abundance,fill=stomatotype))+geom_boxplot()+facet_wrap(~module)+theme_bw()+labs(title=paste(level,'modules (synthetic network fixture)')),paste0('FigureS7_S10_S11_',level))
  met<-read.csv(paste0('results/FigureS12_metrics_',level,'.csv'));save_plot(ggplot(met,aes(group,degree))+geom_boxplot()+theme_bw()+labs(title=paste(level,'degree (synthetic fixture)')),paste0('FigureS12_',level))
}
pdf('plots/FigureS9_network_workflow.pdf',9,4);plot.new();text(.5,.7,'FastSpar correlations -> Six subgroup consensus');text(.5,.4,'Signed adjacency -> WGCNA TOM -> Dynamic tree cut');text(.5,.15,'Module abundance and network centrality');dev.off()
if(file.exists('results/FigureS13_individual_adonis.csv')){v<-read.csv('results/FigureS13_individual_adonis.csv');save_plot(ggplot(v,aes(reorder(variable,R2),R2))+geom_col()+coord_flip()+theme_bw()+labs(title='Explained variance (synthetic data)'),'FigureS13_adonis')}
before<-read.csv('results/balance_before_MetS.csv');after<-read.csv('results/matched/MetS_01_balance.csv');before$cohort<-'before';after$cohort<-'after';bb<-rbind(before,after)
save_plot(ggplot(bb,aes(variable,-log10(pmax(FDR,1e-300)),fill=cohort))+geom_col(position='dodge')+coord_flip()+theme_bw()+labs(title='Covariate balance (synthetic data)'),'FigureS15_balance')
distances<-do.call(rbind,lapply(seq_len(config$matching_repeats),function(s){p<-read.csv(sprintf('results/matched/MetS_%02d.csv',s));data.frame(repeat_id=s,distance=p$distance)}))
save_plot(ggplot(distances,aes(factor(repeat_id),distance))+geom_boxplot()+theme_bw()+theme(axis.text.x=element_blank())+labs(title='Matched distances (synthetic data)',x='Repeat'),'FigureS16_distances')
if(file.exists('results/Figure4b_genus_contributions.csv')){cc<-read.csv('results/Figure4b_genus_contributions.csv');cc<-cc[!grepl('SIM',cc$pathway),];save_plot(ggplot(cc,aes(pathway,proportion,fill=genus))+geom_col()+coord_flip()+theme_bw()+labs(title='Pathway contributions (synthetic data)'),'Figure4b_contributions',10,8)}
if(file.exists('results/FigureS22_pathway_participation.csv')){pp<-read.csv('results/FigureS22_pathway_participation.csv');pp<-pp[!grepl('SIM',pp$pathway),];save_plot(ggplot(pp,aes(pathway,genus,fill=prevalence))+geom_tile()+theme_bw()+theme(axis.text.x=element_text(angle=90,hjust=1))+labs(title='Pathway participation (synthetic data)'),'FigureS22_participation',11,7)}
if(file.exists('results/mediation_all.csv')){
  for(name in c('Figure5b_mediation','FigureS24_mediation')){
    m<-read.csv(paste0('results/',name,'.csv'))
    p<-ggplot(m,aes(feature,outcome,size=abs(proportion),colour=ACME))+geom_point()+scale_colour_gradient2()+theme_bw()+theme(axis.text.x=element_text(angle=90,hjust=1))+labs(title=paste(name,'(synthetic data)'))
    if(!nrow(m))p<-p+annotate('text',x=1,y=1,label='No mediators pass the specified threshold')
    save_plot(p,name)
  }
}

comparison<-read.csv('results/FigureS16_S17_method_comparison.csv')
for(metric in c('abundance','prevalence')){
 save_plot(ggplot(comparison,aes(method,.data[[metric]],fill=method))+geom_boxplot()+theme_bw()+labs(title=paste('Selected genera',metric,'(synthetic data)')),paste0('FigureS17_',metric))
}
counts<-as.data.frame(table(comparison$method));names(counts)<-c('method','genera')
save_plot(ggplot(counts,aes(method,genera,fill=method))+geom_col()+theme_bw()+labs(title='Selected genera (synthetic data)'),'FigureS16_selected_counts')
