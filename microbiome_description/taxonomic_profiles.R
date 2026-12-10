source('r_scripts_library/common.R');require_packages('ggplot2')
x<-read_matrix('genus_relative.csv');g<-read.csv('results/stomatotypes.csv',row.names=1)
taxonomy<-read.csv('Mock_data/genus_taxonomy_fixture.csv')
taxonomy<-taxonomy[match(colnames(x),taxonomy$genus),]
stopifnot(!anyNA(taxonomy$genus))
for(rank in c('phylum','order','family','genus')){
  levels<-unique(taxonomy[[rank]]);agg<-sapply(levels,function(v)rowSums(x[,taxonomy[[rank]]==v,drop=FALSE]))
  out<-data.frame(sample_id=rep(rownames(x),ncol(agg)),taxon=rep(colnames(agg),each=nrow(x)),relative_abundance=as.vector(agg))
  out$stomatotype<-g[out$sample_id,'stomatotype'];out$sample_id<-factor(out$sample_id,levels=rownames(x)[order(g[rownames(x),'stomatotype'])])
  p<-ggplot2::ggplot(out,ggplot2::aes(sample_id,relative_abundance,fill=taxon))+ggplot2::geom_col(width=1)+ggplot2::facet_grid(~stomatotype,scales='free_x',space='free_x')+ggplot2::theme_bw()+ggplot2::theme(axis.text.x=ggplot2::element_blank(),axis.ticks.x=ggplot2::element_blank())+ggplot2::labs(title=paste(rank,'profiles (synthetic taxonomy fixture)'),x='Samples')
  ggplot2::ggsave(paste0('plots/FigureS6_',rank,'.pdf'),p,width=11,height=5)
  write_result(out,paste0('taxonomic_profiles_',rank))
}
pdf('plots/FigureS2_composition.pdf',8,8);pie(colMeans(x),main='Genus composition (synthetic data)');dev.off()
set.seed(config$seed)
comparators<-matrix(rgamma(ncol(x)*7,2),ncol(x),dimnames=list(colnames(x),paste0('SIM_cohort_',1:7)));comparators<-sweep(comparators,2,colSums(comparators),'/')
comparators<-cbind(current=colMeans(x),comparators);heat_plot(comparators,'FigureS2_cohort_comparison','Synthetic cohort comparison')
acc<-sapply(seq(10,nrow(x),length.out=20),function(n)sum(colSums(x[seq_len(round(n)),,drop=FALSE]>0)>0))
write_result(data.frame(samples=round(seq(10,nrow(x),length.out=20)),observed_genera=acc),'FigureS2_accumulation')
