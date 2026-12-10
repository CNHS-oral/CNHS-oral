source('r_scripts_library/common.R');require_packages('ggplot2')
sp<-read_matrix('species_relative.csv');strat<-read_matrix('species_pathway_stratified.csv');tax<-read.csv('Mock_data/taxonomy.csv')
selected<-tax$feature[tax$genus %in% c('Neisseria','Prevotella','Veillonella')]
parts<-strsplit(colnames(strat),'|',fixed=TRUE)
if(any(lengths(parts)!=2))stop('Expected pathway|species columns.')
path_ids<-vapply(parts,'[',character(1),1);species_ids<-vapply(parts,'[',character(1),2)
if(anyDuplicated(colnames(strat))||anyDuplicated(rownames(strat))||anyDuplicated(rownames(sp))||anyDuplicated(colnames(sp)))stop('Duplicate abundance identifiers.')
if(any(!rownames(strat)%in%rownames(sp)))stop('Missing taxonomic samples.')
sp<-sp[rownames(strat),,drop=FALSE]
if(any(!is.finite(sp))||any(!is.finite(strat))||any(sp<0)||any(strat<0))stop('Abundances must be finite and nonnegative.')
if(nrow(sp)<2||!length(selected))stop('At least two samples and selected species are required.')
B<-1000L;n<-nrow(sp)
set.seed(config$seed)
# Resample sample IDs jointly for taxonomy and functional contributions.
weights<-t(replicate(B,tabulate(sample.int(n,n,replace=TRUE),nbins=n)))
boot_sp<-weights %*% sp;boot_strat<-weights %*% strat
bootstrap_summary<-function(estimate,replicates){
 valid<-is.finite(replicates);count<-sum(valid)
 result<-list(lower=NA_real_,upper=NA_real_,p=NA_real_,n_valid=count,status='zero_total')
 if(!is.finite(estimate))return(result)
 if(count!=length(replicates)){result$status<-'undefined_resamples';return(result)}
 interval<-quantile(replicates,c(.025,.975),names=FALSE,type=7)
 result$lower<-interval[1];result$upper<-interval[2]
 if(diff(range(replicates))==0){result$status<-'degenerate_resamples';return(result)}
 # Approximate the null distribution using centered bootstrap differences.
 result$p<-(1+sum(abs(replicates-estimate)>=abs(estimate)))/(length(replicates)+1)
 result$status<-'estimated';result
}
rows<-list()
for(s in selected){
 if(!s%in%colnames(sp))stop('Missing selected species: ',s)
 for(path in unique(path_ids[species_ids==s & !grepl('UNINTEGRATED',path_ids)])){
  focal<-path_ids==path & species_ids==s;other<-path_ids==path & species_ids!=s
  members<-intersect(unique(species_ids[other & !grepl('unclassified',species_ids)]),colnames(sp))
  a<-sum(strat[,focal,drop=FALSE]);b<-sum(strat[,other,drop=FALSE])
  c<-sum(sp[,s]);d<-sum(sp[,members,drop=FALSE])
  pathway_share<-if(a+b>0)a/(a+b) else NA_real_
  taxonomic_share<-if(c+d>0)c/(c+d) else NA_real_
  delta<-pathway_share-taxonomic_share
  ba<-rowSums(boot_strat[,focal,drop=FALSE]);bb<-rowSums(boot_strat[,other,drop=FALSE])
  bc<-boot_sp[,s];bd<-rowSums(boot_sp[,members,drop=FALSE])
  boot_delta<-ba/(ba+bb)-bc/(bc+bd)
  inference<-bootstrap_summary(delta,boot_delta)
  rows[[length(rows)+1L]]<-data.frame(species=s,genus=tax$genus[match(s,tax$feature)],pathway=path,n_samples=n,pathway_share,taxonomic_share,share_difference=delta,lower=inference$lower,upper=inference$upper,p_value=inference$p,bootstrap_repeats=B,n_valid=inference$n_valid,status=inference$status)
 }
}
r<-do.call(rbind,rows);write_result(r,'FigureS22_species_participation')
for(metric in c('p_value','share_difference')){
 mat<-matrix(NA_real_,length(selected),length(unique(r$pathway)),dimnames=list(selected,unique(r$pathway)))
 mat[cbind(match(r$species,rownames(mat)),match(r$pathway,colnames(mat)))]<-r[[metric]]
 write.csv(mat,paste0('results/FigureS22_',metric,'_matrix.csv'))
}
write_result(data.frame(repeats=B,seed=config$seed,unit='sample',resampling='paired taxonomy and pathway rows',statistic='pathway share minus taxonomic share',interval='percentile 95%',test='two-sided centered bootstrap with plus-one correction',p_adjustment='none'),'FigureS22_bootstrap_settings')
p<-ggplot2::ggplot(r,ggplot2::aes(taxonomic_share,pathway_share,color=genus))+ggplot2::geom_point()+ggplot2::geom_abline(slope=1,intercept=0,linetype=2)+ggplot2::facet_wrap(~species)+ggplot2::theme_bw()+ggplot2::labs(x='Taxonomic abundance share',y='Pathway contribution share',title='Species contributions (synthetic data)')
ggplot2::ggsave('plots/FigureS22_species_participation.pdf',p,width=12,height=8)
