source('r_scripts_library/common.R');require_packages('ANCOMBC')
for(pair in list(c('genus_counts.csv','genus'),c('pathway_counts.csv','pathway'),c('species_counts.csv','species'))){
  x<-read_matrix(pair[1]);g<-read.csv('results/stomatotypes.csv',row.names=1)
  if(pair[2]=='species')g<-read.csv('results/shotgun_stomatotypes.csv',row.names=1)
  meta<-data.frame(stomatotype=factor(g[rownames(x),'stomatotype'],levels=c('Neisseria','Prevotella_Veillonella')),row.names=rownames(x))
  meta$sample_id<-rownames(meta)
  fit<-ANCOMBC::ancombc(data=t(x),meta_data=meta,taxa_are_rows=TRUE,formula='stomatotype',p_adj_method='BH',prv_cut=0,lib_cut=0,group='stomatotype',struc_zero=TRUE,neg_lb=TRUE,tol=1e-5,max_iter=100,conserve=TRUE,alpha=.05,global=FALSE,n_cl=1,verbose=FALSE)
  saveRDS(fit,paste0('results/ANCOMBC_',pair[2],'.rds'))
  r<-fit$res;term<-grep('Prevotella',colnames(r$lfc),value=TRUE)[1]
  ids<-if('taxon'%in%names(r$lfc))r$lfc$taxon else rownames(r$lfc)
  out<-data.frame(feature=ids,log2FC=as.numeric(r$lfc[[term]])/log(2),se_log2=as.numeric(r$se[[term]])/log(2),p=as.numeric(r$p_val[[term]]),FDR=as.numeric(r$q_val[[term]]))
  out$significant<-!is.na(out$FDR)&out$FDR<config$fdr&abs(out$log2FC)>config$pathway_log2fc
  write_result(out,paste0('ANCOMBC_',pair[2]))
  pdf(paste0('plots/Figure4a_S5_',pair[2],'_volcano.pdf'),8,6)
  plot(out$log2FC,-log10(pmax(out$FDR,1e-300)),pch=16,col=ifelse(out$significant,ifelse(out$log2FC>0,'#b2182b','#2166ac'),'grey'),xlab='Log2 fold change',ylab='-log10 FDR',main=paste(pair[2],'ANCOM-BC (synthetic data)'));abline(v=c(-.5,.5),h=-log10(.05),lty=2);dev.off()
}
# Aggregate stratified pathway contributions by exact identifiers.
x<-read_matrix('pathway_stratified.csv');parts<-strsplit(colnames(x),'|',fixed=TRUE)
out<-data.frame(pathway=sapply(parts,'[',1),genus=sapply(parts,'[',2),abundance=colMeans(x))
out$proportion<-out$abundance/ave(out$abundance,out$pathway,FUN=sum)
write_result(out,'genus_pathway_contribution_proportions')

# Compare each focal genus with other genus contributions within samples.
contributions<-list()
for(genus in c('Prevotella','Veillonella','Neisseria')){
 rows<-list()
 for(pathway in unique(out$pathway)){
  focal<-which(out$pathway==pathway & out$genus==genus)
  others<-which(out$pathway==pathway & out$genus!=genus)
  if(!length(focal)||!length(others))next
  a<-rowSums(x[,focal,drop=FALSE])+1e-300;b<-rowSums(x[,others,drop=FALSE])+1e-300
  test<-wilcox.test(a,b,paired=TRUE,alternative='greater')
  rows[[pathway]]<-data.frame(pathway,genus,LogFC=log2(mean(a)/mean(b)),p_value=test$p.value)
 }
 z<-do.call(rbind,rows);z<-z[complete.cases(z),,drop=FALSE]
 z$q_value<-p.adjust(z$p_value,method='holm');contributions[[genus]]<-z
}
tests<-do.call(rbind,contributions)
write_result(tests,'genus_pathway_contribution_tests')
combined<-merge(out,tests,by=c('pathway','genus'),all.x=TRUE)
combined$dominant<-!is.na(combined$q_value)&combined$q_value<.05
write_result(combined,'Figure4b_genus_contributions')
