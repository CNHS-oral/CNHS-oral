source('r_scripts_library/common.R');require_packages(c('ape','ggplot2'))
nodes<-read.csv('results/FigureS21_strain_associations.csv');d<-read_metadata();x<-read_matrix('pathway_counts.csv');x<-x/rowSums(x)
out<-list();idx<-0
for(sp in c('Neisseria_elongata','Prevotella_histicola')){
  tree<-ape::read.tree(paste0('Mock_data/trees/',sp,'.nwk'))
  relevant<-nodes[nodes$species==sp&nodes$FDR<.05,]
  if(!nrow(relevant))next
  for(node in unique(relevant$node)){
    tips<-ape::extract.clade(tree,node)$tip.label;ids<-intersect(tree$tip.label,rownames(x));inside<-ids%in%tips
    for(path in colnames(x)[1:8]){
      idx<-idx+1;out[[idx]]<-data.frame(species=sp,node,pathway=path,p=wilcox.test(x[ids,path]~inside,exact=FALSE)$p.value,mean_inside=mean(x[ids[inside],path]),mean_outside=mean(x[ids[!inside],path]),case_fraction=mean(d[ids[inside],'MetS']))
    }
  }
}
r<-if(length(out))do.call(rbind,out) else data.frame(species=character(),node=integer(),pathway=character(),p=numeric(),mean_inside=numeric(),mean_outside=numeric(),case_fraction=numeric())
r$FDR<-p.adjust(r$p,'BH');write_result(r,'FigureS23_strain_pathway_comparisons')
pdf('plots/FigureS23_strain_pathways.pdf',9,6)
if(nrow(r)){plot(r$mean_outside,r$mean_inside,col=ifelse(r$FDR<.05,'red','grey'),pch=16,xlab='Other clades',ylab='Selected clade',main='Pathway abundance (synthetic data)');abline(0,1,lty=2)}else{plot.new();text(.5,.5,'No significant clades in synthetic data')};dev.off()
