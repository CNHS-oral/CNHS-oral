source('r_scripts_library/common.R');require_packages('ape')
nodes<-read.csv('results/FigureS21_strain_associations.csv');d<-read_metadata()
x<-read_matrix('pathway_counts.csv');x<-x/rowSums(x)
comparisons<-read.csv('results/FigureS23_strain_pathway_comparisons.csv')
counts<-list()
# Annotate internal nodes with fitted associations and observed case/control counts.
for(sp in unique(nodes$species)){
 tree<-ape::read.tree(paste0('Mock_data/trees/',sp,'.nwk'))
 for(outcome in c('MetS','OB','HTN','T2DM','DLD')){
  selected<-nodes[nodes$species==sp & nodes$outcome==outcome & nodes$FDR<.05,]
  pdf(paste0('plots/annotated_tree_',sp,'_',outcome,'.pdf'),10,10)
  ape::plot.phylo(tree,show.tip.label=FALSE,main=paste(sp,outcome,'(synthetic tree)'))
  if(nrow(selected)){
   colors<-ifelse(selected$beta>0,'#b2182b','#2166ac')
   ape::nodelabels(node=selected$node,pch=21,bg=colors,cex=.8)
   for(node in selected$node){
    ids<-ape::extract.clade(tree,node)$tip.label;values<-d[ids,outcome]
    counts[[length(counts)+1L]]<-data.frame(species=sp,outcome,node,cases=sum(values==1,na.rm=TRUE),controls=sum(values==0,na.rm=TRUE))
   }
  }
  legend('topleft',c('Positive association','Negative association'),pch=21,pt.bg=c('#b2182b','#2166ac'),bty='n',cex=.7)
  dev.off()
 }
}
counts<-if(length(counts))do.call(rbind,counts) else data.frame(species=character(),outcome=character(),node=integer(),cases=integer(),controls=integer())
write_result(counts,'strain_node_case_control_counts')
# Pair clade pathway distributions with case/control composition and tree position.
for(sp in c('Neisseria_elongata','Prevotella_histicola')){
 tree<-ape::read.tree(paste0('Mock_data/trees/',sp,'.nwk'));z<-comparisons[comparisons$species==sp,]
 pdf(paste0('plots/FigureS23_panels_',sp,'.pdf'),13,5)
 if(!nrow(z)){plot.new();text(.5,.5,'No selected clades (synthetic data)')}
 for(i in seq_len(nrow(z))){
  node<-z$node[i];path<-z$pathway[i];tips<-ape::extract.clade(tree,node)$tip.label;ids<-intersect(tree$tip.label,rownames(x));inside<-ids%in%tips
  par(mfrow=c(1,3),mar=c(5,4,4,1))
  boxplot(x[ids,path]~factor(inside,levels=c(FALSE,TRUE),labels=c('Other clades','Selected clade')),xlab='',ylab='Relative pathway abundance',main=paste(path,'node',node,'(synthetic)'))
  values<-d[tips,'MetS'];pie(c(sum(values==1,na.rm=TRUE),sum(values==0,na.rm=TRUE)),labels=c('MetS','Control'),col=c('#b2182b','#2166ac'),main='Samples within clade')
  ape::plot.phylo(tree,show.tip.label=FALSE,main=sp);ape::nodelabels(node=node,pch=21,bg='gold',cex=1.2)
 }
 dev.off()
}
