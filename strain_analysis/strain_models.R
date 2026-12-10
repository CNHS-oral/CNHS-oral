source('r_scripts_library/common.R');require_packages('ape')
d<-read_metadata();ids<-rownames(d)[d$shotgun==1]

species<-c('Neisseria_subflava','Veillonella_atypica','Veillonella_dispar','Prevotella_pleuritidis','Prevotella_denticola','Neisseria_sp_oral_taxon_014','Neisseria_elongata','Prevotella_histicola')
out<-list();idx<-0
for(sp in species){
  file<-paste0('Mock_data/trees/',sp,'.nwk')
  if(!file.exists(file))stop('Run prepare_mock_data.R first.')
  tree<-ape::read.tree(file);dd<-d[tree$tip.label,]
  for(node in seq_len(tree$Nnode)+length(tree$tip.label)){
    tips<-ape::extract.clade(tree,node)$tip.label
    dd$in_node<-as.integer(rownames(dd)%in%tips)
    if(min(table(dd$in_node))<10 || length(unique(dd$in_node))<2)next
    for(y in c('MetS','OB','HTN','T2DM','DLD')){
      fit<-glm(reformulate(c(y,'age','sex'),'in_node'),data=dd,family=binomial())
      b<-coef(summary(fit))[y,];idx<-idx+1
      out[[idx]]<-data.frame(species=sp,node=node,outcome=y,n_descendants=length(tips),beta=b[1],se=b[2],p=b[4])
    }
  }
  pdf(paste0('plots/FigureS21_S23_',sp,'.pdf'),9,9);plot(tree,show.tip.label=FALSE,main=paste(sp,'(synthetic tree)'));dev.off()
}
r<-do.call(rbind,out);r$FDR<-ave(r$p,r$species,r$outcome,FUN=function(p)p.adjust(p,'BH'));write_result(r,'FigureS21_strain_associations')
# Export node annotations for iTOL.
write.table(r[r$FDR<.05,c('species','node','outcome','beta')],'results/itol_node_annotations.tsv',sep='\t',quote=FALSE,row.names=FALSE)
