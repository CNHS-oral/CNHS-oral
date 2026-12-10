source('r_scripts_library/common.R');require_packages(c('ggplot2','igraph'))
d<-read_metadata();lc<-read.csv('results/lifestyle_clusters.csv',row.names=1)
all_abundance<-list();tests<-list()
for(level in c('genus','shotgun_genus','species')){
 nodes<-read.csv(paste0('results/network_modules_',level,'.csv'))
 edges<-read.csv(paste0('results/network_edges_',level,'.csv'))
 x<-read_matrix(switch(level,genus='genus_relative.csv',shotgun_genus='shotgun_genus_relative.csv',species='species_relative.csv'))
 g<-read.csv(if(level=='genus')'results/stomatotypes.csv' else 'results/shotgun_stomatotypes.csv',row.names=1)
 # Module zero denotes unassigned features.
 for(m in setdiff(unique(nodes$module),0)){
  features<-intersect(nodes$feature[nodes$module==m],colnames(x))
  z<-data.frame(sample_id=rownames(x),level,module=m,abundance=rowSums(x[,features,drop=FALSE]))
  z$stomatotype<-g[z$sample_id,'stomatotype'];z$LC<-lc[z$sample_id,'LC'];z$province<-as.character(d[z$sample_id,'province'])
  all_abundance[[length(all_abundance)+1L]]<-z
  for(group in c('stomatotype','LC')){
   for(pair in combn(sort(unique(na.omit(z[[group]]))),2,simplify=FALSE)){
    left<-z$abundance[!is.na(z[[group]]) & z[[group]]==pair[1]];right<-z$abundance[!is.na(z[[group]]) & z[[group]]==pair[2]]
    tests[[length(tests)+1L]]<-data.frame(level,module=m,group,left=pair[1],right=pair[2],n_left=length(left),n_right=length(right),p=wilcox.test(left,right)$p.value)
   }
  }
 }
 graph<-igraph::graph_from_data_frame(edges,directed=FALSE,vertices=nodes$feature)
 set.seed(config$seed)
 pdf(paste0('plots/core_network_',level,'.pdf'),9,8)
 if(igraph::vcount(graph)){plot(graph,layout=igraph::layout_with_fr(graph,weights=NA),vertex.label.cex=.6,vertex.color=ifelse(nodes$module[match(igraph::V(graph)$name,nodes$feature)]==0,'grey80','lightgreen'),edge.color=ifelse(igraph::E(graph)$correlation>0,'#b2182b','#2166ac'),main=paste(level,'consensus (synthetic matrices)'))}else{plot.new();text(.5,.5,'No consensus edges')}
 dev.off()
 metrics<-read.csv(paste0('results/FigureS12_metrics_',level,'.csv'))
 for(metric in c('degree','betweenness')){
  p<-ggplot2::ggplot(metrics,ggplot2::aes(x=group,y=.data[[metric]]))+ggplot2::geom_boxplot()+ggplot2::theme_bw()+ggplot2::labs(title=paste(level,metric,'(synthetic matrices)'))
  ggplot2::ggsave(paste0('plots/FigureS12_',level,'_',metric,'.pdf'),p,width=9,height=5)
 }
}
z<-if(length(all_abundance))do.call(rbind,all_abundance) else data.frame(sample_id=character(),level=character(),module=integer(),abundance=numeric(),stomatotype=character(),LC=character(),province=character())
write_result(z,'core_module_sample_abundances')
t<-if(length(tests))do.call(rbind,tests) else data.frame(level=character(),module=integer(),group=character(),left=character(),right=character(),n_left=integer(),n_right=integer(),p=numeric())
write_result(t,'core_module_group_tests')
for(group in c('stomatotype','LC')){
 p<-ggplot2::ggplot(z[!is.na(z[[group]]),],ggplot2::aes(x=.data[[group]],y=abundance,fill=.data[[group]]))+ggplot2::geom_violin()+ggplot2::geom_boxplot(width=.2)+ggplot2::theme_bw()
 if(nrow(z))p<-p+ggplot2::facet_wrap(~level+module,scales='free_y') else p<-p+ggplot2::annotate('text',x=1,y=0,label='No assigned core modules')
 ggplot2::ggsave(paste0('plots/core_module_',group,'.pdf'),p,width=12,height=7)
}
a<-read.csv('results/network_modules_genus.csv');b<-read.csv('results/network_modules_shotgun_genus.csv')
a<-a$feature[a$module!=0];b<-b$feature[b$module!=0];shared<-intersect(a,b)
write_result(data.frame(feature=union(a,b),amplicon=union(a,b)%in%a,shotgun=union(a,b)%in%b,shared=union(a,b)%in%shared),'core_genus_overlap')
