source('r_scripts_library/common.R');require_packages(c('WGCNA','dynamicTreeCut','igraph'))
fixture<-TRUE
base<-'Mock_data/network_fixture'
if(!dir.exists(base))stop('Generate the synthetic network fixture first.')
all_nodes<-list();all_edges<-list()
for(level in c('genus','shotgun_genus','species')){
  edges<-list();metrics<-list()
  for(s in c('Guangdong','Hebei','Jilin','LC1','LC2','LC3')){
    dir<-paste0(base,'/',level,'_',s)
    r<-as.matrix(read.delim(file.path(dir,'correlation.tsv'),row.names=1,check.names=FALSE))
    p<-as.matrix(read.delim(file.path(dir,'pvalues.tsv'),row.names=1,check.names=FALSE))
    keep<-abs(r)>config$network_r&p<config$network_p;diag(keep)<-FALSE
    ij<-which(keep&upper.tri(keep),arr.ind=TRUE)
    e<-data.frame(from=rownames(r)[ij[,1]],to=colnames(r)[ij[,2]],correlation=r[ij],group=s)
    edges[[s]]<-e
    graph<-igraph::graph_from_data_frame(e,directed=FALSE,vertices=rownames(r))
    metrics[[s]]<-data.frame(feature=igraph::V(graph)$name,degree=igraph::degree(graph),betweenness=igraph::betweenness(graph,weights=NA),group=s)
  }
  common<-Reduce(intersect,lapply(edges,function(e)paste(e$from,e$to,sep='|')))
  ee<-do.call(rbind,edges);ee<-ee[paste(ee$from,ee$to,sep='|')%in%common,]
  e<-aggregate(correlation~from+to,ee,mean)
  nodes<-sort(unique(c(e$from,e$to)));r<-matrix(0,length(nodes),length(nodes),dimnames=list(nodes,nodes));diag(r)<-1
  r[cbind(match(e$from,nodes),match(e$to,nodes))]<-e$correlation;r[cbind(match(e$to,nodes),match(e$from,nodes))]<-e$correlation
  # Map negative, zero and positive signs to 0, 0.5 and 1.
  adjacency<-0.5+0.5*sign(r);diag(adjacency)<-1
  tom<-WGCNA::TOMsimilarity(adjacency,verbose=0);tree<-hclust(as.dist(1-tom),method='average')
  module<-dynamicTreeCut::cutreeDynamic(tree,method='tree',deepSplit=2)
  n<-data.frame(feature=nodes,module=module,level=level,fixture=fixture)
  write_result(n,paste0('network_modules_',level));write_result(e,paste0('network_edges_',level));write_result(do.call(rbind,metrics),paste0('FigureS12_metrics_',level))
  pdf(paste0('plots/network_',level,'.pdf'),9,6);plot(tree,main=paste('TOM modules',if(fixture)'(synthetic fixture)' else ''));dev.off()
  if(level=='genus')write_result(n,'core_modules')
  all_nodes[[level]]<-n;all_edges[[level]]<-e
}
