source('r_scripts_library/common.R');require_packages(c('DirichletMultinomial','clusterSim'))
x<-read_matrix('genus_counts.csv');rel<-x/rowSums(x)
fits<-lapply(config$cluster_k,function(k)DirichletMultinomial::dmn(x,k=k,seed=config$seed+k))
assignments<-lapply(fits,function(f)max.col(DirichletMultinomial::mixture(f),ties.method='first'))
scores<-vapply(assignments,function(g){
  if(length(unique(g))<2 || !identical(sort(unique(g)),seq_len(max(g))))return(NA_real_)
  clusterSim::index.G1(rel,g,d=dist(rel),centrotypes='medoids')
},numeric(1))
write_result(data.frame(k=config$cluster_k,CH=scores,Laplace=sapply(fits,DirichletMultinomial::laplace)),'DMM_model_selection')
best<-match(2,config$cluster_k);write_result(data.frame(sample_id=rownames(x),cluster=assignments[[best]]),'DMM_clusters')
g<-read.csv('results/stomatotypes.csv',row.names=1)
if(length(unique(assignments[[best]]))==2){
  dg<-label_clusters(rel,assignments[[best]])
  write_result(data.frame(cluster=levels(dg),Jaccard=sapply(levels(dg),function(v){a<-dg==v;b<-g[rownames(x),'stomatotype']==v;sum(a&b)/sum(a|b)})),'DMM_kmeans_Jaccard')
}
