source('r_scripts_library/common.R')
require_packages(c('cluster','uwot','fpc','vegan'))
x <- read_matrix('genus_relative.csv'); x <- x[,colMeans(x>0)>=.02]
set.seed(config$seed)
fits <- lapply(config$cluster_k,function(k)kmeans(x,k,nstart=50,iter.max=100))
scores <- vapply(fits,function(m)ch_index(x,m$cluster),numeric(1))
# Use the paper two-stomatotype model; CH scores describe candidate partitions.
best <- fits[[match(2,config$cluster_k)]]
write_result(data.frame(k=config$cluster_k,CH=scores),'clustering_CH')
groups <- label_clusters(x,best$cluster)
js<-matrix(0,nrow(x),nrow(x));positive<-x+1e-12;positive<-positive/rowSums(positive)
for(i in seq_len(nrow(x)-1))for(j in (i+1):nrow(x)){
  midpoint<-(positive[i,]+positive[j,])/2
  js[i,j]<-js[j,i]<-.5*sum(positive[i,]*log(positive[i,]/midpoint))+.5*sum(positive[j,]*log(positive[j,]/midpoint))
}
pamfits<-lapply(config$cluster_k,function(k)cluster::pam(as.dist(js),k=k,diss=TRUE))
pamscores<-sapply(pamfits,function(f)ch_index(x,f$clustering))
write_result(data.frame(k=config$cluster_k,CH=pamscores),'PAM_model_selection')
# Evaluate the two-type PAM partition.
pamfit <- pamfits[[match(2,config$cluster_k)]]
pg <- label_clusters(x,pamfit$clustering)
write_result(data.frame(sample_id=rownames(x),stomatotype=groups,pam=pg),'stomatotypes')
# Estimate bootstrap cluster stability.
set.seed(config$seed)
stability <- fpc::clusterboot(x,B=config$cluster_bootstraps,bootmethod='boot',clustermethod=fpc::kmeansCBI,krange=2,seed=config$seed)
write_result(data.frame(cluster=seq_along(stability$bootmean),Jaccard=stability$bootmean),'cluster_stability')
jaccard <- function(a,b)sum(a&b)/sum(a|b)
write_result(data.frame(cluster=levels(groups),Jaccard=sapply(levels(groups),function(k)jaccard(groups==k,pg==k))),'kmeans_pam_jaccard')
set.seed(config$seed)
u <- uwot::umap(x,n_neighbors=15,min_dist=.1,n_threads=1,verbose=FALSE)
write_result(data.frame(sample_id=rownames(x),UMAP1=u[,1],UMAP2=u[,2],stomatotype=groups),'UMAP')
pdf('plots/Figure1b_UMAP.pdf',8,6);plot(u,col=c('#2166ac','#b2182b')[groups],pch=16,main='Stomatotypes (synthetic data)',xlab='UMAP 1',ylab='UMAP 2');legend('topright',levels(groups),col=c('#2166ac','#b2182b'),pch=16);dev.off()
pc <- cmdscale(vegan::vegdist(x,method='bray'),k=2,eig=TRUE,add=TRUE)
pdf('plots/FigureS3_PCoA.pdf',8,6);plot(pc$points,col=c('#2166ac','#b2182b')[groups],pch=16,main='Bray-Curtis PCoA (synthetic data)');dev.off()
shot <- read_matrix('shotgun_genus_relative.csv');species<-read_matrix('species_relative.csv')
set.seed(config$seed);sg <- label_clusters(shot,kmeans(species,2,nstart=50)$cluster)
write_result(data.frame(sample_id=rownames(shot),stomatotype=sg),'shotgun_stomatotypes')
write_result(as.data.frame(table(amplicon=groups[match(rownames(shot),rownames(x))],shotgun=sg)),'cross_platform_concordance')

write_result(data.frame(sample_id=rownames(x),stomatotype=pg),'PAM_clusters')
