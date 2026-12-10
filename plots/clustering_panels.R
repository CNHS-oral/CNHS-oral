source('r_scripts_library/common.R');require_packages('ggplot2')
u<-read.csv('results/UMAP.csv');k<-read.csv('results/stomatotypes.csv');p<-read.csv('results/PAM_clusters.csv');d<-read.csv('results/DMM_clusters.csv')
profiles<-read_matrix('genus_relative.csv');d$stomatotype<-label_clusters(profiles[d$sample_id,,drop=FALSE],d$cluster)
rows<-lapply(list(Kmeans=k,PAM=p,DMM=d),function(g){z<-u;z$stomatotype<-g$stomatotype[match(z$sample_id,g$sample_id)];z})
for(i in seq_along(rows))rows[[i]]$algorithm<-names(rows)[i]
z<-do.call(rbind,rows)
p<-ggplot2::ggplot(z,ggplot2::aes(UMAP1,UMAP2,color=stomatotype))+ggplot2::geom_point()+ggplot2::facet_wrap(~algorithm)+ggplot2::theme_bw()+ggplot2::labs(title='Clustering on a shared UMAP embedding (synthetic data)')
ggplot2::ggsave('plots/FigureS4_algorithm_UMAP.pdf',p,width=13,height=4)
