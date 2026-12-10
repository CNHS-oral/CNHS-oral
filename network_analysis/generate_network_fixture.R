# Figure S9 starts from FastSpar co-abundance estimates before WGCNA module analysis.
# These fixed matrices simulate that input; their p-values are not estimated tests.
# See Mock_data/DATA_SOURCES.md.
if(Sys.getenv('CNHS_PREPARING')!='1')stop('Use Rscript prepare_mock_data.R --overwrite to generate inputs.')
source('r_scripts_library/common.R')
# Simulate correlation outputs for downstream module tests.
set.seed(config$seed)
dir.create('Mock_data/network_fixture',showWarnings=FALSE)
for(level in c('genus','shotgun_genus','species')){
  file<-switch(level,genus='genus_relative.csv',shotgun_genus='shotgun_genus_relative.csv',species='species_relative.csv')
  features<-colnames(read_matrix(file));n<-length(features)
  group<-rep(c(1,2),length.out=n)
  for(s in c('Guangdong','Hebei','Jilin','LC1','LC2','LC3')){
    r<-outer(group,group,function(a,b)ifelse(a==b,.65,-.5));diag(r)<-1
    p<-matrix(.0005,n,n);diag(p)<-0;dimnames(r)<-dimnames(p)<-list(features,features)
    dir<-paste0('Mock_data/network_fixture/',level,'_',s);dir.create(dir,showWarnings=FALSE)
    write.table(r,file.path(dir,'correlation.tsv'),sep='\t',quote=FALSE,col.names=NA)
    write.table(p,file.path(dir,'pvalues.tsv'),sep='\t',quote=FALSE,col.names=NA)
  }
}
writeLines('Synthetic correlation and p-value fixtures, not FastSpar estimates.','Mock_data/network_fixture/DATA_NOTICE.txt')
