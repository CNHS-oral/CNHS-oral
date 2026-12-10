# External ROC inputs represent taxonomic profiles and C1A/C1B feature dictionaries.
# Cohorts and module memberships here are synthetic; species features retain their level.
# See DATA_SOURCES.md for the relation to Figure S19 and network-derived features.
if(Sys.getenv('CNHS_PREPARING')!='1')stop('Use prepare_mock_data.R.')
source('r_scripts_library/common.R')
set.seed(config$seed+20)
x<-read_matrix('external_reference_genus.csv')
core<-data.frame(feature=c('Prevotella','Veillonella','Leptotrichia','Alloprevotella','Neisseria','Haemophilus','Rothia','Capnocytophaga'),module=rep(c('C1A','C1B'),each=4))
# Define synthetic core dictionaries independently of external outcomes.
write.csv(core,'Mock_data/external_core_genera.csv',row.names=FALSE)
spcore<-data.frame(feature=paste0(rep(core$feature,each=2),rep(c('_species_A','_species_B'),nrow(core))),module=rep(core$module,each=2))
write.csv(spcore,'Mock_data/external_core_species.csv',row.names=FALSE)
d<-read.csv('Mock_data/external_cohorts.csv')
manifest<-data.frame(study=paste0('SIM_STUDY_',1:6),disease=c('periodontitis_shotgun','periodontitis_16S','head_neck_cancer','laryngeal_cancer','breast_cancer','tooth_decay'),level=c('species','genus','genus','genus','genus','species'))
dir.create('Mock_data/external_roc',showWarnings=FALSE)
for(i in seq_len(nrow(manifest))){
 study<-manifest$study[i]
 if(i<=5){z<-as.matrix(read.csv(paste0('Mock_data/external_genus/',study,'.csv'),row.names=1));meta<-d[d$study==study,c('sample_id','outcome')]}else{
  z<-x[sample(seq_len(nrow(x)),103,replace=TRUE),];rownames(z)<-paste0(study,'_',1:103)
  meta<-data.frame(sample_id=rownames(z),outcome=rbinom(103,1,.3))
 }
 if(manifest$level[i]=='species'){
  ratio<-matrix(runif(length(z),.25,.75),nrow(z),ncol(z))
  a<-z*ratio;b<-z*(1-ratio);colnames(a)<-paste0(colnames(z),'_species_A');colnames(b)<-paste0(colnames(z),'_species_B');z<-cbind(a,b)
 }
 write.csv(z,paste0('Mock_data/external_roc/',study,'_abundance.csv'))
 write.csv(meta,paste0('Mock_data/external_roc/',study,'_metadata.csv'),row.names=FALSE)
}
write.csv(manifest,'Mock_data/external_roc_studies.csv',row.names=FALSE)
