# Figure S19 external associations use cohort abundances and case/control labels.
# Reference profiles, existing-type labels and external profiles here are synthetic.
# See DATA_SOURCES.md for reference-center transfer and input origins.
if(Sys.getenv('CNHS_PREPARING')!='1')stop('Use prepare_mock_data.R.')
source('r_scripts_library/common.R')
x<-read_matrix('genus_relative.csv');set.seed(config$seed+19)
# Simulate reference communities with distinct taxon occurrence patterns.
labels<-rep(c('Neisseria','Prevotella_Veillonella'),each=100)
reference<-matrix(rgamma(200*ncol(x),2),200,ncol(x),dimnames=list(sprintf('SIM_REF_%03d',1:200),colnames(x)))
reference[labels=='Neisseria',c('Prevotella','Veillonella','Leptotrichia','Alloprevotella')]<-0
reference[labels=='Prevotella_Veillonella',c('Neisseria','Haemophilus','Rothia','Capnocytophaga')]<-0
reference[labels=='Neisseria','Neisseria']<-reference[labels=='Neisseria','Neisseria']+30
reference[labels=='Prevotella_Veillonella','Prevotella']<-reference[labels=='Prevotella_Veillonella','Prevotella']+25
reference[labels=='Prevotella_Veillonella','Veillonella']<-reference[labels=='Prevotella_Veillonella','Veillonella']+15
reference<-reference/rowSums(reference)
write.csv(reference,'Mock_data/external_reference_genus.csv')
write.csv(data.frame(sample_id=rownames(reference),stomatotype=labels),'Mock_data/external_reference_stomatotypes.csv',row.names=FALSE)
n<-c(140,150,160,148,160);disease<-c('periodontitis_shotgun','periodontitis_16S','head_neck_cancer','laryngeal_cancer','breast_cancer')
dir.create('Mock_data/external_genus',showWarnings=FALSE)
meta<-list()
for(i in seq_along(n)){
 study<-paste0('SIM_STUDY_',i);ids<-paste0(study,'_',seq_len(n[i]))
 latent<-sample(rep(1:2,length.out=n[i]))
 z<-reference[vapply(latent,function(g)sample(which(labels==c('Neisseria','Prevotella_Veillonella')[g]),1),integer(1)),,drop=FALSE]
 z<-z*matrix(runif(length(z),.8,1.2),nrow(z));z<-z/rowSums(z);rownames(z)<-ids
 # Include mixed communities near the assignment boundary.
 ambiguous<-seq_len(max(2,floor(n[i]*.1)))
 z[ambiguous,]<-matrix(colMeans(reference),length(ambiguous),ncol(z),byrow=TRUE)
 write.csv(z,paste0('Mock_data/external_genus/',study,'.csv'))
 meta[[i]]<-data.frame(sample_id=ids,study,disease=disease[i],outcome=rbinom(n[i],1,ifelse(latent==2,.6,.35)))
}
write.csv(do.call(rbind,meta),'Mock_data/external_cohorts.csv',row.names=FALSE)
