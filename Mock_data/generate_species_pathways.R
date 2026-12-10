# Figure S22 uses species-stratified shotgun functional profiles.
# Abundance-proportional allocation here constructs synthetic inputs only.
# It does not infer species functions from taxonomic abundance. See DATA_SOURCES.md.
if(Sys.getenv('CNHS_PREPARING')!='1')stop('Use prepare_mock_data.R.')
source('r_scripts_library/common.R')
sp<-read_matrix('species_relative.csv');strat<-read_matrix('pathway_stratified.csv');tax<-read.csv('Mock_data/taxonomy.csv')
parts<-lapply(colnames(sp),function(s){
 genus<-tax$genus[match(s,tax$feature)];members<-intersect(colnames(sp),tax$feature[tax$genus==genus])
 total<-rowSums(sp[,members,drop=FALSE]);cols<-endsWith(colnames(strat),paste0('|',genus))
 contribution<-strat[rownames(sp),cols,drop=FALSE]
 if(any(total==0 & rowSums(contribution)!=0))stop('Nonzero pathway contribution for an absent genus.')
 share<-numeric(length(total));positive<-total>0;share[positive]<-sp[positive,s]/total[positive]
 contribution<-contribution*share
 ids<-vapply(strsplit(colnames(contribution),'|',fixed=TRUE),'[',character(1),1)
 colnames(contribution)<-paste(ids,s,sep='|');contribution
})
# Allocate synthetic genus contributions among species by relative abundance.
write.csv(do.call(cbind,parts),'Mock_data/species_pathway_stratified.csv')
