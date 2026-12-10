# Study taxonomy came from sequence annotation; strain trees came from StrainPhlAn.
# Figures S2/S6 use taxonomic summaries; S21/S23 use strain phylogenies.
# These taxonomic groups and ape::rtree trees are artificial. See DATA_SOURCES.md.
if(Sys.getenv('CNHS_PREPARING')!='1')stop('Use prepare_mock_data.R.')
source('r_scripts_library/common.R');require_packages('ape')
x<-read_matrix('genus_relative.csv')
taxonomy<-data.frame(genus=colnames(x),family=paste0('SIM_family_',rep(1:6,length.out=ncol(x))),order=paste0('SIM_order_',rep(1:4,length.out=ncol(x))),phylum=paste0('SIM_phylum_',rep(1:3,length.out=ncol(x))))
write.csv(taxonomy,'Mock_data/genus_taxonomy_fixture.csv',row.names=FALSE)
d<-read_metadata();ids<-rownames(d)[d$shotgun==1]
dir.create('Mock_data/trees',showWarnings=FALSE)
species<-c('Neisseria_subflava','Veillonella_atypica','Veillonella_dispar','Prevotella_pleuritidis','Prevotella_denticola','Neisseria_sp_oral_taxon_014','Neisseria_elongata','Prevotella_histicola')
for(sp in species){set.seed(config$seed+match(sp,species));ape::write.tree(ape::rtree(length(ids),tip.label=ids),paste0('Mock_data/trees/',sp,'.nwk'))}
