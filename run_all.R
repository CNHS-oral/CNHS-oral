args<-commandArgs(TRUE)
if(!file.exists('r_scripts_library/common.R'))stop('Run this script from the project root.')
source('r_scripts_library/common.R')
required<-c('pathway_compound_links.csv','compound_names.csv','species_pathway_stratified.csv','metadata.csv','genus_relative.csv','genus_taxonomy_fixture.csv','external_reference_genus.csv','external_reference_stomatotypes.csv','external_cohorts.csv','external_genus/SIM_STUDY_1.csv','network_fixture/genus_LC1/correlation.tsv','trees/Neisseria_elongata.nwk')
if(any(!file.exists(file.path('Mock_data',required))))stop('Missing inputs. Run Rscript prepare_mock_data.R --overwrite.')
scripts<-c('microbiome_description/summary_tables.R',
 'microbiome_clustering/stomatotypes.R','microbiome_clustering/dmm.R','plots/clustering_panels.R',
 'lifestyle_analysis/lifestyle.R','microbiome_description/taxonomic_profiles.R','association_analysis/stomatotype_associations.R',
 'matching_analysis/matching.R','association_analysis/matched_associations.R',
 'association_analysis/unmatched_associations.R','association_analysis/host_feature_associations.R','functional_analysis/differential_abundance.R',
 'functional_analysis/pathway_mapping.R','functional_analysis/compound_mapping.R','functional_analysis/species_pathways.R',
 'microbiome_variance/variance.R','microbiome_description/rarefaction.R',
 'network_analysis/modules.R','network_analysis/module_comparisons.R','strain_analysis/strain_models.R','strain_analysis/strain_pathways.R','strain_analysis/strain_panels.R',
 'external_validation/shotgun_associations.R','external_validation/external_validation.R','mediation_analysis/mediation.R','plots/assemble_figures.R')
if('--skip-mediation'%in%args)scripts<-setdiff(scripts,'mediation_analysis/mediation.R')
status<-list()
for(script in scripts){
  message('Running ',script)
  log<-file.path('logs',paste0(gsub('/','_',script),'.log'))
  extra<-if(script=='network_analysis/modules.R')'--fixture' else character()
  started<-Sys.time();code<-system2(file.path(R.home('bin'),'Rscript'),c(shQuote(script),extra),stdout=log,stderr=log)
  status[[script]]<-data.frame(script,exit_code=code,seconds=as.numeric(difftime(Sys.time(),started,units='secs')))
  write_result(do.call(rbind,status),'run_status')
  if(code!=0)stop('Failed: ',script,'; see ',log)
}
writeLines(capture.output(sessionInfo()),'logs/R_session_info.txt')
