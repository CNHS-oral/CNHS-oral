args<-commandArgs(TRUE)
prepare<-function(){
 project_root<-getwd()
 existing<-list.files('Mock_data',pattern='\\.(csv|tsv|nwk|txt)$',recursive=TRUE)
 overwrite<-'--overwrite'%in%args
 if(length(existing)&&!overwrite)stop('Synthetic inputs exist. Use --overwrite to replace them.')
 stage_root<-tempfile('cnhs_prepare_');dir.create(stage_root)
 dir.create(file.path(stage_root,'r_scripts_library'))
 file.copy('config.R',stage_root)
 file.copy('r_scripts_library/common.R',file.path(stage_root,'r_scripts_library'))
 previous_flag<-Sys.getenv('CNHS_PREPARING',unset=NA_character_)
 on.exit({setwd(project_root);if(is.na(previous_flag))Sys.unsetenv('CNHS_PREPARING') else Sys.setenv(CNHS_PREPARING=previous_flag)},add=TRUE)
 Sys.setenv(CNHS_PREPARING='1');setwd(stage_root)
 for(script in c('Mock_data/generate_mock_data.R','Mock_data/generate_auxiliary.R','Mock_data/generate_compound_links.R','Mock_data/generate_species_pathways.R','Mock_data/generate_external.R','Mock_data/generate_external_roc.R','network_analysis/generate_network_fixture.R'))sys.source(file.path(project_root,script),envir=new.env(parent=globalenv()))
 generated<-list.files('Mock_data',recursive=TRUE,full.names=FALSE)
 for(rel in generated){
  destination<-file.path(project_root,'Mock_data',rel);dir.create(dirname(destination),recursive=TRUE,showWarnings=FALSE)
  if(!file.copy(file.path('Mock_data',rel),destination,overwrite=overwrite))stop('Unable to copy ',rel)
 }
 message('Prepared ',length(generated),' synthetic input files.')
}
prepare()
