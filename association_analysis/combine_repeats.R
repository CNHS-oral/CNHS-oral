source('r_scripts_library/common.R')
r<-read.csv('results/matched_associations_all_repeats.csv')
stopifnot(config$matching_repeats==50L)
# Merge raw p-values across all scheduled matching repeats.
rows<-list();i<-0
for(pair in list(c('genus_relative.csv','genus'),c('species_relative.csv','species'),c('pathway_counts.csv','pathway'))){
 for(y in c('MetS','OB','HTN','T2DM','DLD'))for(feature in colnames(read_matrix(pair[1]))){
  a<-r[r$level==pair[2]&r$outcome==y&r$feature==feature,]
  stopifnot(!anyDuplicated(a$repeat_id),all(a$repeat_id%in%seq_len(50)))
  p<-rep(1,50);ok<-is.finite(a$p)&a$p>=0&a$p<=1
  p[a$repeat_id[ok]]<-a$p[ok]
  i<-i+1;rows[[i]]<-data.frame(level=pair[2],outcome=y,feature,n_valid=sum(ok),n_scheduled=50,combined_p=min(1,2*median(p)))
 }
}
a<-do.call(rbind,rows)
# Adjust across all feature-outcome tests and assay levels.
a$formal_FDR<-p.adjust(a$combined_p,'BY');a$formal_selected<-a$formal_FDR<config$fdr
write_result(a,'matched_associations_formal')
