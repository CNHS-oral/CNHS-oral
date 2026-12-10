source('r_scripts_library/common.R')
r<-read.csv('results/matched_associations_all_repeats.csv');a<-read.csv('results/matched_associations_formal.csv');s<-read.csv('results/matched_association_summary.csv')
stopifnot(nrow(a)==sum(sapply(c('genus_relative.csv','species_relative.csv','pathway_counts.csv'),function(f)ncol(read_matrix(f))))*5)
for(i in seq_len(nrow(a))){
 q<-r[r$level==a$level[i]&r$outcome==a$outcome[i]&r$feature==a$feature[i],];p<-rep(1,50)
 ok<-is.finite(q$p)&q$p>=0&q$p<=1;p[q$repeat_id[ok]]<-q$p[ok]
 stopifnot(abs(a$combined_p[i]-min(1,2*median(p)))<1e-12)
}
stopifnot(max(abs(a$formal_FDR-p.adjust(a$combined_p,'BY')))<1e-12)
stopifnot(all(s$exploratory_stable==(s$median_FDR_descriptive<.05)))
stopifnot(!'FDR'%in%names(s))
cat('PASS: 50-repeat raw-p merging, global BY and separate exploratory screening.\n')
