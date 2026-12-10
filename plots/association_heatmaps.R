source('r_scripts_library/common.R')
# Render saved association summaries.
s<-read.csv('results/matched_association_summary.csv')
for(level in unique(s$level)){
  q<-s[s$level==level,];z<-xtabs(z~feature+outcome,q)
  heat_plot(z,paste0('Figure3_4b_S21_',level),'Matched associations')
}
s<-read.csv('results/host_feature_association_summary.csv')
for(level in unique(s$level)){
  q<-s[s$level==level,];z<-xtabs(z~feature+term,q)
  heat_plot(z,paste0('Figure3_4b_S21_host_',level),'Host-feature associations')
}
