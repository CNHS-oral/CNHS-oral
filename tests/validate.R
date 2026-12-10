source('r_scripts_library/common.R')
for(f in list.files('.',pattern='\\.[Rr]$',recursive=TRUE,full.names=TRUE))parse(f)
d<-read_metadata();x<-read_matrix('genus_relative.csv');sp<-read_matrix('species_relative.csv')
stopifnot(all(grepl('^SIM',rownames(d))),identical(rownames(d),rownames(x)),max(abs(rowSums(x)-1))<1e-8)
stopifnot(all(vapply(d[,c('MetS','OB','HTN','T2DM','DLD')],function(x)all(x%in%c(0,1)),logical(1))))
a<-read.csv('results/matched_associations_all_repeats.csv')
for(y in unique(a$outcome))for(s in unique(a$repeat_id)){
 p<-read.csv(sprintf('results/matched/%s_%02d.csv',y,s))
 stopifnot(!anyDuplicated(p$control),!anyDuplicated(p$case),!length(intersect(p$case,p$control)))
 expected<-2*sum(p$case%in%rownames(sp)&p$control%in%rownames(sp))
 actual<-a$n[a$level=='species'&a$outcome==y&a$repeat_id==s]
 stopifnot(length(actual)>0,all(actual==expected))
}
cat('PASS: R syntax, synthetic identifiers, labels, compositions and complete shotgun pairs.\n')
