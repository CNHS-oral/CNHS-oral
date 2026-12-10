source('r_scripts_library/common.R');require_packages('vegan')
x<-read_matrix('external_reference_genus.csv');groups<-read.csv('Mock_data/external_reference_stomatotypes.csv',row.names=1)
d<-read.csv('Mock_data/external_cohorts.csv');out<-list();assignments<-list()
labels<-c('Neisseria','Prevotella_Veillonella')
for(study in unique(d$study)){
 z<-as.matrix(read.csv(paste0('Mock_data/external_genus/',study,'.csv'),row.names=1,check.names=FALSE))
 shared<-intersect(colnames(x),colnames(z));if(!length(shared))stop('No shared genera: ',study)
 centres<-do.call(rbind,lapply(labels,function(g)colMeans(x[groups[rownames(x),'stomatotype']==g,shared,drop=FALSE])))
 rownames(centres)<-labels
 distances<-t(apply(z[,shared,drop=FALSE],1,function(point)apply(centres,1,function(centre)as.numeric(vegan::vegdist(rbind(point,centre),method='chao')))))
 assigned<-rep(NA_character_,nrow(z))
 assigned[distances[,1]>=1.1*distances[,2]]<-labels[2]
 assigned[distances[,2]>1.1*distances[,1]]<-labels[1]
 dd<-d[match(rownames(z),d$sample_id),];if(anyNA(dd$sample_id))stop('Missing external sample metadata.')
 keep<-!is.na(assigned)&complete.cases(distances)&!is.na(dd$outcome)
 tab<-table(factor(assigned[keep]==labels[2],levels=c(FALSE,TRUE)),factor(dd$outcome[keep],levels=c(0,1)))
 if(any(rowSums(tab)==0)||any(colSums(tab)==0)){
  estimate<-lower<-upper<-p<-NA_real_
 }else{
  fit<-fisher.test(tab);estimate<-unname(fit$estimate);lower<-fit$conf.int[1];upper<-fit$conf.int[2];p<-fit$p.value
 }
 out[[study]]<-data.frame(study,Disease=dd$disease[1],Oddratio=estimate,low=lower,high=upper,p_value=p,n_total=nrow(z),n_assigned=sum(keep),n_unassigned=sum(!keep),n_shared_genera=length(shared))
 assignments[[study]]<-data.frame(sample_id=rownames(z),study,distance_Neisseria=distances[,1],distance_Prevotella_Veillonella=distances[,2],stomatotype=assigned,included=keep)
}
write_result(do.call(rbind,out),'All_result_oddratio')
write_result(do.call(rbind,assignments),'external_stomatotype_assignments')
