source('r_scripts_library/common.R')
balance_tests <- function(d,y,vars) {
  p <- sapply(vars,function(v){
    ok<-complete.cases(d[,c(v,y)]);a<-d[ok,v];b<-d[ok,y]
    if(length(unique(a))<2 || length(unique(b))<2)return(1)
    if(is.factor(a) || v%in%c('high_salt_fat','smoking','alcohol','exercise')) fisher.test(table(a,b),simulate.p.value=TRUE)$p.value else wilcox.test(a~b)$p.value
  })
  data.frame(variable=vars,p=p,FDR=p.adjust(p,'BH'))
}
match_cohort <- function(d,y,seed) {
  set.seed(seed)
  b<-balance_tests(d,y,config$covariates)
  chosen<-b$variable[b$FDR<.05]
  vars<-unique(c('longitude','latitude',chosen))
  dd<-d[complete.cases(d[,c(y,vars)]),,drop=FALSE]
  x<-model.matrix(reformulate(vars),dd)[,-1,drop=FALSE]
  x<-x[,apply(x,2,sd)>0,drop=FALSE];x<-scale(x)
  # Weight imbalanced covariates before Euclidean matching.
  for(v in chosen){
    weight<-(-log(max(b$FDR[b$variable==v],.Machine$double.xmin),base=20))^(1/(length(chosen)+2))
    idx<-startsWith(colnames(x),v);x[,idx]<-x[,idx,drop=FALSE]*weight
  }
  cases<-sample(which(dd[[y]]==1));available<-which(dd[[y]]==0)
  pairs<-list()
  for(i in cases){
    if(!length(available))break
    dist<-sqrt(rowSums(sweep(x[available,,drop=FALSE],2,x[i,],'-')^2))
    nearest<-available[order(dist,runif(length(dist)))][seq_len(min(config$nearest_controls,length(available)))]
    control<-nearest[sample.int(length(nearest),1)]
    pairs[[length(pairs)+1]]<-data.frame(case=rownames(dd)[i],control=rownames(dd)[control],distance=sqrt(sum((x[i,]-x[control,])^2)))
    available<-setdiff(available,control)
  }
  if(!length(pairs))stop('No case-control pairs for ',y)
  do.call(rbind,pairs)
}
if(sys.nframe()==0){
  d<-read_metadata();dir.create('results/matched',showWarnings=FALSE)
  for(y in c('MetS','OB','HTN','T2DM','DLD')){
    set.seed(config$seed)
    write_result(balance_tests(d,y,config$covariates),paste0('balance_before_',y))
    for(s in seq_len(config$matching_repeats)){
      p<-match_cohort(d,y,config$seed+s)
      write.csv(p,sprintf('results/matched/%s_%02d.csv',y,s),row.names=FALSE)
      dd<-d[c(p$case,p$control),]
      write.csv(balance_tests(dd,y,config$covariates),sprintf('results/matched/%s_%02d_balance.csv',y,s),row.names=FALSE)
    }
  }
}
