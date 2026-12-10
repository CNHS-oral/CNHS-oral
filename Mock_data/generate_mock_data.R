# Study inputs: QIIME 2/SILVA genus profiles, shotgun taxonomic and MetaCyc profiles,
# participant covariates and clinical measurements. See DATA_SOURCES.md.
# All tables below are simulated inputs for downstream analyses.
if(Sys.getenv('CNHS_PREPARING')!='1')stop('Use Rscript prepare_mock_data.R --overwrite to generate inputs.')
source('r_scripts_library/common.R')
set.seed(config$seed)
n <- config$n_16s; ids <- sprintf('SIM%05d',seq_len(n))
# Host covariates represent survey and clinical assessment inputs (Figures 2, 3, S13-S18).
age <- runif(n,20,91); sex <- sample(c('female','male'),n,TRUE,c(.657,.343))
province <- sample(c('Guangdong','Hebei','Jilin'),n,TRUE)
salt <- rbinom(n,1,.3); smoke <- rbinom(n,1,ifelse(sex=='male',.45,.06))
latent <- rbinom(n,1,plogis(-.6+.8*salt+.6*smoke))
d <- data.frame(age,sex,province,ethnicity=sample(c('Han','Yao','Korean','Other'),n,TRUE,c(.76,.16,.07,.01)),
  high_salt_fat=salt,smoking=smoke,alcohol=rbinom(n,1,.25),exercise=rbinom(n,1,.5),
  education=sample(c('primary','secondary','college'),n,TRUE),income=runif(n,1,10),pm25=runif(n,15,65),
  longitude=ifelse(province=='Guangdong',113,ifelse(province=='Hebei',115,126))+rnorm(n),
  latitude=ifelse(province=='Guangdong',23,ifelse(province=='Hebei',39,44))+rnorm(n),
  bmi=pmax(16,rnorm(n,24+1.4*latent+salt,3.6)),
  sbp=rnorm(n,110+.35*age+5*latent,15),dbp=rnorm(n,72+.12*age+3*salt,10),
  fpg=pmax(3,rnorm(n,5+.012*age+.4*latent,1.1)),
  tc=pmax(2,rnorm(n,4.8+.2*latent,.9)),tg=exp(rnorm(n,.2+.3*latent,.5)),
  ldl=pmax(.8,rnorm(n,2.8+.3*latent,.7)),hdl=pmax(.4,rnorm(n,1.3-.12*latent,.25)),
  antihypertensive=rbinom(n,1,.08),antidiabetic=rbinom(n,1,.04),insulin=rbinom(n,1,.01),hdl_medication=rbinom(n,1,.02),row.names=ids)
# Generate synthetic labels without clinical classification rules.
for(y in c('MetS','OB','HTN','T2DM','DLD'))d[[y]]<-rbinom(n,1,plogis(-1.4+.8*latent+.3*salt+.01*(age-50)))
d$height <- ifelse(d$sex=='male',1.72,1.61)+.03*sin(d$age)
d$weight <- d$bmi*d$height^2
index<-seq_len(n)
d$pickled_food<-pmin(7,3*d$high_salt_fat+index%%3)
d$smoking_amount<-d$smoking*(5+index%%20)
d$drinking_amount<-d$alcohol*(1+index%%3)
d$tea_habit<-as.integer(index%%3!=0)
d$tea_amount<-d$tea_habit*(1+index%%7)
d$light_diet<-1-d$high_salt_fat
d$mixed_diet<-as.integer(index%%4==0)
d$high_protein<-as.integer(index%%4==1)
d$high_fiber<-as.integer(index%%4==2)
d$physical_labor<-1+index%%3
d$marital_status<-c('married','unmarried','divorced','widowed')[1+index%%4]
d$city<-paste0(d$province,'_SIM_CITY_',1+index%%3)
d$cold_food<-as.integer(index%%5==0)
d$smoking_history<-d$smoking*pmax(0,d$age-20)
d$drinking_history<-d$alcohol*pmax(0,d$age-20)
d$tea_history<-d$tea_habit*pmax(0,d$age-20)
d$tea_temperature<-c('warm','hot','boiling')[1+index%%3]
d$tea_type<-c('green','black','oolong','mixed')[1+index%%4]
d$alcohol_type<-c('spirits','beer','wine','other')[1+index%%4]
# Genus counts represent annotated 16S profiles (Figures 1 and S2-S8).
genera <- c('Neisseria','Prevotella','Veillonella','Haemophilus','Fusobacterium','Streptococcus','Leptotrichia','Porphyromonas','Rothia','Actinomyces','Alloprevotella','Capnocytophaga')
weights <- matrix(rgamma(n*length(genera),shape=2),n,dimnames=list(ids,genera))
weights[,1] <- weights[,1]+ifelse(latent==0,35,2)
weights[,2] <- weights[,2]+ifelse(latent==1,28,2)
weights[,3] <- weights[,3]+ifelse(latent==1,15,2)
rel <- weights/rowSums(weights)
depth <- sample(18000:45000,n,TRUE)
counts <- t(vapply(seq_len(n),function(i)as.vector(rmultinom(1,depth[i],rel[i,])),numeric(length(genera))))
dimnames(counts) <- dimnames(rel); rel <- counts/rowSums(counts)
# Shotgun profiles represent sequence-based taxonomic abundances (Figures S6, S19, S22).
shot <- sample(ids,config$n_shotgun); d$shotgun <- as.integer(ids %in% shot)
shot_rel <- rel[shot,]*matrix(exp(rnorm(length(shot)*length(genera),0,.15)),length(shot))
shot_rel <- shot_rel/rowSums(shot_rel)
species <- paste0(rep(genera,each=2),rep(c('_species_A','_species_B'),length(genera)))
sp <- shot_rel[,rep(seq_along(genera),each=2)]*matrix(rep(c(.65,.35),length(genera)),nrow(shot_rel),length(species),byrow=TRUE)
colnames(sp) <- species
# MetaCyc pathway profiles are simulated count-like inputs (Figure 4 and Table S8).
paths <- c('PWY-5030','HISDEG-PWY','ARGSYN-PWY','ARGSYNBSUB-PWY','GLUTORN-PWY','PWY-5918','PYRIDNUCSYN-PWY','PWY-2942',paste0('SIM-PWY-',1:92))
pc <- matrix(rpois(length(shot)*length(paths),100),length(shot),dimnames=list(shot,paths))
for(j in seq_along(paths)) pc[,j] <- pc[,j]+rpois(length(shot),if(j<=8)100+300*shot_rel[,ifelse(j%%2,2,1)] else runif(1,80,180))
# Synthetic genus contributions are allocated, not inferred from functional reads.
contrib <- do.call(cbind,lapply(seq_along(paths),function(j) pc[,j]*shot_rel))
colnames(contrib) <- as.vector(t(outer(paths,genera,paste,sep='|')))
for(item in list(list(counts,'genus_counts.csv'),list(rel,'genus_relative.csv'),list(shot_rel,'shotgun_genus_relative.csv'),list(sp,'species_relative.csv'),list(pc,'pathway_counts.csv'),list(contrib,'pathway_stratified.csv')))write.csv(item[[1]],file.path('Mock_data',item[[2]]))
write.csv(d,'Mock_data/metadata.csv')
write.csv(data.frame(sample_id=ids,reads=depth,platform='16S'),'Mock_data/sequencing_16s.csv',row.names=FALSE)
write.csv(data.frame(sample_id=shot,clean_reads=round(runif(length(shot),2e7,7e7)),raw_gb=runif(length(shot),8,18),platform='shotgun'),'Mock_data/sequencing_shotgun.csv',row.names=FALSE)
write.csv(data.frame(feature=species,genus=rep(genera,each=2)),'Mock_data/taxonomy.csv',row.names=FALSE)
# Alternating compound roles are placeholders, not curated biochemical links (Figures 5, S20).
write.csv(data.frame(pathway=paths,category=rep(c('Amino acid metabolism','Carbohydrate metabolism'),length.out=length(paths)),metabolite=rep(c('L-glutamate','L-aspartate'),length.out=length(paths)),role=rep(c('product','substrate'),length.out=length(paths))),'Mock_data/pathway_annotation.csv',row.names=FALSE)
writeLines('Synthetic data; no participant records. Not intended to reproduce published effect sizes.','Mock_data/DATA_NOTICE.txt')
set.seed(config$seed+99)
species_counts<-t(vapply(seq_len(nrow(sp)),function(i)as.vector(rmultinom(1,100000,sp[i,])),numeric(ncol(sp))))
dimnames(species_counts)<-dimnames(sp);write.csv(species_counts,'Mock_data/species_counts.csv')
