source('r_scripts_library/common.R')
require_packages('mediation')
d<-read_metadata();x<-clr(read_matrix('pathway_counts.csv'));d<-d[rownames(x),];d$mediator<-x[,1]
set.seed(config$seed)
m<-lm(mediator~high_salt_fat+age+sex+province,data=d)
y<-glm(MetS~high_salt_fat+mediator+age+sex+province,data=d,family=binomial())
f<-mediation::mediate(m,y,treat='high_salt_fat',mediator='mediator',boot=TRUE,sims=20)
stopifnot(is.finite(f$d.avg),is.finite(f$n.avg),is.finite(f$d.avg.p),is.finite(f$n.avg.p))
cat('PASS: binary-outcome bootstrap smoke test; 20 draws are not an inferential validation.\n')
