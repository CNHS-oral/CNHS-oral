source('r_scripts_library/common.R')
d<-read_metadata()
g<-read.csv('results/shotgun_stomatotypes.csv',stringsAsFactors=FALSE)
if(anyDuplicated(g$sample_id)||any(!g$sample_id %in% rownames(d)))stop('Invalid shotgun sample identifiers.')
types<-c('Neisseria','Prevotella_Veillonella')
if(anyNA(g$stomatotype)||any(!g$stomatotype %in% types))stop('Invalid stomatotype labels.')
d<-d[g$sample_id,,drop=FALSE]
if(anyNA(d$shotgun)||any(d$shotgun!=1))stop('Labels must identify shotgun samples.')
outcomes<-c('MetS','DLD','OB','HTN','T2DM')
rows<-list()
# Fit unadjusted disease models for each stomatotype contrast.
for(type in types){
 for(outcome in outcomes){
  dat<-data.frame(Disease=d[[outcome]],ST=as.integer(g$stomatotype==type))
  dat<-dat[complete.cases(dat),,drop=FALSE]
  if(!all(dat$Disease %in% c(0,1))||length(unique(dat$Disease))!=2||length(unique(dat$ST))!=2)stop('Both outcome and stomatotype classes are required.')
  fit<-glm(Disease~ST,data=dat,family=binomial())
  b<-coef(summary(fit))['ST',]
  rows[[length(rows)+1L]]<-data.frame(stomatotype=type,reference=types[types!=type],outcome,n=nrow(dat),beta=b[1],se=b[2],OR=exp(b[1]),lower=exp(b[1]-1.96*b[2]),upper=exp(b[1]+1.96*b[2]),p_value=b[4],row.names=NULL)
 }
}
r<-do.call(rbind,rows);write_result(r,'FigureS19a_shotgun_OR')
pdf('plots/FigureS19a_shotgun_forest.pdf',9,7)
par(mar=c(5,14,3,2))
y<-rev(seq_len(nrow(r)));colors<-ifelse(r$stomatotype=='Neisseria','#2166ac','#b2182b')
plot(r$OR,y,log='x',xlim=range(c(r$lower,r$upper,1)),yaxt='n',ylab='',xlab='Odds ratio (95% CI)',pch=16,col=colors,main='Shotgun stomatotype associations (synthetic data)')
segments(r$lower,y,r$upper,y,col=colors);abline(v=1,lty=2)
axis(2,y,paste(r$stomatotype,r$outcome,sep=': '),las=2,cex.axis=.7)
dev.off()
