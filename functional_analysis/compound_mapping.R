source('r_scripts_library/common.R')
links<-read.csv('Mock_data/pathway_compound_links.csv');names<-read.csv('Mock_data/compound_names.csv')
if(anyDuplicated(names$Compounds_ID))stop('Compound names must have unique identifiers.')
if(any(!links$Type %in% c('substrate','intermediate','product')))stop('Unknown compound role.')
a<-merge(links,names,by='Compounds_ID',all.x=TRUE)
if(anyNA(a$Compounds_name))stop('Missing compound names.')
associations<-read.csv('results/matched_association_summary.csv')
formal<-read.csv('results/matched_associations_formal.csv')
associations<-associations[associations$level=='pathway' & associations$outcome=='MetS',c('feature','z')]
formal<-formal[formal$level=='pathway' & formal$outcome=='MetS',c('feature','formal_FDR')]
a<-merge(a,associations,by.x='Pathways_ID',by.y='feature',all.x=TRUE)
a<-merge(a,formal,by.x='Pathways_ID',by.y='feature',all.x=TRUE)
# Count compound occurrences across annotated pathway relationships.
a$frequency<-as.integer(table(a$Compounds_ID)[a$Compounds_ID])
a$direction<-ifelse(is.na(a$z),NA,ifelse(a$z>0,'positive','negative'))
a$selected<-!is.na(a$formal_FDR)&a$formal_FDR<.05
write_result(a,'FigureS20_compound_relationships')
summary<-do.call(rbind,lapply(split(a,a$Compounds_ID),function(z)data.frame(Compounds_ID=z$Compounds_ID[1],name=z$Compounds_name[1],frequency=nrow(z),pathways=length(unique(z$Pathways_ID)),selected_pathways=length(unique(z$Pathways_ID[z$selected])),positive=sum(z$selected & z$z>0,na.rm=TRUE),negative=sum(z$selected & z$z<0,na.rm=TRUE))))
write_result(summary,'FigureS20_compound_frequencies')
# Display selected pathways, compound roles and disease-association directions.
z<-a[a$selected & !grepl('^SIM-PWY',a$Pathways_ID),]
pdf('plots/FigureS20_compound_flow.pdf',12,8)
if(!nrow(z)){plot.new();text(.5,.5,'No pathways pass formal screening (synthetic inputs)')}else{
 row_labels<-paste(z$Pathways_ID,z$Type,sep=' / ');paths<-unique(row_labels);compounds<-unique(z$Compounds_name);roles<-c('substrate','intermediate','product')
 py<-setNames(seq(.1,.9,length.out=length(paths)),paths);cy<-setNames(seq(.1,.9,length.out=length(compounds)),compounds)
 plot.new();plot.window(xlim=c(0,1),ylim=c(0,1));title('Pathway-compound relationships (synthetic annotation)')
 for(i in seq_len(nrow(z))){color<-if(z$z[i]>0)'#b2182b' else '#2166ac';segments(.2,py[row_labels[i]],.65,cy[z$Compounds_name[i]],col=color,lwd=2)}
 text(.19,py,names(py),pos=2,cex=.65);text(.66,cy,names(cy),pos=4,cex=.7)
}
dev.off()
