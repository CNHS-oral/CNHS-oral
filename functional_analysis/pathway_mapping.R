source('r_scripts_library/common.R')
a<-read.csv('Mock_data/pathway_annotation.csv');d<-read.csv('results/ANCOMBC_pathway.csv')
a<-merge(a,d,by.x='pathway',by.y='feature');a$stomatotype<-ifelse(a$log2FC>0,'Prevotella_Veillonella','Neisseria')
write_result(a,'Figure5a_S20_pathway_metabolites')
# Draw pathway-to-metabolite relationships.
display<-a[!grepl('^SIM-',a$pathway),]
pdf('plots/Figure5a_S20_pathway_map.pdf',11,8);par(mar=c(1,1,3,1));plot(0,0,type='n',xlim=c(0,1),ylim=c(0,nrow(display)+1),axes=FALSE,xlab='',ylab='',main='Pathway relationships (synthetic annotation)')
for(i in seq_len(nrow(display))){col<-ifelse(display$log2FC[i]>0,'#b2182b','#2166ac');segments(.3,i,.65,i,col=col,lwd=2);text(.29,i,display$pathway[i],pos=2,cex=.6);text(.66,i,paste(display$metabolite[i],display$role[i]),pos=4,cex=.6)};dev.off()
x<-read_matrix('pathway_stratified.csv');p<-read_matrix('pathway_counts.csv')
parts<-strsplit(colnames(x),'|',fixed=TRUE)
participation<-data.frame(pathway=sapply(parts,'[',1),genus=sapply(parts,'[',2),prevalence=colMeans(x>0),mean=colMeans(x))
write_result(participation,'FigureS22_pathway_participation')
