source('r_scripts_library/common.R');require_packages('iNEXT')
x<-read_matrix('genus_counts.csv')
# Estimate diversity across sequencing depths.
fit<-iNEXT::iNEXT(setNames(lapply(seq_len(min(12,nrow(x))),function(i)x[i,]),rownames(x)[seq_len(min(12,nrow(x)))]),q=c(0,1),datatype='abundance',nboot=50)
saveRDS(fit,'results/rarefaction.rds')
pdf('plots/FigureS2_rarefaction.pdf',10,7);print(iNEXT::ggiNEXT(fit,type=1));dev.off()
