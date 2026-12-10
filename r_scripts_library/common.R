options(stringsAsFactors=FALSE)
if (nzchar(Sys.getenv('CNHS_R_LIBRARY'))) .libPaths(c(Sys.getenv('CNHS_R_LIBRARY'),.libPaths()))
if (dir.exists('Rlibrary')) .libPaths(c(normalizePath('Rlibrary'),.libPaths()))
source('config.R')
for (d in c('Mock_data','results','plots','logs')) dir.create(d,showWarnings=FALSE)
read_matrix <- function(name) as.matrix(read.csv(file.path('Mock_data',name),row.names=1,check.names=FALSE))
write_result <- function(x,name) write.csv(x,file.path('results',paste0(name,'.csv')),row.names=FALSE)
require_packages <- function(pkgs) {
  absent <- pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
  if(length(absent)) stop('Missing packages: ',paste(absent,collapse=', '))
}
clr <- function(x) {
  stopifnot(all(is.finite(x)),all(x>=0),all(rowSums(x)>0))
  if(any(x==0)) x <- x+min(x[x>0])/2
  log(x)-rowMeans(log(x))
}
read_metadata <- function() {
  d <- read.csv('Mock_data/metadata.csv',row.names=1)
  for(v in c('sex','province','ethnicity','education')) d[[v]] <- factor(d[[v]])
  d
}
ch_index <- function(x,g) {
  k <- length(unique(g)); n <- nrow(x)
  total <- sum(scale(x,scale=FALSE)^2)
  within <- sum(vapply(split(seq_len(n),g),function(i)sum(scale(x[i,,drop=FALSE],scale=FALSE)^2),numeric(1)))
  if(k<2 || k>=n || within==0) return(NA_real_)
  ((total-within)/(k-1))/(within/(n-k))
}
label_clusters <- function(x,g) {
  u <- sort(unique(g)); score <- sapply(u,function(k)mean(x[g==k,'Neisseria']))
  if(length(u)!=2) stop('Two stomatotypes are required; inspect CH scores.')
  factor(ifelse(g==u[which.max(score)],'Neisseria','Prevotella_Veillonella'),levels=c('Neisseria','Prevotella_Veillonella'))
}
heat_plot <- function(z,name,title='') {
  finite<-z[is.finite(z)];limit<-if(length(finite))max(abs(finite)) else 1
  if(limit==0)limit<-1
  z[!is.finite(z)]<-NA_real_
  pdf(file.path('plots',paste0(name,'.pdf')),width=11,height=max(8,min(22,4+.14*nrow(z))))
  par(mar=c(9,13,3,2))
  if(!length(finite)){plot.new();text(.5,.5,'No finite values');dev.off();return(invisible(NULL))}
  image(seq_len(ncol(z)),seq_len(nrow(z)),t(z),zlim=c(-limit,limit),col=colorRampPalette(c('#2166ac','white','#b2182b'))(101),axes=FALSE,xlab='',ylab='',main=paste(title,'(synthetic data)'))
  if(ncol(z)<=40)axis(1,seq_len(ncol(z)),colnames(z),las=2,cex.axis=.65)
  if(nrow(z)<=120)axis(2,seq_len(nrow(z)),rownames(z),las=2,cex.axis=.65);dev.off()
}
