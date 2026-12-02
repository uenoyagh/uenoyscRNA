#!/usr/bin/env Rscript
# Read-only reconstruction of the frozen v1.0.62 5-state marker DotPlot.
# Usage: Rscript this_script.R input.rds crosswalk.xlsx output_directory
suppressPackageStartupMessages({library(SeuratObject); library(Matrix); library(readxl); library(ggplot2)})
a <- commandArgs(trailingOnly=TRUE)
if(length(a)!=3L) stop('Usage: Rscript script.R input.rds crosswalk.xlsx output_directory')
dir.create(a[3], recursive=TRUE, showWarnings=FALSE)
x <- as.data.frame(read_excel(a[2], sheet='05_All112_Units'))
req <- c('Donor','NAS','Cluster','n cells','Final six-state group')
stopifnot(all(req %in% names(x)), nrow(x)==112L)
key <- function(s,c) paste(as.character(s),as.character(c),sep=':')
k <- key(x$Donor,x$Cluster); stopifnot(!anyDuplicated(k),sum(x[['n cells']])==6720)
o <- readRDS(a[1]); m <- o[[]]
stopifnot(nrow(m)==6720L,all(c('sample_v17','res0_8_cluster_frozen_v18') %in% names(m)))
ix <- match(key(m$sample_v17,m$res0_8_cluster_frozen_v18),k)
stopifnot(!anyNA(ix),all(tabulate(ix,nbins=nrow(x))==x[['n cells']]))
cls <- as.character(x[['Final six-state group']][ix]); nas <- as.integer(x$NAS[ix]); donor <- as.character(x$Donor[ix]); stopifnot(sum(cls=='Unclassified')==332L,sum(cls=='LAM/TREM2')==501L)
lev <- c('Pro-inflammatory','Anti-inflammatory / Resolution','Double-low / Intermediate','Dual-active / Mixed','LAM/TREM2')
stopifnot(all(cls %in% c(lev,'Unclassified')))
inf <- c('IL1B','TNF','CCL2','CCL3','CCL4','CXCL2','NFKBIA','TNFAIP3')
res <- c('MERTK','AXL','GAS6','MFGE8','ANXA1','IL1RN')
lam <- c('TREM2','GPNMB','CD9','APOE','LPL','FABP5')
genes <- c(inf,res,lam)
counts <- LayerData(o,assay='RNA',layer='counts')
stopifnot(all(genes %in% rownames(counts)),all(rownames(m) %in% colnames(counts)))
counts <- counts[,rownames(m),drop=FALSE]; lib <- Matrix::colSums(counts); stopifnot(all(lib>0))
y <- counts[genes,,drop=FALSE]; z <- log1p(y %*% Matrix::Diagonal(x=10000/lib))
groups <- split(which(cls %in% lev),interaction(donor[cls %in% lev],cls[cls %in% lev],drop=TRUE))
d <- do.call(rbind,lapply(groups,function(i) data.frame(donor=donor[i[1]],NAS=nas[i[1]],state=cls[i[1]],gene=genes,n_cells=length(i),pct=100*Matrix::rowMeans(y[,i,drop=FALSE]>0),mean_expr=Matrix::rowMeans(z[,i,drop=FALSE]))))
rownames(d)<-NULL
write.table(d,file.path(a[3],'01_donor_state_marker_expression.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
summarize <- function(by){v <- aggregate(d[c('pct','mean_expr')],d[by],mean); n <- aggregate(d$donor,d[by],function(v)length(unique(v)));v$n_donors<-n$x; v}
pool <- summarize(c('state','gene')); stage <- summarize(c('NAS','state','gene'))
write.table(pool,file.path(a[3],'02_all_NAS_donor_equal.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
write.table(stage,file.path(a[3],'03_by_NAS_donor_equal.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
plot_it <- function(v,cap,by_nas){
 v$state<-factor(v$state,levels=lev);v$gene<-factor(v$gene,levels=rev(genes));v$display<-pmin(v$mean_expr,cap)
 v$panel<-factor(ifelse(as.character(v$gene)%in%inf,'Inflammatory (classification)',ifelse(as.character(v$gene)%in%res,'Resolution (classification)','LAM (identity reference)')),levels=c('Inflammatory (classification)','Resolution (classification)','LAM (identity reference)'))
 if(by_nas){v$stage<-factor(paste('NAS',v$NAS),levels=paste('NAS',c(0,2,4,6)));}
 p<-ggplot(v,aes(state,gene))+geom_point(aes(size=pct,fill=display),shape=21,colour='grey45',stroke=.25)+scale_size_area(max_size=7,limits=c(0,100),name='RNA+ (%)')+scale_fill_gradient2(low='blue',mid='white',high='red',midpoint=cap/2,limits=c(0,cap),name='Mean log1p(CP10k)')+scale_x_discrete(drop=FALSE)+theme_classic(base_size=11)+theme(axis.title=element_blank(),axis.text.x=element_text(angle=45,hjust=1),panel.grid.major.y=element_line(colour='grey90',linewidth=.2),strip.background=element_blank())+labs(title='Human MASH | Frozen Axis1 classification markers',subtitle=paste('Donor-equal means; unclassified excluded; display cap',cap))
 if(by_nas){p<-p+facet_grid(panel~stage,scales='free_y',space='free_y');p<-p+geom_text(aes(label=ifelse(n_donors==1,'1','')),nudge_x=.30,size=2.4)}else{p<-p+facet_grid(panel~.,scales='free_y',space='free_y')}
 p
}
for(cap in c(2,1.5)) for(b in c(FALSE,TRUE)) {nm<-sprintf('Human_Axis1_5State_Markers_%s_Max%.1f.pdf',if(b)'NAS0246'else'AllNAS',cap);ggsave(file.path(a[3],nm),plot_it(if(b)stage else pool,cap,b),width=if(b)17 else 8,height=10,device='pdf')}
message('PASS: frozen crosswalk verified; source RDS unchanged. 4 PDFs and 3 TSVs written to ',a[3])
