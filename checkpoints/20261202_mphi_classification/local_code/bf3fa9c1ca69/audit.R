#!/usr/bin/env Rscript
# Frozen annotation, read-only, descriptive marker audit.
suppressPackageStartupMessages({library(SeuratObject); library(Matrix); library(readxl); library(ggplot2)})
a <- commandArgs(TRUE)
stopifnot(length(a)==5L, all(file.exists(a[1:4])))
out <- a[5]; dir.create(out,recursive=TRUE,showWarnings=FALSE)
write_tsv <- function(x,n) write.table(x,file.path(out,n),sep='\t',row.names=FALSE,quote=FALSE,na='NA')
check <- function(x,msg) if(!isTRUE(x)) stop(msg,call.=FALSE)
key <- function(s,c) paste(as.character(s),as.character(c),sep=':')
qa <- list(); logqa <- function(sp,item,detail) {qa[[length(qa)+1L]] <<- data.frame(species=sp,item=item,status='PASS',detail=as.character(detail)); message('PASS ',sp,' ',item,': ',detail)}
inf <- c('IL1B','TNF','CCL2','CCL3','CCL4','CXCL2','NFKBIA','TNFAIP3')
res <- c('MERTK','AXL','GAS6','MFGE8','ANXA1','IL1RN')
lam <- c('TREM2','GPNMB','CD9','APOE','LPL','FABP5')
# All shared candidates use symbol capitalization convention; not a formal orthology audit.
blocks <- list(Inflammatory=c(inf,'IL1A','NLRP3','PTGS2','IRF5','CXCL10','ISG15'),
  `Resolution and repair`=c(res,'IL10','CD163','MRC1','FOLR2','IGF1','MAF','KLF4','HMOX1'),
  `Resident and monocyte identity`=c('MARCO','VSIG4','TIMD4','CD5L','C1QA','C1QB','C1QC','SLC40A1','CCR2','S100A8','S100A9','VCAN','SELL'),
  `LAM and lipid`=c(lam,'SPP1','LGALS3','CD36','MSR1','PLIN2','ABCA1'))
make_spec <- function(sp) {
 b <- blocks
 if(sp=='Human') b[[3]] <- c(b[[3]],'FCN1','LILRB1','MNDA')
 if(sp=='Mouse') {b[[1]] <- c(b[[1]],'NOS2'); b[[2]] <- c(b[[2]],'ARG1'); b[[3]] <- c(b[[3]],'CLEC4F','LY6C2')}
 g <- unlist(b,use.names=FALSE)
 role <- ifelse(g %in% c(inf,res),'Human original Axis1',ifelse(g %in% lam,'LAM reference','Additional candidate'))
 role[g %in% c('NFKBIA','TNFAIP3')] <- 'Human original Axis1; NF-kB feedback'
 role[g %in% c('CD163','MRC1','FOLR2','C1QA','C1QB','C1QC','MARCO','VSIG4','TIMD4','CD5L','SLC40A1','CLEC4F')] <- 'Identity / repair reference; not functional proof'
 data.frame(species=sp,panel=rep(names(b),lengths(b)),symbol=g,gene=if(sp=='Human') g else paste0(substr(g,1,1),tolower(substring(g,2))),role=role,stringsAsFactors=FALSE)
}
hlev <- c('Pro-inflammatory','Anti-inflammatory / Resolution','Double-low / Intermediate','Dual-active / Mixed','LAM/TREM2')
m6 <- c('Inflammatory-Mphi','ECM-associated inflammatory-Mphi','Lipid-associated/TREM2-Mphi','Other','Anti-inflammatory-Mphi','Repair/Resolution-Mphi')
m4 <- c('Core inflammatory','Monocyte-like/Transitional','LAM/TREM2 + Other','Anti-inflammatory/Resolution')
map4 <- setNames(m4[c(1,2,3,3,4,4)],m6)
ms <- c('STD','CDAHFD','Sham1','Sham20','Tx17','Tx5')
expected4 <- matrix(c(197,262,164,74,823,243,359,184,635,284,1922,909,810,208,1409,781,594,255,1769,1216,626,275,2516,1341),nrow=6,byrow=TRUE,dimnames=list(ms,m4))
hnas <- c(LT1=6,LT2=6,LT3=4,LT4=4,LT5=2,LT6=2,LT7=0,LT8=0)
# Expected detection after sampling 1500 molecules without replacement, conditional on original UMI >=1500.
# Values are not thinned expression. Full-count expression remains separate.
calc_species <- function(sp,path) {
 o <- readRDS(path); m <- o[[]]; cell <- rownames(m)
 check(!anyDuplicated(cell),'Duplicated cell IDs')
 if(sp=='Human') {
  x <- as.data.frame(readxl::read_excel(a[3],sheet='05_All112_Units'))
  check(all(c('Donor','NAS','Cluster','n cells','Final six-state group') %in% names(x)),'Crosswalk headers')
  check(nrow(x)==112L && sum(x[['n cells']])==6720 && !anyDuplicated(key(x$Donor,x$Cluster)),'Crosswalk dimensions')
  check(nrow(m)==6720L && all(c('sample_v17','NAS_v17','res0_8_cluster_frozen_v18','myeloid_state_FINAL_v19') %in% names(m)),'Human metadata')
  donor <- as.character(m$sample_v17); cluster <- as.character(m$res0_8_cluster_frozen_v18)
  ix <- match(key(donor,cluster),key(x$Donor,x$Cluster))
  check(!anyNA(ix) && all(tabulate(ix,nrow(x))==x[['n cells']]),'Human frozen unit counts')
  stage <- paste('NAS',as.integer(x$NAS[ix])); cls <- as.character(x[['Final six-state group']][ix]); id <- as.character(m$myeloid_state_FINAL_v19)
  check(all(as.integer(as.character(m$NAS_v17))==unname(hnas[donor])) && all(stage==paste('NAS',hnas[donor])),'Human stage mapping')
  target <- c(1144,2088,2513,142,501,332)
  check(all(cls %in% c(hlev,'Unclassified')) && all(as.integer(table(factor(cls,levels=c(hlev,'Unclassified'))))==target),'Human class totals')
  check(sum(id=='Lipid-associated/TREM2_Mphi')==501 && all((cls=='LAM/TREM2')==(id=='Lipid-associated/TREM2_Mphi')),'Human LAM identity')
  check(length(unique(cluster))==15,'Human cluster count')
  views <- list(FiveState=cls,Identity5=id,Cluster=cluster)
  levs <- list(FiveState=hlev,Identity5=sort(unique(id)),Cluster=as.character(sort(unique(as.integer(cluster)))))
  stlev <- paste('NAS',c(0,2,4,6)); logqa(sp,'frozen membership','6720 total; 6388 classified; 332 unclassified; 112 units')
 } else {
  check(nrow(m)==17856L && all(c('sample_display_FIXED2','cluster_res2') %in% names(m)),'Mouse metadata')
  pc <- intersect(c('macrophage_class_Res2_FINAL_v4145_char','macrophage_class_Res2_FINAL_v4145'),names(m)); check(length(pc)>0,'Mouse class column')
  sx <- toupper(gsub('[[:space:]_-]','',as.character(m$sample_display_FIXED2)))
  donor <- ifelse(grepl('^STD',sx),'STD',ifelse(grepl('^(CDAHFD|CDHFD)',sx),'CDAHFD',ifelse(sx %in% c('SHAM1','SHAM20'),paste0('Sham',sub('SHAM','',sx)),ifelse(sx %in% c('TX17','TX5'),paste0('Tx',sub('TX','',sx)),NA_character_))))
  check(!anyNA(donor) && setequal(donor,ms),'Mouse sample names')
  cls <- as.character(m[[pc[1]]]); check(setequal(cls,m6),'Mouse six-state labels')
  if(length(pc)>1) check(identical(cls,as.character(m[[pc[2]]])),'Mouse phenotype columns disagree')
  four <- unname(map4[cls]); cluster <- as.character(m$cluster_res2)
  check(!anyNA(cluster) && length(unique(cluster))==25,'Mouse cluster count')
  observed <- table(factor(donor,levels=ms),factor(four,levels=m4)); check(all(observed==expected4),'Mouse v1.0.29 exact 24 sample-state counts')
  stage <- ifelse(donor %in% c('STD','CDAHFD'),donor,ifelse(grepl('^Sham',donor),'Sham','Tx'))
  id <- cls; views <- list(FourState=four,SixState=cls,Cluster=cluster)
  levs <- list(FourState=m4,SixState=m6,Cluster=as.character(sort(unique(as.integer(cluster)))))
  stlev <- c('STD','CDAHFD','Sham','Tx'); logqa(sp,'frozen membership','17856 cells; all 24 v1.0.29 sample/state counts match')
 }
 check(!anyNA(donor) && !anyNA(stage) && !anyNA(cluster) && !anyNA(id),'Missing metadata')
 cnt <- tryCatch(LayerData(o,assay='RNA',layer='counts'),error=function(e) NULL)
 if(is.null(cnt) || ncol(cnt)!=nrow(m) || !setequal(colnames(cnt),cell)) {
  o <- JoinLayers(o,assay='RNA'); cnt <- LayerData(o,assay='RNA',layer='counts')
 }
 check(ncol(cnt)==nrow(m) && setequal(colnames(cnt),cell),'RNA count cell mismatch')
 cnt <- cnt[,cell,drop=FALSE]; lib <- Matrix::colSums(cnt)
 check(all(is.finite(lib) & lib>0 & lib==round(lib)),'Invalid RNA library sizes')
 spec <- make_spec(sp); spec$present <- spec$gene %in% rownames(cnt)
 spec$assay_feature <- ifelse(spec$present,spec$gene,NA_character_)
 check(!anyDuplicated(spec$gene),'Duplicate gene panel')
 logqa(sp,'feature coverage',paste(sum(spec$present),'/',nrow(spec),'exact symbol matches'))
 gs <- spec$gene[spec$present]; check(length(gs)>0,'No panel genes')
 y <- as.matrix(cnt[gs,,drop=FALSE]); check(all(is.finite(y)&y>=0&y==round(y)),'RNA counts not nonnegative integers')
 z <- log1p(sweep(y,2,lib,'/')*10000)
 eligible <- lib>=1500
 q <- matrix(NA_real_,nrow=nrow(y),ncol=ncol(y),dimnames=dimnames(y))
 for(j in seq_len(nrow(y))) q[j,eligible] <- phyper(0,y[j,eligible],lib[eligible]-y[j,eligible],1500,lower.tail=FALSE)
 check(all(is.finite(q[,eligible,drop=FALSE])),'Invalid 1500-UMI probability')
 # n=0 eligible -> NA, not zero. For selection-only, retain full expression and detection.
 summarize_indices <- function(i,label,view) {
  ie <- i[eligible[i]]; n <- length(i); ne <- length(ie)
  getmeans <- function(mat,ix) if(length(ix)) rowMeans(mat[,ix,drop=FALSE]) else rep(NA_real_,nrow(mat))
  data.frame(species=sp,view=view,donor=donor[i[1]],stage=stage[i[1]],state=label,gene=gs,n_cells=n,n_eligible=ne,retention_pct=100*ne/n,median_umi=median(lib[i]),pct=100*getmeans(det,i),mean_expr=getmeans(z,i),pct_eligible_original=100*getmeans(det,ie),expr_eligible_original=getmeans(z,ie),pct_expected_1500=100*getmeans(q,ie),pb_log1p_CPM=log1p(1e6*rowSums(y[,i,drop=FALSE])/sum(lib[i])),stringsAsFactors=FALSE)
 }
 # Avoid rebuilding logical matrix per group.
 det <- y>0
 # donor/state or donor/cluster as independent aggregation units; no pseudoreplication inference.
 ds <- list(); memberships <- list()
 for(v in names(views)) {
  s <- views[[v]]; use <- which(s %in% levs[[v]])
  grp <- split(use,interaction(donor[use],s[use],drop=TRUE))
  ds[[v]] <- do.call(rbind,lapply(grp,function(i) summarize_indices(i,s[i[1]],v)))
  memberships[[v]] <- data.frame(species=sp,view=v,cell=cell,donor=donor,stage=stage,state=s)
 }
 d <- do.call(rbind,ds); rownames(d)<-NULL
 d$low_n <- d$n_cells<20; d$low_n_eligible <- d$n_eligible<20
 d$panel <- spec$panel[match(d$gene,spec$gene)]
 # Original successful Human 20-gene result is an independent numeric regression fixture.
 if(sp=='Human') {
  ref <- read.delim(a[4],check.names=FALSE); h <- d[d$view=='FiveState',]; h$NAS<-as.integer(sub('NAS ','',h$stage))
  jj <- merge(ref,h,by=c('donor','NAS','state','gene'),suffixes=c('.old','.new'))
  check(nrow(ref)==600L && nrow(jj)==600L && all(jj$n_cells.old==jj$n_cells.new),'Human previous 600-row key/count regression')
  err<-max(abs(jj$pct.old-jj$pct.new),abs(jj$mean_expr.old-jj$mean_expr.new)); check(err<1e-8,'Human previous expression regression')
  logqa(sp,'previous 20-gene DotPlot numeric regression',format(err,digits=8))
 }
 write_tsv(spec,paste0(sp,'_01_feature_audit.tsv')); write_tsv(d,paste0(sp,'_02_donor_state_cluster_expression.tsv'))
 write_tsv(unique(d[c('species','view','donor','stage','state','n_cells','n_eligible','retention_pct','median_umi','low_n','low_n_eligible')]),paste0(sp,'_03_cell_and_depth_QA.tsv'))
 # Donor-equal summaries, with explicit eligibility and counts of contributing biological samples.
 summarize <- function(tab,by,gate=0L) {
  tab <- tab[tab$n_cells>=gate,,drop=FALSE]
  grp <- split(seq_len(nrow(tab)),interaction(tab[by],drop=TRUE,lex.order=TRUE))
  avg <- function(v) if(all(is.na(v))) NA_real_ else mean(v,na.rm=TRUE)
  do.call(rbind,lapply(grp,function(i) {
   t<-tab[i,,drop=FALSE]; e<-t$n_eligible>=max(1,gate)
   cbind(t[1,by,drop=FALSE],data.frame(n_donors=nrow(t),min_cells=min(t$n_cells),n_depth_donors=sum(e),min_eligible=if(any(e)) min(t$n_eligible[e]) else NA_integer_,pct=avg(t$pct),mean_expr=avg(t$mean_expr),pct_eligible_original=avg(t$pct_eligible_original[e]),expr_eligible_original=avg(t$expr_eligible_original[e]),pct_expected_1500=avg(t$pct_expected_1500[e]),retention_pct=avg(t$retention_pct),pb_log1p_CPM=avg(t$pb_log1p_CPM)))
  }))
 }
 # Primary descriptive retains all observed donor-state groups to reproduce previous plots; >=20 separate sensitivity.
 pool <- summarize(d,c('view','state','gene','panel')); stage_tab <- summarize(d,c('view','stage','state','gene','panel'))
 write_tsv(pool,paste0(sp,'_04_all_donor_equal.tsv')); write_tsv(stage_tab,paste0(sp,'_05_stage_donor_equal.tsv'))
 write_tsv(summarize(d,c('view','state','gene','panel'),20L),paste0(sp,'_06_all_donor_equal_min20.tsv'))
 write_tsv(summarize(d,c('view','stage','state','gene','panel'),20L),paste0(sp,'_07_stage_donor_equal_min20.tsv'))
 # Audit candidate contrast only within donors with both groups and >=20 cells in both.
 primary <- if(sp=='Human') 'FiveState' else 'FourState'
 aa <- if(sp=='Human') hlev[1:2] else m4[c(1,4)]
 u<-d[d$view==primary & !d$low_n,]; x<-u[u$state==aa[1],]; b<-u[u$state==aa[2],]
 paired<-merge(x,b,by=c('species','view','donor','stage','gene','panel'),suffixes=c('.pro','.res'))
 paired$delta_expr_pro_minus_res<-paired$mean_expr.pro-paired$mean_expr.res
 paired$delta_pct_pro_minus_res<-paired$pct.pro-paired$pct.res
 paired$depth_pair_ok<-paired$n_eligible.pro>=20 & paired$n_eligible.res>=20
 paired$delta_pct_expected1500_pro_minus_res<-ifelse(paired$depth_pair_ok,paired$pct_expected_1500.pro-paired$pct_expected_1500.res,NA_real_)
 write_tsv(paired,paste0(sp,'_08_paired_marker_contrasts.tsv'))
 if(nrow(paired)>0L) {
  pg <- split(seq_len(nrow(paired)),paired$gene)
  ps <- do.call(rbind,lapply(pg,function(i) {
   t<-paired[i,,drop=FALSE]; v<-t$delta_expr_pro_minus_res; dp<-t$delta_pct_pro_minus_res; de<-t$delta_pct_expected1500_pro_minus_res; ok<-is.finite(de)
   data.frame(species=sp,gene=t$gene[1],panel=t$panel[1],n_pairs=nrow(t),mean_delta_expr=mean(v),median_delta_expr=median(v),n_pro_higher_expr=sum(v>0),n_res_higher_expr=sum(v<0),mean_delta_pct=mean(dp),n_depth_pairs=sum(ok),mean_delta_expected1500_pct=if(any(ok)) mean(de[ok]) else NA_real_,n_pro_higher_depth=sum(de[ok]>0),n_res_higher_depth=sum(de[ok]<0))
  }))
  write_tsv(ps,paste0(sp,'_09_paired_marker_summary_DESCRIPTIVE.tsv'))
 }

 # Each PDF has one page per panel. Gray dots mean expression is not encoded only in depth-only figures.
 plot_page <- function(tab,v,p,cap=2,by_stage=FALSE,depth=FALSE) {
  genes <- spec$gene[spec$panel==p]
  t <- tab[tab$view==v & tab$panel==p,,drop=FALSE]
  t$state<-factor(t$state,levels=levs[[v]]); t$gene<-factor(t$gene,levels=rev(genes))
  t$stage<-if(by_stage) factor(t$stage,levels=stlev) else factor('All samples')
  t$display<-pmin(t$mean_expr,cap); t$size_value<-if(depth) t$pct_expected_1500 else t$pct
  t$label<-if(depth) ifelse(t$n_depth_donors==0,'NA',ifelse(t$n_depth_donors==1,'1',ifelse(t$min_eligible<20,'*',''))) else ifelse(t$n_donors==1,'1',ifelse(t$min_cells<20,'*',''))
  t$label<-ifelse(if(depth) !is.na(t$min_eligible)&t$min_eligible<20&t$n_depth_donors==1 else t$min_cells<20&t$n_donors==1,'1*',t$label)
  p0<-ggplot(t,aes(state,gene))
  if(depth) p0<-p0+geom_point(aes(size=size_value),shape=21,fill='grey45',colour='grey30',stroke=.2,na.rm=TRUE) else p0<-p0+geom_point(aes(size=size_value,fill=display),shape=21,colour='grey45',stroke=.25,na.rm=TRUE)+scale_fill_gradient2(low='blue',mid='white',high='red',midpoint=cap/2,limits=c(0,cap),name='Mean log1p(CP10k)')
  p0<-p0+geom_text(aes(label=label),nudge_x=.32,size=2.4,na.rm=TRUE)+scale_size_area(max_size=6,limits=c(0,100),name=if(depth) 'Expected RNA+ (%)\n1500 UMI' else 'RNA+ (%)')+scale_x_discrete(drop=FALSE)+scale_y_discrete(drop=FALSE)+facet_grid(.~stage,drop=FALSE)+theme_classic(base_size=11)+theme(axis.title=element_blank(),axis.text.x=element_text(angle=50,hjust=1,size=if(v=='Cluster') 7 else 9),panel.grid.major.y=element_line(colour='grey90',linewidth=.2),strip.background=element_blank(),panel.spacing=grid::unit(1,'lines'))+labs(title=paste(sp,'MASH |',p,'|',v),subtitle=if(depth) 'Conditional on original UMI >=1500; analytic detection only; not thinned expression' else paste('Original RNA; donor-equal; display maximum',cap),caption='1 = one donor; * = at least one contributing group <20 cells; blank = absent group or feature; NA = no depth-eligible donor. See TSV.')
  p0
 }
 for(v in names(views)) {
  for(by in c(FALSE,TRUE)) {
   # Cluster stage panels are very wide; provide cluster all-donor plots plus full stage TSV.
   if(v=='Cluster' && by) next
   tab <- if(by) stage_tab else pool
   for(cap in c(2,1.5,3)) {
    f<-file.path(out,sprintf('%s_%s_%s_Max%.1f.pdf',sp,v,if(by)'ByStage'else'All',cap))
    grDevices::pdf(f,width=if(by) 20 else if(v=='Cluster') 15 else 10,height=9,onefile=TRUE)
    for(p in names(blocks)) print(plot_page(tab,v,p,cap,by,FALSE))
    grDevices::dev.off()
   }
   f<-file.path(out,sprintf('%s_%s_%s_Depth1500.pdf',sp,v,if(by)'ByStage'else'All'))
   grDevices::pdf(f,width=if(by)20 else if(v=='Cluster')15 else 10,height=9,onefile=TRUE)
   for(p in names(blocks)) print(plot_page(tab,v,p,2,by,TRUE))
   grDevices::dev.off()
  }
 }
 logqa(sp,'output','All donor/stage/cluster tables and panel PDFs written')
 invisible(NULL)
}
# Hash only input files before/after. No saveRDS, no new annotations or labels.
pre <- tools::md5sum(a[1:4]); calc_species('Human',a[1]); gc(); calc_species('Mouse',a[2]); gc(); post<-tools::md5sum(a[1:4]); check(identical(pre,post),'Input file changed')
logqa('Both','source hashes','All 4 input hashes unchanged'); write_tsv(data.frame(path=names(pre),md5_before=unname(pre),md5_after=unname(post)),'00_input_hashes.tsv'); write_tsv(do.call(rbind,qa),'00_QA.tsv')
writeLines(c('STATUS: SUCCESS','Frozen labels unchanged; no RDS writes','No automatic marker selection, no reclassification, no disease-direction selection','All results descriptive; human dual-active one donor; mouse STD/CDAHFD one sample each','Depth 1500 conditional on eligible cells; selection-only and analytic detection separate','Max 1.5/2.0/3.0 are display caps; values in TSV unmodified','Human original 20-gene regression verified'),file.path(out,'SUCCESS.txt'))
message('ALL STEPS COMPLETED')
