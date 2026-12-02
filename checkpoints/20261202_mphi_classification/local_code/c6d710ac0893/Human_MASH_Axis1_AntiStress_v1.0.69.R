#!/usr/bin/env Rscript
# Human MASH frozen Axis1 Anti-inflammatory Mphi stress-response analysis
# v1.0.69: read-only source RDS; frozen t=0.25 classes, no reclustering
# All-Mphi % = positive Anti-inflammatory Mphi / donor total Mphi *100
# Within-Anti % = positive Anti-inflammatory Mphi / donor Anti-inflammatory Mphi *100
# Biological unit = donor (2 donors per NAS). Descriptive (no cell-based p-values).

options(stringsAsFactors=FALSE, width=200)
suppressPackageStartupMessages({
  library(SeuratObject)
  library(Matrix)
  library(ggplot2)
})

VER <- 'v1.0.69'
ROOT <- '/Volumes/SSD990_uenoy/scRNA_MASLD_MASH_pseudobulk'
RDS <- file.path(ROOT,'Human_MASH_RDS',
 'Human_MASH_LT1to8_FinalMyeloidAnnotation_v1.9','objects',
 'Human_MASH_LT1to8_FinalMyeloidAnnotation_v1.9.rds')
OUT <- file.path(ROOT,'Human_MASH_RDS',
 'Human_MASH_Axis1_AntiStress_Original025_v1.0.69')
TAB <- file.path(OUT,'tables')
FIG <- file.path(OUT,'figures')
PROV <- file.path(OUT,'provenance')
for(d in c(TAB,FIG,PROV)) dir.create(d,recursive=TRUE,showWarnings=FALSE)

arg <- grep('^--file=',commandArgs(FALSE),value=TRUE)
SCRIPT_DIR <- if(length(arg)==1L) dirname(normalizePath(sub('^--file=','',arg))) else getwd()
MAP <- file.path(SCRIPT_DIR,'Human_MASH_Axis1_Frozen112_v1.0.63.tsv')
REF <- file.path(SCRIPT_DIR,'01_CD163_Anti_DonorLevel_v1.0.68_reference.csv')
stopifnot(file.exists(RDS),file.exists(MAP),file.exists(REF))

nas_map <- c(LT7=0L,LT8=0L,LT5=2L,LT6=2L,LT3=4L,LT4=4L,LT1=6L,LT2=6L)
modules <- list(
  Oxidative_Redox = c('HMOX1','TXNIP','NQO1','SOD2'),
  ER_ISR = c('DDIT3','HSPA5','ATF4','PPP1R15A'),
  Apoptosis_Priming = c('PMAIP1','BBC3','BAX'),
  DNA_Stress_Cycle = c('GADD45A','CDKN1A'),
  Lipid_Autophagy = c('PLIN2','SQSTM1','CD36'),
  Resolution_Identity = c('CD163','MRC1','FOLR2','MERTK')
)
# These are transcript-response panels, NOT direct cell damage / apoptosis assays.
marker_panel <- do.call(rbind,lapply(names(modules),function(m) {
 data.frame(Module=m,Gene=modules[[m]],stringsAsFactors=FALSE)
}))
rownames(marker_panel) <- NULL

message('[v1.0.69] read-only RDS: ', RDS)
obj <- readRDS(RDS)
stopifnot(ncol(obj)==6720L)
meta <- obj[[]]
stopifnot(identical(rownames(meta), colnames(obj)))
req <- c('sample_v17','NAS_v17','res0_8_cluster_frozen_v18','myeloid_state_FINAL_v19')
if(!all(req %in% colnames(meta))) stop('Missing metadata: ',paste(setdiff(req,colnames(meta)),collapse=', '))
stopifnot('RNA' %in% names(obj@assays))
stopifnot('counts' %in% SeuratObject::Layers(obj[['RNA']]))

map <- read.delim(MAP,sep='\t',check.names=FALSE,stringsAsFactors=FALSE)
stopifnot(nrow(map)==112L, sum(map[['n cells']])==6720L)
stopifnot(!anyDuplicated(paste(map$Donor,map$Cluster,sep='_')))
stopifnot(sum(map[['n cells']][map[['Final six-state group']]=='Anti-inflammatory / Resolution'])==2088L)

z <- data.frame(Cell=colnames(obj),Donor=as.character(meta$sample_v17),
 NAS=as.integer(as.character(meta$NAS_v17)),
 Cluster=as.integer(as.character(meta$res0_8_cluster_frozen_v18)),
 Fixed_identity=as.character(meta$myeloid_state_FINAL_v19),stringsAsFactors=FALSE)
stopifnot(!anyNA(z$Donor),!anyNA(z$NAS),!anyNA(z$Cluster),
          all(z$Donor %in% names(nas_map)), all(z$NAS==nas_map[z$Donor]))
idx <- match(paste(z$Donor,z$Cluster,sep='_'),paste(map$Donor,map$Cluster,sep='_'))
if(anyNA(idx)) stop('Missing donor × cluster units in frozen v1.0.63 map')
if(!identical(as.integer(z$NAS),as.integer(map$NAS[idx]))) stop('NAS mismatch')
if(!identical(z$Fixed_identity,as.character(map[['Fixed identity']][idx]))) stop('UMAP identity mismatch')
actual_unit <- as.integer(table(factor(idx,levels=seq_len(nrow(map)))))
if(!identical(actual_unit,as.integer(map[['n cells']]))) stop('Unit-level cell counts mismatch')
z$State <- map[['Final six-state group']][idx]
z$Anti <- z$State=='Anti-inflammatory / Resolution'
stopifnot(sum(z$Anti)==2088L)

counts <- SeuratObject::GetAssayData(obj,assay='RNA',layer='counts')
stopifnot(identical(colnames(counts),z$Cell))
features <- intersect(marker_panel$Gene,rownames(counts))
missing <- setdiff(marker_panel$Gene,features)
marker_panel$Feature_present <- marker_panel$Gene %in% features
write.csv(marker_panel,file.path(TAB,'00_Marker_Panel_and_Availability_v1.0.69.csv'),row.names=FALSE)
if(length(missing)) message('[v1.0.69] Not measured / missing gene(s): ',paste(missing,collapse=', '))
if(!'CD163' %in% features) stop('CD163 must be measurable for v1.0.68 cross-audit')
if(length(features)<10L) stop('Too few injury-related markers available: ',length(features))

# Only 2,088 anti cells are measured, with total RNA UMI for normalization.
anti <- z[z$Anti,,drop=FALSE]
anti_idx <- which(z$Anti)
anti_counts <- counts[features,anti_idx,drop=FALSE]
anti_umi <- as.numeric(Matrix::colSums(counts[,anti_idx,drop=FALSE]))
if(any(anti_umi<=0)) stop('Zero total RNA UMI in Anti-inflammatory cell(s)')

# The donor-level reference is the previously validated v1.0.68 CD163 analysis.
ref <- read.csv(REF,check.names=FALSE,stringsAsFactors=FALSE)
ref <- ref[match(names(nas_map),ref$Donor),,drop=FALSE]
stopifnot(nrow(ref)==8L, !anyNA(ref$Donor))
if(any(ref$All_Mphi_n != as.integer(table(factor(z$Donor,levels=names(nas_map)))))) stop('All Mphi donor count mismatch vs v1.0.68')
if(any(ref$Anti_n != as.integer(table(factor(anti$Donor,levels=names(nas_map)))))) stop('Anti Mphi donor count mismatch vs v1.0.68')
cd_pos <- as.numeric(anti_counts['CD163',,drop=TRUE])>0
cd_donor <- vapply(names(nas_map),function(d) sum(cd_pos[anti$Donor==d]),numeric(1))
if(any(cd_donor != ref$Anti_CD163_RNA_positive_n)) stop('CD163+ counts differ from v1.0.68. STOP (do not plot)')

# Exact donor aggregation first; NAS donor-equal means second.
res <- vector('list',length(features)*8L)
k <- 0L
for(gene in features) {
  gcounts <- as.numeric(anti_counts[gene,,drop=TRUE])
  gp <- gcounts>0
  for(d in names(nas_map)) {
    aidx <- which(anti$Donor==d)
    n_anti <- length(aidx)
    n_all <- sum(z$Donor==d)
    n_pos <- sum(gp[aidx])
    k <- k+1L
    res[[k]] <- data.frame(Donor=d,NAS=nas_map[[d]],
      Gene=gene,Module=marker_panel$Module[match(gene,marker_panel$Gene)],
      All_Mphi_n=n_all,Anti_n=n_anti,Marker_RNApositive_Anti_n=n_pos,
      Anti_fraction_all_Mphi_pct=100*n_anti/n_all,
      Marker_positive_all_Mphi_pct=100*n_pos/n_all,
      Marker_positive_within_Anti_pct=100*n_pos/n_anti,
      Mean_log1p_CP10k_within_Anti=mean(log1p(10000*gcounts[aidx]/anti_umi[aidx])),
      Pseudobulk_CPM_within_Anti=1e6*sum(gcounts[aidx])/sum(anti_umi[aidx]),
      Median_total_RNA_UMI_in_Anti=median(anti_umi[aidx]),
      stringsAsFactors=FALSE)
  }
}
donor <- do.call(rbind,res)
rownames(donor) <- NULL
donor <- donor[order(donor$Module,donor$Gene,donor$NAS,donor$Donor),,drop=FALSE]

metric_names <- c('Anti_fraction_all_Mphi_pct','Marker_positive_all_Mphi_pct',
                  'Marker_positive_within_Anti_pct','Mean_log1p_CP10k_within_Anti',
                  'Pseudobulk_CPM_within_Anti')
stage <- do.call(rbind,lapply(split(donor,paste(donor$Gene,donor$NAS,sep='_')),function(x) {
  rr <- data.frame(NAS=x$NAS[1],Gene=x$Gene[1],Module=x$Module[1],
                   n_donors=nrow(x),stringsAsFactors=FALSE)
  for(nm in metric_names) rr[[nm]] <- mean(x[[nm]])
  rr
}))
rownames(stage) <- NULL
stage <- stage[order(stage$Module,stage$Gene,stage$NAS),,drop=FALSE]
if(any(stage$n_donors != 2L)) stop('Stage aggregation not 2 donors per NAS')

# Cell-state index: at least 2 positive markers of the same module.
# Strictly an exploratory RNA-co-detection index, not a validated injury score.
co_list <- list(); m <- 0L
for(mod in names(modules)) {
  g <- intersect(modules[[mod]],features)
  if(length(g)<2L) next
  co_n <- Matrix::colSums(anti_counts[g,,drop=FALSE]>0)
  for(d in names(nas_map)) {
    aidx <- which(anti$Donor==d)
    n_anti <- length(aidx); n_all <- sum(z$Donor==d)
    n_two <- sum(co_n[aidx]>=2L)
    m <- m+1L
    co_list[[m]] <- data.frame(Donor=d,NAS=nas_map[[d]],Module=mod,
      Genes_measurable=paste(g,collapse=';'),n_measurable=length(g),
      Anti_n=n_anti,All_Mphi_n=n_all,At_least_2_genes_n=n_two,
      At_least_2_genes_all_Mphi_pct=100*n_two/n_all,
      At_least_2_genes_within_Anti_pct=100*n_two/n_anti,
      stringsAsFactors=FALSE)
  }
}
co_donor <- do.call(rbind,co_list)
co_stage <- do.call(rbind,lapply(split(co_donor,paste(co_donor$Module,co_donor$NAS)),function(x){
 data.frame(NAS=x$NAS[1],Module=x$Module[1],n_donors=nrow(x),
 At_least_2_genes_all_Mphi_pct=mean(x$At_least_2_genes_all_Mphi_pct),
 At_least_2_genes_within_Anti_pct=mean(x$At_least_2_genes_within_Anti_pct),
 stringsAsFactors=FALSE)
}))
rownames(co_stage) <- NULL
co_stage <- co_stage[order(co_stage$Module,co_stage$NAS),,drop=FALSE]

# Technical QC: mt-RNA read fraction reflects captured-RNA technical+biological effects, not direct injury.
mt_genes <- grep('^MT-',rownames(counts),value=TRUE)
qc_donor <- do.call(rbind,lapply(names(nas_map),function(d){
 aidx <- which(anti$Donor==d)
 rr <- data.frame(Donor=d,NAS=nas_map[[d]],Anti_n=length(aidx),
 Median_total_RNA_UMI_in_Anti=median(anti_umi[aidx]),
 Median_detected_genes_in_Anti=median(as.numeric(Matrix::colSums(counts[,anti_idx[aidx],drop=FALSE]>0))),
 stringsAsFactors=FALSE)
 if(length(mt_genes)) {
  mtn <- as.numeric(Matrix::colSums(counts[mt_genes,anti_idx[aidx],drop=FALSE]))
  rr$Median_pct_MT_in_Anti <- median(100*mtn/anti_umi[aidx])
 } else rr$Median_pct_MT_in_Anti <- NA_real_
 rr
}))

write.csv(donor,file.path(TAB,'01_Donor_Marker_Expression_v1.0.69.csv'),row.names=FALSE)
write.csv(stage,file.path(TAB,'02_NAS_Marker_DonorEqual_v1.0.69.csv'),row.names=FALSE)
write.csv(co_donor,file.path(TAB,'03_Donor_Module_Codetection_v1.0.69.csv'),row.names=FALSE)
write.csv(co_stage,file.path(TAB,'04_NAS_Module_Codetection_v1.0.69.csv'),row.names=FALSE)
write.csv(qc_donor,file.path(TAB,'05_Anti_RNA_QC_Donor_v1.0.69.csv'),row.names=FALSE)
write.csv(data.frame(map,RDS_unit_n=actual_unit,Exact_match=actual_unit==map[['n cells']]),
          file.path(TAB,'06_Frozen112_ExactMap_v1.0.69.csv'),row.names=FALSE)

# Paper-oriented overview: each gene panel displayed independently, donor points + stage mean.
plot_genes <- function(mod, metric, nas_set, kind){
 df <- donor[donor$Module==mod & donor$NAS %in% nas_set,,drop=FALSE]
 st <- stage[stage$Module==mod & stage$NAS %in% nas_set,,drop=FALSE]
 if(!nrow(df)) return(invisible(NULL))
 refline <- unique(df[,c('Donor','NAS','Anti_fraction_all_Mphi_pct')])
 refmeans <- aggregate(Anti_fraction_all_Mphi_pct~NAS,refline,mean)
 p <- ggplot() +
  geom_line(data=st,aes(x=NAS,y=.data[[metric]]),linewidth=0.65,color='#205FA8') +
  geom_point(data=st,aes(x=NAS,y=.data[[metric]]),size=2.1,color='#205FA8') +
  geom_point(data=df,aes(x=NAS,y=.data[[metric]]),color='#444444',alpha=.72,
             size=1.25,position=position_jitter(width=.06,height=0,seed=20261202)) +
  facet_wrap(~Gene,ncol=2,scales='free_y') +
  scale_x_continuous(breaks=nas_set) +
  labs(title=paste('Frozen Anti-inflammatory Mphi |',mod),
       subtitle=paste('NAS',paste(nas_set,collapse='/'),'| t=0.25 frozen | 2 donors/NAS'),
       x='NAS',y=if(metric=='Marker_positive_all_Mphi_pct')
         'RNA+ Anti Mphi / all Mphi (%)' else if(metric=='Marker_positive_within_Anti_pct')
         'RNA+ / Anti Mphi (%)' else 'Mean log1p(CP10k) within Anti Mphi',
       caption='Points=donors; blue=donor-equal mean. RNA transcript stress response, not proof of cell injury.') +
  theme_classic(base_size=10) +
  theme(plot.title=element_text(face='bold'),strip.text=element_text(face='bold'),
        plot.caption=element_text(size=7))
 if(metric=='Marker_positive_all_Mphi_pct') {
   p <- p + geom_line(data=refmeans,aes(x=NAS,y=Anti_fraction_all_Mphi_pct),
        linewidth=.4,linetype=2,color='#9A9A9A',inherit.aes=FALSE)
 }
 file <- file.path(FIG,paste0(kind,'_',mod,'_NAS',paste(nas_set,collapse=''),'.pdf'))
 ggsave(file,p,width=9,height=6.1,units='in')
 invisible(file)
}

for(nas_set in list(c(0,2,4,6),c(0,4,6))) {
 for(mod in names(modules)) {
  plot_genes(mod,'Marker_positive_all_Mphi_pct',nas_set,'01_AllMphiPct')
  plot_genes(mod,'Marker_positive_within_Anti_pct',nas_set,'02_WithinAntiPct')
  plot_genes(mod,'Mean_log1p_CP10k_within_Anti',nas_set,'03_ExpressionWithinAnti')
 }
}

plot_codetect <- function(metric,nas_set,typ){
 dn <- co_donor[co_donor$NAS %in% nas_set,,drop=FALSE]
 st <- co_stage[co_stage$NAS %in% nas_set,,drop=FALSE]
 p <- ggplot() +
 geom_line(data=st,aes(x=NAS,y=.data[[metric]],color=Module),linewidth=.9) +
 geom_point(data=st,aes(x=NAS,y=.data[[metric]],color=Module),size=2.6) +
 geom_point(data=dn,aes(x=NAS,y=.data[[metric]],color=Module),shape=1,size=1.8,
            position=position_jitter(width=.06,height=0,seed=20261202)) +
 scale_x_continuous(breaks=nas_set) +
 labs(title='RNA co-detection >=2 marker genes (exploratory)',x='NAS',
      y=if(metric=='At_least_2_genes_all_Mphi_pct')
        'Anti Mphi with >=2 module RNA+ genes / all Mphi (%)' else
        '>=2 RNA+ module genes / Anti Mphi (%)',
      caption='Not a clinical injury metric. n=2 donors per NAS.') +
 theme_classic(base_size=10)
 ggsave(file.path(FIG,paste0('04_Codetect_',typ,'_NAS',paste(nas_set,collapse=''),'.pdf')),
       p,width=9,height=6)
}
for(ns in list(c(0,2,4,6),c(0,4,6))) {
 plot_codetect('At_least_2_genes_all_Mphi_pct',ns,'AllMphi')
 plot_codetect('At_least_2_genes_within_Anti_pct',ns,'WithinAnti')
}

qa <- data.frame(Check=c('RDS total Mphi','Frozen v1.0.63 units','Frozen mapping totals',
  'Frozen Anti cell count','CD163+ Anti cross-check vs v1.0.68',
  'Donor sample counts','Stage donor counts','Marker donor x gene completeness',
  'All percentages bounded','Two-donor stage means'),
  Observed=c(nrow(z),nrow(map),sum(map[['n cells']]),nrow(anti),sum(cd_donor),
    length(unique(z$Donor)),paste(as.integer(table(factor(names(nas_map),levels=names(nas_map)))),collapse='/'),
    nrow(donor),all(donor$Marker_positive_all_Mphi_pct>=0 & donor$Marker_positive_all_Mphi_pct<=100 &
      donor$Marker_positive_within_Anti_pct>=0 & donor$Marker_positive_within_Anti_pct<=100),
    all(stage$n_donors==2L)),
  Expected=c(6720,112,6720,2088,1956,8,'1/1/1/1/1/1/1/1',
             length(features)*8L,TRUE,TRUE),stringsAsFactors=FALSE)
qa$PASS <- as.character(qa$Observed)==as.character(qa$Expected)
# additional correctness: all per-cell positives cannot exceed Anti totals
if(any(donor$Marker_RNApositive_Anti_n>donor$Anti_n)) stop('Positive count exceeds Anti count')
write.csv(qa,file.path(TAB,'07_QA_v1.0.69.csv'),row.names=FALSE)
if(any(!qa$PASS)) stop('QA failed: ',paste(qa$Check[!qa$PASS],collapse='; '))

# xlsx contains underlying data; editable plots can be generated from the same tables.
if(requireNamespace('openxlsx',quietly=TRUE)){
  xl <- openxlsx::createWorkbook()
  tables <- list('Marker_Donor'=donor,'NASMeans'=stage,
                 'Module_Donor'=co_donor,'Module_NAS'=co_stage,
                 'QC'=qc_donor,'Marker_Availability'=marker_panel,'QA'=qa)
  for(nm in names(tables)){
    openxlsx::addWorksheet(xl,nm)
    openxlsx::writeData(xl,nm,tables[[nm]])
    openxlsx::freezePane(xl,nm,firstRow=TRUE)
  }
  openxlsx::saveWorkbook(xl,file.path(OUT,'Human_MASH_Axis1_AntiStress_v1.0.69_tables.xlsx'),overwrite=TRUE)
} else if(requireNamespace('writexl',quietly=TRUE)){
 writexl::write_xlsx(list(Marker_Donor=donor,NASMeans=stage,Module_NAS=co_stage,QA=qa),
    path=file.path(OUT,'Human_MASH_Axis1_AntiStress_v1.0.69_tables.xlsx'))
}

writeLines(c('STATUS: SUCCESS','VERSION: v1.0.69',paste('RDS:',RDS),paste('MAP:',MAP),
  'Frozen Axis1 v1.0.63; original threshold 0.25; 2088 Anti-inflammatory cells',
  'RNA+ defined as original RNA counts > 0; no cell-based inferential p values',
  paste('Measured markers:',paste(features,collapse=',')),
  paste('Missing markers:',paste(missing,collapse=',')),
  paste('OUTPUT:',OUT)),file.path(PROV,'SUCCESS.txt'))
message('[v1.0.69] STATUS: SUCCESS -> ',OUT)
message('[v1.0.69] Please upload: tables/01_Donor_Marker_Expression_v1.0.69.csv and tables/02_NAS_Marker_DonorEqual_v1.0.69.csv (or the xlsx tables).')
