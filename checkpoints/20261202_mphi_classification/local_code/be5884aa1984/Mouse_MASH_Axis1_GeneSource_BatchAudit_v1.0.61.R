#!/usr/bin/env Rscript
# Mouse MASH v1.0.61p2 — GENE-LEVEL SOURCE AND COHORT-CONFOUNDING AUDIT
# p2: housekeeping controls are optional QC, not a required assay feature.
# IMPORTANT: NO FIVE-STATE RECLASSIFICATION; NO RDS WRITES.
# Freeze v1.0.59 original gene and program anchors. Reproduce its I/R scores
# exactly before interpreting depth/cohort associations.
# Experimental contrasts STD/CDAHFD n=1 each; Sham/Tx n=2 each.
options(stringsAsFactors = FALSE, width = 220)
suppressPackageStartupMessages({
  library(SeuratObject)
  library(Matrix)
  library(ggplot2)
})
VERSION <- 'v1.0.61'
ROOT <- '/Volumes/SSD990_uenoy/scRNA_MASLD_MASH_pseudobulk'
RDS_DEFAULT <- file.path(ROOT,'Mouse_MASH_Mphi_RDS','Mouse_Mphi_PrimaryClean_v5.0','objects','Mouse_MASH_Mphi_PrimaryClean_v5.0.rds')
RDS_PATH <- Sys.getenv('MOUSE_MASH_RDS', unset = RDS_DEFAULT)
OUT_DEFAULT <- file.path(ROOT,'Mouse_MASH_Mphi_RDS','Mouse_MASH_Axis1_GeneSource_BatchAudit_v1.0.61')
OUT <- Sys.getenv('MOUSE_MASH_V161_OUT',unset=OUT_DEFAULT)
ARGS <- commandArgs(trailingOnly=TRUE)
package_path <- Sys.getenv('MOUSE_MASH_V161_PACKAGE',unset='')
if(!nzchar(package_path)) {
  args_full <- commandArgs(trailingOnly=FALSE)
  file_arg <- grep('^--file=',args_full,value=TRUE)
  package_path <- if(length(file_arg)) dirname(normalizePath(sub('^--file=','',file_arg[1]),mustWork=TRUE)) else getwd()
}
TAB <- file.path(OUT,'tables'); FIG <- file.path(OUT,'figures'); PROV <- file.path(OUT,'provenance')
for(p in c(TAB,FIG,PROV)) dir.create(p,recursive=TRUE,showWarnings=FALSE)
write_tab <- function(x,name) write.csv(x,file.path(TAB,name),row.names=FALSE,na='')
logmsg <- function(...) message('[Mouse v1.0.61] ',paste0(...,collapse=''))
assert <- function(cond,reason) if(!isTRUE(cond)) stop('QA FAIL: ',reason,call.=FALSE)
mean_na <- function(x) if(length(x)&&any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
median_na <- function(x) if(length(x)&&any(is.finite(x))) median(x[is.finite(x)]) else NA_real_
cor_na <- function(x,y) {
  sel<-is.finite(x)&is.finite(y)
  if(sum(sel)<3L || sd(x[sel])<1e-10 || sd(y[sel])<1e-10) return(NA_real_)
  cor(x[sel],y[sel])
}
SAMPLES <- c('STD','CDAHFD','Sham1','Sham20','Tx17','Tx5')
EXPECTED_N <- c(STD=697L,CDAHFD=1609L,Sham1=3750L,Sham20=3208L,Tx17=3834L,Tx5=4758L)
GROUPS <- c('STD','CDAHFD','Sham','Tx')
SIX_STATES <- c('Anti-inflammatory-Mphi','ECM-associated inflammatory-Mphi',
 'Inflammatory-Mphi','Lipid-associated/TREM2-Mphi','Other','Repair/Resolution-Mphi')
FOUR_MAP <- c('Anti-inflammatory-Mphi'='Anti-inflammatory/Resolution',
 'Repair/Resolution-Mphi'='Anti-inflammatory/Resolution',
 'ECM-associated inflammatory-Mphi'='Monocyte-like/Transitional',
 'Inflammatory-Mphi'='Core inflammatory',
 'Lipid-associated/TREM2-Mphi'='LAM/TREM2 + Other',
 'Other'='LAM/TREM2 + Other')
S4 <- c('Core inflammatory','Monocyte-like/Transitional','LAM/TREM2 + Other','Anti-inflammatory/Resolution')
PROGRAMS <- list(
  Inflammatory=c('Il1b','Tnf','Ccl2','Ccl3','Ccl4','Cxcl2','Nfkbia','Tnfaip3'),
  Resolution=c('Mertk','Axl','Gas6','Mfge8','Anxa1','Il1rn'))
INDEPENDENT <- c('Cd163','Mrc1','Folr2','Hmox1','Apoe','C1qa','Spp1','Gpnmb','Trem2','Lpl',
  'Pdgfb','Thbs1','Cdcp1','Tgfb1','Pdgfa','Pdgfc','Nlrp3','Il1a','Cxcl10','S100a8','S100a9',
  'Bax','Cdkn1a','Ddit3','Sqstm1','Actb','Rpl13a','Gapdh','Eef1a1','Rps18')
HOUSEKEEPING <- c('Actb','Rpl13a','Gapdh','Eef1a1','Rps18')
NON_SCORE_INFLAM <- c('Nlrp3','Il1a','Cxcl10','S100a8','S100a9')
NON_SCORE_REPAIR <- c('Cd163','Mrc1','Folr2','Hmox1','Apoe','C1qa')
STRESS <- c('Hmox1','Bax','Cdkn1a','Ddit3','Sqstm1')
FOCUS <- c('0','1','3','5','21')
map_sample <- function(x) {
  sx <- toupper(gsub('[[:space:]_-]','',as.character(x)))
  ifelse(grepl('^STD',sx),'STD',ifelse(grepl('^(CDAHFD|CDHFD)',sx),'CDAHFD',
    ifelse(sx %in% c('SHAM1','SHAM20'),paste0('Sham',sub('SHAM','',sx)),
    ifelse(sx %in% c('TX17','TX5'),paste0('Tx',sub('TX','',sx)),NA_character_))))
}
cohort <- function(s) ifelse(s %in% c('STD','CDAHFD'),s,ifelse(grepl('^Sham',s),'Sham','Tx'))

# Source RDS QA. Full cell universe preserved.
assert(file.exists(RDS_PATH),paste('RDS missing:',RDS_PATH))
logmsg('READ ONLY RDS: ',RDS_PATH)
obj <- readRDS(RDS_PATH)
md <- obj[[]]
assert(ncol(obj)==17856L && nrow(md)==17856L,'17,856 fixed Mphi')
assert(identical(colnames(obj),rownames(md)),'barcode alignment')
assert(all(c('sample_display_FIXED2','cluster_res2') %in% colnames(md)),'required metadata')
phencols <- intersect(c('macrophage_class_Res2_FINAL_v4145_char',
 'macrophage_class_Res2_FINAL_v4145'),colnames(md))
assert(length(phencols)>=1L,'frozen six-state identity')
if(length(phencols)>1L) assert(identical(as.character(md[[phencols[1]]]),as.character(md[[phencols[2]]])),
                                    'two frozen state metadata columns agree')
cell <- data.frame(Barcode=colnames(obj),Sample=map_sample(md$sample_display_FIXED2),
                   Cluster=as.character(md$cluster_res2),Six=as.character(md[[phencols[1]]]))
assert(!anyNA(cell),'sample, frozen cluster and identity available')
assert(setequal(unique(cell$Sample),SAMPLES),'exact six sample IDs')
assert(identical(as.integer(table(factor(cell$Sample,levels=SAMPLES))),unname(EXPECTED_N)),'six source sample counts')
assert(length(unique(cell$Cluster))==25L,'frozen 25 clusters')
assert(setequal(unique(cell$Six),SIX_STATES),'frozen six-class identities')
cell$Four <- unname(FOUR_MAP[cell$Six]); cell$Group <- cohort(cell$Sample)
assert(!anyNA(cell$Four),'six-to-four frozen map')
for(s in c('STD','CDAHFD')) {
  ex <- if(s=='STD') c(197L,262L,164L,74L) else c(823L,243L,359L,184L)
  assert(identical(as.integer(table(factor(cell$Four[cell$Sample==s],levels=S4))),ex),
         paste('original 4-class counts',s))
}
unit <- unique(cell[,c('Sample','Group','Cluster')]);
unit <- unit[order(match(unit$Sample,SAMPLES),suppressWarnings(as.numeric(unit$Cluster))),]
rownames(unit)<-NULL
unit$UnitID <- paste(unit$Sample,unit$Cluster,sep='|')
cell$UnitID <- paste(cell$Sample,cell$Cluster,sep='|')
uid <- match(cell$UnitID,unit$UnitID)
assert(!anyNA(uid),'unit indexing')
nunit <- nrow(unit)
unit$n_cells <- tabulate(uid,nbins=nunit)
unit$Six <- vapply(seq_len(nunit),function(i){z<-unique(cell$Six[uid==i]);assert(length(z)==1L,'unit identity constant');z},character(1))
unit$Four <- unname(FOUR_MAP[unit$Six]);unit$IsLAM <- unit$Six=='Lipid-associated/TREM2-Mphi'
assert('RNA' %in% SeuratObject::Assays(obj),'RNA assay')
lyrs <- SeuratObject::Layers(obj[['RNA']])
if(!('counts' %in% lyrs)) {
 assert(length(grep('^counts[.]',lyrs))>0L,'RNA counts layers present')
 obj <- SeuratObject::JoinLayers(obj,assay='RNA') # in RAM only
}
counts <- SeuratObject::GetAssayData(obj,assay='RNA',layer='counts')
assert(identical(colnames(counts),cell$Barcode),'RNA counts barcode alignment')
umi <- as.numeric(Matrix::colSums(counts))
assert(all(is.finite(umi)&umi>0),'RNA UMI positive')
unit$Median_UMI <- vapply(seq_len(nunit),function(i)median(umi[uid==i]),numeric(1))
unit$Eligible_n20 <- unit$n_cells>=20L

# Reproduce EXACT v1.0.59 methodology: original full-library CPM -> log1p ->
# gene-wise z anchored across all ORIGINAL eligible sample×cluster units,
# equal weight per eligible unit -> program averages -> program-wise z.
features <- rownames(counts)
all_genes <- unique(c(unlist(PROGRAMS,use.names=FALSE),INDEPENDENT))
feature_match <- setNames(vapply(all_genes,function(g){z<-which(toupper(features)==toupper(g));
   if(length(z)==1L) features[z] else NA_character_},character(1)),all_genes)
score_genes <- unique(unlist(PROGRAMS,use.names=FALSE))
assert(all(!is.na(feature_match[score_genes])),'all 14 original score genes present')
xmat <- as.matrix(counts[unname(feature_match[score_genes]),,drop=FALSE])
rownames(xmat) <- score_genes
n <- nunit
sum_in_units <- function(values,ids) {
  out <- numeric(n)
  if(length(ids)>0L) {
    part <- rowsum(matrix(as.numeric(values),ncol=1L),group=ids,reorder=TRUE)
    out[as.integer(rownames(part))] <- as.numeric(part[,1L])
  }
  out
}
aggregate_unit <- function(ids,selected_mat,lib_vec) {
  assert(ncol(selected_mat)==length(ids) && length(lib_vec)==length(ids),'aggregation dimensions')
  ncell <- tabulate(ids,nbins=n)
  mat <- matrix(0,nrow=nrow(selected_mat),ncol=n,
       dimnames=list(rownames(selected_mat),unit$UnitID))
  for(j in seq_len(nrow(selected_mat))) mat[j,] <- sum_in_units(selected_mat[j,],ids)
  lib <- sum_in_units(lib_vec,ids)
  lx <- matrix(NA_real_,nrow=nrow(mat),ncol=n,dimnames=dimnames(mat))
  good <- lib>0L
  if(any(good)) lx[,good] <- log1p(1e6*sweep(mat[,good,drop=FALSE],2,lib[good],'/'))
  list(n=ncell,lib=lib,gene_umi=mat,log_expr=lx)
}
full <- aggregate_unit(uid,xmat,umi)
assert(identical(as.integer(full$n),as.integer(unit$n_cells)),'full aggregation')
elig <- unit$Eligible_n20
assert(sum(elig)>=35L,'adequate eligible units')
gene_anchor <- data.frame(Gene=score_genes,
 Mean=vapply(score_genes,function(g)mean(full$log_expr[g,elig]),numeric(1)),
 SD=vapply(score_genes,function(g)sd(full$log_expr[g,elig]),numeric(1)))
gene_anchor$Variable <- is.finite(gene_anchor$SD) & gene_anchor$SD>1e-10
active <- gene_anchor$Gene[gene_anchor$Variable]
assert(sum(PROGRAMS$Inflammatory %in% active)>=6L &&
       sum(PROGRAMS$Resolution %in% active)>=5L,'active score genes sufficient')
gene_z <- function(log_expr) {
  z <- matrix(NA_real_,nrow=nrow(log_expr),ncol=ncol(log_expr),dimnames=dimnames(log_expr))
  for(g in active){a<-gene_anchor[match(g,gene_anchor$Gene),];z[g,]<-(log_expr[g,]-a$Mean)/a$SD}
  z
}
z0 <- gene_z(full$log_expr)
rawI <- colMeans(z0[intersect(PROGRAMS$Inflammatory,active),,drop=FALSE],na.rm=TRUE)
rawR <- colMeans(z0[intersect(PROGRAMS$Resolution,active),,drop=FALSE],na.rm=TRUE)
program_anchor <- data.frame(Program=c('Inflammatory','Resolution'),
 Mean=c(mean(rawI[elig]),mean(rawR[elig])),SD=c(sd(rawI[elig]),sd(rawR[elig])))
assert(all(is.finite(program_anchor$SD)&program_anchor$SD>1e-10),'program scales valid')
score_from <- function(agg) {
  z<-gene_z(agg$log_expr)
  rawI<-colMeans(z[intersect(PROGRAMS$Inflammatory,active),,drop=FALSE],na.rm=TRUE)
  rawR<-colMeans(z[intersect(PROGRAMS$Resolution,active),,drop=FALSE],na.rm=TRUE)
  data.frame(I_z=(rawI-program_anchor$Mean[1])/program_anchor$SD[1],
   R_z=(rawR-program_anchor$Mean[2])/program_anchor$SD[2],
   I_raw=rawI,R_raw=rawR)
}
s0 <- score_from(full)
unit$I_z <- s0$I_z;unit$R_z<-s0$R_z
unit$I_raw <- s0$I_raw;unit$R_raw<-s0$R_raw
unit$Log10_Median_UMI <- log10(unit$Median_UMI)
write_tab(gene_anchor,'00_GeneZ_Anchors_FROZEN_v1.0.61.csv')
write_tab(program_anchor,'00_ProgramZ_Anchors_FROZEN_v1.0.61.csv')

# Mandatory exact cross-version numerical verification (n>=20 scored units).
ref_path <- file.path(package_path,'REF_v1.0.60_01_UnitScores.csv')
assert(file.exists(ref_path),'bundled v1.0.59 reference unit table exists')
ref <- read.csv(ref_path,check.names=FALSE)
k <- match(unit$UnitID,ref$UnitID)
assert(!anyNA(k) && nrow(ref)==nunit,'reference unit IDs exact')
assert(all(unit$n_cells==ref$n_cells[k]),'v1.0.59 unit sizes exact')
assert(all(unit$Six==ref$Six[k]),'v1.0.59 six-state IDs exact')
# v1.0.61p1 FIX: the bundled v1.0.60 score CSV uses I_z/R_z.
# The original v1.0.61 script referenced v1.0.59-only names
# Inflammatory_z/Resolution_z; these were NULL and produced -Inf maxima.
required_ref <- c('UnitID','n_cells','Six','I_z','R_z')
assert(all(required_ref %in% names(ref)),
       paste('v1.0.60 reference columns missing:',
             paste(setdiff(required_ref,names(ref)),collapse=', ')))
valid <- which(elig)
assert(length(valid)>0L,'no scored eligible sample-cluster units')
assert(all(is.finite(unit$I_z[valid])) && all(is.finite(unit$R_z[valid])) &&
       all(is.finite(ref$I_z[k[valid]])) && all(is.finite(ref$R_z[k[valid]])),
       'non-finite I_z or R_z in eligible units')
max_di <- max(abs(unit$I_z[valid]-ref$I_z[k[valid]]))
max_dr <- max(abs(unit$R_z[valid]-ref$R_z[k[valid]]))
assert(is.finite(max_di)&&is.finite(max_dr)&&max_di<1e-6&&max_dr<1e-6,
      paste('frozen v1.0.59 I/R score reconstruction',format(max_di),format(max_dr)))
logmsg('EXACT v1.0.59 score reconstruction PASS. Max differences I=',signif(max_di,3),' R=',signif(max_dr,3))
write_tab(unit,'01_Original_SampleCluster_Scores_v1.0.61.csv')

# Gene-level full RNA CPM for the 14 score genes and optional independent controls.
# Control genes DO NOT influence I/R scores.
all_present <- all_genes[!is.na(feature_match[all_genes])]
marker_mat <- as.matrix(counts[unname(feature_match[all_present]),,drop=FALSE])
rownames(marker_mat)<-all_present
agene <- aggregate_unit(uid,marker_mat,umi)
all_genes_long <- do.call(rbind,lapply(all_present,function(g) {
  gene_count<-as.numeric(agene$gene_umi[g,]);lib<-agene$lib
  z <- if(g %in% score_genes) as.numeric(z0[g,]) else rep(NA_real_,n)
  data.frame(UnitID=unit$UnitID,Sample=unit$Sample,Group=unit$Group,Cluster=unit$Cluster,
    Six=unit$Six,n_cells=unit$n_cells,Eligible_n20=elig,
    Median_UMI=unit$Median_UMI,Gene=g,Module=if(g %in% PROGRAMS$Inflammatory) 'Inflammatory' else
      if(g %in% PROGRAMS$Resolution) 'Resolution' else 'Independent_marker',
    Gene_UMI=gene_count,Full_RNA_UMI=lib,
    CPM=ifelse(lib>0,1e6*gene_count/lib,NA_real_),
    Log1p_CPM=as.numeric(agene$log_expr[g,]),Gene_z=z)
}))
write_tab(data.frame(Gene=all_genes,Feature=unname(feature_match[all_genes]),Present=!is.na(feature_match[all_genes]),
                    Module=ifelse(all_genes%in%PROGRAMS$Inflammatory,'Inflammatory',
                                  ifelse(all_genes%in%PROGRAMS$Resolution,'Resolution','Independent'))),
          '02_Gene_Presence_Manifest_v1.0.61.csv')
write_tab(all_genes_long,'03_Original_SampleCluster_GeneExpression_v1.0.61.csv')


# -----------------------------------------------------------------------------
# v1.0.61 NEW analyses: no new classification, same full-RNA score anchors.
# -----------------------------------------------------------------------------
logmsg('v1.0.60 reference score audit PASS; independent/housekeeping marker checks begin.')

# Additional cell-level QC; the number of detected genes and mitochondrial share
# are descriptive QC fields, not evidence of chemistry / batch identity.
feature_n <- as.numeric(Matrix::colSums(counts>0))
mt_rows <- grepl('^mt-',rownames(counts),ignore.case=TRUE)
mt_available <- any(mt_rows)
mt_pct <- if(mt_available) 100*as.numeric(Matrix::colSums(counts[mt_rows,,drop=FALSE]))/umi else rep(NA_real_,length(umi))
qc_unit <- data.frame(UnitID=unit$UnitID,Sample=unit$Sample,Group=unit$Group,
 Cluster=unit$Cluster,Six=unit$Six,Four=unit$Four,n_cells=unit$n_cells,
 Eligible_n20=unit$Eligible_n20,Median_UMI=unit$Median_UMI,
 Median_nFeature=vapply(seq_len(nunit),function(i) median(feature_n[uid==i]),numeric(1)),
 Median_mt_pct=vapply(seq_len(nunit),function(i) median_na(mt_pct[uid==i]),numeric(1)))
qc_sample <- do.call(rbind,lapply(SAMPLES,function(ss){
 j<-which(cell$Sample==ss)
 data.frame(Sample=ss,Group=cohort(ss),n_cells=length(j),
   Median_UMI=median(umi[j]),Median_nFeature=median(feature_n[j]),
   Median_mt_pct=median_na(mt_pct[j]),
   Fraction_UMI_ge_1000=mean(umi[j]>=1000),Fraction_UMI_ge_1500=mean(umi[j]>=1500))
}))
write_tab(qc_unit,'04_Unit_RNA_Quality_v1.0.61.csv')
write_tab(qc_sample,'05_Sample_RNA_Quality_v1.0.61.csv')

# Metadata provenance: identify available fields; do not infer unrecorded chemistry,
# sequencing flowcell, collection date, or processing batch.
md_keys <- grep('batch|chemistry|platform|library|run|lane|date|percent.mt|nCount|nFeature',
  colnames(md),value=TRUE,ignore.case=TRUE)
if(length(md_keys)) {
 metadata_manifest <- do.call(rbind,lapply(md_keys,function(key) {
   values <- as.character(md[[key]])
   per_sample <- vapply(SAMPLES,function(ss){
     z<-unique(values[cell$Sample==ss]); z<-z[!is.na(z) & nzchar(z)]
     if(length(z)>5L) paste0(length(z),' unique values') else paste(z,collapse='; ')
   },character(1))
   data.frame(Field=key,n_distinct_all=length(unique(values[!is.na(values)])),
     Sample=names(per_sample),Observed_values=unname(per_sample))
 }))
} else metadata_manifest <- data.frame(Field=character(0),n_distinct_all=integer(0),
 Sample=character(0),Observed_values=character(0))
write_tab(metadata_manifest,'06_Batch_Metadata_Manifest_v1.0.61.csv')

# Per-cell original RNA detection and mean log1p(CP10k). The previously saved
# gene library CPM and log1p(CPM) remain pseudobulk-style within sample×cluster.
# These are distinct metrics; DO NOT substitute one for the other.
gene_long <- all_genes_long
gene_long$RNApositive_pct_within_unit <- rep(NA_real_,nrow(gene_long))
gene_long$Mean_cell_log1p_CP10k <- rep(NA_real_,nrow(gene_long))
pos_mat <- marker_mat>0
cpm10k <- log1p(10000*sweep(marker_mat,2,umi,'/'))
for(g in all_present) {
 sel<-gene_long$Gene==g
 gene_long$RNApositive_pct_within_unit[sel] <- 100*sum_in_units(as.numeric(pos_mat[g,]),uid)/unit$n_cells
 gene_long$Mean_cell_log1p_CP10k[sel] <- sum_in_units(cpm10k[g,],uid)/unit$n_cells
}
# Metadata in a gene table enables matching on fixed cluster IDs and donors.
write_tab(gene_long,'07_Original_Unit_Gene_Metrics_v1.0.61.csv')

# Optional housekeeping-anchored DIAGNOSTIC. This is NOT part of the
# frozen I/R score and should never stop the primary v1.0.61 analysis.
# Flex/probe-limited gene sets may not contain conventional housekeeping genes.
# Never manufacture zeros, replace unavailable controls with unrelated genes,
# or interpret an absent housekeeping anchor as biological signal.
house_present <- intersect(HOUSEKEEPING,all_present)
house_available <- length(house_present)>=2L
house_manifest <- data.frame(
  Gene=HOUSEKEEPING,
  Feature=unname(feature_match[HOUSEKEEPING]),
  Measured=!is.na(feature_match[HOUSEKEEPING]),
  Used_in_housekeeping_anchor=HOUSEKEEPING%in%house_present & house_available)
write_tab(house_manifest,'00_Housekeeping_Control_Availability_v1.0.61.csv')
if(house_available) {
  logmsg('Housekeeping diagnostic available: ',paste(house_present,collapse=','))
  house_df <- gene_long[gene_long$Gene %in% house_present,c('UnitID','Log1p_CPM')]
  house_mean <- aggregate(Log1p_CPM~UnitID,data=house_df,FUN=mean)
  colnames(house_mean)[2]<-'Mean_Housekeeping_Log1pCPM'
  key_h <- match(gene_long$UnitID,house_mean$UnitID)
  assert(!anyNA(key_h),'housekeeping unit matches all units')
  gene_long$Housekeeping_Anchored_LogCPM <-
    gene_long$Log1p_CPM-house_mean$Mean_Housekeeping_Log1pCPM[key_h]
} else {
  # Keep a complete consistent schema, but skip only the unavailable metric.
  gene_long$Housekeeping_Anchored_LogCPM <- rep(NA_real_,nrow(gene_long))
  logmsg('OPTIONAL QC NOT_AVAILABLE: ',length(house_present),
         ' / ',length(HOUSEKEEPING),
         ' housekeeping genes measured (need >=2). ',
         'Housekeeping-anchored diagnostic set NA, main analyses continue.')
}
# This diagnostic is NEVER used to recalculate I/R scores, labels, or genes.
write_tab(gene_long,'08_Unit_Genes_With_Housekeeping_Diagnostic_v1.0.61.csv')

# Four planned contrasts. Cross-cohort contrasts are strictly descriptive,
# never evidence of biological transition or causation.
comps <- list(
  STD_to_CDAHFD=list(left='STD',right='CDAHFD',evidence='Within_disease_experiment'),
  Sham_to_Tx=list(left=c('Sham1','Sham20'),right=c('Tx17','Tx5'),evidence='Within_transplant_experiment'),
  STD_vs_Sham=list(left='STD',right=c('Sham1','Sham20'),evidence='Cross_experiment_DESCRIPTIVE_ONLY'),
  CDAHFD_vs_Tx=list(left='CDAHFD',right=c('Tx17','Tx5'),evidence='Cross_experiment_DESCRIPTIVE_ONLY'))

groups_for <- function(g) {
 if(g %in% PROGRAMS$Inflammatory) return('Inflammatory_score_gene')
 if(g %in% PROGRAMS$Resolution) return('Resolution_score_gene')
 if(g %in% HOUSEKEEPING) return('Housekeeping_control')
 if(g %in% NON_SCORE_INFLAM) return('Independent_inflammation')
 if(g %in% NON_SCORE_REPAIR) return('Independent_resolution_or_stress')
 if(g %in% STRESS) return('Stress_or_apoptosis_related')
 return('Independent_lipid_or_ligand')
}

all_clust <- sort(unique(unit$Cluster))
contrast_rows<-vector('list',length(comps)*length(all_clust)*length(all_present))
ci<-0L
for(nm in names(comps)) {
 cn<-comps[[nm]]
 for(cl in all_clust) {
  for(g in all_present) {
   d<-gene_long[gene_long$Cluster==cl & gene_long$Gene==g & gene_long$Eligible_n20 &
      gene_long$Six!='Lipid-associated/TREM2-Mphi',]
   a<-d[d$Sample %in% cn$left,]
   b<-d[d$Sample %in% cn$right,]
   ci<-ci+1L
   contrast_rows[[ci]]<-data.frame(Comparison=nm,Evidence_scope=cn$evidence,
     Cluster=cl,Gene=g,Gene_group=groups_for(g),
     n_left=nrow(a),n_right=nrow(b),
     FullReplicates=(nrow(a)==length(cn$left) && nrow(b)==length(cn$right)),
     Left_n_cells=sum(a$n_cells),Right_n_cells=sum(b$n_cells),
     Left_LogCPM=mean_na(a$Log1p_CPM),Right_LogCPM=mean_na(b$Log1p_CPM),
     Delta_LogCPM=mean_na(b$Log1p_CPM)-mean_na(a$Log1p_CPM),
     Left_Positive=mean_na(a$RNApositive_pct_within_unit),
     Right_Positive=mean_na(b$RNApositive_pct_within_unit),
     Delta_Positive=mean_na(b$RNApositive_pct_within_unit)-mean_na(a$RNApositive_pct_within_unit),
     Delta_HousekeepingAnchored=mean_na(b$Housekeeping_Anchored_LogCPM)-mean_na(a$Housekeeping_Anchored_LogCPM),
     Left_mean_cell_logCP10k=mean_na(a$Mean_cell_log1p_CP10k),
     Right_mean_cell_logCP10k=mean_na(b$Mean_cell_log1p_CP10k))
  }
 }
}
contrasts <- do.call(rbind,contrast_rows)
assert(nrow(contrasts)==length(comps)*length(all_clust)*length(all_present),'contrast rows intact')
write_tab(contrasts,'09_FrozenCluster_Gene_Contrasts_4Comparisons_v1.0.61.csv')

# Strict v1.0.60 source-gene reproducibility gate on the two within-experiment
# contrasts. This protects all downstream gene-attribution diagnostics.
ref_gene_path<-file.path(package_path,'REF_v1.0.60_08_14Gene_Contrasts.csv')
assert(file.exists(ref_gene_path),'bundled v1.0.60 14-gene contrast reference')
ref_gene<-read.csv(ref_gene_path,check.names=FALSE)
within_new<-contrasts[contrasts$Comparison %in% c('STD_to_CDAHFD','Sham_to_Tx') &
 contrasts$Gene %in% score_genes,]
ref_comp<-ifelse(within_new$Comparison=='STD_to_CDAHFD','STD_vs_CDAHFD','Sham_vs_Tx')
keys_new<-paste(ref_comp,within_new$Cluster,within_new$Gene,sep='|')
keys_ref<-paste(ref_gene$Comparison,ref_gene$Cluster,ref_gene$Gene,sep='|')
mi<-match(keys_new,keys_ref)
assert(!anyNA(mi) && length(mi)==nrow(ref_gene),'v1.0.60 gene contrasts key identity')
check_n<-within_new$FullReplicates & ref_gene$FullReplicates[mi]
assert(all(within_new$FullReplicates==ref_gene$FullReplicates[mi]),
       'v1.0.60 gene contrast replicate eligibility')
if(any(check_n)) {
  max_genediff<-max(abs(within_new$Delta_LogCPM[check_n]-ref_gene$Delta_LogCPM[mi[check_n]]))
  assert(is.finite(max_genediff) && max_genediff<1e-8,
        paste('v1.0.60 gene contrast replication:',max_genediff))
}
logmsg('EXACT v1.0.60 within-cohort original 14-gene contrasts PASS.')


# Gene-wise contribution: exact contribution of each score gene to changes in
# original I/R z values, using ORIGINAL frozen gene/program anchors.
# Contribution for g = (delta of gene log1p(CPM)/SD_g) / n_active / SD_program.
contrib <- contrasts[contrasts$Gene %in% score_genes,]
contrib$Program <- ifelse(contrib$Gene %in% PROGRAMS$Inflammatory,'Inflammatory','Resolution')
contrib$SD_gene <- gene_anchor$SD[match(contrib$Gene,gene_anchor$Gene)]
contrib$N_genes_program <- vapply(contrib$Program,function(pr) sum(PROGRAMS[[pr]]%in%active),integer(1))
contrib$SD_program <- program_anchor$SD[match(contrib$Program,program_anchor$Program)]
contrib$Z_Contribution <- (contrib$Delta_LogCPM/contrib$SD_gene)/contrib$N_genes_program/contrib$SD_program
contrib$Absolute_Z_Contribution <- abs(contrib$Z_Contribution)
# No second re-normalization or threshold reclassification.
write_tab(contrib,'10_Gene_Wise_Contributions_To_Score_Difference_v1.0.61.csv')

# Numerically compare reconstructed contributions against score deltas for
# complete eligible contrasts, including two-donor Sham/Tx contrasts.
score_validation<-list();vi<-0L
for(nm in names(comps)) for(cl in all_clust) {
 d<-contrib[contrib$Comparison==nm & contrib$Cluster==cl & contrib$FullReplicates,]
 if(!nrow(d)) next
 cn<-comps[[nm]]
 a<-unit[unit$Cluster==cl & unit$Sample%in%cn$left & unit$Eligible_n20 & !unit$IsLAM,]
 b<-unit[unit$Cluster==cl & unit$Sample%in%cn$right & unit$Eligible_n20 & !unit$IsLAM,]
 if(nrow(a)!=length(cn$left) || nrow(b)!=length(cn$right)) next
 vi<-vi+1L
 score_validation[[vi]]<-data.frame(Comparison=nm,Cluster=cl,
  Observed_delta_I=mean(b$I_z)-mean(a$I_z),
  Reconstructed_delta_I=sum(d$Z_Contribution[d$Program=='Inflammatory']),
  Observed_delta_R=mean(b$R_z)-mean(a$R_z),
  Reconstructed_delta_R=sum(d$Z_Contribution[d$Program=='Resolution']))
}
scorecheck<-do.call(rbind,score_validation)
scorecheck$AbsError_I<-abs(scorecheck$Observed_delta_I-scorecheck$Reconstructed_delta_I)
scorecheck$AbsError_R<-abs(scorecheck$Observed_delta_R-scorecheck$Reconstructed_delta_R)
max_score_delta_error <- max(scorecheck$AbsError_I,scorecheck$AbsError_R,na.rm=TRUE)
assert(is.finite(max_score_delta_error) && max_score_delta_error<1e-8,
       paste('score difference contributions mismatch:',max_score_delta_error))
write_tab(scorecheck,'11_Gene_Contribution_Exact_QA_v1.0.61.csv')

# Robustness to removing ONE score gene, without changing the original anchors.
# This is a score-sensitivity calculation, not an alternative annotation.
loo_rows<-list();li<-0L
for(nm in names(comps)) for(cl in FOCUS) {
 d<-contrib[contrib$Comparison==nm & contrib$Cluster==cl & contrib$FullReplicates,]
 if(!nrow(d)) next
 for(pr in names(PROGRAMS)) {
  dd<-d[d$Program==pr,]
  if(nrow(dd)<2L || any(!is.finite(dd$Z_Contribution))) next
  full_delta<-sum(dd$Z_Contribution)
  nprog<-nrow(dd)
  for(i in seq_len(nprog)) {
   # Re-average the remaining per-gene z differences; keep original program SD.
   excluded<-dd[i,]
   leave_out_delta<-(sum(dd$Z_Contribution)-excluded$Z_Contribution)*nprog/(nprog-1)
   li<-li+1L
   loo_rows[[li]]<-data.frame(Comparison=nm,Cluster=cl,Program=pr,
    Excluded_gene=excluded$Gene,Full_delta=full_delta,
    LeaveOneOut_delta=leave_out_delta,
    Delta_due_to_exclusion=leave_out_delta-full_delta,
    FullReplicates=TRUE)
  }
 }
}
loo<-if(length(loo_rows)) do.call(rbind,loo_rows) else data.frame()
write_tab(loo,'12_LeaveOneGeneOut_Score_Sensitivity_v1.0.61.csv')

# Within-experiment gene direction across the five focus clusters; one can
# report these as descriptive gene/cluster comparisons, NOT independent tests.
focus <- contrasts[contrasts$Cluster %in% FOCUS & contrasts$FullReplicates,]
count_dirs<-do.call(rbind,lapply(c('STD_to_CDAHFD','Sham_to_Tx','STD_vs_Sham','CDAHFD_vs_Tx'),function(nm){
 do.call(rbind,lapply(c('Inflammatory_score_gene','Resolution_score_gene',
   'Housekeeping_control','Independent_inflammation','Independent_resolution_or_stress'),function(gp){
   dd<-focus[focus$Comparison==nm & focus$Gene_group==gp & is.finite(focus$Delta_LogCPM),]
   data.frame(Comparison=nm,Gene_group=gp,Eligible_Cluster_Gene_Comparisons=nrow(dd),
     Increased=sum(dd$Delta_LogCPM>0),Decreased=sum(dd$Delta_LogCPM<0),
     Median_Delta_LogCPM=median_na(dd$Delta_LogCPM),
     Median_Delta_HousekeepingAnchored=median_na(dd$Delta_HousekeepingAnchored))
 }))
}))
write_tab(count_dirs,'13_Focus5_Gene_Direction_Summary_v1.0.61.csv')

# Sample-specific fixed-cluster scores: help identify between-experiment offsets,
# without treating clusters as biological replicates or declaring batch corrected.
focusunit <- merge(unit[unit$Cluster%in%FOCUS,c('UnitID','Sample','Group','Cluster','Six','Four',
         'n_cells','Eligible_n20','Median_UMI','I_z','R_z')],
    qc_unit[,c('UnitID','Median_nFeature','Median_mt_pct')],by='UnitID',sort=FALSE)
write_tab(focusunit,'14_Focus5_Unit_Score_QC_v1.0.61.csv')

# QA summary is computational only: no biological adoption conclusion.
checks <- data.frame(Check=c('17,856 frozen cells','six original sample counts',
 '25 original cluster IDs','six-to-four fixed membership','14-score gene coverage',
 'v1.0.60 original scores reproduced','v1.0.60 14-gene contrasts reproduced','positive/gene metrics valid',
 'gene contribution reconstruction','optional housekeeping-anchored diagnostic',
 'only diagnostic contrasts, no new labels','RDS read-only'),
 Status=c(rep('PASS',9),if(house_available) 'PASS' else 'NOT_AVAILABLE',rep('PASS',2)),Detail=c('17856',paste(EXPECTED_N,collapse='/'),
 '25','fixed original 4 and 6 states',
 '8 I / 6 R',sprintf('I max abs error %.4g; R %.4g',max_di,max_dr),
 'within-cohort original delta logCPM exact match',
 'full RNA and per-cell detection, separate denominators',
 sprintf('max score delta reconstruction error %.4g',max_score_delta_error),
 if(house_available) paste(house_present,collapse=';') else
   paste('Skipped optional anchor: only',length(house_present),'of',length(HOUSEKEEPING),'genes measured'),
 'Cross-cohort contrasts flagged as descriptive; no p-values',
 'readRDS only (optional JoinLayers modifies RAM object only)'))
write_tab(checks,'15_QA_Gates_v1.0.61.csv')

# Simple static diagnostics; PNGs are intended for exploratory inspection.
plotdiag<-focus[focus$Comparison%in%c('STD_to_CDAHFD','Sham_to_Tx') &
 focus$Gene_group %in%c('Inflammatory_score_gene','Resolution_score_gene') &
 is.finite(focus$Delta_LogCPM),]
plotdiag$Gene <- factor(plotdiag$Gene,levels=rev(score_genes))
plotdiag$Cluster <- factor(plotdiag$Cluster,levels=FOCUS)
p1<-ggplot(plotdiag,aes(x=Cluster,y=Gene,fill=Delta_LogCPM))+
  geom_tile(color='white',linewidth=.2)+facet_wrap(~Comparison,nrow=1)+
  scale_fill_gradient2(low='#0432FF',mid='white',high='#FF0100',midpoint=0)+
  theme_bw(base_size=10)+labs(title='Original CPM gene effects within fixed clusters',
    subtitle='STD -> CDAHFD and Sham -> Tx remain separate experiments',
    fill='Delta log1p(CPM)')
ggsave(file.path(FIG,'01_WithinExperiment_14Gene_Effects_v1.0.61.png'),p1,width=12,height=7,dpi=200)

plotcross<-focus[focus$Comparison%in%c('STD_vs_Sham','CDAHFD_vs_Tx') &
 focus$Gene_group %in%c('Inflammatory_score_gene','Resolution_score_gene','Housekeeping_control') &
 is.finite(focus$Delta_LogCPM),]
plotcross$Gene <- factor(plotcross$Gene,levels=rev(c(score_genes,house_present)))
plotcross$Cluster <- factor(plotcross$Cluster,levels=FOCUS)
p2<-ggplot(plotcross,aes(x=Cluster,y=Gene,fill=Delta_LogCPM))+
  geom_tile(color='white',linewidth=.2)+facet_wrap(~Comparison,nrow=1)+
  scale_fill_gradient2(low='#0432FF',mid='white',high='#FF0100',midpoint=0)+
  theme_bw(base_size=10)+labs(title='CROSS-EXPERIMENT DIAGNOSTIC ONLY — batch confounded',
    subtitle='STD vs Sham and CDAHFD vs Tx: RNA shifts are NOT independent biological contrasts',
    fill='Delta log1p(CPM)')
ggsave(file.path(FIG,'02_CrossExperiment_GeneControls_DESCRIPTIVE_v1.0.61.png'),p2,width=12,height=7.5,dpi=200)

plotqc <- qc_unit[qc_unit$Cluster%in%FOCUS & qc_unit$Eligible_n20,]
p3 <- ggplot(plotqc,aes(x=Sample,y=Median_UMI,color=factor(Cluster)))+
 geom_point(position=position_dodge(width=.45),size=2.4)+
 scale_y_log10()+theme_bw(base_size=11)+
 labs(title='RNA depth for matched frozen clusters (QC, not batch correction)',
      subtitle='C0 / C1 / C3 / C5 / C21 across six samples',color='Cluster',
      x=NULL,y='Median RNA UMI per sample×cluster (log scale)')
ggsave(file.path(FIG,'03_Focus_UMI_QC_v1.0.61.png'),p3,width=10,height=5.5,dpi=200)

writeLines(capture.output(sessionInfo()),file.path(PROV,'sessionInfo_v1.0.61.txt'))
writeLines(c('COMPUTATIONAL QA PASS; CROSS-EXPERIMENT COMPARABILITY STILL UNESTABLISHED',
  'Original 14 gene anchors reproduced exactly against v1.0.60',
  paste('Max score delta attribution error:',max_score_delta_error),
  'STD vs CDAHFD: n=1 vs 1; Sham vs Tx: biological n=2 vs 2',
  'Cross-experiment contrasts are DESCRIPTIVE ONLY and cannot separate cohort/batch from biology',
  'Cluster×gene comparisons are not independent biological replicates',
  paste('Housekeeping-anchored diagnostic:',if(house_available) 'AVAILABLE (exploratory only)' else
        'NOT_AVAILABLE (fewer than 2 measured; not imputed)'),
  'No new five-state class labels; no threshold retuning; RDS read-only',
  paste('Original RDS:',RDS_PATH),paste('Output:',OUT)),
 file.path(PROV,'STATUS_v1.0.61.txt'))
logmsg('STATUS: core computational QA PASS; optional housekeeping-anchored diagnostic ',
       if(house_available) 'AVAILABLE' else 'NOT_AVAILABLE',
       '; not a validation of 5-class transfer.')
logmsg('OUTPUT: ',OUT)
logmsg('UPLOAD: tables/05_Sample_RNA_Quality_v1.0.61.csv')
logmsg('UPLOAD: tables/06_Batch_Metadata_Manifest_v1.0.61.csv')
logmsg('UPLOAD: tables/09_FrozenCluster_Gene_Contrasts_4Comparisons_v1.0.61.csv')
logmsg('UPLOAD: tables/10_Gene_Wise_Contributions_To_Score_Difference_v1.0.61.csv')
logmsg('UPLOAD: tables/12_LeaveOneGeneOut_Score_Sensitivity_v1.0.61.csv')
logmsg('UPLOAD: tables/13_Focus5_Gene_Direction_Summary_v1.0.61.csv')
logmsg('UPLOAD: tables/15_QA_Gates_v1.0.61.csv')
