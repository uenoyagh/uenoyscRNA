#!/usr/bin/env Rscript
# Mouse MASH v1.0.62 — assay breadth, detectability, and between-experiment comparability audit
# DOES NOT REANNOTATE CELLS, CHANGE CLUSTERS, OR ALTER I/R SCORE ANCHORS.
# Descriptive only: biological effects and chemistry/library effects are confounded between experiments.
options(stringsAsFactors=FALSE, width=220)
suppressPackageStartupMessages({library(SeuratObject);library(Matrix)})
VERSION <- 'v1.0.62'
ROOT <- '/Volumes/SSD990_uenoy/scRNA_MASLD_MASH_pseudobulk'
RDS0 <- file.path(ROOT,'Mouse_MASH_Mphi_RDS','Mouse_Mphi_PrimaryClean_v5.0','objects','Mouse_MASH_Mphi_PrimaryClean_v5.0.rds')
OUT0 <- file.path(ROOT,'Mouse_MASH_Mphi_RDS','Mouse_MASH_Axis1_BatchDetectability_Audit_v1.0.62')
RDS <- Sys.getenv('MOUSE_MASH_RDS', unset=RDS0)
OUT <- Sys.getenv('MOUSE_MASH_V162_OUT', unset=OUT0)
full_cmd <- commandArgs(trailingOnly=FALSE)
farg <- grep('^--file=',full_cmd,value=TRUE)
PKG <- if(length(farg)) dirname(normalizePath(sub('^--file=','',farg[1]),mustWork=TRUE)) else getwd()
TAB <- file.path(OUT,'tables'); FIG <- file.path(OUT,'figures'); PROV <- file.path(OUT,'provenance')
for(p in c(TAB,FIG,PROV)) dir.create(p,recursive=TRUE,showWarnings=FALSE)
save_csv <- function(x,nm) write.csv(x,file.path(TAB,nm),row.names=FALSE,na='')
msg <- function(...) message('[Mouse v1.0.62] ',paste(...,collapse=''))
assert <- function(x,detail) if(!isTRUE(x)) stop('QA FAIL: ',detail,call.=FALSE)
median_ok <- function(x) if(any(is.finite(x))) median(x[is.finite(x)]) else NA_real_
mean_ok <- function(x) if(any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
SAMPLES <- c('STD','CDAHFD','Sham1','Sham20','Tx17','Tx5')
EXPECTED <- c(STD=697L,CDAHFD=1609L,Sham1=3750L,Sham20=3208L,Tx17=3834L,Tx5=4758L)
FOCUS <- c('0','1','3','5','21')
FOUR <- c('Anti-inflammatory-Mphi'='Anti-inflammatory/Resolution',
 'Repair/Resolution-Mphi'='Anti-inflammatory/Resolution',
 'ECM-associated inflammatory-Mphi'='Monocyte-like/Transitional',
 'Inflammatory-Mphi'='Core inflammatory',
 'Lipid-associated/TREM2-Mphi'='LAM/TREM2 + Other',
 'Other'='LAM/TREM2 + Other')
SIX <- names(FOUR)
SCORE <- list(Inflammatory=c('Il1b','Tnf','Ccl2','Ccl3','Ccl4','Cxcl2','Nfkbia','Tnfaip3'),
 Resolution=c('Mertk','Axl','Gas6','Mfge8','Anxa1','Il1rn'))
SCORE_GENES <- unique(unlist(SCORE,use.names=FALSE))
INDEPENDENT <- unique(c('Nlrp3','Il1a','Cxcl10','S100a8','S100a9',
 'Cd163','Mrc1','Folr2','Hmox1','Apoe','C1qa','Spp1','Gpnmb','Trem2','Lpl',
 'Bax','Cdkn1a','Ddit3','Sqstm1','Tgfb1','Thbs1','Pdgfb','Pdgfa','Pdgfc','Cdcp1'))
EXPECTED_HOUSE <- c('Actb','Rpl13a','Gapdh','Eef1a1','Rps18')
ALL_MARKERS <- unique(c(SCORE_GENES,INDEPENDENT,EXPECTED_HOUSE))
EXPECTED_FIELDS <- c('sample','library_id','10x_chemistry','probe_set','cellranger_version',
 'sequencing_run','flowcell_or_lane','library_preparation_batch','reference_genome','notes')
map_sample <- function(x) {
 sx <- toupper(gsub('[[:space:]_-]','',as.character(x)))
 ifelse(grepl('^STD',sx),'STD',ifelse(grepl('^(CDAHFD|CDHFD)',sx),'CDAHFD',
  ifelse(sx%in%c('SHAM1','SHAM20'),paste0('Sham',sub('SHAM','',sx)),
  ifelse(sx%in%c('TX17','TX5'),paste0('Tx',sub('TX','',sx)),NA_character_))))
}
group_of <- function(x) ifelse(x%in%c('STD','CDAHFD'),x,ifelse(grepl('^Sham',x),'Sham','Tx'))
experiment_of <- function(x) ifelse(x%in%c('STD','CDAHFD'),'Disease_STD_CDAHFD','Intervention_Sham_Tx')

assert(file.exists(RDS),paste('Missing RDS',RDS))
msg('RDS READ ONLY: ',RDS)
obj<-readRDS(RDS)
md<-obj[[]]
assert(ncol(obj)==17856L&&nrow(md)==17856L,'source 17,856 cells')
assert(identical(colnames(obj),rownames(md)),'RDS barcode order')
assert(all(c('sample_display_FIXED2','cluster_res2')%in%colnames(md)),'frozen metadata fields')
phen<-intersect(c('macrophage_class_Res2_FINAL_v4145_char','macrophage_class_Res2_FINAL_v4145'),colnames(md))
assert(length(phen)>0L,'frozen 6 state field')
if(length(phen)>1L) assert(identical(as.character(md[[phen[1]]]),as.character(md[[phen[2]]])),'identity fields concordant')
cell <- data.frame(Barcode=colnames(obj),Sample=map_sample(md$sample_display_FIXED2),
 Cluster=as.character(md$cluster_res2),Six=as.character(md[[phen[1]]]))
assert(!anyNA(cell),'sample / cluster / identity complete')
assert(setequal(unique(cell$Sample),SAMPLES),'six fixed sample IDs')
assert(identical(as.integer(table(factor(cell$Sample,levels=SAMPLES))),unname(EXPECTED)),'original sample cell counts')
assert(length(unique(cell$Cluster))==25L,'25 frozen clusters')
assert(setequal(unique(cell$Six),SIX),'six frozen state labels')
cell$Four<-unname(FOUR[cell$Six]);cell$Group<-group_of(cell$Sample)
assert(!anyNA(cell$Four),'fixed six-to-four mapping')
for(s in c('STD','CDAHFD')){
 expect<-if(s=='STD') c(197L,262L,164L,74L) else c(823L,243L,359L,184L)
 got<-as.integer(table(factor(cell$Four[cell$Sample==s],
 levels=c('Core inflammatory','Monocyte-like/Transitional','LAM/TREM2 + Other','Anti-inflammatory/Resolution'))))
 assert(identical(got,expect),paste('original frozen 4 class counts',s))
}
assert('RNA'%in%SeuratObject::Assays(obj),'RNA assay')
lyrs<-SeuratObject::Layers(obj[['RNA']])
if(!('counts'%in%lyrs)){
 assert(length(grep('^counts[.]',lyrs))>=1L,'RNA count layers exist')
 obj<-SeuratObject::JoinLayers(obj,assay='RNA') # in memory, NEVER saved
}
counts<-SeuratObject::GetAssayData(obj,assay='RNA',layer='counts')
assert(identical(colnames(counts),cell$Barcode),'count-cell barcode alignment')
assert(inherits(counts,'sparseMatrix'),'sparse original RNA counts')
lib<-as.numeric(Matrix::colSums(counts))
assert(all(is.finite(lib)&lib>0),'all cells have positive RNA UMI')
feat_n<-as.numeric(Matrix::colSums(counts>0))
mt_rows<-grepl('^mt-',rownames(counts),ignore.case=TRUE)
mt_pct<-if(any(mt_rows)) 100*as.numeric(Matrix::colSums(counts[mt_rows,,drop=FALSE]))/lib else rep(NA_real_,length(lib))
cell$UnitID<-paste(cell$Sample,cell$Cluster,sep='|')
features<-rownames(counts)
assert(!anyDuplicated(toupper(features)),'unique case-insensitive RNA feature names')

# Read only original frozen v1.0.60 scores and verify matching cell membership/depth.
reffile<-file.path(PKG,'REF_v1.0.60_01_UnitScores.csv')
assert(file.exists(reffile),'bundled frozen scores reference')
ref<-read.csv(reffile,check.names=FALSE)
required<-c('Sample','Group','Cluster','UnitID','n_cells','I_z','R_z','Median_UMI','Six','Four')
assert(all(required%in%colnames(ref)),'reference schema')
assert(!anyDuplicated(ref$UnitID),'reference unique sample×cluster')
assert(setequal(unique(ref$Sample),SAMPLES),'reference sample identity')
assert(setequal(unique(cell$UnitID),ref$UnitID),'reference fixed sample×cluster universe')
ui<-match(cell$UnitID,ref$UnitID)
assert(!anyNA(ui),'all cells in reference units')
nunit<-nrow(ref)
assert(identical(as.integer(tabulate(ui,nbins=nunit)),as.integer(ref$n_cells)),'sample×cluster cell counts reproduce')
assert(max(abs(vapply(seq_len(nunit),function(j) median(lib[ui==j]),numeric(1))-ref$Median_UMI))<1e-7,
 'original sample×cluster RNA UMI medians reproduce')
assert(all(ref$Sample==sub('\\|.*','',ref$UnitID)),'reference UnitID agrees with sample')
assert(all(ref$Group==group_of(ref$Sample)),'reference sample groups')
assert(all(ref$Six==as.character(tapply(cell$Six,ui,function(x)unique(x))[seq_len(nunit)])),
 'original six-state cluster identities agree')
assert(all(ref$Four==unname(FOUR[ref$Six])),'reference six-to-four exact')
msg('Frozen v1.0.60 sample×cluster reference membership and RNA depth: PASS')

# Metadata/experimental design: absent metadata must not be guessed.
meta_cols<-grep('batch|chemistry|platform|library|run|lane|date|probe|reference',
 colnames(md),ignore.case=TRUE,value=TRUE)
metadata <- if(length(meta_cols)) do.call(rbind,lapply(meta_cols,function(v){
 z<-as.character(md[[v]])
 do.call(rbind,lapply(SAMPLES,function(s){u<-unique(z[cell$Sample==s]);u<-u[!is.na(u)&nzchar(u)]
 data.frame(Metadata_field=v,Sample=s,Unique_values=length(u),
  Observed=if(length(u)>6L) paste0('[',length(u),' distinct values]') else paste(u,collapse='; '))}))
})) else data.frame(Metadata_field=character(),Sample=character(),Unique_values=integer(),Observed=character())
save_csv(metadata,'01_RDS_Batch_Metadata_Observed_v1.0.62.csv')
external<-file.path(PKG,'OPTIONAL_External_Batch_Metadata.csv')
user_external<-Sys.getenv('MOUSE_MASH_BATCH_METADATA',unset='')
if(nzchar(user_external)) external<-user_external
if(file.exists(external)){
 xm<-read.csv(external,check.names=FALSE,na.strings=c('','NA'))
 assert(all(EXPECTED_FIELDS%in%colnames(xm)),'optional batch metadata required columns')
 assert(nrow(xm)==6L && setequal(as.character(xm$sample),SAMPLES),'optional sample-level batch manifest 6 unique rows')
 assert(!anyDuplicated(xm$sample),'optional batch metadata sample uniqueness')
 xm<-xm[match(SAMPLES,xm$sample),,drop=FALSE]
} else {
 xm<-data.frame(sample=SAMPLES,library_id=NA_character_,`10x_chemistry`=NA_character_,
 probe_set=NA_character_,cellranger_version=NA_character_,sequencing_run=NA_character_,
 flowcell_or_lane=NA_character_,library_preparation_batch=NA_character_,reference_genome=NA_character_,notes=NA_character_,check.names=FALSE)
}
save_csv(xm,'02_External_Batch_Metadata_Status_v1.0.62.csv')
meta_present<-sapply(setdiff(EXPECTED_FIELDS,c('sample','notes')),function(x){
 vals<-as.character(xm[[x]]);all(!is.na(vals) & nzchar(vals))
})
metadata_complete<-all(meta_present)

# Source assay breadth and empirical control discovery: must NOT be considered invariant controls.
si<-match(cell$Sample,SAMPLES)
Smat<-Matrix::sparseMatrix(i=seq_len(ncol(counts)),j=si,x=1,
 dims=c(ncol(counts),length(SAMPLES)),dimnames=list(NULL,SAMPLES))
gene_umi_sample<-counts %*% Smat
positive_sample<- (counts>0) %*% Smat
samplen<-as.integer(table(factor(cell$Sample,levels=SAMPLES)))
RNA_detect<-as.matrix(positive_sample)
RNA_pct<-100*sweep(RNA_detect,2,samplen,'/')
colnames(RNA_pct)<-SAMPLES
minimum_pct<-apply(RNA_pct,1,min)
mean_pct<-rowMeans(RNA_pct)
neg<-unique(toupper(c(SCORE_GENES,INDEPENDENT,'Xist','Malat1','Neat1','Hbb-bs','Hbb-bt','Hba-a1','Hba-a2')))
exclude <- toupper(features)%in%neg | grepl('^(MT-|RPL|RPS|HBA|HBB|Gm[0-9])',features,ignore.case=TRUE)
name_ok<-grepl('^[A-Za-z][A-Za-z0-9.-]+$',features)
non_score<-which(!exclude&name_ok)
ord<-non_score[order(-minimum_pct[non_score],-mean_pct[non_score],features[non_score])]
# Most broadly detectable transcripts only; not selected for group-invariance or residual variation.
control_candidates<-head(ord,30L)
if(length(control_candidates)<3L) msg('WARNING: <3 empirical non-score controls measurable; audit may be inconclusive.')
control_genes<-features[control_candidates]
manifest<-data.frame(Gene=features,Detected_cells_as_RNA_positive=rowSums(RNA_detect),
 Mean_detection_pct_across_samples=mean_pct,Min_detection_pct_across_samples=minimum_pct,
 Score_gene=features%in%SCORE_GENES,Independent_gene=features%in%INDEPENDENT,
 Broad_NonScore_ControlCandidate=seq_along(features)%in%control_candidates)
save_csv(manifest,'03_AllFeatures_Detectability_Manifest_v1.0.62.csv')
ctrlinfo<-data.frame(Gene=control_genes,Min_detection_pct=minimum_pct[control_candidates],
 Mean_detection_pct=mean_pct[control_candidates],
 Selection_note='Top non-score non-mt/non-ribo genes by minimum detection across all six samples; NOT assumed invariant')
save_csv(ctrlinfo,'04_Broad_NonScore_Control_Candidates_v1.0.62.csv')
covered <- ALL_MARKERS[toupper(ALL_MARKERS)%in%toupper(features)]
missing <- setdiff(ALL_MARKERS,covered)
featname <- function(g){ ii<-match(toupper(g),toupper(features)); ifelse(is.na(ii),NA_character_,features[ii]) }
assay_manifest<-data.frame(Gene=ALL_MARKERS,Feature=featname(ALL_MARKERS),
 Role=ifelse(ALL_MARKERS%in%SCORE_GENES,'Frozen_I_R_score',
    ifelse(ALL_MARKERS%in%INDEPENDENT,'Independent_marker','Conventional_housekeeping_candidate')),
 Measured_in_assay=!is.na(featname(ALL_MARKERS)))
save_csv(assay_manifest,'05_Requested_Gene_Assay_Coverage_v1.0.62.csv')
assert(all(SCORE_GENES%in%covered),'14 exact score genes measured in assay')
G<-unique(c(covered,control_genes))
featG<-featname(G)
assert(all(!is.na(featG)),'all selected gene features map to RNA assay')
# For lower memory pressure, only selected genes are materialized as a dense submatrix.
selected_mat<-as.matrix(counts[featG,,drop=FALSE]);rownames(selected_mat)<-G
Gtype<-setNames(ifelse(G%in%SCORE_GENES,ifelse(G%in%SCORE$Inflammatory,'Inflammatory','Resolution'),
 ifelse(G%in%INDEPENDENT,'Independent',ifelse(G%in%EXPECTED_HOUSE,'Conventional_housekeeping','Broad_non_score_control'))),G)

# Per sample cellular QC and robust low-depth filtering diagnostics.
sample_qc<-do.call(rbind,lapply(SAMPLES,function(s){j<-which(cell$Sample==s)
 data.frame(Sample=s,Experiment=experiment_of(s),Group=group_of(s),n_cells=length(j),
 Median_RNA_UMI=median(lib[j]),Median_nFeature=median(feat_n[j]),Median_mt_pct=median_ok(mt_pct[j]),
 Frac_UMI_1000=mean(lib[j]>=1000),Frac_UMI_1500=mean(lib[j]>=1500))}))
save_csv(sample_qc,'06_Sample_RNA_QC_v1.0.62.csv')
# Independent per-sample depth and nFeature replication against verified v1.0.61.
oldq<-file.path(PKG,'REF_v1.0.61_05_Sample_RNA_Quality.csv')
assert(file.exists(oldq),'v1.0.61 original sample QC reference')
refq<-read.csv(oldq,check.names=FALSE)
kq<-match(sample_qc$Sample,refq$Sample)
assert(!anyNA(kq),'v1.0.61 reference sample keys')
for(pair in list(c('n_cells','n_cells'),c('Median_RNA_UMI','Median_UMI'),
                 c('Median_nFeature','Median_nFeature'),c('Median_mt_pct','Median_mt_pct'))){
 d<-abs(sample_qc[[pair[1]]]-refq[[pair[2]]][kq]);d<-d[is.finite(d)]
 assert(length(d)==length(SAMPLES) && max(d)<1e-6,
   paste('v1.0.61 per-sample QC source QA',pair[1]))
}
msg('v1.0.61 independently reported RNA depth/feature/mt QC: PASS')

# Expected RNA detection at identical UMI depth uses the exact multivariate
# hypergeometric probability: 1 - choose(N-k, depth)/choose(N, depth).
# This is conditional on cells already meeting the threshold. It does NOT recover excluded cells.
expected_detection <- function(k,N,T){
 assert(length(k)==length(N),'gene count and RNA lib lengths')
 assert(all(N>=T),'expected-detection requires preselected cells')
 p<-numeric(length(k)); nz<-k>0
 if(any(nz)){
   kk<-k[nz];NN<-N[nz]
   certain<-NN-kk<T
   vals<-numeric(length(kk))
   vals[certain]<-1
   if(any(!certain)){
     lp<-lchoose(NN[!certain]-kk[!certain],T)-lchoose(NN[!certain],T)
     vals[!certain]<-pmax(0,pmin(1,-expm1(lp)))
   }
   p[nz]<-vals
 }
 p
}

# Per-sample gene original CPM / fraction-positive / UMI-eligible and exact
# expected detection on selected cells at 1000 and 1500 RNA UMI.
gene_sample_rows<-vector('list',length(SAMPLES)); names(gene_sample_rows)<-SAMPLES
for(s in SAMPLES){
 j<-which(cell$Sample==s);N<-lib[j]; nc<-length(j)
 aa<-selected_mat[,j,drop=FALSE]
 sums<-rowSums(aa);total<-sum(N)
 original<-100*rowMeans(aa>0)
 out<-data.frame(Sample=s,Group=group_of(s),Experiment=experiment_of(s),Gene=G,
  Gene_category=unname(Gtype[G]),n_cells_full=nc,
  Log1p_CPM_full=log1p(1e6*sums/total),RNApositive_pct_full=original,
  UMI_full=sums)
 for(T in c(1000L,1500L)){
  good<-which(N>=T);nkeep<-length(good)
  pe<-rep(NA_real_,length(G));po<-rep(NA_real_,length(G))
  if(nkeep){
   ag<-aa[,good,drop=FALSE];NN<-N[good]
   po<-100*rowMeans(ag>0)
   pe<-vapply(seq_len(nrow(ag)),function(g)100*mean(expected_detection(ag[g,],NN,T)),numeric(1))
  }
  out[[paste0('n_cells_ge',T)]]<-nkeep
  out[[paste0('retention_frac_',T)]]<-nkeep/nc
  out[[paste0('RNApositive_pct_selection_only_',T)]]<-po
  out[[paste0('RNApositive_pct_depth_expected_',T)]]<-pe
 }
 gene_sample_rows[[s]]<-out
 msg('sample gene detection completed: ',s)
}
gene_sample<-do.call(rbind,gene_sample_rows)
save_csv(gene_sample,'07_Sample_Gene_Detection_DepthMatched_v1.0.62.csv')

# 5 frozen clusters in all samples, use pseudobulk from actual raw count sums.
focus_rows<-list();krow<-0L
for(s in SAMPLES){for(cl in FOCUS){
 j<-which(cell$Sample==s&cell$Cluster==cl)
 if(!length(j)) next
 nc<-length(j);N<-lib[j]; aa<-selected_mat[,j,drop=FALSE]
 sums<-rowSums(aa)
 t1500<-which(N>=1500)
 expect1500<-rep(NA_real_,length(G));selected1500<-rep(NA_real_,length(G))
 if(length(t1500)){
   ag<-aa[,t1500,drop=FALSE]; NN<-N[t1500]
   selected1500<-100*rowMeans(ag>0)
   expect1500<-vapply(seq_len(nrow(ag)),function(g)100*mean(expected_detection(ag[g,],NN,1500L)),numeric(1))
 }
 krow<-krow+1L
 focus_rows[[krow]]<-data.frame(Sample=s,Experiment=experiment_of(s),Group=group_of(s),
  Cluster=cl,UnitID=paste(s,cl,sep='|'),Gene=G,Gene_category=unname(Gtype[G]),
  n_cells=nc,Eligible_n20=nc>=20L,Median_UMI=median(N),
  n_cells_ge1500=length(t1500),Retention_frac_1500=length(t1500)/nc,
  Log1p_CPM_full=log1p(1e6*sums/sum(N)),
  RNApositive_pct_full=100*rowMeans(aa>0),
  RNApositive_pct_selection_only_1500=selected1500,
  RNApositive_pct_depth_expected_1500=expect1500)
}}
focus_data<-do.call(rbind,focus_rows)
assert(nrow(focus_data)>0,'focus cluster data present')
focus_data$Original_I_z<-ref$I_z[match(focus_data$UnitID,ref$UnitID)]
focus_data$Original_R_z<-ref$R_z[match(focus_data$UnitID,ref$UnitID)]
save_csv(focus_data,'08_Focus5_Unit_Gene_Detection_DepthMatched_v1.0.62.csv')

# Donor-equal (not cell-pooled) group means within the SAME frozen cluster;
# comparisons between the two experiment families remain descriptive-only.
comps<-list(STD_to_CDAHFD=list(left='STD',right='CDAHFD',scope='Within_disease_n1_each'),
 Sham_to_Tx=list(left=c('Sham1','Sham20'),right=c('Tx17','Tx5'),scope='Within_intervention_n2_each'),
 STD_vs_Sham=list(left='STD',right=c('Sham1','Sham20'),scope='CROSS_EXPERIMENT_CONFOUNDED'),
 CDAHFD_vs_Tx=list(left='CDAHFD',right=c('Tx17','Tx5'),scope='CROSS_EXPERIMENT_CONFOUNDED'))
contrast_data<-list(); ci<-0L
for(nm in names(comps)){
 cc<-comps[[nm]]
 for(cl in FOCUS){for(g in G){
   L<-focus_data[focus_data$Cluster==cl&focus_data$Gene==g&focus_data$Sample%in%cc$left & focus_data$Eligible_n20,]
   R<-focus_data[focus_data$Cluster==cl&focus_data$Gene==g&focus_data$Sample%in%cc$right & focus_data$Eligible_n20,]
   if(!nrow(L)||!nrow(R)) next
   ci<-ci+1L
   contrast_data[[ci]]<-data.frame(Comparison=nm,Evidence_scope=cc$scope,Cluster=cl,
    Gene=g,Gene_category=unname(Gtype[g]),
    n_left=length(unique(L$Sample)),n_right=length(unique(R$Sample)),
    Full_replicates=nrow(L)==length(cc$left)&&nrow(R)==length(cc$right),
    Left_LogCPM=mean_ok(L$Log1p_CPM_full),Right_LogCPM=mean_ok(R$Log1p_CPM_full),
    Delta_Log1p_CPM=mean_ok(R$Log1p_CPM_full)-mean_ok(L$Log1p_CPM_full),
    Left_Positive_pct=mean_ok(L$RNApositive_pct_full),Right_Positive_pct=mean_ok(R$RNApositive_pct_full),
    Delta_Positive_pct=mean_ok(R$RNApositive_pct_full)-mean_ok(L$RNApositive_pct_full),
    Left_Retention1500=mean_ok(L$Retention_frac_1500),Right_Retention1500=mean_ok(R$Retention_frac_1500),
    Left_Positive1500=mean_ok(L$RNApositive_pct_depth_expected_1500),
    Right_Positive1500=mean_ok(R$RNApositive_pct_depth_expected_1500),
    Delta_Positive1500=mean_ok(R$RNApositive_pct_depth_expected_1500)-mean_ok(L$RNApositive_pct_depth_expected_1500))
 }}}
contrasts<-if(length(contrast_data))do.call(rbind,contrast_data) else data.frame()
assert(nrow(contrasts)>0,'gene depth comparison table')
save_csv(contrasts,'09_Focus5_Gene_Contrasts_DepthMatched_v1.0.62.csv')

# Background distribution: independent of biological claim and no "batch correction".
summaries<-list();si2<-0L
for(nm in names(comps)){
 d<-contrasts[contrasts$Comparison==nm & contrasts$Full_replicates,]
 for(role in c('Inflammatory','Resolution','Independent','Conventional_housekeeping','Broad_non_score_control')){
  dd<-d[d$Gene_category==role,]
  si2<-si2+1L
  summaries[[si2]]<-data.frame(Comparison=nm,Evidence_scope=comps[[nm]]$scope,
   Gene_category=role,n_gene_cluster_pairs=nrow(dd),n_distinct_genes=length(unique(dd$Gene)),
   Median_Delta_LogCPM=median_ok(dd$Delta_Log1p_CPM),
   Frac_Positive_Delta_LogCPM=if(nrow(dd))mean(dd$Delta_Log1p_CPM>0) else NA_real_,
   Median_Delta_Positive_pct=median_ok(dd$Delta_Positive_pct),
   Median_Delta_Positive1500=median_ok(dd$Delta_Positive1500),
   Caveat='Descriptive pairs of gene x frozen cluster, NOT independent biological replicates')
 }}
save_csv(do.call(rbind,summaries),'10_Comparison_GeneCategory_Distribution_v1.0.62.csv')

# Flag likely panel/sensitivity discrepancies: complete zero RNA detection in one
# experiment family with positive RNA detection in the other. This is a WARNING,
# NOT proof of missing probe coverage, which cannot be inferred from RNA counts.
panel_flags<-do.call(rbind,lapply(G,function(g){
 z<-gene_sample[gene_sample$Gene==g,]
 a<-z$RNApositive_pct_full[z$Experiment=='Disease_STD_CDAHFD']
 b<-z$RNApositive_pct_full[z$Experiment=='Intervention_Sham_Tx']
 data.frame(Gene=g,Gene_category=unname(Gtype[g]),
  Disease_min_positive_pct=min(a),Disease_max_positive_pct=max(a),
  Intervention_min_positive_pct=min(b),Intervention_max_positive_pct=max(b),
  One_family_entirely_RNA_zero=(all(a==0)&&any(b>0))||(all(b==0)&&any(a>0)),
  Interpretation='Zero RNA != verified unassayed probe; compare original probe-panel manifests')
}))
save_csv(panel_flags,'13_Experiment_Family_ZeroDetection_Flags_v1.0.62.csv')

# Frozen score directional audit: no recalculation, no threshold or class changes.
score_rows<-list();zi<-0L
for(nm in names(comps)){
 cc<-comps[[nm]]
 for(cl in FOCUS){
  L<-ref[ref$Sample%in%cc$left & ref$Cluster==cl & ref$n_cells>=20 & !ref$IsLAM,]
  R<-ref[ref$Sample%in%cc$right & ref$Cluster==cl & ref$n_cells>=20 & !ref$IsLAM,]
  if(!nrow(L)||!nrow(R))next
  zi<-zi+1L
  score_rows[[zi]]<-data.frame(Comparison=nm,Evidence_scope=cc$scope,Cluster=cl,
   n_left=nrow(L),n_right=nrow(R),Full_replicates=nrow(L)==length(cc$left)&&nrow(R)==length(cc$right),
   Original_Iz_left=mean_ok(L$I_z),Original_Iz_right=mean_ok(R$I_z),
   Delta_Original_Iz=mean_ok(R$I_z)-mean_ok(L$I_z),
   Original_Rz_left=mean_ok(L$R_z),Original_Rz_right=mean_ok(R$R_z),
   Delta_Original_Rz=mean_ok(R$R_z)-mean_ok(L$R_z))
 }}
scores<-if(length(score_rows))do.call(rbind,score_rows) else data.frame()
save_csv(scores,'11_Original_Frozen_Score_Contrasts_NO_Reclassification_v1.0.62.csv')

# Explicitly distinguish computational checks, missing process metadata, and biological comparability.
checks<-data.frame(Check=c('RDS 17856 frozen cells','six sample counts','25 frozen clusters',
 'six-to-four identities exact','v1.0.60 unit counts/UMI source match','14 score genes assayed',
 'raw vs depth matched rates bounded','no five-class reannotation','read-only RDS',
 'independent batching metadata complete','empirical non-score gene candidates exist',
 'v1.0.61 sample-level RNA QC independently reproduced'),
 Status=c(rep('PASS',9),if(metadata_complete)'PRESENT' else 'NOT_AVAILABLE',
 if(length(control_genes)>=3)'PASS' else 'LIMITED','PASS'),
 Detail=c('17856',paste(EXPECTED,collapse='/'),'25','v1.0.29 frozen labels',
  'exact cell membership and per-unit UMI median','8 I / 6 R',
  'hypergeometric expected detection conditional on >= target UMI',
  'only original continuous I/R read from reference, not recalculated',
  'readRDS; JoinLayers in memory only',
  if(metadata_complete)'all external fields populated' else paste('Missing/partial:',paste(names(meta_present)[!meta_present],collapse='; ')),
  paste('Non-score broad detection candidates:',length(control_genes)),
  'n_cells, median RNA UMI, nFeature and mitochondria fraction reproduce v1.0.61 exactly'))
assert(all(is.finite(gene_sample$RNApositive_pct_full) & gene_sample$RNApositive_pct_full>=0 & gene_sample$RNApositive_pct_full<=100),'RNA positivity boundaries')
for(nm in grep('RNApositive_pct_depth_expected_',names(gene_sample),value=TRUE))
 assert(all(gene_sample[[nm]][is.finite(gene_sample[[nm]])]>=0 & gene_sample[[nm]][is.finite(gene_sample[[nm]])]<=100),paste('expected positivity boundaries',nm))
save_csv(checks,'12_QA_Gates_v1.0.62.csv')

# Simple figures, no statistical inference; keep text outside axes.
png(file.path(FIG,'01_RNA_Depth_And_UMI_Retention_v1.0.62.png'),width=1750,height=800,res=145)
par(mfrow=c(1,2),mar=c(7,5,4,1))
barplot(sample_qc$Median_RNA_UMI,names.arg=sample_qc$Sample,las=2,
 ylab='Median RNA UMI',main='Original RNA depth by sample',col='gray60')
mat<-rbind(sample_qc$Frac_UMI_1000,sample_qc$Frac_UMI_1500)
barplot(mat,beside=TRUE,names.arg=sample_qc$Sample,las=2,ylim=c(0,1),
 ylab='Fraction of cells retained',col=c('gray30','gray75'),
 main='Cell selection at UMI cutoffs')
legend('topright',legend=c('>=1000 UMI','>=1500 UMI'),fill=c('gray30','gray75'),bty='n',cex=.82)
dev.off()

# A second figure: compare original and 1500-UMI expected positivity for 14 score genes
# averaged equally across the focus 5 frozen clusters, without interpreting it as correction.
d <- gene_sample[gene_sample$Gene%in%SCORE_GENES,]
plot_genes <- SCORE_GENES
panels<-c('STD','CDAHFD','Sham1','Sham20','Tx17','Tx5')
png(file.path(FIG,'02_Original_Versus_DepthExpected_ScoreGene_Detection_v1.0.62.png'),
 width=1880,height=1150,res=145)
par(mfrow=c(2,3),mar=c(7,5,3,1))
for(s in panels){
 z<-d[match(paste(s,plot_genes),paste(d$Sample,d$Gene)),]
 plot(seq_along(plot_genes),z$RNApositive_pct_full,pch=16,col='#434343',type='b',
  ylim=c(0,100),xaxt='n',xlab='',ylab='RNA+ cells (%)',main=paste0(s,' / retained ',
 round(unique(z$retention_frac_1500)[1]*100,1),'%'))
 axis(1,at=seq_along(plot_genes),labels=plot_genes,las=2,cex.axis=.7)
 lines(seq_along(plot_genes),z$RNApositive_pct_depth_expected_1500,
  col='#0432FF',type='b',pch=1)
 if(s=='STD')legend('topright',legend=c('Original all cells','Expected at 1500 UMI; selected cells'),
 col=c('#434343','#0432FF'),pch=c(16,1),lty=1,bty='n',cex=.72)
}
dev.off()

writeLines(capture.output(sessionInfo()),file.path(PROV,'sessionInfo_v1.0.62.txt'))
writeLines(c('Mouse v1.0.62: TECHNICAL DETECTABILITY AUDIT ONLY',
 'Original 17,856 cells and 25 cluster labels retained; no reannotation',
 'Original v1.0.60 I/R z-scores are read from bundled immutable reference; NOT recalculated',
 'All six donors independent; STD and CDAHFD each n=1, Sham and Tx each n=2',
 'CROSS_EXPERIMENT_CONFOUNDED contrasts cannot separate biology from laboratory batch',
 'Broad non-score controls are chosen by detection coverage and are NOT invariant standards',
 'Depth expected detection is conditional on RNA UMI>=1500 and does NOT recover excluded cells',
 'External chemistry / library / run metadata unavailable unless supplied and validated',
 paste('Original RNA RDS:',RDS),
 paste('Reference SHA256 must be verified by RUN_MAC shell before executing R'),
 'Main recommendation: do NOT adopt human-like five-state mouse classification from this computational audit'),
 file.path(PROV,'INTERPRETATION_LIMITS_v1.0.62.txt'))
msg('COMPUTATIONAL QA PASS. Inter-experiment biological comparability: NOT ESTABLISHED.')
msg('OUTPUT DIRECTORY: ',OUT)
msg('UPLOAD 02_External_Batch_Metadata_Status, 03_AllFeatures_Detectability_Manifest, 04_Broad_NonScore_Control_Candidates, 05_Requested_Gene_Assay_Coverage, 06_Sample_RNA_QC, 07_Sample_Gene_Detection_DepthMatched, 08_Focus5_Unit_Gene_Detection_DepthMatched, 09_Focus5_Gene_Contrasts_DepthMatched, 10_Comparison_GeneCategory_Distribution, 11_Original_Frozen_Score_Contrasts, 12_QA_Gates, 13_Experiment_Family_ZeroDetection_Flags.')
