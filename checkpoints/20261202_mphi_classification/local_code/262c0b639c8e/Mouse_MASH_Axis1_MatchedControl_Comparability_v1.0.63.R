#!/usr/bin/env Rscript
# Mouse MASH v1.0.63: reference-gene matching / experimental-family comparability.
# Frozen identities and I/R scores (v1.0.59/0.60) are NEVER recalculated or modified.
# RDS READ ONLY. Descriptive diagnostics; no batch correction, reannotation, or p-values.
options(stringsAsFactors=FALSE, width=240)
suppressPackageStartupMessages({library(SeuratObject); library(Matrix)})
VERSION <- 'v1.0.63'
ROOT <- '/Volumes/SSD990_uenoy/scRNA_MASLD_MASH_pseudobulk'
RDS0 <- file.path(ROOT,'Mouse_MASH_Mphi_RDS','Mouse_Mphi_PrimaryClean_v5.0','objects','Mouse_MASH_Mphi_PrimaryClean_v5.0.rds')
OUT0 <- file.path(ROOT,'Mouse_MASH_Mphi_RDS','Mouse_MASH_Axis1_MatchedControl_Comparability_v1.0.63')
RDS <- Sys.getenv('MOUSE_MASH_RDS',unset=RDS0)
OUT <- Sys.getenv('MOUSE_MASH_V163_OUT',unset=OUT0)
args <- commandArgs(trailingOnly=FALSE)
filearg <- grep('^--file=',args,value=TRUE)
PKG <- if(length(filearg)) dirname(normalizePath(sub('^--file=','',filearg[1]),mustWork=TRUE)) else getwd()
TAB <- file.path(OUT,'tables'); FIG <- file.path(OUT,'figures'); PROV <- file.path(OUT,'provenance')
for(p in c(TAB,FIG,PROV)) dir.create(p,recursive=TRUE,showWarnings=FALSE)
write_tab <- function(x,nm) write.csv(x,file.path(TAB,nm),row.names=FALSE,na='')
msg <- function(...) message('[Mouse v1.0.63] ',paste0(...,collapse=''))
check <- function(ok,description) if(!isTRUE(ok)) stop('QA FAIL: ',description,call.=FALSE)
finite_mean <- function(x) if(any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
finite_med <- function(x) if(any(is.finite(x))) median(x[is.finite(x)]) else NA_real_
SAMPLES <- c('STD','CDAHFD','Sham1','Sham20','Tx17','Tx5')
EXPECT <- c(STD=697L,CDAHFD=1609L,Sham1=3750L,Sham20=3208L,Tx17=3834L,Tx5=4758L)
FOCUS <- c('0','1','3','5','21')
I <- c('Il1b','Tnf','Ccl2','Ccl3','Ccl4','Cxcl2','Nfkbia','Tnfaip3')
R <- c('Mertk','Axl','Gas6','Mfge8','Anxa1','Il1rn')
TARGET <- c(I,R)
INDEPENDENT <- c('Nlrp3','Il1a','Cxcl10','S100a8','S100a9','Cd163','Mrc1','Folr2','Hmox1','Apoe','C1qa','Spp1','Gpnmb','Trem2','Lpl','Bax','Cdkn1a','Ddit3','Sqstm1','Tgfb1','Thbs1','Pdgfb','Pdgfa','Pdgfc','Cdcp1')
FOUR <- c('Anti-inflammatory-Mphi'='Anti-inflammatory/Resolution',
 'Repair/Resolution-Mphi'='Anti-inflammatory/Resolution',
 'ECM-associated inflammatory-Mphi'='Monocyte-like/Transitional',
 'Inflammatory-Mphi'='Core inflammatory',
 'Lipid-associated/TREM2-Mphi'='LAM/TREM2 + Other',
 'Other'='LAM/TREM2 + Other')
family_of <- function(s) ifelse(s%in%c('STD','CDAHFD'),'Disease_STD_CDAHFD','Intervention_Sham_Tx')
group_of <- function(s) ifelse(s%in%c('STD','CDAHFD'),s,ifelse(grepl('^Sham',s),'Sham','Tx'))
map_sample <- function(x){
 sx <- toupper(gsub('[[:space:]_-]','',as.character(x)))
 ifelse(grepl('^STD',sx),'STD',ifelse(grepl('^(CDAHFD|CDHFD)',sx),'CDAHFD',
 ifelse(sx%in%c('SHAM1','SHAM20'),paste0('Sham',sub('SHAM','',sx)),
 ifelse(sx%in%c('TX17','TX5'),paste0('Tx',sub('TX','',sx)),NA_character_))))
}
read_reference <- function(nm,required){
 path<-file.path(PKG,nm);check(file.exists(path),paste('missing reference file',nm))
 x<-read.csv(path,check.names=FALSE)
 check(all(required%in%colnames(x)),paste('reference schema',nm))
 x
}

# 1: frozen sample/cluster membership, original counts, reference scores.
check(file.exists(RDS),paste('RDS missing:',RDS)); msg('READ ONLY RDS: ',RDS)
obj <- readRDS(RDS)
md <- obj[[]]
check(ncol(obj)==17856L && nrow(md)==17856L,'17,856 frozen cells')
check(identical(colnames(obj),rownames(md)),'RDS barcode ordering')
check(all(c('sample_display_FIXED2','cluster_res2')%in%colnames(md)),'frozen sample/cluster metadata')
phen <- intersect(c('macrophage_class_Res2_FINAL_v4145_char','macrophage_class_Res2_FINAL_v4145'),colnames(md))
check(length(phen)>0L,'frozen six class metadata')
if(length(phen)==2L) check(identical(as.character(md[[phen[1]]]),as.character(md[[phen[2]]])),'six class metadata agreement')
cell <- data.frame(Barcode=colnames(obj), Sample=map_sample(md$sample_display_FIXED2),
 Cluster=as.character(md$cluster_res2), Six=as.character(md[[phen[1]]]))
check(!anyNA(cell),'sample/cluster/six state nonmissing')
check(identical(as.integer(table(factor(cell$Sample,levels=SAMPLES))),unname(EXPECT)),'six fixed sample counts')
check(length(unique(cell$Cluster))==25L,'25 frozen UMAP clusters')
check(setequal(unique(cell$Six),names(FOUR)),'six frozen classes')
cell$Four<-unname(FOUR[cell$Six]);cell$UnitID<-paste(cell$Sample,cell$Cluster,sep='|')
check(!anyNA(cell$Four),'six-to-four class map')
for(s in c('STD','CDAHFD')){
 wanted<-if(s=='STD') c(197L,262L,164L,74L) else c(823L,243L,359L,184L)
 actual<-as.integer(table(factor(cell$Four[cell$Sample==s],
 levels=c('Core inflammatory','Monocyte-like/Transitional','LAM/TREM2 + Other','Anti-inflammatory/Resolution'))))
 check(identical(actual,wanted),paste('v1.0.29 4 class counts',s))
}
lyrs <- SeuratObject::Layers(obj[['RNA']])
if(!('counts'%in%lyrs)){
 check(length(grep('^counts[.]',lyrs))>=1,'RNA counts layers present')
 obj<-SeuratObject::JoinLayers(obj,assay='RNA') # Only in memory.
}
mat <- SeuratObject::GetAssayData(obj,assay='RNA',layer='counts')
check(inherits(mat,'sparseMatrix')&&identical(colnames(mat),cell$Barcode),'raw sparse RNA counts aligned')
features<-rownames(mat)
check(!anyDuplicated(toupper(features)),'unique feature names case-insensitive')
check(all(TARGET%in%features),'all 14 I/R genes measured')
lib<-as.numeric(Matrix::colSums(mat))
check(all(lib>0 & is.finite(lib)),'RNA lib sizes positive')
ref <- read_reference('REF_v1.0.60_01_UnitScores.csv',
 c('Sample','Group','Cluster','UnitID','n_cells','Six','Four','IsLAM','Median_UMI','Eligible_n20','I_z','R_z'))
check(!anyDuplicated(ref$UnitID),'reference unique unit keys')
check(setequal(unique(ref$Sample),SAMPLES),'reference six samples')
check(setequal(unique(cell$UnitID),ref$UnitID),'reference exact unit universe')
ui <- match(cell$UnitID,ref$UnitID)
check(!anyNA(ui),'all cells mapped to reference')
check(identical(as.integer(tabulate(ui,nbins=nrow(ref))),as.integer(ref$n_cells)),
 'original sample-by-cluster cell counts exact')
median_by_unit<-vapply(seq_len(nrow(ref)),function(j) median(lib[ui==j]),numeric(1))
check(max(abs(median_by_unit-ref$Median_UMI))<1e-7,'reference sample-by-cluster UMI depth exact')
check(all(ref$Group==group_of(ref$Sample)),'frozen reference group IDs')
check(all(ref$Six==as.character(tapply(cell$Six,ui,function(x)unique(x))[seq_len(nrow(ref))])),
 'frozen reference six-state identities')
check(all(ref$Four==unname(FOUR[ref$Six])),'frozen 4 class identities')
check(all(is.finite(ref$I_z[ref$Eligible_n20 & !ref$IsLAM])) &&
 all(is.finite(ref$R_z[ref$Eligible_n20 & !ref$IsLAM])),'original eligible I/R scores finite')
msg('Frozen RDS and v1.0.60 score reference: PASS')

# 2: exact RNA QC v1.0.62 reference. No analysis if source data changed.
s_n <- as.integer(table(factor(cell$Sample,levels=SAMPLES)))
si <- match(cell$Sample,SAMPLES)
Smat <- Matrix::sparseMatrix(i=seq_len(ncol(mat)),j=si,x=1,
 dims=c(ncol(mat),length(SAMPLES)),dimnames=list(NULL,SAMPLES))
RNA_per_gene_sample <- as.matrix(mat %*% Smat)
POS_per_gene_sample <- as.matrix((mat>0) %*% Smat)
colnames(RNA_per_gene_sample)<-colnames(POS_per_gene_sample)<-SAMPLES
lib_per_sample <- as.numeric(rowsum(lib,group=factor(cell$Sample,levels=SAMPLES),reorder=TRUE)[,1])
# rowsum factor uses factor level order; explicitly verify matching.
lib_per_sample2 <- vapply(SAMPLES,function(s) sum(lib[cell$Sample==s]),numeric(1))
check(max(abs(lib_per_sample2-lib_per_sample))==0,'sample RNA UMI aggregation')
PCT <- sweep(POS_per_gene_sample,2,s_n,'/')*100
LOGCPM <- log1p(sweep(RNA_per_gene_sample,2,lib_per_sample,'/')*1e6)
qref<-read_reference('REF_v1.0.62_06_Sample_RNA_QC.csv',c('Sample','n_cells','Median_RNA_UMI','Median_nFeature','Frac_UMI_1500'))
check(setequal(qref$Sample,SAMPLES),'v1.0.62 QC sample IDs')
qref<-qref[match(SAMPLES,qref$Sample),,drop=FALSE]
nfeat<-as.numeric(Matrix::colSums(mat>0))
qc<-data.frame(Sample=SAMPLES,Experiment=family_of(SAMPLES),Group=group_of(SAMPLES),
 n_cells=s_n,Median_RNA_UMI=vapply(SAMPLES,function(s)median(lib[cell$Sample==s]),numeric(1)),
 Median_nFeature=vapply(SAMPLES,function(s)median(nfeat[cell$Sample==s]),numeric(1)),
 Frac_UMI_1500=vapply(SAMPLES,function(s)mean(lib[cell$Sample==s]>=1500),numeric(1)))
for(nm in c('n_cells','Median_RNA_UMI','Median_nFeature','Frac_UMI_1500'))
 check(max(abs(qc[[nm]]-qref[[nm]]))<1e-9,paste('v1.0.62 source QC replicated',nm))
write_tab(qc,'01_Source_RNA_QC_Reproduced_v1.0.63.csv')

# Replicate 14-gene source-level logCPM and percent RNA+ against independent v1.0.62 output.
gref<-read_reference('REF_v1.0.62_07_Sample_Gene_Detection_DepthMatched.csv',
 c('Sample','Gene','Log1p_CPM_full','RNApositive_pct_full'))
sel<-gref$Gene%in%TARGET
check(sum(sel)==length(TARGET)*length(SAMPLES),'v1.0.62 reference contains all 14 x 6')
z<-gref[sel,,drop=FALSE]
colidx<-match(z$Sample,SAMPLES);rowidx<-match(z$Gene,features)
check(!anyNA(colidx)&!anyNA(rowidx),'v1.0.62 sample/gene references mapped')
check(max(abs(LOGCPM[cbind(rowidx,colidx)]-z$Log1p_CPM_full))<1e-8,
 'source-level logCPM exactly matches v1.0.62')
check(max(abs(PCT[cbind(rowidx,colidx)]-z$RNApositive_pct_full))<1e-8,
 'source-level gene detection exactly matches v1.0.62')
msg('v1.0.62 gene-level 14-marker RNA count metrics reproduced: PASS')

# 3: batch/probe design evidence. Never infer unassayed probe from 0 RNA.
base_cols<-c('sample','library_id','10x_chemistry','probe_set','cellranger_version',
 'sequencing_run','flowcell_or_lane','library_preparation_batch','reference_genome','notes')
metadata_path<-Sys.getenv('MOUSE_MASH_BATCH_METADATA',unset=file.path(PKG,'OPTIONAL_External_Batch_Metadata.csv'))
if(file.exists(metadata_path)){
 meta<-read.csv(metadata_path,check.names=FALSE,na.strings=c('','NA'))
 check(all(base_cols%in%names(meta)),'external batch metadata schema')
 check(nrow(meta)==6L && !anyDuplicated(meta$sample) && setequal(meta$sample,SAMPLES),
 'external metadata exact 6 samples')
 meta<-meta[match(SAMPLES,meta$sample),base_cols,drop=FALSE]
} else {
 meta<-as.data.frame(matrix(NA_character_,nrow=6,ncol=length(base_cols)),stringsAsFactors=FALSE)
 names(meta)<-base_cols;meta$sample<-SAMPLES
}
write_tab(meta,'02_Optional_Batch_Metadata_Status_v1.0.63.csv')
# RDS metadata observations, not inferred sequencing chemistry or external source records.
meta_fields_in_rds<-grep('batch|chemistry|platform|library|run|lane|probe|reference|date',
 names(md),ignore.case=TRUE,value=TRUE)
observed_rows<-list();obs_i<-0L
for(f in meta_fields_in_rds)for(s in SAMPLES){
 vals<-unique(as.character(md[[f]][cell$Sample==s]));vals<-vals[!is.na(vals)&nzchar(vals)]
 obs_i<-obs_i+1L
 observed_rows[[obs_i]]<-data.frame(Sample=s,RDS_metadata_field=f,
  n_distinct_nonempty=length(vals),Observed_values=if(length(vals)>6)paste0('[',length(vals),' distinct values]') else paste(vals,collapse='; '))
}
observed_rds<-if(length(observed_rows)) do.call(rbind,observed_rows) else
 data.frame(Sample=character(),RDS_metadata_field=character(),n_distinct_nonempty=integer(),Observed_values=character())
write_tab(observed_rds,'02b_RDS_Batch_Metadata_Observed_v1.0.63.csv')
known_by_field<-vapply(setdiff(base_cols,c('sample','notes')),function(f){
 sum(!is.na(meta[[f]])&nzchar(trimws(as.character(meta[[f]]))))},integer(1))
metadata_complete<-all(known_by_field==6L)
probe_file<-Sys.getenv('MOUSE_MASH_PROBE_MANIFEST',unset=file.path(PKG,'OPTIONAL_Probe_Panel_Verification.csv'))
probe_tab<-data.frame(Gene=TARGET,Assay_or_probe_evidence='NOT_VERIFIED',
 Panel_coverage_status='UNKNOWN',Notes='RNA counts are not independent probe coverage evidence')
if(file.exists(probe_file)){
 extprobe<-read.csv(probe_file,check.names=FALSE)
 check(all(c('Gene','Evidence_source','Verified_status','Notes')%in%names(extprobe)),'probe manifest required fields')
 check(!anyDuplicated(extprobe$Gene),'probe manifest gene unique')
 check(all(extprobe$Verified_status%in%c('PRESENT_ALL_SIX','ABSENT_IN_ONE_OR_MORE','UNKNOWN')),
 'probe status controlled vocabulary')
 k<-match(TARGET,extprobe$Gene)
 present<-which(!is.na(k))
 if(length(present)){
   probe_tab$Assay_or_probe_evidence[present]<-as.character(extprobe$Evidence_source[k[present]])
   probe_tab$Panel_coverage_status[present]<-as.character(extprobe$Verified_status[k[present]])
   probe_tab$Notes[present]<-as.character(extprobe$Notes[k[present]])
 }
}
write_tab(probe_tab,'03_Independent_Probe_Coverage_Evidence_v1.0.63.csv')

# 4: Match negative/reference genes to each TARGET's baseline detection AND logCPM.
# Two INDEPENDENT baseline anchors; no matching on cross-experiment delta.
exclude<-toupper(c(TARGET,INDEPENDENT,'Xist','Malat1','Neat1','Hbb-bs','Hbb-bt','Hba-a1','Hba-a2'))
mask<- !(toupper(features)%in%exclude) &
 !grepl('^(MT-|RPL|RPS|HBA|HBB|Gm[0-9])',features,ignore.case=TRUE) &
 grepl('^[A-Za-z][A-Za-z0-9.-]+$',features)
# Candidate RNA must have positive evidence in both experiment families; RNA positive is NOT probe verification.
expr_a<-rowSums(POS_per_gene_sample[,c('STD','CDAHFD'),drop=FALSE])
expr_b<-rowSums(POS_per_gene_sample[,c('Sham1','Sham20','Tx17','Tx5'),drop=FALSE])
mask<-mask & (expr_a>=5) & (expr_b>=5)
CANDS<-which(mask)
check(length(CANDS)>=50L,'sufficient shared-assay candidate features (>=50)')
anchors<-list(Disease_STD='STD',Intervention_Sham=c('Sham1','Sham20'))
caliper_det<-function(p) max(5,0.25*p)
caliper_expr<-1.25
N_MATCH<-3L
matchrows<-list();matchnum<-0L
coverage<-list();covnum<-0L
for(anchor in names(anchors)){
 samps<-anchors[[anchor]]
 pp<-rowMeans(PCT[,samps,drop=FALSE]);ll<-rowMeans(LOGCPM[,samps,drop=FALSE])
 for(g in TARGET){
   ti<-match(g,features)
   dp<-abs(pp[CANDS]-pp[ti]);de<-abs(ll[CANDS]-ll[ti])
   cp<-caliper_det(pp[ti]);cl<-caliper_expr
   valid<-which(dp<=cp & de<=cl)
   chosen<-integer(0)
   if(length(valid)){
     dist<-(dp[valid]/cp)^2+(de[valid]/cl)^2
     ord<-order(dist,features[CANDS[valid]])
     chosen<-CANDS[valid[ord[seq_len(min(N_MATCH,length(ord)))]]]
   }
   covnum<-covnum+1L
   coverage[[covnum]]<-data.frame(Anchor=anchor,Target=g,
       Target_category=if(g%in%I)'Inflammatory' else 'Resolution',
       Baseline_RNApositive_pct=pp[ti],Baseline_LogCPM=ll[ti],
       Caliper_positive_pct=cp,Caliper_LogCPM=cl,
       n_candidates_in_caliper=length(valid),n_selected=length(chosen),
       Matching_status=if(length(chosen)==N_MATCH)'FULL_3' else if(length(chosen))'PARTIAL' else 'NO_MATCH')
   if(length(chosen))for(rank in seq_along(chosen)){
     ci<-chosen[rank];matchnum<-matchnum+1L
     matchrows[[matchnum]]<-data.frame(Anchor=anchor,Target=g,
       Target_category=if(g%in%I)'Inflammatory' else 'Resolution',
       Control=features[ci],Rank=rank,
       Target_baseline_positive_pct=pp[ti],Control_baseline_positive_pct=pp[ci],
       Target_baseline_LogCPM=ll[ti],Control_baseline_LogCPM=ll[ci],
       Absolute_detection_gap_pct=abs(pp[ci]-pp[ti]),
       Absolute_LogCPM_gap=abs(ll[ci]-ll[ti]),
       Match_distance=(abs(pp[ci]-pp[ti])/cp)^2+(abs(ll[ci]-ll[ti])/cl)^2,
       Selection_caveat='Matched on ONE baseline experiment family; neither invariant nor technically independent')
   }
 }
}
cover<-do.call(rbind,coverage)
matchtab<-if(length(matchrows))do.call(rbind,matchrows) else data.frame()
write_tab(cover,'04_Matched_Control_Coverage_v1.0.63.csv')
write_tab(matchtab,'05_Matched_Control_Pairs_v1.0.63.csv')
check(nrow(matchtab)>0,'at least one gene-matched control pair')
msg('Matched controls: ',nrow(matchtab),' pairs for ',sum(cover$n_selected>0),' / ',nrow(cover),' target x anchor cases')

# 5: original 14-marker / control gene expression, by six samples and five frozen clusters.
G<-unique(c(TARGET,matchtab$Control))
check(all(G%in%features),'matched genes must exist in RNA assay')
idxG<-match(G,features)
selected_mat<-as.matrix(mat[idxG,,drop=FALSE]) # <=~100 rows x 17,856 cells.
rownames(selected_mat)<-G
# Exact 1500 UMI detection probability (hypergeometric), only among cells nUMI>=1500.
expected_det<-function(k,N,t){
  check(length(k)==length(N)&&all(N>=t),'expected detection inputs')
  z<-numeric(length(k));nonzero<-k>0
  if(any(nonzero)){
    kk<-k[nonzero];nn<-N[nonzero]
    cert<-nn-kk<t
    v<-numeric(length(kk));v[cert]<-1
    if(any(!cert)){
      lp<-lchoose(nn[!cert]-kk[!cert],t)-lchoose(nn[!cert],t)
      v[!cert]<-pmax(0,pmin(1,-expm1(lp)))
    }
    z[nonzero]<-v
  }
  z
}
focusrows<-list();jrow<-0L
for(s in SAMPLES)for(cl in FOCUS){
  ids<-which(cell$Sample==s & cell$Cluster==cl)
  if(!length(ids))next
  ns<-lib[ids];aa<-selected_mat[,ids,drop=FALSE]
  sums<-rowSums(aa);kept<-which(ns>=1500)
  ex<-rep(NA_real_,length(G));posit_sel<-rep(NA_real_,length(G))
  if(length(kept)){
    bb<-aa[,kept,drop=FALSE];nn<-ns[kept]
    posit_sel<-100*rowMeans(bb>0)
    ex<-vapply(seq_len(length(G)),function(k)100*mean(expected_det(bb[k,],nn,1500L)),numeric(1))
  }
  jrow<-jrow+1L
  focusrows[[jrow]]<-data.frame(Sample=s,Group=group_of(s),Experiment=family_of(s),
   Cluster=cl,UnitID=paste(s,cl,sep='|'),Gene=G,
   Marker_role=ifelse(G%in%I,'Inflammatory',ifelse(G%in%R,'Resolution','Matched_non_score')),
   n_cells=length(ids),Eligible_n20=length(ids)>=20,
   n_cells_ge1500=length(kept),Retention_1500=length(kept)/length(ids),
   Median_UMI=median(ns),Log1p_CPM_full=log1p(1e6*sums/sum(ns)),
   RNApositive_pct_full=100*rowMeans(aa>0),
   RNApositive_pct_selection_only_1500=posit_sel,
   RNApositive_pct_expected_1500=ex)
}
focusdata<-do.call(rbind,focusrows)
focusdata$Original_I_z<-ref$I_z[match(focusdata$UnitID,ref$UnitID)]
focusdata$Original_R_z<-ref$R_z[match(focusdata$UnitID,ref$UnitID)]
write_tab(focusdata,'06_Focus5_Marker_Control_Original_DepthMatched_v1.0.63.csv')

# 6: biological comparisons are within an experiment. Cross-experiment rows are DIAGNOSTICS ONLY.
comparisons<-list(STD_to_CDAHFD=list(left='STD',right='CDAHFD',scope='WITHIN_DISEASE_N1_EACH'),
 Sham_to_Tx=list(left=c('Sham1','Sham20'),right=c('Tx17','Tx5'),scope='WITHIN_INTERVENTION_N2_EACH'),
 STD_vs_Sham=list(left='STD',right=c('Sham1','Sham20'),scope='CROSS_EXPERIMENT_CONFOUNDED'),
 CDAHFD_vs_Tx=list(left='CDAHFD',right=c('Tx17','Tx5'),scope='CROSS_EXPERIMENT_CONFOUNDED'))
cr<-list();nr<-0L
for(comp in names(comparisons)){
 c0<-comparisons[[comp]]
 for(cl in FOCUS)for(g in G){
  l<-focusdata[focusdata$Cluster==cl&focusdata$Gene==g&focusdata$Sample%in%c0$left&focusdata$Eligible_n20,,drop=FALSE]
  r<-focusdata[focusdata$Cluster==cl&focusdata$Gene==g&focusdata$Sample%in%c0$right&focusdata$Eligible_n20,,drop=FALSE]
  if(!nrow(l)||!nrow(r))next
  nr<-nr+1L
  cr[[nr]]<-data.frame(Comparison=comp,Evidence_scope=c0$scope,Cluster=cl,Gene=g,
   Marker_role=if(g%in%I)'Inflammatory' else if(g%in%R)'Resolution' else 'Matched_non_score',
   n_left=nrow(l),n_right=nrow(r),Complete_donor_coverage=nrow(l)==length(c0$left)&&nrow(r)==length(c0$right),
   Delta_Log1p_CPM=finite_mean(r$Log1p_CPM_full)-finite_mean(l$Log1p_CPM_full),
   Delta_RNApositive_pct=finite_mean(r$RNApositive_pct_full)-finite_mean(l$RNApositive_pct_full),
   Delta_Expected1500=finite_mean(r$RNApositive_pct_expected_1500)-finite_mean(l$RNApositive_pct_expected_1500),
   Retention1500_left=finite_mean(l$Retention_1500),Retention1500_right=finite_mean(r$Retention_1500),
   n_ge1500_left=min(l$n_cells_ge1500),n_ge1500_right=min(r$n_cells_ge1500))
 }
}
contr<-do.call(rbind,cr)
write_tab(contr,'07_Focus5_All_Marker_Control_Contrasts_v1.0.63.csv')

# 7: per target-gene and fixed-cluster anchored matched excess. NOT a batch correction.
anchored<-list();ai<-0L
for(comp in names(comparisons)){
 recommended<-if(comp=='STD_to_CDAHFD') 'Disease_STD' else
 if(comp=='Sham_to_Tx') 'Intervention_Sham' else names(anchors)
 for(anchor in recommended){
  pairs<-matchtab[matchtab$Anchor==anchor,,drop=FALSE]
  for(g in TARGET){
   controls<-unique(pairs$Control[pairs$Target==g])
   if(!length(controls))next
   for(cl in FOCUS){
    sub<-contr[contr$Comparison==comp&contr$Cluster==cl,,drop=FALSE]
    marker<-sub[sub$Gene==g,,drop=FALSE]
    if(nrow(marker)!=1 || !marker$Complete_donor_coverage)next
    con<-sub[sub$Gene%in%controls&sub$Complete_donor_coverage,,drop=FALSE]
    if(!nrow(con))next
    validdepth<-con$n_ge1500_left>=20 & con$n_ge1500_right>=20 &
                marker$n_ge1500_left>=20 & marker$n_ge1500_right>=20
    ai<-ai+1L
    anchored[[ai]]<-data.frame(Comparison=comp,Evidence_scope=marker$Evidence_scope,
      Anchor=anchor,Cluster=cl,Target=g,Program=if(g%in%I)'Inflammatory' else 'Resolution',
      n_matched_controls=nrow(con),n_matched_controls_depth_eligible=sum(validdepth),
      Target_Delta_LogCPM=marker$Delta_Log1p_CPM,
      Control_Median_Delta_LogCPM=median(con$Delta_Log1p_CPM),
      Excess_Delta_LogCPM=marker$Delta_Log1p_CPM-median(con$Delta_Log1p_CPM),
      Target_Delta_Positive_pct=marker$Delta_RNApositive_pct,
      Control_Median_Delta_Positive_pct=median(con$Delta_RNApositive_pct),
      Excess_Delta_Positive_pct=marker$Delta_RNApositive_pct-median(con$Delta_RNApositive_pct),
      Target_Delta_Expected1500=if(any(validdepth))marker$Delta_Expected1500 else NA_real_,
      Control_Median_Delta_Expected1500=if(any(validdepth))finite_med(con$Delta_Expected1500[validdepth]) else NA_real_,
      Excess_Delta_Expected1500=if(any(validdepth))marker$Delta_Expected1500-finite_med(con$Delta_Expected1500[validdepth]) else NA_real_,
      Caveat='Matched genes are observational comparators, not invariant controls; excess is NOT causal adjustment')
   }
  }
 }
}
control_excess<-if(length(anchored))do.call(rbind,anchored) else data.frame()
check(nrow(control_excess)>0,'matched contrasts exist')
write_tab(control_excess,'08_Matched_Control_Excess_ByCluster_v1.0.63.csv')
summaryrows<-list();nrow2<-0L
keys<-unique(control_excess[,c('Comparison','Evidence_scope','Anchor','Target','Program'),drop=FALSE])
for(j in seq_len(nrow(keys))){
 key<-keys[j,]; xx<-control_excess[
  control_excess$Comparison==key$Comparison&control_excess$Anchor==key$Anchor&
  control_excess$Target==key$Target,,drop=FALSE]
 nrow2<-nrow2+1L
 summaryrows[[nrow2]]<-data.frame(Comparison=key$Comparison,Evidence_scope=key$Evidence_scope,
  Anchor=key$Anchor,Target=key$Target,Program=key$Program,
  n_frozen_clusters=length(unique(xx$Cluster)),
  Median_target_Delta_LogCPM=finite_med(xx$Target_Delta_LogCPM),
  Median_control_Delta_LogCPM=finite_med(xx$Control_Median_Delta_LogCPM),
  Median_excess_Delta_LogCPM=finite_med(xx$Excess_Delta_LogCPM),
  Frac_clusters_excess_positive=mean(xx$Excess_Delta_LogCPM>0),
  Median_excess_Delta_Positive_pct=finite_med(xx$Excess_Delta_Positive_pct),
  Median_excess_Delta_Expected1500=finite_med(xx$Excess_Delta_Expected1500),
  n_clusters_with_depth_comparison=sum(is.finite(xx$Excess_Delta_Expected1500)),
  Nonindependence='Cluster comparisons are descriptive, not independent biological replicates')
}
control_summary<-do.call(rbind,summaryrows)
write_tab(control_summary,'09_Matched_Control_Excess_Summary_v1.0.63.csv')

# 8: Continuous, ORIGINAL frozen I/R scores; within each experiment, no threshold and no reclassification.
unit_cont<-ref[ref$Cluster%in%FOCUS&ref$n_cells>=20&!ref$IsLAM,
 c('Sample','Group','Cluster','UnitID','n_cells','Six','Four','Median_UMI','I_z','R_z'),drop=FALSE]
unit_cont$Experiment<-family_of(unit_cont$Sample)
write_tab(unit_cont,'10_Original_Frozen_Continuous_IR_FocusUnits_v1.0.63.csv')
sc<-list();scid<-0L
for(comp in c('STD_to_CDAHFD','Sham_to_Tx')){
 c0<-comparisons[[comp]]
 for(cl in FOCUS){
  l<-unit_cont[unit_cont$Cluster==cl&unit_cont$Sample%in%c0$left,,drop=FALSE]
  r<-unit_cont[unit_cont$Cluster==cl&unit_cont$Sample%in%c0$right,,drop=FALSE]
  if(!nrow(l)||!nrow(r))next
  scid<-scid+1L
  sc[[scid]]<-data.frame(Comparison=comp,Evidence_scope=c0$scope,Cluster=cl,
   n_left=nrow(l),n_right=nrow(r),Complete_donor_coverage=nrow(l)==length(c0$left)&&nrow(r)==length(c0$right),
   Original_I_z_left=finite_mean(l$I_z),Original_I_z_right=finite_mean(r$I_z),
   Delta_Original_I_z=finite_mean(r$I_z)-finite_mean(l$I_z),
   Original_R_z_left=finite_mean(l$R_z),Original_R_z_right=finite_mean(r$R_z),
   Delta_Original_R_z=finite_mean(r$R_z)-finite_mean(l$R_z))
 }
}
score_cont<-if(length(sc))do.call(rbind,sc) else data.frame()
write_tab(score_cont,'11_WithinExperiment_Frozen_ContinuousIR_Contrasts_v1.0.63.csv')

# 9: decision evidence, explicit distinction between computational PASS and biological uncertainty.
metadata_fields<-data.frame(Field=names(known_by_field),n_samples_with_verified_value=as.integer(known_by_field),
 Complete_6of6=as.integer(known_by_field)==6L)
write_tab(metadata_fields,'12_External_Batch_Metadata_Coverage_v1.0.63.csv')
checks<-data.frame(Check=c('RDS 17856 cells','six sample counts','25 clusters and six identities',
 'original v1.0.29 four-class counts','original v1.0.60 unit counts and RNA depth',
 '14 I/R genes present','v1.0.62 six-sample RNA QC numerical match',
 'v1.0.62 14-gene expression/detection numerical match',
 'baseline-matched gene pairs measurable','negative-control matching coverage full 3 per target/anchor',
 'independent batch fields complete','independent probe coverage verified all 14 genes',
 'no 5-class relabeling','RDS never written'),
 Status=c(rep('PASS',9),if(all(cover$n_selected==3))'PASS' else 'LIMITED',
 if(metadata_complete)'VERIFIED' else 'NOT_AVAILABLE',
 if(all(probe_tab$Panel_coverage_status=='PRESENT_ALL_SIX'))'VERIFIED' else 'NOT_AVAILABLE',
 'PASS','PASS'),
 Detail=c('17856',paste(EXPECT,collapse='/'),'frozen source',
 'STD/CDAHFD fixed original 4-class membership','cell and depth exact',
 '8 inflammatory / 6 resolution', 'independent v1.0.62 QC reference',
 'each sample original RNA positive % and logCPM exact',
 paste('Matched pairs:',nrow(matchtab)),
 paste('Full matches:',sum(cover$n_selected==3),'of',nrow(cover)),
 if(metadata_complete)'six samples verified' else 'external original metadata missing/incomplete',
 'No RNA-count inference of probe coverage',
 'Only original continuous scores read; existing 4/6 labels kept',
 'readRDS; in-memory JoinLayers only'))
write_tab(checks,'13_QA_Gates_v1.0.63.csv')

# 10: descriptive graphics. No significance symbols.
fn<-file.path(FIG,'01_WithinExperiment_Original_IR_Scores_v1.0.63.png')
png(fn,width=1750,height=980,res=145)
par(mfrow=c(2,2),mar=c(4.3,5,3,1),oma=c(1,1,1,1))
for(cmp in c('STD_to_CDAHFD','Sham_to_Tx'))for(prog in c('I_z','R_z')){
  s0<-score_cont[score_cont$Comparison==cmp & score_cont$Complete_donor_coverage,,drop=FALSE]
  yleft<-if(prog=='I_z')s0$Original_I_z_left else s0$Original_R_z_left
  yright<-if(prog=='I_z')s0$Original_I_z_right else s0$Original_R_z_right
  ymax<-range(c(yleft,yright,0),finite=TRUE);if(diff(ymax)<0.1)ymax<-ymax+c(-.1,.1)
  plot(c(1,2),range(ymax),type='n',xaxt='n',xlab='',ylab='Frozen z-score',
   main=paste(cmp,prog,sep=' / '))
  axis(1,at=c(1,2),labels=if(cmp=='STD_to_CDAHFD')c('STD','CDAHFD') else c('Sham','Tx'))
  abline(h=0,lty=3,col='gray70')
  if(nrow(s0))for(k in seq_len(nrow(s0))){
    lines(c(1,2),c(yleft[k],yright[k]),type='b',pch=16,lwd=1.4,
     col=c('#2F566E','#915D40','#687E3D','#754F7D','#B14B55')[match(s0$Cluster[k],FOCUS)])
  }
}
dev.off()

fn2<-file.path(FIG,'02_Matched_Control_Delta_LogCPM_v1.0.63.png')
png(fn2,width=1680,height=950,res=145)
par(mfrow=c(1,2),mar=c(8,5,4,2),oma=c(0,0,2,0))
for(comp in c('STD_to_CDAHFD','Sham_to_Tx')){
 z<-control_summary[control_summary$Comparison==comp & control_summary$Program=='Inflammatory',,drop=FALSE]
 z<-z[match(I,z$Target),,drop=FALSE]
 z<-z[is.finite(z$Median_target_Delta_LogCPM)&is.finite(z$Median_control_Delta_LogCPM),,drop=FALSE]
 if(!nrow(z)){
   plot.new();text(.5,.5,paste('No eligible matched contrasts:',comp));next
 }
 barplot(rbind(z$Median_target_Delta_LogCPM,z$Median_control_Delta_LogCPM),beside=TRUE,
  names.arg=z$Target,las=2,col=c('#444444','#AAAAAA'),ylab='Median delta log1p(CPM) across 5 clusters',
  main=comp)
 abline(h=0,lty=2,col='gray60')
 legend('topright',legend=c('Inflammatory gene','baseline-matched comparators'),fill=c('#444444','#AAAAAA'),bty='n',cex=.75)
}
dev.off()

writeLines(capture.output(sessionInfo()),file.path(PROV,'sessionInfo_v1.0.63.txt'))
writeLines(c('MOUSE v1.0.63 DESCRIPTIVE COMPARABILITY AUDIT','FROZEN: Mouse 17856 cells, 25 clusters, v1.0.29 four/six classes',
 'Frozen original I/R z-scores read from v1.0.60 reference, no re-z-scoring/reannotation',
 'Controls matched to baseline RNA-positive percent and logCPM; not assumed invariant',
 'Matching anchors: STD, and donor-equal Sham1/Sham20; no selection on between-family delta',
 'Within experiment STD vs CDAHFD biological n=1 each, Sham vs Tx n=2 each',
 'Comparisons between experiment families remain confounded, even if gene-excess seems selective',
 'Depth matched detection only among RNA>=1500 cells; excluded cells are not reconstructed',
 'Matching is not batch correction, causal inference, or confirmation of equal probe performance',
 'Cell Ranger chemistry/probe-set records require independent evidence and are optional',
 'Human-like mouse 5-class classification remains ON HOLD; existing 4-class main analysis unchanged',
 paste('Original RDS:',RDS),paste('Output:',OUT)),
 file.path(PROV,'INTERPRETATION_LIMITS_v1.0.63.txt'))
msg('COMPUTATIONAL QA PASS. FIVE-STATE BIOLOGICAL VALIDATION: NOT ESTABLISHED.')
msg('OUTPUT: ',OUT)
msg('Upload tables 03, 04, 05, 09, 11, 12, 13 plus 06/08 if more detailed audit is needed.')
