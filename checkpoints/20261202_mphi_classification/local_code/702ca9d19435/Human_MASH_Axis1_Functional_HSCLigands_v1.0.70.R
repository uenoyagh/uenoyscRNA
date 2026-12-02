#!/usr/bin/env Rscript
# Human MASH v1.0.70 — Frozen Axis1 functional reprogramming and HSC ligands
# Source: human v1.9 RNA counts + v1.0.63 frozen donor×UMAP class assignments.
# All original 0.25 classifications kept exactly; no threshold reclassification.
# No reclustering, UMAP rebuilding, original RDS modification, or pseudoreplication tests.

options(stringsAsFactors=FALSE, width=220)
suppressPackageStartupMessages({
  library(SeuratObject)
  library(Matrix)
  library(ggplot2)
})
VERSION <- 'v1.0.70'
ROOT <- '/Volumes/SSD990_uenoy/scRNA_MASLD_MASH_pseudobulk'
DEFAULT_RDS <- file.path(ROOT,'Human_MASH_RDS',
  'Human_MASH_LT1to8_FinalMyeloidAnnotation_v1.9','objects',
  'Human_MASH_LT1to8_FinalMyeloidAnnotation_v1.9.rds')
RDS <- Sys.getenv('HUMAN_MASH_RDS', unset=DEFAULT_RDS)
DEFAULT_OUT <- file.path(ROOT,'Human_MASH_RDS',
  'Human_MASH_Axis1_Functional_HSCLigands_v1.0.70')
OUT <- Sys.getenv('HUMAN_MASH_V170_OUT', unset=DEFAULT_OUT)
TAB <- file.path(OUT,'tables'); FIG <- file.path(OUT,'figures')
PROV <- file.path(OUT,'provenance')
for(d in c(TAB,FIG,PROV)) dir.create(d,recursive=TRUE,showWarnings=FALSE)
args <- grep('^--file=',commandArgs(FALSE),value=TRUE)
SCRIPT_DIR <- if(length(args)==1) dirname(normalizePath(sub('^--file=','',args))) else getwd()
MAP <- file.path(SCRIPT_DIR,'Human_MASH_Axis1_Frozen112_v1.0.63.tsv')
REF69 <- file.path(SCRIPT_DIR,'v1.0.69_AntiMarker_Donor_reference.csv')
if(!file.exists(RDS)) stop('Source RDS not found: ',RDS)
if(!file.exists(MAP)) stop('Frozen class table not found: ',MAP)

nas_map <- c(LT7=0L,LT8=0L,LT5=2L,LT6=2L,LT3=4L,LT4=4L,LT1=6L,LT2=6L)
nas_all <- c(0L,2L,4L,6L)
STATES <- c('Pro-inflammatory','Anti-inflammatory / Resolution',
  'Double-low / Intermediate','Dual-active / Mixed','LAM/TREM2','Unclassified')
PLOT_STATES <- STATES[1:5]
SHORT <- c('Pro-inflammatory'='Pro-inflammatory',
  'Anti-inflammatory / Resolution'='Anti-inflammatory',
  'Double-low / Intermediate'='Double-low',
  'Dual-active / Mixed'='Double-positive',
  'LAM/TREM2'='LAM/TREM2','Unclassified'='Unclassified')
COLORS <- c('Pro-inflammatory'='#DC4C43',
  'Anti-inflammatory / Resolution'='#2877B8',
  'Double-low / Intermediate'='#999999',
  'Dual-active / Mixed'='#9462B9',
  'LAM/TREM2'='#198F7A','Unclassified'='#CFB567')

functional_modules <- list(
  Inflammatory=c('IL1B','TNF','CCL2','NLRP3','CCL3'),
  Resolution_Efferocytosis=c('CD163','MRC1','MERTK','AXL','IL1RN','FOLR2'),
  Lipid_Stress=c('TREM2','GPNMB','LPL','HMOX1','TXNIP','SQSTM1')
)
ligands <- c('SPP1','CDCP1','TGFB1','PDGFA','PDGFB','PDGFC','THBS1')
panel <- do.call(rbind,c(
  lapply(names(functional_modules),function(mod)
    data.frame(Analysis='Functional',Module=mod,Gene=functional_modules[[mod]])),
  list(data.frame(Analysis='HSC_Ligand',Module='HSC_Ligand',Gene=ligands))
))
rownames(panel) <- NULL
if(anyDuplicated(panel$Gene)) stop('Panel has duplicate gene names')

say <- function(...) message('[v1.0.70] ',paste0(...,collapse=''))
write_tbl <- function(df,file) write.csv(df,file.path(TAB,file),row.names=FALSE,na='')
mean_or_na <- function(v) if(!length(v) || all(is.na(v))) NA_real_ else mean(v,na.rm=TRUE)

say('Reading RDS (READ ONLY): ',RDS)
obj <- readRDS(RDS)
meta <- obj[[]]
if(ncol(obj)!=6720L || !identical(rownames(meta),colnames(obj)))
  stop('Human v1.9 RDS 6,720-cell contract failed')
required <- c('sample_v17','NAS_v17','res0_8_cluster_frozen_v18','myeloid_state_FINAL_v19')
if(!all(required %in% colnames(meta)))
  stop('Missing metadata: ',paste(setdiff(required,colnames(meta)),collapse=', '))
if(!'RNA' %in% SeuratObject::Assays(obj)) stop('RNA assay absent')
if(!'counts' %in% SeuratObject::Layers(obj[['RNA']])) stop('RNA counts layer absent')

map <- read.delim(MAP,sep='\t',check.names=FALSE,stringsAsFactors=FALSE)
expected_cols <- c('Donor','NAS','Cluster','Fixed identity','n cells',
  'In frozen Axis1','Final six-state group')
if(!all(expected_cols %in% colnames(map))) stop('Frozen map schema mismatch')
if(nrow(map)!=112L || sum(map[['n cells']])!=6720L) stop('Frozen map count mismatch')
if(anyDuplicated(paste(map$Donor,map$Cluster,sep='|'))) stop('Duplicated frozen units')
if(!setequal(unique(map[['Final six-state group']]),STATES)) stop('Frozen group identity mismatch')

z <- data.frame(Cell=colnames(obj),Donor=as.character(meta$sample_v17),
  NAS=as.integer(as.character(meta$NAS_v17)),
  Cluster=as.integer(as.character(meta$res0_8_cluster_frozen_v18)),
  Fixed_identity=as.character(meta$myeloid_state_FINAL_v19),stringsAsFactors=FALSE)
if(anyNA(z[,c('Donor','NAS','Cluster','Fixed_identity')])) stop('Missing cell metadata')
if(!all(z$Donor %in% names(nas_map)) || any(z$NAS!=nas_map[z$Donor]))
  stop('NAS or donor mismatches')
idx <- match(paste(z$Donor,z$Cluster,sep='|'),paste(map$Donor,map$Cluster,sep='|'))
if(anyNA(idx)) stop('Donor×cluster unit not in frozen map')
if(any(z$NAS!=as.integer(map$NAS[idx]))) stop('NAS mismatch vs map')
if(!identical(z$Fixed_identity,as.character(map[['Fixed identity']][idx])))
  stop('Fixed 5-state identity mismatch vs map')
actual_n <- as.integer(tabulate(idx,nbins=nrow(map)))
if(!identical(actual_n,as.integer(map[['n cells']]))) stop('Per unit counts mismatch')
z$State <- as.character(map[['Final six-state group']][idx])
expected_state_n <- c('Pro-inflammatory'=1144,'Anti-inflammatory / Resolution'=2088,
 'Double-low / Intermediate'=2513,'Dual-active / Mixed'=142,
 'LAM/TREM2'=501,'Unclassified'=332)
actual_state_n <- table(factor(z$State,levels=STATES))
if(!identical(as.integer(actual_state_n),as.integer(expected_state_n[STATES])))
  stop('Original frozen state counts mismatch')
if(sum(map[['In frozen Axis1']]=='YES')!=84L) stop('Frozen-unit eligibility mismatch')

counts <- SeuratObject::GetAssayData(obj,assay='RNA',layer='counts')
if(!identical(colnames(counts),z$Cell)) stop('RNA counts columns out of alignment')
umi <- as.numeric(Matrix::colSums(counts))
if(any(!is.finite(umi)) || any(umi<=0)) stop('Zero/invalid RNA UMI')
panel$Measurable <- panel$Gene %in% rownames(counts)
write_tbl(panel,'00_Panel_and_FeatureAvailability_v1.0.70.csv')
measured <- panel$Gene[panel$Measurable]
missing <- panel$Gene[!panel$Measurable]
if(!all(c('SPP1','PDGFB','THBS1','CD163') %in% measured))
  stop('One or more required genes SPP1/PDGFB/THBS1/CD163 absent from RNA assay')
say('Genes measured ',length(measured),'/',nrow(panel),
   '; missing: ',if(length(missing)) paste(missing,collapse=',') else 'none')

# Construct a complete donor × state × gene grid. A state may have zero captured
# cells in a donor: within-state values are NA (never artificially zero), while
# contribution to all-Mphi counts/frequency is zero.
all_idx <- lapply(names(nas_map),function(d) which(z$Donor==d))
names(all_idx) <- names(nas_map)
state_idx <- lapply(names(nas_map),function(d){
  di <- all_idx[[d]]; tmp <- lapply(STATES,function(s) di[z$State[di]==s]);
  names(tmp) <- STATES; tmp
})
names(state_idx) <- names(nas_map)

# Base composition and library QC; output is independent of marker presence.
base <- do.call(rbind,lapply(names(nas_map),function(d){
 di <- all_idx[[d]]
 do.call(rbind,lapply(STATES,function(s){
  ii <- state_idx[[d]][[s]]
  data.frame(Donor=d,NAS=nas_map[[d]],State=s,
    State_short=SHORT[[s]],All_Mphi_n=length(di),State_n=length(ii),
    State_pct_all_Mphi=100*length(ii)/length(di),
    Median_RNA_UMI=if(length(ii)) median(umi[ii]) else NA_real_,
    Median_RNA_genes_detected=NA_real_, stringsAsFactors=FALSE)
 }))
}))
for(i in seq_len(nrow(base))){
 d<-base$Donor[i]; s<-base$State[i]; ii<-state_idx[[d]][[s]]
 if(length(ii)) base$Median_RNA_genes_detected[i] <- median(as.numeric(Matrix::colSums(counts[,ii,drop=FALSE]>0)))
}
write_tbl(base,'01_Donor_State_Composition_v1.0.70.csv')

base_mean <- do.call(rbind,lapply(nas_all,function(nas){
 do.call(rbind,lapply(STATES,function(st){
  a<-base[base$NAS==nas & base$State==st,,drop=FALSE]
  data.frame(NAS=nas,State=st,State_short=SHORT[[st]],
    Donors=length(unique(a$Donor)),
    Mean_pct_all_Mphi=mean(a$State_pct_all_Mphi),
    Min_donor_pct=min(a$State_pct_all_Mphi),Max_donor_pct=max(a$State_pct_all_Mphi),
    stringsAsFactors=FALSE)
 }))
}))
write_tbl(base_mean,'02_NAS_State_Composition_v1.0.70.csv')

# Main RNA metrics. All per-cell values use original RNA counts (not integrated).
# Whole/state CPM here is pseudobulk sum(counts) / sum(total RNA UMI) × 1e6,
# per biological donor; do not equate directly to the historical v1.0.13 CPM.
res <- vector('list',length(measured)*length(nas_map)*length(STATES))
whole_res <- vector('list',length(measured)*length(nas_map))
cluster_res <- vector('list',length(measured)*nrow(map))
r<-0L; w<-0L; k<-0L
for(gene in measured){
 x <- as.numeric(counts[gene,,drop=TRUE])
 positivity <- x>0
 for(d in names(nas_map)){
   di <- all_idx[[d]]
   x_all <- sum(x[di]); umi_all <- sum(umi[di]); all_n <- length(di)
   w<-w+1L
   whole_res[[w]] <- data.frame(Donor=d,NAS=nas_map[[d]],Gene=gene,
     All_Mphi_n=all_n,All_GeneRawCount=x_all,All_TotalRNA_UMI=umi_all,
     Whole_Mphi_Pseudobulk_CPM=1e6*x_all/umi_all,
     Whole_Mphi_RNApositive_pct=100*sum(positivity[di])/all_n,
     stringsAsFactors=FALSE)
   for(st in STATES){
     ii <- state_idx[[d]][[st]]; ns <- length(ii)
     gx <- sum(x[ii]); npos <- sum(positivity[ii])
     r<-r+1L
     res[[r]] <- data.frame(Donor=d,NAS=nas_map[[d]],State=st,
       State_short=SHORT[[st]],Gene=gene,
       Analysis=panel$Analysis[match(gene,panel$Gene)],
       Module=panel$Module[match(gene,panel$Gene)],
       All_Mphi_n=all_n,State_n=ns,Marker_positive_n=npos,
       State_pct_all_Mphi=100*ns/all_n,
       Marker_positive_pct_all_Mphi=100*npos/all_n,
       Marker_positive_pct_within_State=if(ns) 100*npos/ns else NA_real_,
       Mean_log1p_CP10k_within_State=if(ns) mean(log1p(10000*x[ii]/umi[ii])) else NA_real_,
       Pseudobulk_CPM_within_State=if(ns) 1e6*gx/sum(umi[ii]) else NA_real_,
       State_GeneRawCount=gx,
       State_TotalRNA_UMI=sum(umi[ii]),
       State_CPM_Contribution_to_Whole=1e6*gx/umi_all,
       State_RNA_Burden_Pct=if(x_all>0) 100*gx/x_all else NA_real_,
       Whole_Mphi_Pseudobulk_CPM=1e6*x_all/umi_all,
       stringsAsFactors=FALSE)
   }
 }
 # UMAP-cluster-level RNA expression; controls within-state changes driven by
 # changes in the mix of constituent res0.8 clusters across NAS.
 for(u in seq_len(nrow(map))){
   ii <- which(idx==u); row <- map[u,,drop=FALSE]
   k<-k+1L
   cluster_res[[k]] <- data.frame(Donor=row$Donor,NAS=as.integer(row$NAS),
     Cluster=as.integer(row$Cluster),State=as.character(row[['Final six-state group']]),
     Gene=gene,n_cells=length(ii),RNA_positive_n=sum(positivity[ii]),
     RNA_positive_pct=100*mean(positivity[ii]),
     Mean_log1p_CP10k=mean(log1p(10000*x[ii]/umi[ii])),
     Pseudobulk_CPM=1e6*sum(x[ii])/sum(umi[ii]),
     Gene_RawCount=sum(x[ii]),stringsAsFactors=FALSE)
 }
}
donor <- do.call(rbind,res); whole <- do.call(rbind,whole_res)
cluster_gene <- do.call(rbind,cluster_res)
rownames(donor)<-NULL;rownames(whole)<-NULL;rownames(cluster_gene)<-NULL
# No missing values in within-state values for non-empty states; zero-cell units must be NA.
if(any(donor$State_n>0 & is.na(donor$Mean_log1p_CP10k_within_State)))
  stop('Missing expression for a present cell state')
write_tbl(donor,'03_Donor_State_Gene_Expression_v1.0.70.csv')
write_tbl(cluster_gene,'04_Donor_UMAPCluster_Gene_Expression_v1.0.70.csv')
write_tbl(whole,'05_WholeMphi_Donor_Gene_Expression_v1.0.70.csv')

# Stage summaries: donor-equal means. Within-state means condition on donors
# having >0 cells; n_donors_present reported explicitly. All-Mphi percentages
# and RNA burdens include both donors (zeros are true when state absent).
metrics <- c('State_pct_all_Mphi','Marker_positive_pct_all_Mphi',
  'Marker_positive_pct_within_State','Mean_log1p_CP10k_within_State',
  'Pseudobulk_CPM_within_State','State_CPM_Contribution_to_Whole',
  'State_RNA_Burden_Pct')
stage <- do.call(rbind,lapply(nas_all,function(nas){
  do.call(rbind,lapply(STATES,function(st){
    do.call(rbind,lapply(measured,function(g){
      a<-donor[donor$NAS==nas & donor$State==st & donor$Gene==g,,drop=FALSE]
      if(nrow(a)!=2L) stop('Incomplete NAS×state×gene donor rows')
      o<-data.frame(NAS=nas,State=st,State_short=SHORT[[st]],Gene=g,
        Analysis=a$Analysis[1],Module=a$Module[1],n_donors=2L,
        n_donors_state_present=sum(a$State_n>0),
        n_donors_gene_captured=sum(!is.na(a$State_RNA_Burden_Pct)),
        Mean_state_n=mean(a$State_n),stringsAsFactors=FALSE)
      for(m in metrics) o[[m]] <- mean_or_na(a[[m]])
      o
    }))
  }))
}))
rownames(stage)<-NULL
write_tbl(stage,'06_NAS_State_Gene_DonorEqual_v1.0.70.csv')

whole_stage <- do.call(rbind,lapply(nas_all,function(nas){
  do.call(rbind,lapply(measured,function(g){
   a<-whole[whole$NAS==nas & whole$Gene==g,,drop=FALSE]
   data.frame(NAS=nas,Gene=g,n_donors=nrow(a),
     Whole_Mphi_CPM_DonorMean=mean(a$Whole_Mphi_Pseudobulk_CPM),
     Whole_Mphi_RNApositive_DonorMean_pct=mean(a$Whole_Mphi_RNApositive_pct),
     Donor_min_CPM=min(a$Whole_Mphi_Pseudobulk_CPM),
     Donor_max_CPM=max(a$Whole_Mphi_Pseudobulk_CPM),
     stringsAsFactors=FALSE)
  }))
}))
write_tbl(whole_stage,'07_NAS_WholeMphi_Gene_DonorEqual_v1.0.70.csv')

# Verify decomposition (six non-overlapping states, 100% of captured Mphi).
for(d in names(nas_map)) for(g in measured){
 aa <- donor[donor$Donor==d & donor$Gene==g,,drop=FALSE]
 wh <- whole[whole$Donor==d & whole$Gene==g,,drop=FALSE]
 if(nrow(aa)!=length(STATES) || nrow(wh)!=1L ||
    sum(aa$State_n)!=wh$All_Mphi_n ||
    sum(aa$State_GeneRawCount)!=wh$All_GeneRawCount ||
    abs(sum(aa$State_CPM_Contribution_to_Whole)-wh$Whole_Mphi_Pseudobulk_CPM)>1e-8)
   stop('RNA composition/decomposition failed for ',d,' ',g)
 if(wh$All_GeneRawCount>0 && abs(sum(aa$State_RNA_Burden_Pct)-100)>1e-7)
   stop('RNA burden fractions not 100%: ',d,' ',g)
}

# Cross-audit independently completed v1.0.69 Anti-inflammatory marker analysis.
# Markers absent from this v1.0.70 panel are not cross-checked.
reference_qa <- data.frame(Gene=character(),Donor=character(),
  Ref_positive=integer(),Current_positive=integer(),PASS=logical())
if(file.exists(REF69)){
  ref <- read.csv(REF69,check.names=FALSE,stringsAsFactors=FALSE)
  ref <- ref[ref$Gene %in% measured,,drop=FALSE]
  target <- donor[donor$State=='Anti-inflammatory / Resolution',,
                  drop=FALSE]
  ix <- match(paste(ref$Donor,ref$Gene),paste(target$Donor,target$Gene))
  if(anyNA(ix)) stop('v1.0.69 cross-reference missing donor×gene')
  reference_qa <- data.frame(Gene=ref$Gene,Donor=ref$Donor,
    Ref_positive=ref$Marker_RNApositive_Anti_n,
    Current_positive=target$Marker_positive_n[ix],
    PASS=ref$Marker_RNApositive_Anti_n==target$Marker_positive_n[ix])
  if(any(!reference_qa$PASS)) stop('Cross-audit vs successful v1.0.69 FAILED')
}
write_tbl(reference_qa,'08_v1.0.69_AntiMarker_CrossAudit_v1.0.70.csv')

# Plotting
caption <- paste('Human frozen v1.0.63 Axis1 t=0.25; 8 donors (n=2/NAS).',
 'RNA signal only; donor-equal means; no secretion or causal inference.')
make_dot <- function(analysis,nas_set){
 a <- stage[stage$Analysis==analysis & stage$NAS %in% nas_set &
   stage$State %in% PLOT_STATES & stage$n_donors_state_present>0,,drop=FALSE]
 if(!nrow(a)) return(invisible(NULL))
 # Gene-wise z is for display only; original mean expression preserved in tables.
 a$GeneZ <- NA_real_
 for(g in unique(a$Gene)){
   ii <- which(a$Gene==g & is.finite(a$Mean_log1p_CP10k_within_State))
   v <- a$Mean_log1p_CP10k_within_State[ii]
   a$GeneZ[ii] <- if(length(ii)>1 && sd(v)>0) (v-mean(v))/sd(v) else 0
 }
 a$GeneZ <- pmax(-2,pmin(2,a$GeneZ))
 a$State_short <- factor(a$State_short,levels=unname(SHORT[PLOT_STATES]))
 a$Gene <- factor(a$Gene,levels=rev(panel$Gene[panel$Analysis==analysis]))
 a$NAS <- factor(a$NAS,levels=nas_set)
 p<-ggplot(a,aes(x=State_short,y=Gene))+
   geom_point(aes(size=Marker_positive_pct_within_State,color=GeneZ),alpha=.91)+
   facet_grid(~NAS)+
   scale_size_continuous(name='RNA+ within state (%)',limits=c(0,100),range=c(0.6,7))+
   scale_color_gradient2(low='#3466A4',mid='#F1F1F1',high='#C64737',
     midpoint=0,limits=c(-2,2),name='Expression\n(gene-wise z)')+
   labs(title=if(analysis=='Functional')
     'Functional marker programs by frozen Axis1 state and NAS' else
     'HSC-associated ligand RNA by frozen Axis1 state and NAS',
     subtitle=paste('NAS',paste(nas_set,collapse='/'),
                    '| dot size=within-state RNA+; color=donor-equal gene-wise centered expression'),
     x=NULL,y=NULL,caption=paste(caption,'Empty groups omitted; see donor-count tables.'))+
   theme_minimal(base_size=10)+
   theme(axis.text.x=element_text(angle=55,hjust=1,vjust=1),
     panel.grid.minor=element_blank(),
     strip.text=element_text(face='bold'),plot.title=element_text(face='bold'),
     plot.caption=element_text(size=7))
 fn<-file.path(FIG,paste0('01_DotPlot_',analysis,'_NAS',paste(nas_set,collapse=''),'.pdf'))
 ggsave(fn,p,width=if(length(nas_set)==4) 17 else 13,height=if(analysis=='Functional') 9.8 else 5.9)
 invisible(fn)
}

make_ligand_lines <- function(nas_set,metric,kind){
 a <- stage[stage$Analysis=='HSC_Ligand' & stage$State %in% PLOT_STATES &
   stage$NAS %in% nas_set,,drop=FALSE]
 d <- donor[donor$Analysis=='HSC_Ligand' & donor$State %in% PLOT_STATES &
   donor$NAS %in% nas_set,,drop=FALSE]
 # Treat absent donor state as NA rather than a zero within-state score.
 if(metric %in% c('Marker_positive_pct_within_State',
                   'Pseudobulk_CPM_within_State')){
   d <- d[d$State_n>0,,drop=FALSE]
 }
 p <- ggplot() +
    geom_line(data=a,aes(x=NAS,y=.data[[metric]],color=State,group=State),linewidth=.8,na.rm=TRUE)+
    geom_point(data=a,aes(x=NAS,y=.data[[metric]],color=State),size=2.1,na.rm=TRUE)+
    geom_point(data=d,aes(x=NAS,y=.data[[metric]],color=State),
       size=1.2,alpha=.35,position=position_jitter(width=.055,height=0,seed=20261202),na.rm=TRUE)+
    facet_wrap(~Gene,scales='free_y',ncol=3)+
    scale_color_manual(values=COLORS[PLOT_STATES],drop=FALSE)+
    scale_x_continuous(breaks=nas_set)+
    labs(title=paste('HSC ligands |',kind,'| NAS',paste(nas_set,collapse='/')),
      subtitle='Solid lines=NAS donor-equal means; small points=individual donors',
      x='NAS',y=if(metric=='Pseudobulk_CPM_within_State')
        'Within-state pseudobulk CPM' else if(metric=='Marker_positive_pct_within_State')
        'RNA+ / within-state Mphi (%)' else if(metric=='Marker_positive_pct_all_Mphi')
        'RNA+ state cells / all Mphi (%)' else 'Gene RNA burden by state (%)',
      color='Frozen Axis1 state',caption=caption)+
    theme_classic(base_size=10)+
    theme(plot.title=element_text(face='bold'),plot.caption=element_text(size=7),
          strip.text=element_text(face='bold'))
 fn<-file.path(FIG,paste0('02_Ligand_',kind,'_NAS',paste(nas_set,collapse=''),'.pdf'))
 ggsave(fn,p,width=15,height=9.5)
 invisible(fn)
}

plot_source_burden <- function(nas_set){
 a <- stage[stage$Analysis=='HSC_Ligand' & stage$NAS %in% nas_set,,drop=FALSE]
 a$State <- factor(a$State,levels=STATES)
 p<-ggplot(a,aes(x=factor(NAS,levels=nas_set),
                 y=State_RNA_Burden_Pct,fill=State))+
   geom_col(width=.75,na.rm=TRUE)+facet_wrap(~Gene,ncol=3)+
   scale_fill_manual(values=COLORS,drop=FALSE)+
   coord_cartesian(ylim=c(0,100))+
   labs(title='Share of whole-Mphi ligand RNA counts by frozen state',
     subtitle=paste('NAS',paste(nas_set,collapse='/'),
         '| RNA fractions first calculated within donors, then averaged equally'),
     x='NAS',y='Share of whole-Mphi gene RNA counts (%)',fill='Frozen state',
     caption=paste(caption,'Includes Unclassified for denominator closure.'))+
   theme_classic(base_size=10)+theme(plot.title=element_text(face='bold'),
      plot.caption=element_text(size=7))
 fn<-file.path(FIG,paste0('03_Ligand_SourceBurden_NAS',paste(nas_set,collapse=''),'.pdf'))
 ggsave(fn,p,width=15,height=9.5)
 invisible(fn)
}

plot_whole <- function(nas_set){
 a<-whole_stage[whole_stage$Gene %in% ligands & whole_stage$NAS %in% nas_set,,drop=FALSE]
 d<-whole[whole$Gene %in% ligands & whole$NAS %in% nas_set,,drop=FALSE]
 p<-ggplot()+
  geom_line(data=a,aes(x=NAS,y=Whole_Mphi_CPM_DonorMean),linewidth=.85,color='#202020')+
  geom_point(data=a,aes(x=NAS,y=Whole_Mphi_CPM_DonorMean),size=2.3,color='#202020')+
  geom_point(data=d,aes(x=NAS,y=Whole_Mphi_Pseudobulk_CPM),size=1.7,alpha=.5,
       color='#2877B8',position=position_jitter(width=.045,height=0,seed=20261202))+
  facet_wrap(~Gene,ncol=3,scales='free_y')+
  scale_x_continuous(breaks=nas_set)+
  labs(title='Whole-Mphi HSC-associated ligand RNA across NAS',
    subtitle='Original v1.9 RNA; per-donor pseudobulk CPM, not historical v1.0.13 CPM',
    x='NAS',y='Whole-Mphi pseudobulk CPM',caption=caption)+
  theme_classic(base_size=10)+theme(plot.title=element_text(face='bold'),
    plot.caption=element_text(size=7))
 fn<-file.path(FIG,paste0('04_Ligand_WholeMphi_CPM_NAS',paste(nas_set,collapse=''),'.pdf'))
 ggsave(fn,p,width=15,height=9.5)
 invisible(fn)
}

plot_composition <- function(nas_set){
 a<-base_mean[base_mean$NAS %in% nas_set & base_mean$State %in% PLOT_STATES,,drop=FALSE]
 d<-base[base$NAS %in% nas_set & base$State %in% PLOT_STATES,,drop=FALSE]
 p<-ggplot()+
  geom_line(data=a,aes(x=NAS,y=Mean_pct_all_Mphi,color=State),linewidth=.9)+
  geom_point(data=a,aes(x=NAS,y=Mean_pct_all_Mphi,color=State),size=2.3)+
  geom_point(data=d,aes(x=NAS,y=State_pct_all_Mphi,color=State),
       size=1.5,alpha=.45,position=position_jitter(width=.06,height=0,seed=20261202))+
  scale_color_manual(values=COLORS[PLOT_STATES],drop=FALSE)+
  scale_x_continuous(breaks=nas_set)+
  labs(title='Frozen Axis1 functional-state composition across NAS',
    x='NAS',y='State cells / all Mphi (%)',color='Functional state',caption=caption)+
  theme_classic(base_size=11)
 fn<-file.path(FIG,paste0('00_Frozen_Composition_NAS',paste(nas_set,collapse=''),'.pdf'))
 ggsave(fn,p,width=10,height=6)
 invisible(fn)
}

for(ns in list(c(0L,2L,4L,6L),c(0L,4L,6L))){
 plot_composition(ns)
 make_dot('Functional',ns)
 make_dot('HSC_Ligand',ns)
 make_ligand_lines(ns,'Pseudobulk_CPM_within_State','WithinState_CPM')
 make_ligand_lines(ns,'Marker_positive_pct_within_State','WithinState_RNApositive')
 make_ligand_lines(ns,'Marker_positive_pct_all_Mphi','AllMphi_RNApositiveFrequency')
 make_ligand_lines(ns,'State_RNA_Burden_Pct','Gene_RNA_Burden')
 plot_source_burden(ns)
 plot_whole(ns)
}

# QA and provenance, deliberately separate from biological significance.
qa <- data.frame(
 Check=c('Total captured Mphi','Donors','Frozen donor×cluster units',
  'Original frozen Anti-inflammatory cells','Original LAM cells',
  'Original Unclassified cells','Measured features','Donor×state×gene output rows',
  'All donor×gene raw RNA contributions sum to original RNA',
  'Prior v1.0.69 Anti marker cross audit','NAS sample count exactly 2',
  'No new cells or classes'),
 Observed=c(nrow(z),length(unique(z$Donor)),nrow(map),
  sum(z$State=='Anti-inflammatory / Resolution'),sum(z$State=='LAM/TREM2'),
  sum(z$State=='Unclassified'),length(measured),nrow(donor),
  TRUE,if(nrow(reference_qa)) all(reference_qa$PASS) else NA,
  all(table(factor(nas_map,levels=nas_all))==2),
  setequal(unique(z$State),STATES)),
 Expected=c(6720,8,112,2088,501,332,length(measured),
   length(measured)*length(nas_map)*length(STATES),TRUE,
   if(nrow(reference_qa)) TRUE else NA,TRUE,TRUE),
 stringsAsFactors=FALSE)
qa$Status <- ifelse(is.na(qa$Observed), 'NOT_CHECKED',
                   ifelse(as.character(qa$Observed)==as.character(qa$Expected),'PASS','FAIL'))
write_tbl(qa,'09_QA_v1.0.70.csv')
if(any(qa$Status=='FAIL')) stop('QA FAILURE: ',paste(qa$Check[qa$Status=='FAIL'],collapse='; '))

# Optional Excel tables: edit-friendly underlying tables, not embedded charts.
if(requireNamespace('openxlsx',quietly=TRUE)){
  xl<-openxlsx::createWorkbook()
  tables<-list('Panel'=panel,'Composition'=base_mean,'WholeMphi_NAS'=whole_stage,
    'StateGene_NAS'=stage,'StateGene_Donor'=donor,
    'UMAPCluster_Gene'=cluster_gene,'SourceQA'=qa)
  for(nm in names(tables)){
    openxlsx::addWorksheet(xl,nm)
    openxlsx::writeData(xl,nm,tables[[nm]])
    openxlsx::freezePane(xl,nm,firstRow=TRUE)
  }
  openxlsx::saveWorkbook(xl,file.path(OUT,
    'Human_MASH_Axis1_Functional_HSCLigands_v1.0.70_tables.xlsx'),overwrite=TRUE)
} else if(requireNamespace('writexl',quietly=TRUE)){
  writexl::write_xlsx(list(Panel=panel,Composition=base_mean,
    WholeMphi_NAS=whole_stage,StateGene_NAS=stage,
    StateGene_Donor=donor,UMAPCluster_Gene=cluster_gene,QA=qa),
    path=file.path(OUT,'Human_MASH_Axis1_Functional_HSCLigands_v1.0.70_tables.xlsx'))
}

writeLines(capture.output(sessionInfo()),file.path(PROV,'sessionInfo_v1.0.70.txt'))
writeLines(c('STATUS: SUCCESS','VERSION: v1.0.70',
   paste('RDS (READ ONLY):',RDS),paste('MAP:',MAP),
   'Frozen v1.0.63 Original t=0.25 classes used as assigned, not recalculated',
   '6,720 myeloid cells; 8 donors; n=2 per NAS; 112 donor×cluster units',
   paste('Measured genes:',paste(measured,collapse=',')),
   paste('Unavailable genes:',if(length(missing)) paste(missing,collapse=',') else 'none'),
   'Donor-equal means; no inferential p values',
   'Gene RNA counts fraction is NOT protein secretion nor direct HSC activation',
   'Zero-cell state within-state expression is NA; all-Mphi contribution is zero',
   'DotPlot color is gene-wise centered display z; use original expression tables for claims',
   'No source RDS modified; no cluster relabeling',
   paste('Output:',OUT)),file.path(PROV,'SUCCESS.txt'))
say('STATUS: SUCCESS | output: ',OUT)
say('Please upload tables/03_Donor_State_Gene_Expression_v1.0.70.csv, ',
  'tables/06_NAS_State_Gene_DonorEqual_v1.0.70.csv, ',
  'tables/07_NAS_WholeMphi_Gene_DonorEqual_v1.0.70.csv, ',
  'tables/09_QA_v1.0.70.csv (or optional xlsx).')
