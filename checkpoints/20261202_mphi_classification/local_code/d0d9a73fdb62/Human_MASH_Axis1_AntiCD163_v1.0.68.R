#!/usr/bin/env Rscript
# Human MASH v1.0.63 Frozen Axis1 Anti-inflammatory × CD163 RNA positivity
# Version v1.0.68 | Source RDS read-only, no reclustering or threshold change
# Detection = original RNA counts > 0 (transcript-positive, NOT surface protein)
# Biological unit = donor; NAS means = two donors equally weighted

options(stringsAsFactors = FALSE, width = 180)
suppressPackageStartupMessages({
  library(SeuratObject)
  library(Matrix)
  library(ggplot2)
})

VERSION <- "v1.0.68"
ROOT <- "/Volumes/SSD990_uenoy/scRNA_MASLD_MASH_pseudobulk"
RDS <- file.path(ROOT, "Human_MASH_RDS", "Human_MASH_LT1to8_FinalMyeloidAnnotation_v1.9",
                 "objects", "Human_MASH_LT1to8_FinalMyeloidAnnotation_v1.9.rds")
OUT <- file.path(ROOT, "Human_MASH_RDS",
                 "Human_MASH_Mphi_Axis1_AntiCD163_Positive_", VERSION)
TAB <- file.path(OUT, "tables")
FIG <- file.path(OUT, "figures")
PROV <- file.path(OUT, "provenance")
for (dd in c(TAB, FIG, PROV)) dir.create(dd, recursive = TRUE, showWarnings = FALSE)

script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
SCRIPT_DIR <- if (length(script_arg) == 1L) dirname(normalizePath(sub("^--file=", "", script_arg))) else getwd()
MAP <- file.path(SCRIPT_DIR, "Human_MASH_Axis1_Frozen112_v1.0.63.tsv")
stopifnot(file.exists(RDS), file.exists(MAP))

message("[v1.0.68] Reading original RDS (read-only): ", RDS)
obj <- readRDS(RDS)
stopifnot(ncol(obj) == 6720L)
meta <- obj[[]]
stopifnot(identical(rownames(meta), colnames(obj)))
req <- c("sample_v17", "NAS_v17", "res0_8_cluster_frozen_v18", "myeloid_state_FINAL_v19")
stopifnot(all(req %in% names(meta)))
stopifnot("RNA" %in% names(obj@assays))
stopifnot("counts" %in% SeuratObject::Layers(obj[["RNA"]]))

annotation <- read.delim(MAP, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(nrow(annotation) == 112L, sum(annotation[['n cells']]) == 6720L)
stopifnot(sum(annotation[['n cells']][annotation[['Final six-state group']] == "Anti-inflammatory / Resolution"]) == 2088L)
stopifnot(!anyDuplicated(paste(annotation$Donor, annotation$Cluster, sep = "_")))

z <- data.frame(
  Cell = colnames(obj),
  Donor = as.character(meta$sample_v17),
  NAS = suppressWarnings(as.integer(as.character(meta$NAS_v17))),
  Cluster = suppressWarnings(as.integer(as.character(meta$res0_8_cluster_frozen_v18))),
  Fixed_identity = as.character(meta$myeloid_state_FINAL_v19),
  stringsAsFactors = FALSE
)
stopifnot(!anyNA(z$Donor), !anyNA(z$NAS), !anyNA(z$Cluster))
lookup_keys <- paste(annotation$Donor, annotation$Cluster, sep = "_")
idx <- match(paste(z$Donor, z$Cluster, sep = "_"), lookup_keys)
if (anyNA(idx)) stop("RDS contains donor × cluster units absent from v1.0.63 frozen mapping")
z$State <- annotation[['Final six-state group']][idx]
if (!identical(as.integer(z$NAS), as.integer(annotation$NAS[idx]))) stop("NAS mismatch against workbook")
if (!identical(as.character(z$Fixed_identity), as.character(annotation[['Fixed identity']][idx]))) {
  stop("Identity mismatch against frozen mapping; check input RDS")
}

# QA: all 112 donor×cluster counts must match exactly, not just donor totals.
actual_unit <- as.integer(table(factor(idx, levels = seq_len(nrow(annotation)))))
if (!identical(actual_unit, as.integer(annotation[['n cells']]))) {
  bad <- which(actual_unit != as.integer(annotation[['n cells']]))
  stop("Exact donor × cluster cell count mismatch in ", length(bad), " units. First: ", bad[1])
}
stopifnot(sum(z$State == "Anti-inflammatory / Resolution") == 2088L)

counts <- SeuratObject::GetAssayData(obj, assay = "RNA", layer = "counts")
if (!"CD163" %in% rownames(counts)) stop("CD163 feature missing from original RNA counts")
if (!identical(colnames(counts), z$Cell)) stop("RNA count-column order does not match cells")
z$CD163_count <- as.numeric(counts["CD163", , drop = TRUE])
if (anyNA(z$CD163_count) || any(z$CD163_count < 0)) stop("Invalid CD163 counts")
z$CD163_RNA_pos <- z$CD163_count > 0
z$Anti <- z$State == "Anti-inflammatory / Resolution"
z$Anti_CD163_pos <- z$Anti & z$CD163_RNA_pos

nas_map <- c(LT7=0L, LT8=0L, LT5=2L, LT6=2L, LT3=4L, LT4=4L, LT1=6L, LT2=6L)
stopifnot(length(unique(z$Donor)) == 8L)
stopifnot(all(z$Donor %in% names(nas_map)))
stopifnot(all(z$NAS == unname(nas_map[z$Donor])))

# Donor equal: per-donor calculations FIRST; then mean percentages by NAS.
donors <- names(nas_map)
donor_df <- do.call(rbind, lapply(donors, function(id) {
  d <- z[z$Donor == id, , drop = FALSE]
  n_anti <- sum(d$Anti)
  n_pos <- sum(d$Anti_CD163_pos)
  data.frame(Donor=id, NAS=nas_map[[id]], All_Mphi_n=nrow(d),
             Anti_n=n_anti, Anti_CD163_RNA_positive_n=n_pos,
             Anti_CD163_RNA_negative_n=n_anti-n_pos,
             Anti_fraction_all_Mphi_pct=100*n_anti/nrow(d),
             CD163_positive_within_Anti_pct=if (n_anti) 100*n_pos/n_anti else NA_real_,
             Anti_CD163_positive_all_Mphi_pct=100*n_pos/nrow(d),
             stringsAsFactors=FALSE)
}))
rownames(donor_df) <- NULL
donor_df <- donor_df[order(donor_df$NAS, donor_df$Donor),,drop=FALSE]

vars <- c("CD163_positive_within_Anti_pct", "Anti_CD163_positive_all_Mphi_pct",
          "Anti_fraction_all_Mphi_pct")
stage <- do.call(rbind, lapply(sort(unique(donor_df$NAS)), function(nas) {
  dd <- donor_df[donor_df$NAS == nas,,drop=FALSE]
  data.frame(NAS=nas, n_donors=nrow(dd),
             CD163_positive_within_Anti_pct=mean(dd$CD163_positive_within_Anti_pct),
             Anti_CD163_positive_all_Mphi_pct=mean(dd$Anti_CD163_positive_all_Mphi_pct),
             Anti_fraction_all_Mphi_pct=mean(dd$Anti_fraction_all_Mphi_pct),
             stringsAsFactors=FALSE)
}))

# Capture donor×cluster contribution to CD163+ Anti subset, including zeros.
anti <- z[z$Anti,,drop=FALSE]
cluster_summary <- do.call(rbind, lapply(seq_len(nrow(annotation)), function(i) {
  if (annotation[['Final six-state group']][i] != "Anti-inflammatory / Resolution") return(NULL)
  d <- anti[anti$Donor == annotation$Donor[i] & anti$Cluster == annotation$Cluster[i],,drop=FALSE]
  data.frame(Donor=annotation$Donor[i], NAS=annotation$NAS[i],
             Cluster=annotation$Cluster[i], Fixed_identity=annotation[['Fixed identity']][i],
             Anti_n=nrow(d), Anti_CD163_positive_n=sum(d$CD163_RNA_pos),
             CD163_positive_within_cluster_pct=100*mean(d$CD163_RNA_pos),
             stringsAsFactors=FALSE)
}))

# Data/QC outputs
write.csv(donor_df, file.path(TAB,"01_CD163_Anti_DonorLevel_v1.0.68.csv"), row.names=FALSE)
write.csv(stage, file.path(TAB,"02_CD163_Anti_NAS_DonorEqual_v1.0.68.csv"), row.names=FALSE)
write.csv(cluster_summary, file.path(TAB,"03_CD163_Anti_DonorCluster_v1.0.68.csv"), row.names=FALSE)
write.csv(data.frame(annotation, RDS_count=actual_unit, Check=ifelse(actual_unit==annotation[['n cells']],"PASS","FAIL")),
          file.path(TAB,"04_Frozen112_ExactMapping_QA_v1.0.68.csv"), row.names=FALSE)
qa <- data.frame(Check=c("RDS cells", "Frozen mapping units", "Frozen total cells", "Anti-inflammatory cells", "CD163 feature", "Donor sample counts", "NAS donor counts"),
                 Observed=c(nrow(z),nrow(annotation),sum(annotation[['n cells']]),sum(z$Anti),"PRESENT",nrow(donor_df),paste(table(donor_df$NAS),collapse="/")),
                 Expected=c("6720","112","6720","2088","PRESENT","8","2/2/2/2"),
                 stringsAsFactors=FALSE)
qa$PASS <- qa$Observed == qa$Expected
if(!all(qa$PASS)) stop("QA failed; review source: ", paste(qa$Check[!qa$PASS],collapse=", "))
write.csv(qa,file.path(TAB,"05_QA_v1.0.68.csv"),row.names=FALSE)

# Plot: donor points and donor-equal NAS mean connected by line.
plot_metric <- function(metric, label, subset_nas, fname, title) {
  dn <- donor_df[donor_df$NAS %in% subset_nas,,drop=FALSE]
  sm <- stage[stage$NAS %in% subset_nas,,drop=FALSE]
  p <- ggplot() +
    geom_line(data=sm,aes(x=NAS,y=.data[[metric]]),color="#1261A0",linewidth=0.9) +
    geom_point(data=sm,aes(x=NAS,y=.data[[metric]]),color="#1261A0",size=3) +
    geom_point(data=dn,aes(x=NAS,y=.data[[metric]]),color="#252525",alpha=0.7,size=1.9,
               position=position_jitter(width=0.065,height=0,seed=20261202)) +
    scale_x_continuous(breaks=subset_nas,limits=c(min(subset_nas)-0.45,max(subset_nas)+0.45)) +
    labs(title=title,subtitle="Human v1.0.63 Frozen Axis1 (t=0.25); n=2 biological donors per NAS; individual donor dots",
         x="NAS", y=label, caption="CD163 RNA positive = original RNA counts > 0; descriptive only") +
    theme_classic(base_size=12) +
    theme(plot.title=element_text(face="bold"),plot.caption=element_text(size=8))
  ggsave(file.path(FIG,fname), p, width=8.0, height=5.0, units="in")
  invisible(p)
}
for (nas_set in list(c(0,2,4,6),c(0,4,6))) {
  tag <- paste0("NAS",paste(nas_set,collapse=""))
  plot_metric("CD163_positive_within_Anti_pct", "CD163 RNA+ / Anti-inflammatory MΦ (%)",nas_set,
              paste0("01_Within_Anti_CD163_Pos_",tag,".pdf"),
              "CD163-positive fraction WITHIN Anti-inflammatory MΦ")
  plot_metric("Anti_CD163_positive_all_Mphi_pct", "CD163+ Anti-inflammatory MΦ / all MΦ (%)",nas_set,
              paste0("02_AllMphi_Anti_CD163_Pos_",tag,".pdf"),
              "CD163-positive Anti-inflammatory MΦ among all MΦ")
  plot_metric("Anti_fraction_all_Mphi_pct", "Anti-inflammatory MΦ / all MΦ (%)",nas_set,
              paste0("03_Anti_Fraction_Reference_",tag,".pdf"),
              "Frozen Anti-inflammatory MΦ reference frequency")
}

# Optional spreadsheet export of genuine result tables when the R package is available.
if (requireNamespace("openxlsx", quietly=TRUE)) {
  xlsx <- openxlsx::createWorkbook()
  for (nm in c("Donor", "NASMeans", "Cluster", "MappingQA", "QA")) openxlsx::addWorksheet(xlsx,nm)
  openxlsx::writeData(xlsx,"Donor",donor_df)
  openxlsx::writeData(xlsx,"NASMeans",stage)
  openxlsx::writeData(xlsx,"Cluster",cluster_summary)
  openxlsx::writeData(xlsx,"MappingQA",data.frame(annotation,RDS_count=actual_unit))
  openxlsx::writeData(xlsx,"QA",qa)
  openxlsx::saveWorkbook(xlsx,file.path(OUT,"Human_MASH_Axis1_AntiCD163_v1.0.68_tables.xlsx"),overwrite=TRUE)
} else if (requireNamespace("writexl",quietly=TRUE)) {
  writexl::write_xlsx(list(Donor=donor_df,NASMeans=stage,Cluster=cluster_summary,QA=qa),
                      path=file.path(OUT,"Human_MASH_Axis1_AntiCD163_v1.0.68_tables.xlsx"))
}

writeLines(c("STATUS: SUCCESS", paste0("VERSION: ",VERSION), paste0("RDS: ",RDS),
             paste0("MAPPING: ",MAP),"Classification: original Frozen Axis1 v1.0.63 (t=0.25)",
             "CD163 RNA+: raw RNA counts > 0","Biological unit: donor equal per NAS",
             paste0("CD163+ Anti cells: ",sum(z$Anti_CD163_pos)),paste0("OUTPUT: ",OUT)),
           file.path(PROV,"SUCCESS.txt"))
message("[v1.0.68] SUCCESS ", OUT)
message("[v1.0.68] Upload tables/01_CD163_Anti_DonorLevel_v1.0.68.csv if you want an editable Excel chart generated in ChatGPT")
