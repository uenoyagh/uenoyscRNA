#!/bin/bash
set -Eeuo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="${MASH_ROOT:-/Volumes/SSD990_uenoy/scRNA_MASLD_MASH_pseudobulk}"
H="$ROOT/Human_MASH_RDS/Human_MASH_LT1to8_FinalMyeloidAnnotation_v1.9/objects/Human_MASH_LT1to8_FinalMyeloidAnnotation_v1.9.rds"
M="$ROOT/Mouse_MASH_Mphi_RDS/Mouse_Mphi_PrimaryClean_v5.0/objects/Mouse_MASH_Mphi_PrimaryClean_v5.0.rds"
X="${HUMAN_CROSSWALK:-$HOME/Downloads/Human_MASH_Axis1_SixState_UnclassifiedAudit_v1.0.62_Editable.xlsx}"
OUT="$ROOT/CrossSpecies_MASH_Mphi/Human_Mouse_Mphi_ExpandedMarkerAudit_v1.0.1"
for f in "$H" "$M" "$X" "$HERE/audit.R" "$HERE/human_previous_reference.tsv"; do test -f "$f" || { echo "Missing: $f"; exit 1; }; done
mkdir -p "$OUT"
rm -f "$OUT/SUCCESS.txt"
Rscript -e 'invisible(parse(file=commandArgs(TRUE)[1])); for(p in c("SeuratObject","Matrix","readxl","ggplot2")) stopifnot(requireNamespace(p,quietly=TRUE)); cat("PARSE AND PACKAGE QA PASS\n")' "$HERE/audit.R"
Rscript "$HERE/audit.R" "$H" "$M" "$X" "$HERE/human_previous_reference.tsv" "$OUT" 2>&1 | tee "$OUT/run.log"
test -f "$OUT/SUCCESS.txt"
(cd "$(dirname "$OUT")" && /usr/bin/zip -q -r "$HOME/Downloads/Human_Mouse_Mphi_ExpandedMarkerAudit_v1.0.1_results.zip" "$(basename "$OUT")")
open "$OUT"
