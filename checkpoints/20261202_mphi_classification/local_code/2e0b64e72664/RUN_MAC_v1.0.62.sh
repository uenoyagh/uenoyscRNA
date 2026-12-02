#!/usr/bin/env bash
set -Eeuo pipefail
PKG="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$PKG"
echo '[v1.0.62] Verify frozen reference checksum'
shasum -a 256 -c SHA256_INPUTS.txt
echo '[v1.0.62] R script parse check'
Rscript -e 'parse(file=commandArgs(TRUE)[1]);cat("R PARSE OK\n")' "$PKG/Mouse_MASH_Axis1_BatchDetectability_Audit_v1.0.62.R"
echo '[v1.0.62] Execute READ-ONLY RDS assay audit'
Rscript "$PKG/Mouse_MASH_Axis1_BatchDetectability_Audit_v1.0.62.R"
echo '[v1.0.62] COMPLETED'
