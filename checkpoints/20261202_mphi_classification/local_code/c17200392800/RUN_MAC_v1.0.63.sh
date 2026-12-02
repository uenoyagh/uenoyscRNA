#!/usr/bin/env bash
set -Eeuo pipefail
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$DIR"
echo '[Mouse v1.0.63] Checksum verify'
shasum -a 256 -c SHA256_INPUTS.txt
echo '[Mouse v1.0.63] R syntax parse'
Rscript -e 'parse(file=commandArgs(TRUE)[1]);cat("R PARSE OK\n")' "$DIR/Mouse_MASH_Axis1_MatchedControl_Comparability_v1.0.63.R"
echo '[Mouse v1.0.63] Execute read-only RDS analysis'
Rscript "$DIR/Mouse_MASH_Axis1_MatchedControl_Comparability_v1.0.63.R"
echo '[Mouse v1.0.63] ANALYSIS COMPLETED'
