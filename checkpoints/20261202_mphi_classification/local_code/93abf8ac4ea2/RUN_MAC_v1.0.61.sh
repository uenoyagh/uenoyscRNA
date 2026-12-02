#!/usr/bin/env bash
set -Eeuo pipefail
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export MOUSE_MASH_V161_PACKAGE="$DIR"
Rscript "$DIR/Mouse_MASH_Axis1_GeneSource_BatchAudit_v1.0.61.R" "$@"
