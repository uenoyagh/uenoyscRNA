#!/bin/bash
set -Eeuo pipefail
KIT="$(cd "$(dirname "$0")" && pwd)"
REPO="$HOME/Projects/uenoyscRNA"
SSD="/Volumes/SSD990_uenoy/scRNA_MASLD_MASH_pseudobulk"
test -d "$SSD"
test -d "$REPO/.git"
git -C "$REPO" status --short
python3 "$KIT/prepare.py" "$KIT" "$REPO" "$SSD"
cd "$REPO"
git status --short -- checkpoints/20261202_mphi_classification
printf '\nPreparation only: no git add/commit/push performed. Review expected_file_status.tsv and local_file_inventory.tsv.\n'
