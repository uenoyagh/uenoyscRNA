#!/bin/bash
set -Eeuo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
ZIP="${1:-$HOME/Downloads/Human_Mouse_Mphi_ExpandedMarkerAudit_v1.0.1_results.zip}"
OUT="${2:-$HERE/reproduced_results}"
test -f "$ZIP"
python3 -c 'import pandas,numpy,scipy,matplotlib; from scipy.optimize import milp'
python3 "$HERE/analysis.py" "$ZIP" "$OUT"
python3 "$HERE/supplement.py" "$ZIP" "$OUT"
open "$OUT"
