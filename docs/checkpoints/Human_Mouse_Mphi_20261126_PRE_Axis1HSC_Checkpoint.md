# Human–Mouse MASH MΦ manuscript figures and HSC-sender checkpoint — 2026-11-26

**State:** PHASE 1 (remote provenance manifest saved; source-bundle sync on Mac still required). This document is intentionally not a claim that the new R scripts, binary Excel artifacts, or underlying RDS are already in GitHub.

**Remote baseline:** `uenoyagh/uenoyscRNA` default-branch `main` SHA `70106c0a97141a28560c1a1a71e4772507e80c2b`.
**Checkpoint branch:** `checkpoint/human-mouse-mphi-20261126`. The branch protects `main` and excludes unsuccessful/incomplete analyses.

## Canonical figure states (freeze without reclassification)

| Component | Canonical version | State |
|---|---|---|
| Mouse MΦ main figure, 4 states | `Mouse_MASH_Mphi_v1.0.29_FourClass_Axis1_ReframedPanelB_Supp3Class_Editable.xlsx` | FROZEN. Four labels are Core inflammatory, Monocyte-like/Transitional, LAM/TREM2 + Other, Anti-inflammatory/Resolution. 3-class supplementary sensitivity only. |
| Mouse earlier HumanLike axes | `Mouse_MASH_Mphi_HumanLike_v1.0.15p1_FixedAxes_Editable2.xlsx` | HISTORICAL/reference; not the new 4-state main classification. |
| Human paper figure (B1,C1,C2a/b,Axis1/2/3,D1–D3) | `Human_MASH_Mphi_v1.0.53_MouseFigureAligned_Editable.xlsx` | CURRENT FIGURE LAYOUT; do not assume all human/mouse functional definitions match. |
| Human–Mouse within-state figures | `Human_Mouse_Mphi_v1.0.51_Integrated_D1_D2_D3_Editable.xlsx` | Completed D1/D2/D3 editable figures. |
| Human MΦ–HSC ligands (7 genes) | `Human_MASH_Mphi_HSC_SenderAxisCrosswalk_v1.0.54_Editable.xlsx` | COMPLETED; Human donor n=8; Axis1 sample×cluster cross-tab still unresolved. |
| Human Axis1 × 5-state × 7 ligand exact cross-tab | `Human_MASH_Mphi_Axis1_5State_HSC_Ligands_v1.0.55_bundle.zip` | **SCRIPT PREPARED; NOT RUN; NO BIOLOGICAL RESULTS.** |

**Do not substitute** `Human_MASH_Mphi_v1.0.53_AllFigures_Integrated_Editable.xlsx` (not the actual title) for `Human_MASH_Mphi_v1.0.53_MouseFigureAligned_Editable.xlsx`. The older integrated archival file is `Human_MASH_Mphi_v1.0.52_AllFigures_Integrated_Editable.xlsx`.

## RDS input contract (local SSD only; NEVER commit to GitHub)

```
/Volumes/SSD990_uenoy/scRNA_MASLD_MASH_pseudobulk/Human_MASH_RDS/Human_MASH_LT1to8_FinalMyeloidAnnotation_v1.9/objects/Human_MASH_LT1to8_FinalMyeloidAnnotation_v1.9.rds
/Volumes/SSD990_uenoy/scRNA_MASLD_MASH_pseudobulk/Mouse_MASH_Mphi_RDS/Mouse_Mphi_PrimaryClean_v5.0/objects/Mouse_MASH_Mphi_PrimaryClean_v5.0.rds
```

Human fixed-identity universe = 6,720 MΦ, donors LT7 LT8 LT5 LT6 LT3 LT4 LT1 LT2, NAS 0/2/4/6 two donors per NAS. Mouse fixed-identity universe = 17,856 MΦ, samples STD 697, CDAHFD 1609, Sham1 3750, Sham20 3208, Tx17 3834, Tx5 4758. Mouse STD/CDAHFD biological n=1 each; Sham/Tx biological n=2 each. These comparisons are distinct cohorts, not longitudinal stages.

Human historical Axis1 functional 3-class pseudobulk uses eligible sample × frozen cluster (>=20 cells), **6,369 cells**, not all 6,720. Its exact source is `03_default_sample_cluster_scores_v1.1.5.tsv`; the cross-tab script v1.0.55 must validate sample/cluster cell counts before assignment. Do not infer Axis1 labels from fixed 5-state names.

## Human MΦ → HSC signal summary (transcript-level evidence)

Seven genes: SPP1, CDCP1, TGFB1, PDGFA, PDGFB, PDGFC, THBS1. Human v1.0.54 found NAS6 MΦ RNA-UMI source fractions: SPP1 ~66.5% in LAM/TREM2; CDCP1 ~47.7%, TGFB1 ~42.7%, PDGFB ~62.2%, PDGFC ~49.7% in Resident/Kupffer-like. PDGFA sparse: a high fraction does not imply a high absolute abundance. RNA fractions are **not** secretion, HSC-receptor activation, causation or temporal cell-state conversion. SPP1-associated HSC integrin pathway has strongest predictive support; CDCP1–EGFR direct ligand–receptor causality remains unproved.

## Validated source provenance (to sync separately)

Successful scripts/inputs used after the remote baseline:
- `Human_Mouse_Mphi_Axis1_GeneProgramAudit_v1.0.41.R`
- `Human_Mouse_Mphi_FrozenAxes_Kitagawa_v1.0.42.R`
- `Human_MASH_Mphi_WithinState_ContinuousPrograms_v1.0.46p2.R`
- `Human_Mouse_Mphi_CrossCohortMarkerAudit_v1.0.48.R`
- `Human_Mouse_Mphi_D3_IdentityInflammatory_v1.0.50p1.R` and `RESUME_DONOR_PLOTS_v1.0.50p1.R`
- `Human_MASH_Mphi_HSC_SenderAxisCrosswalk_v1.0.54.R`

Not yet biologically executed: `Human_MASH_Mphi_Axis1_5State_HSC_Ligands_v1.0.55.R` (include as `pending/` or label explicitly).

Generated Excel figure formatting and imported data are independently archived and SHA256-verified; bitwise re-creation of every Excel chart is **not** guaranteed from the R scripts alone. Full reproducibility requires (1) local RDS and original Axis1 classification, (2) source scripts/versioned renv environment, (3) output TSV/PDF, (4) frozen Excel binaries or their generator code. No data, patient-level records, RDS, or other unpublished binary figures are to be pushed into this **public** GitHub repository by the checkpoint script.

## Artifact SHA256 (as received in the November 26 project archive)

```text
913fac6cfc98853c5cff0fa312b5f594ad0c3edfa78b14c288f4d5dfa28d751c  Human_MASH_Mphi_v1.0.53_MouseFigureAligned_Editable.xlsx
234d6e73f0b2b04dc0ec6b56ef076521d604529973aad268a12bbeb8412042d2  Human_MASH_Mphi_HSC_SenderAxisCrosswalk_v1.0.54_Editable.xlsx
e0c65df2b011e36d49688ac641e2031585d2fa055643f11c662e58da0cedf534  Human_Mouse_Mphi_v1.0.51_Integrated_D1_D2_D3_Editable.xlsx
e62ce977dccf9621aaaf15431a431fe76c19e0a89c49acc93c376f92cacd59b4  Human_Mouse_Mphi_D3_IdentityInflammatory_v1.0.50p1_results.zip
8a3a3dedb3bd3647083a8bf5101cc3ac0a19f1fab7b695bc2d1f3fe233f17718  Human_Mouse_Mphi_CrossCohortMarkerAudit_v1.0.48_results.zip
10daaae4a06039f5ee4d0934a4563a74bd1349cad9e0886d5beb769df892abd7  Human_MASH_Mphi_HSC_SenderAxisCrosswalk_v1.0.54_results.zip
```

Mouse v1.0.29 and HumanLike v1.0.15p1 actual Excel byte hashes **not confirmed** in the current execution environment. Verify on the Mac before claiming complete provenance.

## Safe source-sync procedure

1. Obtain `Human_Mouse_Mphi_20261126_LocalSourceSync.zip` and run its included `SYNC_CHECKPOINT_TO_GITHUB.sh` locally.
2. The helper creates a dedicated Git worktree on this checkpoint branch, copies only explicitly enumerated successful R sources and related README/provenance, parses the R files, stages only these paths, and commits/pushes to the checkpoint branch. This does **not** reset, clean or switch the working branch of the user's existing Mac repo.
3. Confirm remote commit and hashes; preserve RDS and Excel privately under the SSD/project archive.
4. After v1.0.55 actually runs and passes QA, make a separate tagged checkpoint and do not silently replace this frozen state.

**Status boundary:** Until the Mac-side sync is completed, this GitHub branch stores an **accurate methodological/provenance checkpoint**, not the entire executable analysis history.
