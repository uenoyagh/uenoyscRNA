# MASH macrophage classification checkpoint — 2026-12-02 (JST)

Threads: 「0.25の意味説明」 / 「前スレッド解析再開」.
Status: freeze established annotations; alternative marker models exploratory, not promoted. This is a checkpoint of decisions, scripts and file references, not a new analysis or an assertion of Git push success.

## Canonical analysis
- Human: v1.9 source (6,720 cells, 8 donors, 15 frozen clusters). Frozen PrimaryClean Axis1 donor×cluster labels remain unchanged (84 eligible units; 6,369 cells). LAM identity override (cluster 6, 501 cells including 19 outside Axis1); 332 non-LAM unclassified, not a biological state. Five displayed states: Pro-inflammatory, Anti-inflammatory / Resolution, Double-low / Intermediate, Dual-active / Mixed, LAM/TREM2. Total classified 6,388. All-cell denominator for main composition; unclassified must be accounted for. LAM-excluded views have their own denominator as documented by source. Dual-active/Mixed 142 cells from LT1 only. The 0.25 thresholds refer to standardized program scores (activity and dominance margin), not 25% or a p-value. Preserve frozen labels; sensitivity at 0.50/0.75 is not the new canonical threshold.
- Human original inflammatory score genes: IL1B TNF CCL2 CCL3 CCL4 CXCL2 NFKBIA TNFAIP3; resolution/efferocytosis: MERTK AXL GAS6 MFGE8 ANXA1 IL1RN. Pseudobulk full-library log1p(CPM), gene-wise then program-wise z. Exact implementation/reference population must follow source scripts.
- Mouse: PrimaryClean v5.0 RDS (17,856 cells, 6 samples, 25 clusters); frozen original six labels maintained. Canonical main figure v1.0.64p1: Core inflammatory = Inflammatory-Mphi; Monocyte-like / Transitional = ECM-associated inflammatory-Mphi; Anti-inflammatory / Resolution = Anti-inflammatory-Mphi + Repair/Resolution-Mphi; LAM/TREM2 = Lipid-associated/TREM2-Mphi; Other / Unresolved = Other. v1.0.29 four-group figure historical; 6 original states retained for sensitivity. NOT the Human-like candidate five-function classification. STD/CDAHFD n=1 each; Sham/Tx n=2 each, donor-equal. v1.0.65 cluster-level components of canonical groups, fraction of all MΦ. The two species' main display labels do not establish homologous states.

## Current-thread outputs verified in supplied archives
- Mouse v1.0.58 DotPlots original + Max2.0 and Max1.5 PDFs: vector-color reconstruction for display, not exact replot from RNA tables. Preserve originals.
- Human Axis1 5State ClassificationMarker DotPlot: successful original result ZIP (4 PDFs and 3 TSVs, log); R script line 38 extra ')' corrected in snapshot to match documented successful patch. Local R parse check still required before rerun; no new R execution performed here.
- ExpandedMarkerAudit v1.0.1: source bundle and successful result ZIP. Human 55/56 genes, mouse 56/57 genes measured; input hashes unchanged, 600-row human numeric regression PASS. Raw expression and detection, conditional 1500-UMI expected detection; not depth-corrected expression.
- MarkerOptimization v1.0.2 and v1.0.3: exploratory models B common, C species-specific, D multiaxis. v1.0.3 reproduces all seven candidate model scores/labels from v1.0.2; Human A original reference remains preferred. Mouse A in these audits is legacy four-state reference, NOT the new canonical five-display-group v1.0.64p1. No final reclassification. GAS6 dependence, Resident identity confounding and depth/batch effects remain. HSC ligand analysis not complete (only SPP1 measured in v1.0.1 panel). No source RDS writes.
- mouse_5state_inflammatory_marker_graphs: Model D candidate, not canonical mouse five groups. Delta mean log1p(CP10k); missing classes are NA, not zero. Do not use as definitive main figures. Next: regenerate actual stage means/line charts from canonical six-state aggregation (combine Anti + Repair within donor, separate LAM and Other), then donor-equal stage means, RNA+ and expression separately.

## Other-thread artifacts
The filenames in expected_other_thread.tsv are retrieved from previous thread records. Their bytes and complete execution history are not all accessible here. The Mac preparation script searches Downloads, the project repository and SSD, records exact locations and SHA-256 for matching files, archives matching Downloads files on SSD and captures source code from those files/archives. Missing expected items remain explicitly MISSING. Additional discovered versions are NOT implicitly promoted to canonical status. No claim of full recovery until inventory is reviewed.

## Source roots
- Repository: ~/Projects/uenoyscRNA
- SSD: /Volumes/SSD990_uenoy/scRNA_MASLD_MASH_pseudobulk
- Human input: Human_MASH_RDS/Human_MASH_LT1to8_FinalMyeloidAnnotation_v1.9/objects/Human_MASH_LT1to8_FinalMyeloidAnnotation_v1.9.rds
- Mouse input: Mouse_MASH_Mphi_RDS/Mouse_Mphi_PrimaryClean_v5.0/objects/Mouse_MASH_Mphi_PrimaryClean_v5.0.rds
- Archive on SSD: CrossSpecies_MASH_Mphi/Checkpoints/20261202_mphi_classification
- Git tag: human-mouse-mash-mphi-classification-20261202
- Git includes scripts and manifests only; no RDS, PDFs, XLSX or results ZIPs. Source code captured from other-thread local files is archival and not independently run-verified.

## Reproduction of completed candidate audits
See embedded scripts/*/README.txt. v1.0.1 uses existing two RDS + frozen crosswalk + enclosed human previous reference; v1.0.2 uses v1.0.1 results ZIP; v1.0.3 uses v1.0.1 and v1.0.2 results ZIPs. Exact archive member hashes in bundled_archive_manifest.tsv. For any other-thread outputs with no script available, recovery/reproduction remains pending. Do not overwrite historical sources.
