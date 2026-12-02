Human_Mouse_Mphi_ExpandedMarkerAudit_v1.0.1

Run on Mac using bash RUN_MAC.sh after unpacking to Downloads.
Inputs: Human v1.9 RDS (6720 cells), Human v1.0.62 frozen crosswalk workbook
in Downloads, Mouse PrimaryClean v5.0 RDS (17856 cells), and enclosed
human_previous_reference.tsv (600 rows from the successful prior DotPlot).
Optional environment variables: MASH_ROOT, HUMAN_CROSSWALK.

Output is under CrossSpecies_MASH_Mphi/Human_Mouse_Mphi_ExpandedMarkerAudit_v1.0.1
and a results ZIP is created in Downloads on success.

Primary Human FiveState excludes the 332 Unclassified cells, while Identity5
and Cluster use all 6720 cells. Mouse FourState and SixState and Cluster use
all 17856 cells. These views are not homologous biological classes. The
mouse six states retain the original label names, including historical ECM.

Four pages per PDF: inflammatory, resolution/repair, resident/monocyte,
LAM/lipid. Original expression plots cap at 1.5, 2.0 or 3.0 and use a fixed
midpoint of half the cap. True values remain in tables. All donor means
weight contributing donors equally; stage views show only observed groups.
The cluster view has pooled PDFs and full donor/stage tables, not stage PDFs.
Missing exact gene symbols are explicitly listed as absent and not zero.
Gray depth-only dots are expected detection at exactly 1500 sampled UMIs,
conditional on original library >=1500; NOT depth-matched expression.
TSV also reports unthinned values for depth-eligible cells, and >=20-cell
sensitivity, and donor-paired contrasts of Pro vs Resolution within species.
No statistical tests or automatic marker selection. No cross-species absolute
expression comparison. Human dual-active is a single donor. Mouse STD and
CDAHFD each have one sample. No RDS modifications or reclustering.

QA: exact Human crosswalk counts and previous 600-row numerical regression;
Mouse exact 24 sample/state counts; exact feature names; input MD5 before and
after. Shell syntax and R bracket balance checked in preparation; actual R
parse, package check, and data execution must run on user's Mac.
