#!/bin/bash
# MRlap and MR-APSS for the 29 outcomes of the largest-sample analysis. Run from the repository root: bash scripts/08_sample_overlap/run_overlap.sh [parallel jobs]
# Needs: prep_ldsc_input.sh GCST90165267; the FinnGen, UK Biobank and MVP components (stream_hm3.py, stream_ukbb_meta.py, stream_panukb_mpn.py); and the consortium files
# <accession>.h.tsv.gz in data/outcomes/overlap_methods (download_gwascat.py): GCST90624412 GCST90624738 GCST90624745 GCST90104539 GCST90104540 GCST90399720 GCST90399736
# GCST90132314 GCST90399713 GCST90399694 GCST90624053 GCST90270871 GCST90707271
set -e
export CHIP_MR_ROOT="$(pwd)"; J=${1:-2}; D=data/outcomes/overlap_methods; mkdir -p $D/work $D/logs
runone() { # <accession or COMB:label> <label> [cases controls]
  mkdir -p "$CHIP_MR_ROOT/data/outcomes/overlap_methods/work/$2"; cd "$CHIP_MR_ROOT/data/outcomes/overlap_methods/work/$2"
  NCASE=$3 NCTRL=$4 Rscript "$CHIP_MR_ROOT/scripts/08_sample_overlap/overlap_mrlap_apss.R" "$1" "$2" > "../../logs/$2.log" 2>&1; }
export -f runone
# consortium GWAS: the first five are used alone (atrial fibrillation, CLL, MGUS, stroke), the others are combined with MVP below
xargs -P "$J" -L 1 bash -c 'runone "$@"' _ <<LIST
GCST90624412 Atrial_fibrillation
GCST90624738 CLL 4442 1104335
GCST90624745 MGUS 5106 1223020
GCST90104539 Stroke_any 73652 1234808
GCST90104540 Ischaemic_stroke 62100 1234808
GCST90399720 IPF
GCST90399736 Thyroid_cancer_GBMI
GCST90132314 Coronary_artery_disease
GCST90399713 Heart_failure_GBMI
GCST90399694 COPD_GBMI
GCST90624053 Pneumonia
GCST90270871 Sepsis
LIST
# 24 outcomes combined from several datasets (the consortium runs above also write the HapMap 3 files that combine_overlap_meta.R reads)
Rscript scripts/08_sample_overlap/combine_overlap_meta.R
for f in $D/combined/*.tsv; do l=$(basename $f .tsv); echo "COMB:$l $l"; done | xargs -P "$J" -L 1 bash -c 'runone "$@"' _
Rscript scripts/08_sample_overlap/overlap_summary.R
