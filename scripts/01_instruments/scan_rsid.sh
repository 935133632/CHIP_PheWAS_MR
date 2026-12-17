#!/bin/bash
# usage: scan_rsid.sh <accession> <rsid_list> <out_dir> -> rows of the harmonised GWAS whose rsid (col 27) is in the list
acc=$1; list=$2; out=$3
mkdir -p "$out"
gzip -dc data/kessler2022/${acc}.h.tsv.gz | awk -F'\t' -v L="$list" 'BEGIN{while((getline l < L)>0) s[l]=1} NR==1{print; next} ($27 in s)' > ${out}/rsid_effects_${acc}.tsv
echo "$acc: $(($(wc -l < ${out}/rsid_effects_${acc}.tsv)-1)) rows"
