#!/bin/bash
# usage: extract_sig.sh <accession>  -> sig_p1e-5/<accession>.tsv (header + rows with p_value < 1e-5)
a=$1
cd data/kessler2022; mkdir -p sig_p1e-5
gzip -dc ${a}.h.tsv.gz | awk -F'\t' 'NR==1{print; next} $8!="NA" && $8+0<1e-5' > sig_p1e-5/${a}.tsv.tmp && mv sig_p1e-5/${a}.tsv.tmp sig_p1e-5/${a}.tsv
echo "$a done: $(($(wc -l < sig_p1e-5/${a}.tsv)-1)) rows"
