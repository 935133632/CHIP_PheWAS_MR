#!/bin/bash
# usage: prep_ldsc_input.sh <accession> -> data/kessler2022/ldsc_in/<acc>.txt  (SNP A1 A2 BETA P N MAF), HapMap3 SNPs only
acc=$1
HM3=data/reference/eur_w_ld_chr/w_hm3.snplist
out=data/kessler2022/ldsc_in/${acc}.txt
mkdir -p data/kessler2022/ldsc_in
gzip -dc data/kessler2022/${acc}.h.tsv.gz | awk -F'\t' -v OFS='\t' -v L="$HM3" '
BEGIN{while((getline l < L)>0){split(l,a,"\t"); s[a[1]]=1}; print "SNP","A1","A2","BETA","P","N","MAF"}
NR>1 && ($27 in s) && $5>0 && $8!="NA" && $7!="NA" && $16>0 && $20>0 {
  neff=4/(1/$16+1/$20); maf=($7<0.5)?$7:1-$7;
  print $27,$3,$4,log($5),$8,neff,maf }' > ${out}.tmp && mv ${out}.tmp ${out}
echo "$acc: $(($(wc -l < $out)-1)) HapMap3 SNPs"
