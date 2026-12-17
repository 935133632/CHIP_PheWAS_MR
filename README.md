# CHIP_PheWAS_MR

Analysis code for the two-sample Mendelian randomization study of genetic liability to clonal hematopoiesis of indeterminate potential (CHIP) across 1,866 FinnGen release 13 endpoints. The repository contains the analysis steps only. Data and results are not included; all input data are public.

## How to run

Run every script from the repository root, for example `Rscript scripts/02_forward_mr/fg_forward_mr.R 8`. All paths are relative to the root, and all inputs and outputs go to `data/` (ignored by git). The header of each script gives its arguments and output.

Place these files before starting:

| Path | Content |
|---|---|
| `data/reference/1kg.v3/EUR.{bed,bim,fam}` | 1000 Genomes phase 3 European panel (PLINK format) |
| `data/reference/eur_w_ld_chr/` | European LD scores and `w_hm3.snplist` |
| `data/outcomes/finngen_r13/finngen_R13_manifest.tsv` | FinnGen release 13 manifest |
| `data/outcomes/replication/meta_r12_ukbb_mapping.tsv` | Endpoint mapping of the FinnGen release 12 and UK Biobank meta-analysis |

PLINK 1.9 is called as `plink`; set the environment variable `PLINK` if it is installed elsewhere. `tl_fetch_opengwas.R` needs a personal OpenGWAS token in the environment variable `OPENGWAS_JWT`.

## Order of the steps

`<w>` is the number of parallel workers.

1. **Instruments** (`01_instruments`)
   - `python download_gwascat.py data/kessler2022 <accessions>`: GCST90165267 (CHIP), GCST90165261 (CHIP without mCA), GCST90165271 (DNMT3A), GCST90165281 (TET2); GCST90165259, GCST90165273, GCST90165275, GCST90165277, GCST90165279, GCST90165283 and GCST90165285 (other CHIP-related traits); GCST90165263, GCST90165265 and GCST90165269 (African, East Asian and South Asian CHIP files, which `make_iv.py` also reads but the study does not use)
   - `extract_sig.sh <accession>` for each file, `summarize_sig.py data/kessler2022/sig_p1e-5`, then `make_iv.py data/kessler2022/sig_p1e-5 data/kessler2022/iv <plink> data/reference/1kg.v3/EUR`
   - `fg_prep_forward.R`, `prep_variant_lists.R`, `liftover_ensembl.py`
2. **Forward MR** (`02_forward_mr`): `finngen_scan.R <w> 300`, `fg_forward_mr.R <w>`, `fg_summarize_forward.R`, `fg_hit_criteria.R` (evidence levels L1 to L4), `fg_hits_followup.R <w>` (MR-PRESSO, MR-Radial, leave-one-out), `fg_summarize_followup.R`; without the TERT region: `fg_noTERT_mr.R`, `fg_summarize_noTERT.R`, `fg_mpn_leaveregion.R`. The estimators are in `mr_panel.R`.
3. **Adjustment for telomere length** (`03_telomere_mvmr`): `tl_fetch_opengwas.R`; `01_instruments/scan_rsid.sh <accession> data/telomere_mvmr/rsid_union.txt data/telomere_mvmr` for GCST90165267 and GCST90165271; `tl_joint_instruments.R`, `fg_tl_scan.R <w>`, `fg_mvmr_tl.R`, `mvmr_excl.R` (CHIP without mCA), `fg_summarize_mvmr.R`. `mvmr_excl_scan.R <w>` is a slower, more robust reader for the outcome data of `mvmr_excl.R`.
4. **Reverse MR** (`05_reverse_mr`): `finngen_gws_fetch.py 300 <w>`, `fg_reverse_prep.R`, `fg_reverse_mr.R <w>`, `fg_summarize_reverse.R`
5. **Colocalization, susceptibility loci and evidence tiers** (`04_coloc_pleiotropy_tiers`, after the reverse MR because the tier table includes its results): `fg_coloc.R <w>`, `fg_summarize_coloc.R`, `catalog_iv_hits.py`, `fg_pleio_catalog.R`, `fg_evidence_tiers.R`
6. **Other CHIP-related traits** (`06_other_chip_traits`): `01_instruments/fg_extra_prep.R`, `fg_extra_scan.R <w> 300`, `fg_extra_forward_mr.R <w>`, `fg_extra_summarize.R`, `fg_extra_hits.R`, `fg_extra_reverse_prep.R`, `fg_extra_reverse_mr.R <w>`, `fg_extra_summarize_reverse.R`
7. **Validation** (`07_validation`)
   - dataset search: `catalog_search.py`, `catalog_search_nulls.py`, `mvp_index.py`, `replication_groups.R`
   - outcome data at the instruments: `rep_stream.py <accessions>` (the accessions are listed in `rep_compare.R`, `rep_meta.R` and `rep_meta_nulls.R`), `rep_ukb_meta.R` and `rep_ukb_meta.R K11_FIBROCHIRLIV`, `pan_scan.R`
   - independent validation in the Million Veteran Program: `rep_mr.R`, `rep_compare.R`
   - largest available samples: `rep_meta.R`, `rep_table.R` (classification of support), `rep_component_heterogeneity.R`; endpoints not significant in FinnGen: `rep_meta_nulls.R`, `rep_meta_nulls_noTERT.R`
8. **Sample overlap** (`08_sample_overlap`): `prep_ldsc_input.sh GCST90165267`, `stream_hm3.py`, `stream_ukbb_meta.py`, `stream_panukb_mpn.py`, then `run_overlap.sh` (MRlap and MR-APSS)

## Software

R 4.4.2 with TwoSampleMR 0.6.8, MendelianRandomization 0.10.0, MRcML 0.0.0.9000, mr.raps 0.2, MRPRESSO 1.0, RadialMR 1.1, MVMR 0.4, coloc 5.2.3, susieR 0.14.20, MRlap, MRAPSS, ieugwasr, data.table, Rsamtools and GenomicRanges; Python 3 with pandas and numpy; PLINK 1.9; bash, gzip and awk.

## Data sources

- CHIP GWAS (UK Biobank; Kessler et al. 2022): GWAS Catalog, accessions above
- FinnGen release 13 and the FinnGen release 12 and UK Biobank meta-analysis: https://www.finngen.fi/en/access_results
- Million Veteran Program, Global Biobank Meta-analysis Initiative and consortium GWAS: GWAS Catalog, accessions in the scripts
- Pan-UK Biobank: https://pan.ukbb.broadinstitute.org
- Leukocyte telomere length: OpenGWAS, ieu-b-4879
