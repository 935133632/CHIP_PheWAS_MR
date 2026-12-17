"""Build LD-clumped instrument tables from the P<1e-5 candidate files (Kessler 2022 CHIP GWAS).

Effect size = ln(odds_ratio) (consistent with effect_allele after GWAS Catalog harmonisation; the raw
REGENIE_BETA in additional_info can have the opposite sign for hm_code==11 rows), SE = REGENIE_SE.
Clumping: plink 1.9 against 1000G phase 3 EUR (rsID matched), p1 = p2 = threshold.

Usage: python -I make_iv.py <sig_dir> <out_dir> <plink> <ref_bfile>
"""
import os
import subprocess
import sys

import numpy as np
import pandas as pd

sig_dir, out_dir, plink, ref = sys.argv[1:5]
os.makedirs(out_dir, exist_ok=True)

ACC = {
    "GCST90165267": "CHIP_inclusive_EUR", "GCST90165261": "CHIP_exclusive_EUR",
    "GCST90165271": "DNMT3A_EUR", "GCST90165281": "TET2_EUR", "GCST90165259": "ASXL1_EUR",
    "GCST90165273": "JAK2_EUR", "GCST90165275": "PPM1D_EUR", "GCST90165277": "SF3B1_EUR",
    "GCST90165279": "SRSF2_EUR", "GCST90165283": "TP53_EUR", "GCST90165263": "CHIP_AFR",
    "GCST90165265": "CHIP_EAS", "GCST90165269": "CHIP_SAS", "GCST90165285": "mCAaut_EUR",
}
THRESH = [5e-8, 1e-5]
R2 = [0.1, 0.001]
KB = 10000


def parse(info):
    return dict(kv.split("=", 1) for kv in str(info).split(";") if "=" in kv)


def load(acc):
    df = pd.read_csv(os.path.join(sig_dir, f"{acc}.tsv"), sep="\t", low_memory=False)
    ai = df["additional_info"].map(parse)
    df["se"] = ai.map(lambda d: float(d["REGENIE_SE"]))
    df["info"] = ai.map(lambda d: float(d.get("INFO", "nan")))
    df["source"] = ai.map(lambda d: d.get("source", "NA"))
    df["beta"] = np.log(df["odds_ratio"])
    df["eaf"] = df["effect_allele_frequency"]
    df["maf"] = np.minimum(df["eaf"], 1 - df["eaf"])
    df = df[(df["maf"] > 0.01) & df["rsid"].notna() & np.isfinite(df["beta"]) & (df["se"] > 0)]
    df = df[~(df["info"] < 0.6)]  # keep rows without INFO (NaN) and rows with INFO >= 0.6
    df = df.sort_values("p_value").drop_duplicates("rsid")
    df["F"] = (df["beta"] / df["se"]) ** 2
    return df


data = {acc: load(acc) for acc in ACC}

# one small reference subset covering every candidate rsID
union = sorted(set().union(*[set(d["rsid"]) for d in data.values()]))
with open(os.path.join(out_dir, "candidate_rsids.txt"), "w") as fh:
    fh.write("\n".join(union) + "\n")
sub = os.path.join(out_dir, "ref_EUR_candidates")
subprocess.run([plink, "--bfile", ref, "--extract", os.path.join(out_dir, "candidate_rsids.txt"),
                "--make-bed", "--out", sub], check=True, capture_output=True)
ref_ids = set(pd.read_csv(sub + ".bim", sep="\t", header=None)[1])
print(f"candidate rsIDs: {len(union)}, present in 1000G EUR reference: {len(ref_ids)}")

rows = []
for acc, label in ACC.items():
    d = data[acc]
    for thr in THRESH:
        cand = d[d["p_value"] < thr]
        for r2 in R2:
            tag = f"{label}_p{thr:g}_r2{r2:g}"
            inp = os.path.join(out_dir, f"{tag}.in")
            cand[["rsid", "p_value"]].rename(columns={"rsid": "SNP", "p_value": "P"}).to_csv(inp, sep="\t", index=False)
            subprocess.run([plink, "--bfile", sub, "--clump", inp, "--clump-p1", str(thr), "--clump-p2", str(thr),
                            "--clump-r2", str(r2), "--clump-kb", str(KB), "--out", os.path.join(out_dir, tag)],
                           capture_output=True)
            cf = os.path.join(out_dir, f"{tag}.clumped")
            if os.path.exists(cf) and os.path.getsize(cf) > 0:
                lead = pd.read_csv(cf, sep=r"\s+")["SNP"].tolist()
                iv = cand[cand["rsid"].isin(lead)].copy()
            else:
                iv = cand.iloc[0:0].copy()
            iv_cols = ["rsid", "chromosome", "base_pair_location", "effect_allele", "other_allele", "eaf",
                       "beta", "se", "p_value", "F", "num_cases", "num_controls", "source"]
            iv[iv_cols].sort_values("p_value").to_csv(os.path.join(out_dir, f"IV_{tag}.tsv"), sep="\t", index=False)
            rows.append({"trait": label, "p_thr": thr, "r2": r2, "n_candidates": len(cand),
                         "n_in_ref": int(cand["rsid"].isin(ref_ids).sum()), "n_IV": len(iv),
                         "mean_F": round(iv["F"].mean(), 1) if len(iv) else np.nan,
                         "min_F": round(iv["F"].min(), 1) if len(iv) else np.nan})
summary = pd.DataFrame(rows)
summary.to_csv(os.path.join(out_dir, "iv_summary.tsv"), sep="\t", index=False)
pd.set_option("display.width", 200)
print(summary.to_string(index=False))
