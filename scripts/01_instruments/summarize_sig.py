"""Summarise the P<1e-5 candidate variants extracted from each Kessler 2022 GWAS file.

Reports per file: rows by source, rsid coverage, common-variant counts at P<5e-8 / 1e-5,
and how many loci (1 Mb windows around lead variants) the common variants fall into.
Usage: python -I summarize_sig.py <sig_dir>
"""
import sys
import pandas as pd
import numpy as np

sig_dir = sys.argv[1]
ACC = {
    "GCST90165267": "CHIP_inclusive EUR", "GCST90165261": "CHIP_exclusive EUR",
    "GCST90165271": "DNMT3A", "GCST90165281": "TET2", "GCST90165259": "ASXL1",
    "GCST90165273": "JAK2", "GCST90165275": "PPM1D", "GCST90165277": "SF3B1",
    "GCST90165279": "SRSF2", "GCST90165283": "TP53", "GCST90165263": "CHIP AFR",
    "GCST90165265": "CHIP EAS", "GCST90165269": "CHIP SAS", "GCST90165285": "mCA autosomes",
}


def parse(info):
    out = {}
    for kv in str(info).split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            out[k] = v
    return out


def loci(df, window=500_000):
    """Greedy count of independent 1 Mb loci by lead variant (smallest p first)."""
    n = 0
    taken = []
    for chrom, pos in df.sort_values("p_value")[["chromosome", "base_pair_location"]].itertuples(index=False):
        if not any(c == chrom and abs(pos - p) < window for c, p in taken):
            taken.append((chrom, pos))
            n += 1
    return n


rows = []
for acc, label in ACC.items():
    df = pd.read_csv(f"{sig_dir}/{acc}.tsv", sep="\t", low_memory=False)
    ai = df["additional_info"].map(parse)
    df["beta"] = ai.map(lambda d: float(d.get("REGENIE_BETA", "nan")))
    df["se"] = ai.map(lambda d: float(d.get("REGENIE_SE", "nan")))
    df["info"] = ai.map(lambda d: float(d.get("INFO", "nan")))
    df["mac"] = ai.map(lambda d: float(d.get("MAC", "nan")))
    df["source"] = ai.map(lambda d: d.get("source", "NA"))
    df["maf"] = np.minimum(df["effect_allele_frequency"], 1 - df["effect_allele_frequency"])
    common = df[(df["maf"] > 0.01) & df["rsid"].notna()]
    gw = common[common["p_value"] < 5e-8]
    rows.append({
        "acc": acc, "trait": label, "n_rows_p1e-5": len(df),
        "sources": ";".join(f"{k}:{v}" for k, v in df["source"].value_counts().items()),
        "rsid_missing_%": round(100 * df["rsid"].isna().mean(), 1),
        "rare(maf<=1%)": int((df["maf"] <= 0.01).sum()),
        "common_p1e-5": len(common[common["p_value"] < 1e-5]),
        "common_p5e-8": len(gw),
        "loci_p5e-8": loci(gw) if len(gw) else 0,
        "loci_p1e-5": loci(common) if len(common) else 0,
        "beta_vs_lnOR_maxdiff": float(np.nanmax(np.abs(df["beta"] - np.log(df["odds_ratio"])))) if len(df) else np.nan,
    })
res = pd.DataFrame(rows)
pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_colwidth", 60)
print(res.to_string(index=False))
