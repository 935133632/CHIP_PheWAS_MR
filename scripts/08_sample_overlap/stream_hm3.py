"""Stream a genome-wide summary-statistics file over HTTPS, keep HapMap3 variants, write a small harmonised table (no full file stored).
Usage: python stream_hm3.py fg13 <CODE> ...        FinnGen R13 endpoint  -> data/outcomes/overlap_methods/comp/fg13_<CODE>.tsv
       python stream_hm3.py cat <GCST> ...         GWAS Catalog harmonised file -> comp/cat_<GCST>.tsv
Columns written: chr pos ea oa beta se p rsid (log-odds scale)."""
import math, os, sys, time, urllib.request, zlib
HM3 = "data/reference/eur_w_ld_chr/w_hm3.snplist"; OUT = "data/outcomes/overlap_methods/comp"
os.makedirs(OUT, exist_ok=True)
hm3 = set(l.split()[0] for l in open(HM3) if not l.startswith("SNP"))

def url(kind, x):
    if kind == "fg13": return "https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_%s.gz" % x
    n = int(x[4:]); lo = (n - 1) // 1000 * 1000 + 1
    return "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST%08d-GCST%08d/%s/harmonised/%s.h.tsv.gz" % (lo, lo + 999, x, x)

def rows(kind, x):
    loc = "data/outcomes/overlap_methods/%s.h.tsv.gz" % x
    if kind == "cat" and os.path.exists(loc):          # file already downloaded (parallel ranged download); read it locally
        import gzip
        with gzip.open(loc, "rt", encoding="utf-8", errors="replace", newline="") as fh:
            for l in fh: yield l.rstrip(chr(10)).split(chr(9))
        return
    for attempt in range(1, 6):
        try:
            resp = urllib.request.urlopen(urllib.request.Request(url(kind, x), headers={"User-Agent": "chip-mr-stream/1.0"}), timeout=120)
            dec = zlib.decompressobj(31); buf = b""
            while True:
                ch = resp.read(1 << 20)
                if not ch: break
                data = ch
                while data:
                    buf += dec.decompress(data)
                    if dec.eof: data = dec.unused_data; dec = zlib.decompressobj(31)
                    else: data = b""
                ls = buf.split(b"\n"); buf = ls.pop()
                for l in ls: yield l.decode("utf-8", "replace").split("\t")
            return
        except Exception as e:
            print(x, "attempt", attempt, "failed", repr(e), flush=True); time.sleep(15 * attempt)
            raise_ = attempt == 5
    raise RuntimeError("failed " + x)

def one(kind, x):
    out = os.path.join(OUT, "%s_%s.tsv" % (kind, x))
    if os.path.exists(out): return
    n = k = 0; idx = None
    with open(out + ".part", "w", newline="") as fo:
        fo.write("chr\tpos\tea\toa\tbeta\tse\tp\trsid\tneff\n")
        for f in rows(kind, x):
            if idx is None:
                h = {c: i for i, c in enumerate(f)}; idx = h; continue
            n += 1
            try:
                if kind == "fg13":
                    rs = next((r for r in f[idx["rsids"]].split(",") if r in hm3), None)
                    if not rs: continue
                    b, se, p = float(f[idx["beta"]]), float(f[idx["sebeta"]]), float(f[idx["pval"]])
                    rec = [f[0].replace("chr", ""), f[1], f[idx["alt"]], f[idx["ref"]], b, se, p, rs, "NA"]
                else:
                    rs = f[idx["rsid"]]
                    if rs not in hm3: continue
                    p = float(f[idx["p_value"]]) if f[idx["p_value"]] not in ("NA", "") else float("nan")
                    if "beta" in idx and f[idx["beta"]] not in ("NA", ""): b = float(f[idx["beta"]])
                    else: b = math.log(float(f[idx["odds_ratio"]]))
                    se = f[idx["standard_error"]]
                    if se in ("NA", "") and "ci_upper" in idx and f[idx["ci_upper"]] not in ("True", "False", "NA", ""): se = (math.log(float(f[idx["ci_upper"]])) - math.log(float(f[idx["ci_lower"]]))) / 3.92
                    try: se = float(se)
                    except ValueError: se = float("nan")
                    if not (se > 0) and p == p and 0 < p < 1:          # no usable SE or CI (e.g. MVP coronary artery disease): derive from the P value
                        from statistics import NormalDist
                        se = abs(b) / NormalDist().inv_cdf(1 - p / 2) if b != 0 else float("nan")
                    ne = "NA"
                    try:
                        if "num_cases" in idx and f[idx["num_cases"]] not in ("NA", ""): ne = 4 / (1 / float(f[idx["num_cases"]]) + 1 / float(f[idx["num_controls"]]))
                        elif "n" in idx and f[idx["n"]] not in ("NA", ""): ne = float(f[idx["n"]])
                    except (ValueError, ZeroDivisionError): ne = "NA"
                    rec = [f[idx["chromosome"]], f[idx["base_pair_location"]], f[idx["effect_allele"]], f[idx["other_allele"]], b, se, p, rs, ne]
                if not (se > 0) or math.isnan(b): continue
                fo.write("\t".join(str(v) for v in rec) + "\n"); k += 1
            except (ValueError, KeyError, ZeroDivisionError):
                continue
    os.replace(out + ".part", out)
    print(time.strftime("%H:%M:%S"), kind, x, "read", n, "kept", k, flush=True)

if __name__ == "__main__":
    for x in sys.argv[2:]: one(sys.argv[1], x)
    print("ALL DONE", flush=True)
