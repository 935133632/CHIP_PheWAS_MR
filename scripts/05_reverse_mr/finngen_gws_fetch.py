"""Fetch genome-wide significant variants (P<5e-8, incl. lead variants flagged 'peak') of every FinnGen R13 endpoint
from the public FinnGen browser (PheWeb) API. Usage: python finngen_gws_fetch.py <min_cases> <workers> [limit]"""
import csv, gzip, io, json, os, sys, time, urllib.request
from concurrent.futures import ThreadPoolExecutor
min_cases, workers = float(sys.argv[1]), int(sys.argv[2]); limit = int(sys.argv[3]) if len(sys.argv) > 3 else None
od = r"data/outcomes/finngen_r13"
rows = [r for r in csv.DictReader(open(f"{od}/finngen_R13_manifest.tsv", encoding="utf-8"), delimiter="\t") if float(r["num_cases"]) >= min_cases]
rows.sort(key=lambda r: -float(r["num_cases"]))
if limit: rows = rows[:limit]
FIELDS = ["chrom", "pos", "ref", "alt", "rsids", "pval", "beta", "sebeta", "af_alt", "peak", "nearest_genes"]
def fetch(r):
    code = r["phenocode"]; out = f"{od}/gws/{code}.tsv.gz"
    if os.path.exists(out): return code, "cached", None
    for att in range(4):
        try:
            with urllib.request.urlopen(f"https://r13.finngen.fi/api/manhattan/pheno/{code}", timeout=120) as resp: raw = resp.read()
            d = json.loads(gzip.decompress(raw)); uv = d.get("unbinned_variants", [])
            buf = io.StringIO(); w = csv.writer(buf, delimiter="\t"); w.writerow(FIELDS)
            for v in uv: w.writerow([v.get(f) for f in FIELDS])
            with gzip.open(out + ".tmp", "wt", encoding="utf-8") as fh: fh.write(buf.getvalue())
            os.replace(out + ".tmp", out)
            return code, "ok", (len(uv), sum(1 for v in uv if v.get("peak")))
        except Exception as e:
            err = repr(e); time.sleep(3 * (att + 1))
    return code, "FAILED", err
t0 = time.time(); res = []
with ThreadPoolExecutor(max_workers=workers) as ex:
    for i, x in enumerate(ex.map(fetch, rows), 1):
        res.append(x)
        if i % 100 == 0 or i == len(rows): print(f"{i}/{len(rows)} {time.time()-t0:.0f}s", flush=True)
ok = [x for x in res if x[1] == "ok"]; print("ok", len(ok), "cached", sum(1 for x in res if x[1] == "cached"), "failed", sum(1 for x in res if x[1] == "FAILED"))
if ok: peaks = sorted(x[2][1] for x in ok); print("peaks per endpoint (this run): median", peaks[len(peaks)//2], "| >=3:", sum(1 for p in peaks if p >= 3), "of", len(peaks))
