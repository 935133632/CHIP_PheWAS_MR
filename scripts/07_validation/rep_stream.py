"""Stream each replication GWAS (harmonised GWAS Catalog file, or the raw file when no harmonised one exists) once and keep only rows at the IV positions.
Usage: python -I rep_stream.py <acc> [<acc> ...]   -> data/outcomes/replication/scan_raw/<acc>.tsv (raw lines, header first)"""
import gzip, os, sys, time, urllib.request, concurrent.futures as cf

RD = r"data/outcomes/replication"
BASE = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics"
iv = {tuple(l.split()) for l in open(f"{RD}/iv_positions.tsv").read().strip().splitlines()[1:]}


def url(a):
    n = int(a[4:]); lo = (n - 1) // 1000 * 1000 + 1
    return f"{BASE}/GCST{lo:08d}-GCST{lo + 999:08d}/{a}/harmonised/{a}.h.tsv.gz"


def run(a):
    out = f"{RD}/scan_raw/{a}.tsv"
    if os.path.exists(out):
        return a, "cached"
    local = f"{RD}/{a}.tsv.gz"
    for att in range(4):
        try:
            if os.path.exists(local):
                src, hdr_cols = gzip.open(local, "rt"), None
            else:
                src = gzip.open(urllib.request.urlopen(url(a), timeout=120), "rt")
            hits, header = [], None
            for i, line in enumerate(src):
                if i == 0:
                    header = line; continue
                f = line.split("\t", 3)
                if (f[0], f[1]) in iv:
                    hits.append(line)
            os.makedirs(f"{RD}/scan_raw", exist_ok=True)
            with open(out + ".tmp", "w") as fh:
                fh.write(header); fh.writelines(hits)
            os.replace(out + ".tmp", out)
            return a, f"ok {len(hits)} rows"
        except Exception as e:
            err = repr(e)[:100]; time.sleep(10 * (att + 1))
    return a, "FAILED " + err


if __name__ == "__main__":
    accs = sys.argv[1:]
    with cf.ThreadPoolExecutor(max_workers=4) as ex:
        for a, s in ex.map(run, accs):
            print(time.strftime("%H:%M:%S"), a, s, flush=True)
