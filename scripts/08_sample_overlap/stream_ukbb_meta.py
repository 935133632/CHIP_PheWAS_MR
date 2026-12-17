"""Stream the FinnGen R12 FinnGen-UKBB meta-analysis files (about 1.6 GB each), keep the UK Biobank-only columns for HapMap3 variants and save a small table.
Usage: python stream_ukbb_meta.py <out_dir> <code> [<code> ...]   (code as in finngen_R12_<code>_meta_out.tsv.gz)
Resumable: a code with an existing output file is skipped. Only UKBB_* columns are kept because the overlap with the CHIP exposure sample is the UK Biobank part."""
import gzip, os, sys, time, urllib.request, zlib

BASE = "https://storage.googleapis.com/finngen-public-data-r12/meta_analysis/ukbb/summary_stats/finngen_R12_%s_meta_out.tsv.gz"
HM3 = "data/reference/eur_w_ld_chr/w_hm3.snplist"
KEEP = ["#CHR", "POS", "REF", "ALT", "UKBB_beta", "UKBB_sebeta", "UKBB_pval", "UKBB_af_alt", "rsid"]


def log(out_dir, msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    print(line, flush=True)
    with open(os.path.join(out_dir, "stream_log.txt"), "a", encoding="utf-8") as fh:
        fh.write(line + "\n")


def stream_one(code, out_dir, hm3):
    out = os.path.join(out_dir, code + ".tsv")
    if os.path.exists(out):
        return
    url = BASE % code
    for attempt in range(1, 6):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "chip-mr-stream/1.0"})
            resp = urllib.request.urlopen(req, timeout=120)
            dec = zlib.decompressobj(16 + zlib.MAX_WBITS)
            tmp = out + ".part"
            n_in = n_out = 0
            buf = b""
            idx = None
            with open(tmp, "w", encoding="utf-8", newline="") as fo:
                while True:
                    chunk = resp.read(1 << 20)
                    if not chunk:
                        break
                    data = chunk
                    while data:                                   # bgzip files are concatenated gzip members
                        buf += dec.decompress(data)
                        if dec.eof:
                            data = dec.unused_data; dec = zlib.decompressobj(16 + zlib.MAX_WBITS)
                        else:
                            data = b""
                    lines = buf.split(b"\n")
                    buf = lines.pop()
                    for ln in lines:
                        f = ln.decode("utf-8", "replace").split("\t")
                        if idx is None:
                            idx = [f.index(k) for k in KEEP]
                            fo.write("\t".join(k.lstrip("#") for k in KEEP) + "\n")
                            continue
                        n_in += 1
                        rs = f[idx[-1]]
                        if rs in hm3 and f[idx[4]] not in ("NA", ""):
                            fo.write("\t".join(f[i] for i in idx) + "\n")
                            n_out += 1
            os.replace(tmp, out)
            log(out_dir, "%s: %d lines read, %d HapMap3 variants with UKBB estimates kept" % (code, n_in, n_out))
            return
        except Exception as exc:
            log(out_dir, "%s: attempt %d failed: %r" % (code, attempt, exc))
            time.sleep(10 * attempt)
    log(out_dir, "%s: FAILED" % code)


if __name__ == "__main__":
    out_dir = sys.argv[1]
    os.makedirs(out_dir, exist_ok=True)
    hm3 = set(l.split()[0] for l in open(HM3, encoding="utf-8") if not l.startswith("SNP"))
    for code in sys.argv[2:]:
        stream_one(code, out_dir, hm3)
    log(out_dir, "ALL DONE")
