"""Stream Pan-UKB phecode-200 (myeloproliferative disease, GRCh37, EUR columns), keep HapMap3 variants (rsID from the 1000G EUR panel by chr:pos and alleles)."""
import os, time, urllib.request, zlib
URL = "https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/phecode-200-both_sexes.tsv.bgz"
HM3 = "data/reference/eur_w_ld_chr/w_hm3.snplist"; BIM = "data/reference/1kg.v3/EUR.bim"
OUT = "data/outcomes/overlap_methods/ukbmeta/MPN_pan.tsv"
hm3 = set(l.split()[0] for l in open(HM3) if not l.startswith("SNP"))
bim = {}
for l in open(BIM):
    c, rs, _, pos, a1, a2 = l.split()
    if rs in hm3: bim[(c, pos)] = (rs, {a1, a2})
print("HM3 in panel:", len(bim), flush=True)
resp = urllib.request.urlopen(urllib.request.Request(URL, headers={"User-Agent": "chip-mr-stream/1.0"}), timeout=120)
dec = zlib.decompressobj(31); buf = b""; first = True; n_in = n_out = 0
with open(OUT + ".part", "w", newline="") as fo:
    fo.write("CHR\tPOS\tREF\tALT\tUKBB_beta\tUKBB_sebeta\tUKBB_pval\tUKBB_af_alt\trsid\n")
    while True:
        ch = resp.read(1 << 20)
        if not ch: break
        data = ch
        while data:
            buf += dec.decompress(data)
            if dec.eof: data = dec.unused_data; dec = zlib.decompressobj(31)
            else: data = b""
        lines = buf.split(b"\n"); buf = lines.pop()
        for ln in lines:
            if first: first = False; continue
            f = ln.decode().split("\t"); n_in += 1
            k = (f[0], f[1]); h = bim.get(k)
            if not h or f[9] == "true" or f[6] in ("NA", "") or {f[2], f[3]} != h[1]: continue
            p = 10 ** (-float(f[8])) if f[8] not in ("NA", "") else float("nan")
            af = (float(f[4]) + float(f[5])) / 2 if f[4] != "NA" and f[5] != "NA" else float("nan")
            fo.write("\t".join([f[0], f[1], f[2], f[3], f[6], f[7], repr(p), repr(af), h[0]]) + "\n"); n_out += 1
os.replace(OUT + ".part", OUT); print("read", n_in, "kept", n_out)
