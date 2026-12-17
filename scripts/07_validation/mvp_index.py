"""Index the trait names of the GWAS Catalog accessions GCST90475001-GCST90478000 (the PheCode GWAS series of the Million Veteran Program, European ancestry).
Fetches each accession's metadata yaml in parallel; writes data/outcomes/replication/mvp_trait_index.tsv."""
import concurrent.futures as cf
import re
import urllib.request

BASE = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics"
OUT = r"data/outcomes/replication/mvp_trait_index.tsv"


def meta_url(n):
    lo = (n - 1) // 1000 * 1000 + 1
    a = f"GCST{n:08d}"
    return a, f"{BASE}/GCST{lo:08d}-GCST{lo + 999:08d}/{a}/{a}.tsv.gz-meta.yaml"


def fetch(n):
    a, u = meta_url(n)
    for _ in range(3):
        try:
            with urllib.request.urlopen(u, timeout=40) as r:
                t = r.read().decode("utf-8", "replace")
            trait = re.search(r"trait_description:\s*\n\s*-\s*(.+)", t)
            size = re.search(r"sample_size:\s*(\d+)", t)
            anc = re.search(r"sample_ancestry_category:\s*\n\s*-\s*(.+)", t)
            build = re.search(r"genome_assembly:\s*(\S+)", t)
            return a, (trait.group(1).strip().strip("'") if trait else ""), size.group(1) if size else "", anc.group(1).strip() if anc else "", build.group(1) if build else ""
        except Exception:
            continue
    return a, "", "", "", "NOT_FOUND"


rows = []
with cf.ThreadPoolExecutor(max_workers=24) as ex:
    for i, r in enumerate(ex.map(fetch, range(90475001, 90478001)), 1):
        rows.append(r)
        if i % 500 == 0:
            print(i, flush=True)
with open(OUT, "w", encoding="utf-8") as fh:
    fh.write("accession\ttrait\tsample_size\tancestry\tbuild\n")
    for r in rows:
        fh.write("\t".join(r) + "\n")
found = [r for r in rows if r[4] != "NOT_FOUND"]
print("accessions with metadata:", len(found), "of", len(rows))
