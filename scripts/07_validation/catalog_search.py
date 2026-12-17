"""Search the GWAS Catalog v2 API for the largest European-ancestry study with full summary statistics, per disease group.
Output: data/outcomes/replication/catalog_candidates.tsv (all hits) and a ranked console summary. Sample sizes are parsed from initial_sample_size."""
import json
import re
import time
import urllib.parse
import urllib.request

OUT = r"data/outcomes/replication/catalog_candidates.tsv"
API = "https://www.ebi.ac.uk/gwas/rest/api/v2/studies"

GROUPS = {
    "MPN": ["myeloproliferative neoplasm", "myeloproliferative disorder", "chronic myeloproliferative disease"],
    "Polycythaemia vera": ["polycythemia vera", "polycythemia"],
    "Essential thrombocythaemia": ["essential thrombocythemia", "thrombocythemia"],
    "Melanoma": ["melanoma", "cutaneous melanoma"],
    "Skin cancer / BCC / SCC": ["basal cell carcinoma", "cutaneous squamous cell carcinoma", "keratinocyte carcinoma", "skin carcinoma", "non-melanoma skin cancer"],
    "IPF / ILD": ["idiopathic pulmonary fibrosis", "interstitial lung disease", "pulmonary fibrosis"],
    "NHL": ["non-Hodgkins lymphoma", "non-Hodgkin lymphoma", "lymphoma", "diffuse large B-cell lymphoma", "follicular lymphoma", "marginal zone lymphoma"],
    "CLL": ["chronic lymphocytic leukemia"],
    "AML / MDS / myeloid": ["acute myeloid leukemia", "myelodysplastic syndrome", "myeloid leukemia"],
    "MGUS / myeloma": ["monoclonal gammopathy", "multiple myeloma"],
    "Glioma": ["glioma", "glioblastoma multiforme", "brain neoplasm"],
    "Meningioma": ["meningioma"],
    "BPH": ["benign prostatic hyperplasia", "prostate hyperplasia"],
    "Uterine fibroids": ["uterine fibroid", "leiomyoma", "uterine leiomyoma"],
    "Atrial fibrillation": ["atrial fibrillation"],
    "Hyperparathyroidism": ["hyperparathyroidism", "primary hyperparathyroidism", "parathyroid disease"],
    "Thyroid cancer": ["thyroid carcinoma", "thyroid cancer", "papillary thyroid carcinoma"],
    "Cerebral atherosclerosis / stroke": ["cerebral atherosclerosis", "intracranial atherosclerosis"],
}


def get(term):
    studies, page = [], 0
    while True:
        q = urllib.parse.urlencode({"efo_trait": term, "size": 200, "page": page})
        d = None
        for k in range(5):
            try:
                with urllib.request.urlopen(f"{API}?{q}", timeout=60) as r:
                    d = json.load(r)
                break
            except Exception as e:
                time.sleep(3 * (k + 1))
        if d is None:
            print(f"  !! request failed for '{term}' page {page}", flush=True)
        if not d:
            break
        studies += d.get("_embedded", {}).get("studies", [])
        if page + 1 >= d["page"]["totalPages"]:
            break
        page += 1
    return studies


def eur(s):
    t = s.get("initial_sample_size") or ""
    num = r"(\d[\d,]*)"
    cases = sum(int(x.replace(",", "")) for x in re.findall(num + r"\s+(?:[\w\- ]*?)European(?:\s+ancestry)?\s+cases", t))
    ctrl = sum(int(x.replace(",", "")) for x in re.findall(num + r"\s+(?:[\w\- ]*?)European(?:\s+ancestry)?\s+controls", t))
    ind = sum(int(x.replace(",", "")) for x in re.findall(num + r"\s+(?:[\w\- ]*?)European(?:\s+ancestry)?\s+(?:individuals|ancestry individuals|males|females)", t))
    return cases, ctrl, ind


rows = []
for g, terms in GROUPS.items():
    seen = set()
    for term in terms:
        for s in get(term):
            if s["accession_id"] in seen:
                continue
            seen.add(s["accession_id"])
            c, k, i = eur(s)
            rows.append((g, term, s["accession_id"], s.get("pubmed_id"), (s.get("disease_trait") or "")[:60], bool(s.get("full_summary_stats_available")), c, k, i, s.get("cohort") or "", (s.get("initial_sample_size") or "")[:120]))

with open(OUT, "w", encoding="utf-8") as fh:
    fh.write("group\tefo_term\taccession\tpubmed\ttrait\tfull_sumstats\teur_cases\teur_controls\teur_individuals\tcohort\tsample\n")
    for r in rows:
        fh.write("\t".join(str(x) for x in r) + "\n")

for g in GROUPS:
    cand = [r for r in rows if r[0] == g and r[5]]
    cand.sort(key=lambda r: -(r[6] or r[8]))
    print(f"\n== {g}: {sum(1 for r in rows if r[0] == g)} studies, {len(cand)} with full summary statistics")
    for r in cand[:5]:
        print(f"  {r[2]} PMID {r[3]} | {r[4]} | EUR cases {r[6]} controls {r[7]} indiv {r[8]} | cohort: {r[9][:40]}")
