"""GRCh38 -> GRCh37 coordinates for the CHIP IV rsids via the Ensembl GRCh37 REST server. Output: data/outcomes/replication/iv_rsids_grch37.tsv"""
import json, urllib.request, csv, time
src = list(csv.DictReader(open(r"data/outcomes/replication/iv_rsids.tsv"), delimiter="\t"))
ids = [r["rsid"] for r in src]
out = {}
for i in range(0, len(ids), 100):
    body = json.dumps({"ids": ids[i:i + 100]}).encode()
    for k in range(5):
        try:
            req = urllib.request.Request("https://grch37.rest.ensembl.org/variation/homo_sapiens", data=body, headers={"Content-Type": "application/json", "Accept": "application/json"})
            d = json.load(urllib.request.urlopen(req, timeout=60)); break
        except Exception as e:
            d = {}; time.sleep(5 * (k + 1))
    for rs, v in d.items():
        m = [x for x in v.get("mappings", []) if x["assembly_name"] == "GRCh37" and x["seq_region_name"] in [str(c) for c in range(1, 23)]]
        if m:
            out[rs] = (m[0]["seq_region_name"], m[0]["start"], m[0]["allele_string"])
with open(r"data/outcomes/replication/iv_rsids_grch37.tsv", "w") as fh:
    fh.write("rsid\tchr37\tpos37\talleles37\n")
    for rs in ids:
        if rs in out:
            fh.write(f"{rs}\t{out[rs][0]}\t{out[rs][1]}\t{out[rs][2]}\n")
print("lifted", len(out), "of", len(ids))
