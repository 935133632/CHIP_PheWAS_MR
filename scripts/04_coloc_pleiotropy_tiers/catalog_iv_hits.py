"""GWAS Catalog associations (P < 5e-8) of each CHIP instrument, looked up by rsID (REST API v2). Output: data/outcomes/finngen_r13/catalog_iv_hits.tsv"""
import csv, json, time, urllib.request
rows = list(csv.DictReader(open('data/outcomes/replication/iv_rsids.tsv'), delimiter='\t'))
out = []
for r in rows:
    rs = r['rsid']; page = 0
    while True:
        u = 'https://www.ebi.ac.uk/gwas/rest/api/v2/associations?rs_id=%s&size=500&page=%d' % (rs, page)
        for att in range(3):
            try:
                d = json.load(urllib.request.urlopen(u, timeout=40)); break
            except Exception as e:
                d = None; time.sleep(3)
        if d is None: print('FAIL', rs); break
        for a in d.get('_embedded', {}).get('associations', []):
            if a.get('p_value') is not None and a['p_value'] < 5e-8:
                out.append([rs, r['chr'], r['pos'], a['p_value'], '|'.join(t['efo_trait'] for t in a.get('efo_traits', [])), '|'.join(a.get('reported_trait', [])), a.get('accession_id'), a.get('pubmed_id'), ','.join(a.get('mapped_genes', []))])
        tp = d.get('page', {}).get('totalPages', 1); page += 1
        if page >= tp: break
print(len(out))
with open('data/outcomes/finngen_r13/catalog_iv_hits.tsv', 'w', encoding='utf-8', newline='') as f:
    w = csv.writer(f, delimiter='\t'); w.writerow(['rsid','chr','pos','p','efo_traits','reported_trait','gcst','pmid','genes']); w.writerows(out)
