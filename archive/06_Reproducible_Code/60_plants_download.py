"""60_plants_download.py -- gene positions for annotated land plants, matched by exact RefSeq gene description. Needs `es` (NCBI E-utilities GET) in scope.
Names: descriptions borne by exactly one gene in Vitis vinifera and exactly one in Oryza sativa Japonica (a eudicot and a monocot)."""
import json, os, random, re, time, pandas as pd
from collections import Counter; from urllib.parse import quote
BF = os.environ.get("BF", "/home/claude/Biology_Findings"); OUT = BF + "/06_Reproducible_Code/inputs/genes_new"; R0 = os.environ.get("PHASE1", "/home/claude/results")
s = pd.read_csv(R0 + "/data/species.csv", low_memory=False); s = s[(s.kingdom == "Viridiplantae") & s.assembly.str.startswith("GCF")].drop_duplicates("taxid"); ALL = s.taxid.astype(int).tolist()
def table(ids):
    r = []
    for i in range(0, len(ids), 220):
        for l in es("efetch.fcgi", db="gene", id=",".join(ids[i:i + 220]), rettype="tabular", retmode="text").splitlines():
            f = l.split("\t")
            if len(f) >= 15 and f[0] != "tax_id": r.append([f[0], f[2], f[7].strip().lower(), f[10], f[11], f[12], f[13], f[14]])
    return r
def search(term): return json.loads(es("esearch.fcgi", db="gene", term=term, retmax=10000, retmode="json"), strict=False)["esearchresult"]["idlist"]
def search_all(tax):
    ids = []
    for c in range(0, 40000, 9999):
        r = json.loads(es("esearch.fcgi", db="gene", term=f'txid{tax}[orgn] AND alive[prop] AND "genetype protein coding"[prop]', retmax=9999, retstart=c, retmode="json"), strict=False)["esearchresult"].get("idlist", []); ids += r
        if len(r) < 9999: break
    return list(dict.fromkeys(ids))
fn = OUT + "/plants_names.json"
if not os.path.exists(fn):
    cnt = []
    for tax in (29760, 39947): r = table(search_all(tax)); cnt.append(Counter(x[2] for x in r)); print(tax, len(r), flush=True)
    bad = re.compile(r"uncharacter|-like|probable|putative|loc\d|hypothetical|pseudogene|transposon|retro|disease resistance|f-box")
    n = [d for d in cnt[0] if cnt[0][d] == 1 and cnt[1].get(d) == 1 and 8 <= len(d) <= 75 and re.fullmatch(r"[a-z0-9 ,/'-]+", d) and not bad.search(d)]; print("names single-copy in both", len(n)); random.Random(20261220).shuffle(n); json.dump(n[:1500], open(fn, "w"))
n = json.load(open(fn)); ok = set(n); fo, fd = OUT + "/plants.genes.tsv", OUT + "/plants.done"; done = set(open(fd).read().split()) if os.path.exists(fd) else set(); chunks, cur, ln = [], [], 0
for d in n:
    q = len(quote(f' OR "{d}"[TITL]', safe=""))
    if cur and ln + q > 2500: chunks.append(cur); cur, ln = [], 0
    cur.append(d); ln += q
chunks.append(cur); jobs = [(i, c) for c in range(len(chunks)) for i in range(0, len(ALL), 10)]; print("species", len(ALL), "names", len(n), "jobs", len(jobs), flush=True)
for k, (i, c) in enumerate(jobs):
    if f"{i}_{c}" in done: continue
    rows = [r for r in table(search("(" + " OR ".join(f"txid{t}[orgn]" for t in ALL[i:i + 10]) + ") AND alive[prop] AND (" + " OR ".join(f'"{d}"[TITL]' for d in chunks[c]) + ")")) if r[2] in ok]
    open(fo, "a").write("".join("\t".join(r) + "\n" for r in rows)); open(fd, "a").write(f"{i}_{c}\n")
    if k % 20 == 0: print(time.strftime("%H:%M:%S"), k, len(rows), flush=True)
print("ALL DONE")
