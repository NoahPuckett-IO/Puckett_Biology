"""23_insects.py -- gene positions for annotated insects, matched by exact RefSeq gene description (insect symbols are mostly anonymous). Needs `es` (NCBI E-utilities GET) in scope."""
import json, os, random, re, time, pandas as pd
OUT = os.environ.get("BF", "/home/claude/Biology_Findings") + "/06_Reproducible_Code/inputs/genes_new"; R0 = os.environ.get("PHASE1", "/home/claude/results"); os.makedirs(OUT, exist_ok=True)
s = pd.read_csv(R0 + "/data/species.csv", low_memory=False); s = s[s.assembly.str.startswith("GCF")].drop_duplicates("taxid"); tx = {o: s[s.order == o].taxid.astype(int).tolist() for o in ("Diptera", "Hymenoptera", "Lepidoptera", "Coleoptera")}; json.dump(tx, open(OUT + "/insects_taxa.json", "w")); allt = [t for v in tx.values() for t in v]; print({k: len(v) for k, v in tx.items()})
def table(ids):
    r = []
    for i in range(0, len(ids), 220):
        for l in es("efetch.fcgi", db="gene", id=",".join(ids[i:i + 220]), rettype="tabular", retmode="text").splitlines():
            f = l.split("\t")
            if len(f) >= 15 and f[0] != "tax_id": r.append([f[0], f[2], f[7].strip().lower(), f[10], f[11], f[12], f[13], f[14]])
    return r
def search(term): return json.loads(es("esearch.fcgi", db="gene", term=term, retmax=10000, retmode="json"), strict=False)["esearchresult"]["idlist"]
fn = OUT + "/insects_names.json"
if not os.path.exists(fn):
    ids = search('txid7070[orgn] AND alive[prop] AND "genetype protein coding"[prop]'); random.Random(20261220).shuffle(ids); n = []; i = 0
    while len(n) < 900 and i < len(ids):
        for r in table(ids[i:i + 220]):
            d = r[2]
            if 8 <= len(d) <= 70 and re.fullmatch(r"[a-z0-9 ,/'-]+", d) and not re.search(r"uncharacter|-like|probable|putative|loc\d|odorant|gustatory|cytochrome p450|zinc finger protein|trypsin|histone|cuticle", d) and d not in n: n.append(d)
        i += 220
    json.dump(n[:900], open(fn, "w"))
n = json.load(open(fn)); fo, fd = OUT + "/insects.genes.tsv", OUT + "/insects.done"; done = set(open(fd).read().split()) if os.path.exists(fd) else set(); ok = set(n); chunks, cur, ln = [], [], 0                       # keep each request short: the server rejects very long addresses
from urllib.parse import quote
for d in n:
    q = len(quote(f' OR "{d}"[TITL]', safe=""))
    if cur and ln + q > 2600: chunks.append(cur); cur, ln = [], 0
    cur.append(d); ln += q
chunks.append(cur); jobs = [(i, c) for i in range(0, len(allt), 8) for c in range(len(chunks))]; print("names", len(n), "jobs", len(jobs), flush=True)
for k, (i, c) in enumerate(jobs):
    if f"{i}_{c}" in done: continue
    rows = [r for r in table(search("(" + " OR ".join(f"txid{t}[orgn]" for t in allt[i:i + 8]) + ") AND alive[prop] AND (" + " OR ".join(f'"{d}"[TITL]' for d in chunks[c]) + ")")) if r[2] in ok]
    open(fo, "a").write("".join("\t".join(r) + "\n" for r in rows)); open(fd, "a").write(f"{i}_{c}\n")
    if k % 25 == 0: print(time.strftime("%H:%M:%S"), k, len(rows), flush=True)
print("ALL DONE")
