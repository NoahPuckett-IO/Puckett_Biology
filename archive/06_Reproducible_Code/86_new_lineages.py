"""86_new_lineages.py MODE -- gene positions for animals never used in this project. MODE plan: writes inputs/plan_lineages.json. MODE (worker number): downloads (needs `es` in scope, WORKER, NWORK)."""
import json, os, random, re, sys, time, glob, gzip, pandas as pd
from urllib.parse import quote
BF = os.environ.get("BF", "/home/claude/Biology_Findings"); CD = BF + "/06_Reproducible_Code"; R0 = os.environ.get("PHASE1", "/home/claude/results"); OUT = CD + "/inputs/genes_lineages"; os.makedirs(OUT, exist_ok=True); PL = CD + "/inputs/plan_lineages.json"
def make_plan():
    s = pd.read_csv(R0 + "/data/species.csv", low_memory=False); s = s[s.assembly.str.startswith("GCF")].drop_duplicates("taxid"); used = set()
    for f in glob.glob(R0 + "/data/genes/*.genes.tsv.gz") + glob.glob(CD + "/inputs/genes_new/*.genes.tsv.gz"): used |= set(pd.read_csv(f, sep="\t", header=None, usecols=[0], dtype=str)[0])
    used |= {str(x) for v in json.load(open(CD + "/inputs/genes_new/insects_taxa.json")).values() for x in (v if isinstance(v, list) else [v])} if os.path.exists(CD + "/inputs/genes_new/insects_taxa.json") else set(); f = s[~s.taxid.astype(str).isin(used)]; P = {}
    c = lambda *k: f[f["class"].isin(k)].taxid.astype(int).tolist(); P["sharks"] = dict(taxids=c("Chondrichthyes"), by="symbol", n=1500); P["fishes3"] = dict(taxids=c("Actinopteri"), by="symbol", n=1200); P["reptiles3"] = dict(taxids=c("Lepidosauria") + f[f.order.isin(["Testudines", "Crocodylia"])].taxid.astype(int).tolist(), by="symbol", n=1200); P["amphibians3"] = dict(taxids=c("Amphibia"), by="symbol", n=1200)
    inv = f[(f.kingdom == "Metazoa") & (f.phylum != "Chordata")]; P["invertebrates"] = dict(taxids=inv.taxid.astype(int).tolist(), by="name", n=900); json.dump(P, open(PL, "w")); print({k: len(v["taxids"]) for k, v in P.items()}); print(inv.groupby(["phylum", "class"]).size().to_dict())
if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "plan": make_plan()
def table(ids):
    r = []
    for i in range(0, len(ids), 220):
        for l in es("efetch.fcgi", db="gene", id=",".join(ids[i:i + 220]), rettype="tabular", retmode="text").splitlines():
            f = l.split("\t")
            if len(f) >= 15 and f[0] != "tax_id": r.append([f[0], f[2], f[5], f[7].strip().lower(), f[10], f[11], f[12], f[13], f[14]])
    return r
def search(term, m=10000): return json.loads(es("esearch.fcgi", db="gene", term=term, retmax=m, retmode="json"), strict=False)["esearchresult"]["idlist"]
REF = dict(sharks=7830, fishes3=8090, reptiles3=64176, amphibians3=8364)
def names(g, p):
    fn = f"{OUT}/{g}.names.json"
    if os.path.exists(fn): return json.load(open(fn))
    if p["by"] == "name": n = json.load(open(CD + "/inputs/genes_new/insects_names.json")); n = n if isinstance(n, list) else list(n)
    else:
        ids = search(f"txid{REF[g]}[orgn] AND alive[prop] AND \"genetype protein coding\"[prop]"); random.Random(20261221).shuffle(ids); n = []
        for i in range(0, len(ids), 220):
            for r in table(ids[i:i + 220]):
                q = r[2]
                if q and not q.startswith("LOC") and r[5] and len(q) <= 12 and q.replace("-", "").replace(".", "").isalnum() and q not in n: n.append(q)
            if len(n) >= p["n"]: break
        n = n[:p["n"]]
    json.dump(n, open(fn, "w")); print(g, "names", len(n), flush=True); return n
def jobs():
    P = json.load(open(PL)); out = []
    for g in ("sharks", "amphibians3", "reptiles3", "fishes3", "invertebrates"):
        p = P[g]; n = names(g, p); tag = "[PREF]" if p["by"] == "symbol" else "[TITL]"; per = 6 if tag == "[PREF]" else 9; ch, cur, ln = [], [], 0
        for d in n:
            q = len(quote(f" OR {d}[PREF]" if tag == "[PREF]" else f' OR "{d}"[TITL]', safe=""))
            if cur and (ln + q > 2400 or len(cur) >= 110): ch.append(cur); cur, ln = [], 0
            cur.append(d); ln += q
        ch.append(cur); out += [(g, i, c, p["taxids"][i:i + per], ch[c], tag) for c in range(len(ch)) for i in range(0, len(p["taxids"]), per)]
    return out
def work(W, N):
    J = jobs(); 
    if W < 0: print("jobs", len(J), {g: sum(j[0] == g for j in J) for g in {j[0] for j in J}}); return
    fd = f"{OUT}/done.{W}"; done = set(open(fd).read().split()) if os.path.exists(fd) else set()
    for k, (g, i, c, tx, nn, tag) in enumerate(J[W::N]):
        if f"{g}_{i}_{c}" in done: continue
        t = "(" + " OR ".join(f"txid{x}[orgn]" for x in tx) + ") AND alive[prop] AND (" + " OR ".join(f"{d}[PREF]" if tag == "[PREF]" else f'"{d}"[TITL]' for d in nn) + ")"
        for a in range(6):
            try: rows = table(search(t)); break
            except Exception as e: print("wait", type(e).__name__, str(e)[:120], flush=True); time.sleep(45)
        else: raise SystemExit("stopped after repeated failures")
        ok = set(nn); key = (lambda r: r[2]) if tag == "[PREF]" else (lambda r: r[3]); open(f"{OUT}/{g}.{W}.tsv", "a").write("".join("\t".join([r[0], r[1], key(r)] + r[4:]) + "\n" for r in rows if tag == "[PREF]" or key(r) in ok)); open(fd, "a").write(f"{g}_{i}_{c}\n")
        if k % 10 == 0: print(time.strftime("%H:%M:%S"), k, len(J[W::N]), g, len(rows), flush=True)
    print("ALL DONE", W, flush=True)
