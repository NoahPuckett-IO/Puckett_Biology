"""115_fungi.py MODE -- FROZEN_PLAN_FUNGI.md. MODE names / download need the NCBI client `es` in scope (exec after loading it, with MODE set). MODE design: counts only. MODE open: the tests."""
import os, sys, json, time, random, re, collections; from urllib.parse import quote
MODE = globals().get("MODE") or (sys.argv[1] if len(sys.argv) > 1 else "design"); CD = os.path.dirname(os.path.abspath(globals().get("__file__", "115_fungi.py"))) if "__file__" in globals() else os.getcwd(); D = "inputs/genes_fungi/"; os.makedirs(D, exist_ok=True); REF = [559292, 284812, 367110, 227321, 214684, 237561]
def table(ids):
    r = []
    for i in range(0, len(ids), 220):
        for l in es("efetch.fcgi", db="gene", id=",".join(ids[i:i + 220]), rettype="tabular", retmode="text").splitlines():
            f = l.split("\t")
            if len(f) >= 15 and f[0] != "tax_id": r.append([f[0], f[2], f[5], f[7].strip().lower(), f[10], f[11], f[12], f[13], f[14]])
    return r
def search(t, m=10000): return json.loads(es("esearch.fcgi", db="gene", term=t, retmax=m, retmode="json"), strict=False)["esearchresult"]["idlist"]
if MODE == "names":
    C = collections.defaultdict(set); R = {}
    for x in REF:
        ids = search(f'txid{x}[orgn] AND alive[prop] AND "genetype protein coding"[prop]'); t = table(ids); n = collections.Counter(q[3] for q in t); R[x] = len(ids); print(x, len(ids), len(n), flush=True)
        for d, k in n.items():
            if k == 1 and 6 <= len(d) <= 70 and not re.search(r"hypothetical|uncharacter|unknown|predicted|putative protein$|domain-containing|family protein|conserved", d) and '"' not in d: C[d].add(x)
    N = sorted(d for d, v in C.items() if len(v) >= 3) + sorted(d for d, v in C.items() if len(v) == 2); json.dump(N[:1400], open(D + "names.json", "w")); print("names", len(N), "shared by 3 or more", sum(len(v) >= 3 for v in C.values()))
if MODE == "download":
    import pandas as pd, importlib; sys.path.insert(0, os.getcwd()); G = importlib.import_module("regions"); s = pd.read_csv(G.R0 + "/data/species.csv", low_memory=False); s = s[s.assembly.str.startswith("GCF") & (s.kingdom == "Fungi")].drop_duplicates("taxid"); tx = s.taxid.astype(int).tolist(); N = json.load(open(D + "names.json")); ch, cur, ln = [], [], 0
    for d in N:
        q = len(quote(f' OR "{d}"[TITL]', safe=""))
        if cur and ln + q > 2300: ch.append(cur); cur, ln = [], 0
        cur.append(d); ln += q
    ch.append(cur); J = [(c, i) for c in range(len(ch)) for i in range(0, len(tx), 12)]; fd = D + f"done.{W_}"; done = set(open(fd).read().split()) if os.path.exists(fd) else set(); print("species", len(tx), "jobs", len(J), flush=True)
    for k, (c, i) in enumerate(J[W_::N_]):
        if f"{c}_{i}" in done: continue
        t = "(" + " OR ".join(f"txid{x}[orgn]" for x in tx[i:i + 12]) + ") AND alive[prop] AND (" + " OR ".join(f'"{d}"[TITL]' for d in ch[c]) + ")"
        for a in range(6):
            try: rows = table(search(t)); break
            except Exception as e: print("wait", type(e).__name__, str(e)[:120], flush=True); time.sleep(45)
        else: raise SystemExit("stopped")
        ok = set(ch[c]); open(D + f"fungi.{W_}.tsv", "a").write("".join("\t".join([r[0], r[1], r[3]] + r[4:]) + "\n" for r in rows if r[3] in ok)); open(fd, "a").write(f"{c}_{i}\n")
        if k % 10 == 0: print(time.strftime("%H:%M:%S"), k, len(J[W_::N_]), len(rows), flush=True)
    print("ALL DONE", W_, flush=True)
if MODE in ("design", "open"):
    import glob, importlib, numpy as np, pandas as pd, pairwise as P, vert, warnings; warnings.filterwarnings("ignore"); S = P.S; G = S.G; M85 = importlib.import_module("85_precision"); raw = pd.concat([pd.read_csv(f, sep="\t", header=None, dtype=str) for f in sorted(glob.glob(D + "fungi.[0-9].tsv*"))]).drop_duplicates(); raw.to_csv(D + "fungi_all.tsv.gz", sep="\t", header=False, index=False); sc = pd.read_csv(G.R0 + "/data/species.csv", low_memory=False).drop_duplicates("taxid"); lin = {int(t): str(l).split(";") for t, l in zip(sc.taxid, sc.lineage)}; X = {t: d for t, d in vert.load_genes(D + "fungi_all.tsv.gz").items() if t in lin and len(d) >= 100}; pr = P.taxonomy_pairs({t: lin[t] for t in X}); p = pd.concat([d.rename(columns={"acc": "chrom"})[["chrom", "mid"]].reset_index().rename(columns={"sym": "gene"}).assign(species=t) for t, d in X.items()]); F = P.frames(p, [(a, b, np.nan) for a, b, _ in pr]); B = M85.standard(M85.slopes(F)); print("species", len(X), "median genes", np.median([len(d) for d in X.values()]), "pairs", len(pr), "usable", B.pair.nunique(), "chromosomes", len(B))
    if MODE == "open":
        rows = []; rep = lambda l, r: (rows.append(dict(test=l, **r)), print(l, {a: round(float(b), 4) for a, b in r.items()}, flush=True)); col = ["pair", "chrom", "d"]; rep("U1", S.test(B[col], B=10000, seed=1)); rng = np.random.default_rng(1); H = [(h.pos.values, 1 / (h.v + np.median(h.v) * .1 + (1.4826 * np.median(np.abs(h.pos))) ** 2).values) for _, h in B.groupby("pair")]; XY = []
        for _ in range(200):
            q = []
            for x, w in H: i = rng.permutation(len(x)); a, b = i[: len(x) // 2], i[len(x) // 2:]; q.append((np.average(x[a], weights=w[a]), np.average(x[b], weights=w[b])))
            XY.append(q)
        XY = np.array(XY); sc_ = np.array([np.sqrt(np.mean(x ** 2)) for x, _ in H]); XY = XY / sc_[None, :, None]; c = lambda s: np.mean(np.sum(XY[:, :, 0] * XY[:, :, 1] * s, 1) / np.sqrt(np.sum(XY[:, :, 0] ** 2, 1) * np.sum(XY[:, :, 1] ** 2, 1))); o = c(1); nul = [c(rng.choice([-1, 1], len(H))) for _ in range(10000)]; rep("U2", dict(pairs=len(H), r=o, p=(1 + np.sum(np.array(nul) >= o)) / 10001)); f = F.assign(u=rng.permutation(F.u.values)); rep("U3", S.test(M85.standard(M85.slopes(f))[col], B=10000, seed=1)); pd.DataFrame(rows).to_csv("tables/fungi_test.csv", index=False); F.to_pickle("inputs/frames_fungi.pkl")
