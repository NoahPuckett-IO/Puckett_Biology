"""104_repeats_download.py -- repeat content of chromosome ends and middles for FROZEN_PLAN_REPEATS.md, through the gene-regulation plugin's UCSC calls (loaded before this file runs). Writes inputs/repeats_windows.csv (one row per window) only."""
import os, re, time, json, numpy as np, pandas as pd, vert, importlib; M85 = importlib.import_module("85_precision"); G = M85.G; HL = 20000
sc = pd.read_csv(G.R0 + "/data/species.csv", low_memory=False).drop_duplicates("taxid"); sc["b"] = sc.species.str.split().str[:2].str.join(" "); ac = dict(zip(sc.b, sc.assembly)); tx = dict(zip(sc.b, sc.taxid.astype(int)))
d = pd.read_csv("tables/episodic_pairs_named.csv"); d = d[(d.post > .8) & d.group.isin(["fishes", "fishes_new", "birds", "birds_new", "mammals", "mammals_new", "squamates", "amphibians"])]; genes = {}
for f in [G.R0 + f"/data/genes/{g}.genes.tsv.gz" for g in ("fishes", "birds", "mammals", "squamates", "amphibians")] + [f"inputs/genes_new/{g}_new.genes.tsv.gz" for g in ("fishes", "birds", "mammals")]: genes.update(vert.load_genes(f))
OUT = "inputs/repeats_windows.csv"; done = set(pd.read_csv(OUT).species) if os.path.exists(OUT) else set(); rx = re.compile(r"\d+ +([\d.]+) +[\d.]+ +[\d.]+ +\S+ +(\d+) +(\d+) +\(-?\d+\)"); skip = re.compile(r"Simple_repeat|Low_complexity|Satellite|RNA")
def union(iv, a, b):
    iv = sorted((max(x, a), min(y, b)) for x, y in iv if y > a and x < b); t, e = 0, a
    for x, y in iv:
        if y > e: t += y - max(x, e); e = y
    return t
def windows(sp):
    q = genes[tx[sp]]; n = q.groupby(["acc", "chr"]).size().reset_index(); n = n[n.chr.astype(str).str.fullmatch(r"\d+|X|Z")]; asm = ac[sp]; L = {c["name"]: c["size_bp"] for c in ucsc_chrom_sizes(asm, max_chroms=4000)["chromosomes"]}; n["L"] = n.acc.map(L); n = n.dropna().sort_values("L", ascending=False).head(6); rows = []
    for c in n.itertuples():
        for u in (.03, .08, .40, .46):
            for v in (u, 1 - u):
                m = int(v * c.L); a, b = max(0, m - HL), min(int(c.L), m + HL); r = ucsc_track_data("repeatMasker", "chr" + str(c.chr), a, b, genome=asm, max_rows=5000)
                if r["rows"] and r["rows"][0]["chrom"] != c.acc: raise LookupError(f"{sp} chr{c.chr}: name points to {r['rows'][0]['chrom']}, not {c.acc}")
                al, yo, ev = [], [], []
                for x in r["rows"]:
                    fr = [(float(g[0]), int(g[1]) - 1, int(g[2])) for g in rx.findall(x["description"])]; ev += [(s, e) for _, s, e in fr]
                    if not skip.search(x["name"].split("#")[-1]): al += [(s, e) for _, s, e in fr]; yo += [(s, e) for dv, s, e in fr if dv < 10]
                rows.append(dict(species=sp, assembly=asm, chrom=c.acc, u=u, side=int(v > .5), F=union(al, a, b) / (b - a), young=union(yo, a, b) / (b - a), any=union(ev, a, b) / (b - a), items=len(r["rows"]), truncated=r["truncated"]))
    return rows
todo = [s for r in d.itertuples() for s in (r.a, r.b)]; fail = {}
for sp in dict.fromkeys(todo):
    if sp in done: continue
    for k in range(3):
        try: rows = windows(sp); break
        except Exception as e:
            rows = None; m = str(e)[:200]; fail[sp] = type(e).__name__ + ": " + m
            if type(e).__name__ in ("NetworkRefused", "LookupError", "KeyError") or "HTTP 400" in m: break
            w = re.search(r"[Ww]ait (\d+)", m); time.sleep(int(w.group(1)) + 2 if w else 20)
    if rows: pd.DataFrame(rows).to_csv(OUT, mode="a", header=not os.path.exists(OUT), index=False); fail.pop(sp, None); print(time.strftime("%H:%M:%S"), sp, len(rows), flush=True)
    else: print("no data:", sp, fail.get(sp), flush=True)
json.dump(fail, open("inputs/repeats_missing.json", "w"), indent=1); print("finished; missing", len(fail))
