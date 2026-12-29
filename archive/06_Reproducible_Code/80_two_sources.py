"""80_two_sources.py -- are the shared shifts produced by annotation or assembly error? EXPLORATORY, after the main result.
Two sources for the same species: NCBI (RefSeq) and Ensembl 116. They use different annotation pipelines and, for many species, different assemblies.
A. Technical floor: compare a species with ITSELF across the two sources. True shift = 0 (plus polymorphism when the assemblies differ).
B. Cross-source coordination: for a pair of species, multiply the shift of chromosome c measured in NCBI by the shift of ANOTHER chromosome c' measured in Ensembl. Error private to a source cannot contribute. Reported for all pairs, and for pairs where BOTH species have different assemblies in the two sources.
Null: flip each chromosome's sign, the same way in both sources."""
import sys, glob, json, importlib, numpy as np, pandas as pd, pairwise as P, warnings; warnings.filterwarnings("ignore"); S = P.S; G = S.G; C6 = S.C6; X = importlib.import_module("52_shift_axes"); import vert, os
ds = json.load(open("inputs/ensembl/datasets.json")); breeds = ("ssbamei ssberkshire sshampshire ssjinhua sslandrace sslargewhite ssmeishan sspietrain ssrongchang sstibetan ssusmarc sswuzhishan bihybrid cldingo ttruncatus_x").split()
def ens(name):
    f = f"inputs/ensembl/{name}.tsv"
    if not os.path.exists(f): return None
    g = pd.read_csv(f, sep="\t", dtype=str).dropna(subset=["external_gene_name"]); g.columns = ["id", "gene", "chrom", "start", "end"]; g["gene"] = g.gene.str.upper(); g["mid"] = (g.start.astype(float) + g.end.astype(float)) / 2; g["glen"] = g.end.astype(float) - g.start.astype(float) + 1
    g = g[g.groupby("gene").id.transform("nunique") == 1].drop_duplicates("gene"); n = g.groupby("chrom").gene.transform("size"); g = g[(n >= 15) & ~g.chrom.str.contains(r"MT|PATCH|CHR_|HSCHR", regex=True)]; return g.set_index("gene")[["chrom", "mid", "glen"]]
def ncbi(group):
    out = {}
    for x in (group, group + "_new"):
        if os.path.exists(f"inputs/{x}_positions.pkl"):
            p = pd.read_pickle(f"inputs/{x}_positions.pkl")
            for s, h in p.groupby("species"):
                h = h.assign(gene=h.gene.str.upper()).drop_duplicates("gene").set_index("gene")[["chrom", "mid"]]; out[s] = h if s not in out or len(h) > len(out[s]) else out[s]
    return out
def key(s): a = s.split("_"); return (a[0][0] + a[1]).lower()
def units(a, b, k):
    f = P.pair_frame(a, b, k); return None if f is None else X.slopes(f)
def cross(L):
    """L: list of (x, y) arrays, shift of the same chromosomes in two sources; products of different chromosomes only"""
    num = den = 0.; per = []
    for x, y in L:
        x = x / np.sqrt(np.mean(x ** 2)); y = y / np.sqrt(np.mean(y ** 2)); n = len(x); v = (x.sum() * y.sum() - (x * y).sum()) / (n - 1); num += v; den += n; per.append((v, n))
    return num / den, np.array(per)
def ctest(L, B=4000, seed=0):
    rng = np.random.default_rng(seed); o, per = cross(L); z = [cross([(x * f, y * f) for x, y in L for f in [rng.choice([-1, 1], len(x))]])[0] for _ in range(B)]; i = rng.integers(0, len(per), (4000, len(per))); bs = per[i, 0].sum(1) / per[i, 1].sum(1); return dict(pairs=len(L), units=int(per[:, 1].sum()), coordination=o, lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5), p=(1 + np.sum(np.array(z) >= o)) / (B + 1))
if __name__ == "__main__":
    sc = pd.read_csv(G.R0 + "/data/species.csv", low_memory=False); names = {d[0].replace("_gene_ensembl", ""): d[1] for d in ds}; rows, floor = [], []; allL = {"all": [], "different assemblies": [], "ncbi": [], "ens": []}; tech = []
    for g in ("fishes", "birds", "mammals"):
        N = ncbi(g); E = {}
        for s in N:
            if key(s) in names:
                e = ens(key(s) + "_gene_ensembl")
                if e is not None and len(e) > 300 and e.chrom.nunique() <= 60: E[s] = e
        same = {}
        for s, e in E.items():
            f = P.pair_frame(N[s], e[["chrom", "mid"]], 0)
            if f is None: continue
            same[s] = float(np.mean(np.abs(f.z) < .02)); u = X.slopes(f); tech.append(dict(group=g, species=s, ensembl=names[key(s)].split("(")[-1].rstrip(")"), shared_regions=len(f), identical=same[s], units=len(u), sd_pos=u.pos.std() if len(u) else np.nan, rms_pos=np.sqrt(np.mean(u.pos ** 2)) if len(u) else np.nan, mean_pos=u.pos.mean() if len(u) else np.nan)); u["pair"] = s; floor.append(u.assign(group=g, diff=same[s] < .6))
        T = S.TREES[g](); ok = sorted(same); pr = S.disjoint_pairs(T, ok); print(g, "species in both sources", len(ok), "with different assemblies", sum(v < .6 for v in same.values()), "pairs", len(pr)); L = {"all": [], "different assemblies": [], "ncbi": [], "ens": []}; amp = []
        for k, (a, b, t) in enumerate(pr):
            un, ue = units(N[a], N[b], k), units(E[a][["chrom", "mid"]], E[b][["chrom", "mid"]], k)
            if un is None or ue is None or not len(un) or not len(ue): continue
            m = E[a].join(N[a].chrom.rename("nc"), how="inner").groupby("chrom").nc.agg(lambda x: x.mode()[0]); ue["chrom"] = ue.chrom.map(m); ue = ue.drop_duplicates("chrom"); j = un.set_index("chrom")[["pos", "len"]].join(ue.set_index("chrom")[["pos", "len"]], rsuffix="_e", how="inner").dropna()
            if len(j) < 4: continue
            q = (j.pos.values, j.pos_e.values); L["all"].append(q); amp.append(np.corrcoef(*q)[0, 1]); L["ncbi"].append((q[0], q[0])); L["ens"].append((q[1], q[1]))
            if same[a] < .6 and same[b] < .6: L["different assemblies"].append(q)
        for lab, l in L.items():
            allL[lab] += l
            if len(l) >= 3: rows.append(dict(group=g, test=lab, **ctest(l), same_chromosome_r=np.median(amp))); print("  ", lab, {a: round(b, 4) if isinstance(b, float) else b for a, b in rows[-1].items() if a not in ("group", "test")})
    for lab, l in allL.items(): rows.append(dict(group="pooled", test=lab, **ctest(l))); print("pooled", lab, {a: round(b, 4) if isinstance(b, float) else b for a, b in rows[-1].items() if a not in ("group", "test")})
    tech = pd.DataFrame(tech); tech.to_csv("tables/two_sources_floor.csv", index=False); Fl = pd.concat(floor); Fl.to_csv("tables/two_sources_floor_units.csv", index=False)
    for d, h in Fl.groupby("diff"):
        D = h.rename(columns={"pos": "d"})[["pair", "chrom", "d"]]; r = S.test(D[D.groupby("pair").d.transform(lambda x: np.any(x != 0))], B=2000); print("species against itself;", "different assemblies" if d else "same assembly", "| rms shift %.4f median |shift| %.4f units %d species %d |" % (np.sqrt(np.mean(h.pos ** 2)), h.pos.abs().median(), len(h), h.pair.nunique()), {a: round(b, 3) for a, b in r.items()}); rows.append(dict(group="floor", test="different assemblies" if d else "same assembly", rms=np.sqrt(np.mean(h.pos ** 2)), **r))
    for g in ("fishes", "birds", "mammals"):
        q = pd.concat([pd.read_csv(f"tables/slopes_{x}.csv") for x in (g, g + "_new")]); print(g, "between-species rms shift %.4f median |shift| %.4f" % (np.sqrt(np.mean(q.pos ** 2)), q.pos.abs().median()), "| floor", {k: round(np.sqrt(np.mean(h.pos ** 2)), 4) for k, h in Fl[Fl.group == g].groupby("diff")})
    pd.DataFrame(rows).to_csv("tables/two_sources.csv", index=False)
