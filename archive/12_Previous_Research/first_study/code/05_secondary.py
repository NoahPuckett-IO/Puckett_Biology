#!/usr/bin/env python3
"""05_secondary.py -- Lepidoptera homology, vertebrate homology, replicates, growth law, scale spectrum, theory check.
Inputs: data/ (from 03_build.py; genes/*.tsv.gz from 02_download_genes.py; wright2024/ from Wright et al. 2024, GitHub).
Writes tables/*.csv and tables/results.json."""
import os, re, json, tarfile, importlib, warnings
import numpy as np, pandas as pd, scipy.stats as st
import sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import kglib as K, pairs as PR, vert as VT, growthlaw as GL
g4 = importlib.import_module("04_global")
warnings.filterwarnings("ignore", category=RuntimeWarning)
D, T = HERE + "/../data", HERE + "/../tables"; W = D + "/wright2024"; os.makedirs(T, exist_ok=True)
R = {}; rng = np.random.default_rng(3)

# ---------------------------------------------------------------- 1. Lepidoptera: homologous (Merian) chromosomes
pm = pd.read_csv(W + "/prop.tsv", sep="\t"); au = pm[pm.assigned_ref_chr != "MZ"]
LM = au.pivot_table(index="species", columns="assigned_ref_chr", values="length", aggfunc="first"); LL = np.log(LM)
tree = K.parse_newick(open(W + "/tree.nwk").read()); tp = set(K.tips(tree))
nm = [s for s in LL.index if LL.loc[s].notna().sum() >= 20 and s in tp]; P = K.sister_pairs(tree, nm)
LP = pd.DataFrame([dict(a=a, b=b, d=d, U=(LL.loc[b] - LL.loc[a]).mean(), s2=(LL.loc[b] - LL.loc[a]).var(), n=(LL.loc[b] - LL.loc[a]).notna().sum()) for a, b, d in P])
LP.to_csv(T + "/lepidoptera_pairs.csv", index=False)
C, Psi = PR.C_psi(LP.U, LP.s2, LP.n); bs = np.array([PR.C_psi(*[LP[k].values[j] for k in ("U", "s2", "n")]) for j in rng.integers(0, len(LP), (2000, len(LP)))])
R["lep"] = dict(pairs=len(LP), C=C, C_ci=np.percentile(bs[:, 0], [2.5, 97.5]).tolist(), Psi=Psi, Psi_ci=np.percentile(bs[:, 1], [2.5, 97.5]).tolist(), msU=(LP.U ** 2).mean(), indep=(LP.s2 / LP.n).mean())
# elasticity of every chromosome against its relative repeat density
rp = pd.read_csv(W + "/combined_repeat_counts_per_chr_and_Merian.tsv", sep="\t", header=None, names="species chr s e rep".split()).drop_duplicates(["species", "chr"])
rep = dict(zip(zip(rp.species, rp.chr), rp.rep)); au = au.assign(rep=[rep.get(k) for k in zip(au.species, au.chr)])
RM = au.pivot_table(index="species", columns="assigned_ref_chr", values="rep", aggfunc="first")
q = RM.div((RM * LM).sum(axis=1) / LM.where(RM.notna()).sum(axis=1), axis=0).mean()
Z = pd.DataFrame([LL.loc[b] - LL.loc[a] for a, b, d in P]); Z.index = range(len(P))
G = np.array([np.log(LM.loc[b][Z.loc[i].notna()].sum() / LM.loc[a][Z.loc[i].notna()].sum()) for i, (a, b, d) in enumerate(P)])


def elast(j):
    o = []
    for m in Z.columns:
        z = Z[m].values[j]; ok = ~np.isnan(z); o.append(K.slope0(G[j][ok], z[ok]))
    return np.array(o)


e = elast(np.arange(len(P))); be = np.array([elast(rng.integers(0, len(P), len(P))) for _ in range(1000)])
E = pd.DataFrame(dict(merian=Z.columns, elasticity=e, lo=np.percentile(be, 2.5, axis=0), hi=np.percentile(be, 97.5, axis=0), rel_repeat=q[Z.columns].values)); E.to_csv(T + "/lepidoptera_elasticity.csv", index=False)
k = [st.linregress(E.rel_repeat, b).slope for b in be]
R["kappa"] = dict(est=st.linregress(E.rel_repeat, e).slope, ci=np.percentile(k, [2.5, 97.5]).tolist(), elast_range=[e.min(), e.max()])
zZ = pm[pm.assigned_ref_chr == "MZ"].set_index("species").length; zr = []
for a, b, d in P:
    if a in zZ.index and b in zZ.index:
        z = (LL.loc[b] - LL.loc[a]).dropna(); zr.append((abs(np.log(zZ[b] / zZ[a]) - z.mean()) / z.std(), (abs(z - z.mean()) / z.std()).mean()))
zr = np.array(zr); R["lepZ"] = dict(pairs=len(zr), Z=np.median(zr[:, 0]), auto=np.median(zr[:, 1]), p=st.wilcoxon(zr[:, 0], zr[:, 1]).pvalue)

# ---------------------------------------------------------------- 2. vertebrates: homology from shared gene symbols
S = pd.read_csv(D + "/species.csv.gz", low_memory=False); CH = pd.read_csv(D + "/chromosomes.csv.gz"); S["group"] = [g4.group(l) for l in S.lineage]
St = S.drop_duplicates("taxid").set_index("taxid"); Lname = {a: {n: (l, kk) for n, l, kk in zip(g["name"], g["length"], g["kind"])} for a, g in CH.groupby("assembly")}


def nrm(s):
    s = re.sub(r"^(chromosome|chrom|chr|lg)[_\s\-:]*", "", str(s), flags=re.I); return s.lstrip("0") or "0"


rows, long, GG = [], [], {}
for grp in ("mammals", "birds", "squamates", "amphibians", "fishes"):
    gg = VT.load_genes(f"{D}/genes/{grp}.genes.tsv.gz"); GG.update(gg); tx = [t for t in gg if t in St.index and len(gg[t]) >= 200]
    for fa, f in St.loc[tx, ["family", "genus", "assembly"]].groupby("family"):
        pl = []
        for _, qq in f.sort_values("genus").groupby("genus"):
            ix = list(qq.index); pl += [(ix[i], ix[i + 1]) for i in range(0, len(ix) - 1, 2)]
        used = {x for p in pl for x in p}; rest = [t for t in f.index if t not in used]; pl += [(rest[i], rest[i + 1]) for i in range(0, len(rest) - 1, 2)]
        for a, b in pl:
            H, ns = VT.homologues(gg[a], gg[b]); ca, cb = (gg[t].drop_duplicates("acc").set_index("acc").chr for t in (a, b)); La, Lb = Lname.get(St.assembly[a], {}), Lname.get(St.assembly[b], {}); zz = []
            for x, y, kk in H:
                u, v = La.get(nrm(ca[x])), Lb.get(nrm(cb[y]))
                if u and v:
                    zz.append((u[0], v[0], "sex" if "sex" in (u[1], v[1]) else "auto", kk))
            aa = [t for t in zz if t[2] == "auto"]
            if len(aa) < 5:
                continue
            la, lb = np.log([t[0] for t in aa]), np.log([t[1] for t in aa]); z = lb - la
            rows.append(dict(grp=grp, fam=fa, ta=a, tb=b, a=St.species[a], b=St.species[b], n=len(z), U=z.mean(), s2=z.var(ddof=1), sda=la.std(ddof=1), sdb=lb.std(ddof=1), gma=la.mean(), gmb=lb.mean()))
            long += [(len(rows) - 1, grp) + t for t in zz]
VP = pd.DataFrame(rows); VL = pd.DataFrame(long, columns="pair grp La Lb kind ngenes".split()); VP.to_csv(T + "/vertebrate_pairs.csv", index=False); VL.to_csv(T + "/vertebrate_chromosomes.csv", index=False)
R["vert"] = {g: {k: float(v) for k, v in PR.summarise(f, rng, clus="fam").items()} for g, f in [("all", VP)] + list(VP.groupby("grp"))}
VL["z"] = np.log(VL.Lb / VL.La); m = VL[VL.kind == "auto"].groupby("pair").z.agg(["mean", "std"]); VL["t"] = (VL.z - m["mean"][VL.pair].values).abs() / m["std"][VL.pair].values
sx = VL[VL.kind == "sex"].groupby("pair").t.mean(); h = sx - VL[(VL.kind == "auto") & VL.pair.isin(sx.index)].groupby("pair").t.mean(); R["vert_sex"] = dict(pairs=len(h), median_diff=h.median(), p=st.wilcoxon(h).pvalue)

# ---------------------------------------------------------------- 3. same-species replicates (technical + within-species noise)
RS = pd.read_csv(D + "/replicates/species.csv.gz", low_memory=False); RC = pd.read_csv(D + "/replicates/chromosomes.csv.gz")
ok = lambda s: s[(s.n_auto >= 5) & (s.placed >= .9) & (s.placed <= 1.001) & (s.contig_n50 >= 1e5)].drop_duplicates("species").set_index("species")
A, B = ok(S), ok(RS); X1, X2 = ({a: np.sort(np.log(g.values)) for a, g in c[c.kind == "auto"].groupby("assembly").length} for c in (CH, RC)); rr = []
for s in A.index.intersection(B.index):
    x, y = X1[A.assembly[s]], X2[B.assembly[s]]
    if len(x) == len(y):
        rr.append(dict(species=s, group=A.group[s], half=A.half[s], n=len(x), U=(y - x).mean(), s2=(y - x).var(ddof=1)))
RP = pd.DataFrame(rr); RP.to_csv(T + "/replicate_pairs.csv", index=False)

# ---------------------------------------------------------------- 4. growth law s2 = a + b|U|^p on congeneric pairs
Q = []
for half in ("explore", "confirm"):
    s_, x_ = g4.load(half); d = g4.draw(s_, g4.Pairs(x_), "genus", np.random.default_rng(2)); Q.append(d[d.s2r < .25].assign(half=half))
Q = pd.concat(Q); Q.to_csv(T + "/congener_pairs_one_draw.csv", index=False)


def law(U, s2, cl):
    a, b, p, c = GL.fit(U, s2); ci = GL.boot_p(U, s2, cl)[:, 2]; return dict(n=len(U), floor_sd=a ** .5, b=b, p=p, p_ci=ci.tolist())


R["law"] = dict(explore=law(*[Q[Q.half == "explore"][c] for c in ("U", "s2r", "cl")]), confirm=law(*[Q[Q.half == "confirm"][c] for c in ("U", "s2r", "cl")]), vertebrates=law(VP.U, VP.s2, VP.fam), lepidoptera=law(LP.U, LP.s2, LP.a))
R["tech"] = [dict(half=h, group=g, congeners=len(x), med_congener=x.U.abs().median(), replicates=len(r), med_replicate=r.U.abs().median(), p=st.mannwhitneyu(x.U.abs(), r.U.abs(), alternative="greater").pvalue)
             for (h, g), x in Q.groupby(["half", "group"]) for r in [RP[(RP.group == g) & (RP.half == h)]] if len(x) >= 20 and len(r) >= 20]


# ---------------------------------------------------------------- 5. variance of local expansion against window size
def runs(ca, pa, cb, pb):
    o = []
    for _, g in pd.DataFrame(dict(ca=ca, pa=pa, cb=cb, pb=pb)).groupby(["ca", "cb"]):
        if len(g) < 4:
            continue
        g = g.sort_values("pa"); s = np.diff(g.pb.rank().values); x, y, i0, ii = g.pa.values, g.pb.values, 0, []
        for i in range(1, len(g)):
            if abs(s[i - 1]) != 1 or (i - i0 >= 2 and s[i - 1] != s[i0]):
                ii.append((i0, i)); i0 = i
        ii.append((i0, len(g))); o += [(x[i:j] - x[i], np.abs(y[i:j] - y[i])) for i, j in ii if j - i >= 2]
    return o


def spec(rs, sc, U0, minw=15):
    r, gm, v = np.exp(U0), np.exp(U0 / 2), []
    for L in sc:
        u = []
        for a, b in rs:
            x, i = (a + b / r) / 2, 0
            while True:
                j = np.searchsorted(x, x[i] + L / gm)
                if j >= len(x):
                    break
                if a[j] > a[i] and b[j] > b[i]:
                    u.append(np.log((b[j] - b[i]) / (a[j] - a[i])))
                i = j
        v.append(np.var(u, ddof=1) if len(u) >= minw else np.nan)
    return v


def slope(M, sc):
    M = M[np.isfinite(M).all(1)]; f = lambda x: st.linregress(np.log(sc), np.log(np.median(x, axis=0))).slope
    return dict(slope=f(M), ci=np.percentile([f(M[rng.integers(0, len(M), len(M))]) for _ in range(1000)], [2.5, 97.5]).tolist(), pairs=len(M))


rec = []
with tarfile.open(W + "/busco.tar.gz") as t:
    for mm in t:
        b = os.path.basename(mm.name); s = b[:-4]
        if mm.isfile() and b.endswith(".tsv") and not b.startswith("._") and s in set(nm):
            for l in t.extractfile(mm).read().decode("utf8", "replace").splitlines():
                f = l.split("\t")
                if len(f) >= 6 and f[1] == "Complete":
                    rec.append((s, f[0], f[2].split(":")[0], (int(f[3]) + int(f[4])) / 2))
BU = {s: g.drop_duplicates("busco").set_index("busco") for s, g in pd.DataFrame(rec, columns="species busco chr mid".split()).groupby("species")}
cm = dict(zip(zip(au.species, au.chr), au.assigned_ref_chr)); s1, s2 = np.array([.03, .06, .125, .25, .5, 1, 2, 4, 8]) * 1e6, np.array([2, 4, 8, 16, 32]) * 1e6; SL, SV = [], []
for a, b, d in P:
    a1, b1 = BU[a], BU[b]; ix = a1.index.intersection(b1.index); ma, mb = [cm.get((a, x)) for x in a1.chr[ix]], [cm.get((b, x)) for x in b1.chr[ix]]; kk = np.array([x is not None and x == y for x, y in zip(ma, mb)])
    SL.append(spec(runs(a1.chr[ix].values[kk], a1.mid[ix].values[kk], b1.chr[ix].values[kk], b1.mid[ix].values[kk]), s1, (LL.loc[b] - LL.loc[a]).mean()))
for r in VP.itertuples():
    a1, b1 = GG[r.ta], GG[r.tb]; ix = a1.index.intersection(b1.index); SV.append(spec(runs(a1.acc[ix].values, a1.mid[ix].values, b1.acc[ix].values, b1.mid[ix].values), s2, r.U))
SL, SV = np.array(SL), np.array(SV); pd.DataFrame(SL, columns=s1).to_csv(T + "/spectrum_lepidoptera.csv", index=False); pd.DataFrame(SV, columns=s2).to_csv(T + "/spectrum_vertebrates.csv", index=False)
R["spectrum"] = dict(lep_small=slope(SL[:, :5], s1[:5]), lep_large=slope(SL[:, 5:], s1[5:]), vert=slope(SV[:, :4], s2[:4]), lep_chr_med=LP.s2.median(), lep_U2_med=(LP.U ** 2).median(), vert_chr_med=VP.s2.median(), vert_U2_med=(VP.U ** 2).median())


# ---------------------------------------------------------------- 6. theory: e_i = 1 + kappa (q_i - 1), kappa = (u lam - v)/(u - v)
def te(u, v, lam, seed, n=20, size=400., T_=.05, steps=60):
    rg = np.random.default_rng(seed); L = rg.gamma(8, 1 / 8, n) * 15e6; r = (L / L.mean()) ** -.6 * L; r *= .35 * L.sum() / r.sum(); core = L - r; c = np.round(r / size); L = core + c * size; L0 = L.copy(); q0 = (c / c.sum()) / (L / L.sum())
    for _ in range(steps):
        new = rg.poisson(u * T_ / steps * c.sum()); cis = rg.binomial(new, lam)
        c = c + rg.multinomial(cis, c / c.sum()) + rg.multinomial(new - cis, L / L.sum()) - rg.binomial(c.astype(int), 1 - np.exp(-v * T_ / steps)); L = core + c * size
    return st.linregress(q0, np.log(L / L0) / np.log(L.sum() / L0.sum())).slope


R["theory"] = []
for u, v, lam in ((1, 0, 0), (1, 0, 1), (1, 0, .3), (1, .3, .3), (1, .3, 0), (1, .5, .8)):
    x = [te(u, v, lam, s) for s in range(40)]; R["theory"].append(dict(u=u, v=v, lam=lam, predicted=(u * lam - v) / (u - v), simulated=np.mean(x), se=np.std(x) / 40 ** .5))
json.dump(R, open(T + "/results.json", "w"), indent=1, default=float); print(json.dumps(R, indent=0, default=float))
