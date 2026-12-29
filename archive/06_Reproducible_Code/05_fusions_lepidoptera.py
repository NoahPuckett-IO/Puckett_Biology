"""05_fusions_lepidoptera.py -- natural experiment: when an element is fused into a bigger chromosome, do its size and repeat density follow the NEW chromosome size (size-set equilibrium) or stay with the element (local equilibrium)?"""
import regions as G, pandas as pd, numpy as np, json, scipy.stats as st
pos = pd.read_pickle(G.H + "/inputs/lep_positions.pkl"); d = pd.read_pickle(G.H + "/inputs/lep_chains.pkl"); mer = d["merian"]; W = pd.read_pickle(G.H + "/inputs/lep_regions.pkl"); T = G.lep_tree(); sp = [s for s in W.index if W.loc[s].notna().mean() > .6]; W = W.loc[sp]; V = T.vcv(sp); t = np.diag(V); D = t[:, None] + t[None] - 2 * V; out = {}
B = G.blocks(W, d["chains"], 4); B = B.loc[:, B.notna().sum() >= 60]; S, R, _ = G.relative(B); bm = {k: pd.Series([mer.get(x) for r in d["chains"][k[0]][k[1]:k[1] + 4] for x in r.split("|")]).dropna().mode() for k in B.columns}; bm = pd.Series({k: (v[0] if len(v) else None) for k, v in bm.items()}).reindex(B.columns)
X = pd.DataFrame({m: R.loc[:, (bm == m).values].median(axis=1) for m in sorted(set(bm.dropna()))})                                # element's own relative size, from its internal regions only
p = pos[pos.species.isin(sp)].assign(m=lambda q: q.gene.map(mer)).dropna(subset=["m"]); c = p.groupby(["species", "chrom", "m"]).size().rename("n").reset_index(); tot = p.groupby(["species", "m"]).size(); c["frac"] = c.n / tot.reindex(pd.MultiIndex.from_frame(c[["species", "m"]])).values
whole = c[(c.frac >= .9) & (c.n >= 10)]; k = whole.groupby(["species", "chrom"]).m.agg(list); rp = pd.read_csv(G.R0 + "/data/wright2024/combined_repeat_counts_per_chr_and_Merian.tsv", sep="\t", header=None, names="species chrom m len rep".split(), low_memory=False); rp["m"] = rp.m.astype(str); rp["len"] = pd.to_numeric(rp.len, errors="coerce"); rp["rep"] = pd.to_numeric(rp.rep, errors="coerce"); rp = rp.dropna(subset=["len", "rep"]).sort_values("len").drop_duplicates(["species", "chrom"], keep="last").set_index(["species", "chrom"])
z = k.rename("els").reset_index(); z["len"] = rp.len.reindex(pd.MultiIndex.from_frame(z[["species", "chrom"]])).values; z["rep"] = rp.rep.reindex(pd.MultiIndex.from_frame(z[["species", "chrom"]])).values; z = z.dropna(subset=["len", "rep"]); z["n"] = z.els.map(len)
# other material on the chromosome? keep chromosomes made only of whole elements
oth = c[(c.frac < .9) & (c.n >= 10)].groupby(["species", "chrom"]).size(); z = z[~pd.MultiIndex.from_frame(z[["species", "chrom"]]).isin(oth.index)]; z = z[~z.els.map(lambda e: "MZ" in e)]; print("autosomes made of whole elements:", len(z), "fused:", (z.n > 1).sum(), "species with a fusion:", z[z.n > 1].species.nunique()); print(z[z.n > 1].els.map(lambda e: "+".join(sorted(e))).value_counts().head(5).to_dict())
# (1) repeat density: size law fitted to unfused chromosomes of the same species; element law = mean relative density of each element when unfused
rows = []; one = z[z.n == 1].assign(m=lambda q: q.els.str[0]); g = {a: st.linregress(np.log(v.len), v.rep) for a, v in one.groupby("species") if len(v) >= 8}; one = one[one.species.isin(g)]; mu = one.groupby("species").rep.mean(); one["rel"] = one.rep / mu.reindex(one.species).values; em = one.groupby("m").rel.mean(); el = one.assign(s=one.len / one.groupby("species").len.transform("mean")).groupby("m").s.mean()
for _, q in z[(z.n > 1) & z.species.isin(g)].iterrows():
    e = [x for x in q.els if x in em.index]
    if len(e) < len(q.els): continue
    w = el[e].values; rows.append(dict(species=q.species, els="+".join(sorted(e)), obs=q.rep / mu[q.species], content=float((em[e].values * w).sum() / w.sum()), size=(g[q.species].intercept + g[q.species].slope * np.log(q.len)) / mu[q.species]))
F = pd.DataFrame(rows); F.to_csv(G.H + "/tables/lep_fused_repeats.csv", index=False); F["y"], F["x"] = F.obs - F.content, F["size"] - F.content; ev = F.groupby(["els"]); 
def slope(a): return (a.x * a.y).sum() / (a.x ** 2).sum()
fam = {}
def clus(a): return a.els + "|" + a.species.str.split("_").str[0]
F["cl"] = clus(F); u = F.groupby("cl")[["x", "y"]].mean(); rng = np.random.default_rng(0); bs = [slope(u.iloc[rng.integers(0, len(u), len(u))]) for _ in range(2000)]; w2 = F.groupby("els")[["x", "y"]].mean(); bs2 = [slope(w2.iloc[rng.integers(0, len(w2), len(w2))]) for _ in range(2000)]
out["repeat"] = dict(n=len(F), genus_events=len(u), combos=len(w2), slope=float(slope(u)), ci=np.percentile(bs, [2.5, 97.5]).tolist(), slope_combo=float(slope(w2)), ci_combo=np.percentile(bs2, [2.5, 97.5]).tolist(), mean_x=float(u.x.mean()), mean_y=float(u.y.mean())); print("repeat density: 0 = stays with content, 1 = follows new size", out["repeat"])
# (2) size: element's relative size against ln(chromosome size / element size), element-specific means, phylogenetic covariance
sz = {}; 
for a, b, e, L in zip(z.species, z.chrom, z.els, z.len):
    for m in e: sz[(a, m)] = (len(e), L)
A = np.zeros((2, 2)); tot_ = []; Cov = np.exp(-np.log(2) / .13 * D); pr = []
for m in X.columns:
    if m == "MZ" or m not in el.index: continue
    q = np.array([(0. if sz[(a, m)][0] == 1 else np.log(sz[(a, m)][1] / (el[m] * np.exp(S[a]) / np.exp(S).mean() * one.len.mean()))) if (a, m) in sz else np.nan for a in sp]); y = X[m].values; o = np.isfinite(q) & np.isfinite(y)
    if o.sum() < 30 or np.nanstd(q[o]) == 0: continue
    P = np.linalg.inv(Cov[np.ix_(o, o)] + .15 * np.eye(o.sum())); Z = np.c_[np.ones(o.sum()), q[o]]; I = Z.T @ P @ Z; b = np.linalg.solve(I, Z.T @ P @ y[o]); r = y[o] - Z @ b; s2 = r @ P @ r / (o.sum() - 2); pr.append((m, b[1], np.sqrt(s2 * np.linalg.inv(I)[1, 1]), int((q[o] > 0).sum())))
pr = pd.DataFrame(pr, columns="m b se fused".split()); wt = 1 / pr.se ** 2; est, se = (wt * pr.b).sum() / wt.sum(), wt.sum() ** -.5; Q = (wt * (pr.b - est) ** 2).sum(); tau2 = max(0, (Q - len(pr) + 1) / (wt.sum() - (wt ** 2).sum() / wt.sum())); wr = 1 / (pr.se ** 2 + tau2); er, sr = (wr * pr.b).sum() / wr.sum(), wr.sum() ** -.5
sl = np.median([v.slope for v in g.values()]); exp_b = sl / (1 - one.rep.mean()); out["size"] = dict(elements=len(pr), slope=float(er), ci=[float(er - 1.96 * sr), float(er + 1.96 * sr)], expected_if_size_sets_equilibrium=float(exp_b), repeat_vs_lnsize_slope=float(sl), mean_repeat=float(one.rep.mean())); print("element size after fusion", out["size"]); pr.to_csv(G.H + "/tables/lep_fused_sizes.csv", index=False); json.dump(out, open(G.H + "/tables/lep_fusions.json", "w"), indent=1)
