"""113_two_ends_dense.py -- EXPLORATORY. The two ends of chromosomes in the full Ensembl gene maps (thousands of regions per species pair). Q as in 110, and the raw slopes of single chromosomes in the pairs with the largest shared shifts."""
import importlib, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore"); T = importlib.import_module("110_two_ends"); T80 = importlib.import_module("80_two_sources"); R = importlib.import_module("111_active_end"); q = pd.read_csv("tables/episodic_pairs_ensembl.csv"); q = q[q.kind == "between species"]; FR, rng = [], np.random.default_rng(1)
for i, r in enumerate(q.itertuples()):
    a, b = T80.ens(r.a + "_gene_ensembl"), T80.ens(r.b + "_gene_ensembl"); f = T.pair_halves(a[["chrom", "mid"]], b[["chrom", "mid"]], i)
    if f is not None: FR.append(f.assign(a=r.a, b=r.b, group=r.group))
F = pd.concat(FR); F.to_pickle("inputs/frames_halves_dense.pkl"); H = T.half_slopes(F, mn=20); nm = F.drop_duplicates("pair").set_index("pair")[["a", "b", "group"]]; H = H.join(nm, on="pair"); H.to_csv("tables/two_ends_dense_units.csv", index=False); rows = [T.analyse(T.parts(H), "Ensembl full maps, all", B=2000)]
for g in ("fishes", "mammals"): rows.append(T.analyse(T.parts(H[H.group == g]), g, B=2000))
pd.DataFrame(rows).to_csv("tables/two_ends_dense.csv", index=False)
wi, ac, n = T.stat(T.parts(H)); ks = sorted(H.pair.unique()); top = pd.DataFrame(dict(pair=ks, within=wi, across=ac, chroms=n)).join(nm, on="pair").sort_values("across", ascending=False); print(top.head(12).round(3).to_string())
for k in top.pair.head(5): h = H[H.pair == k].pivot_table(index="chrom", columns="half", values=["pos", "v"]); print(nm.loc[k].tolist()); print(pd.DataFrame(dict(left=h.pos[0], right=h.pos[1], se_l=h.v[0] ** .5, se_r=h.v[1] ** .5)).round(2).T.to_string())
