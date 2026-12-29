"""145_loss_mechanisms.py -- EXPLORATORY, decided after 142. 
1  Trimming: the result falls when the 3 most influential pairs are dropped. Is that more than expected? Same trimming applied to sign-flipped data (null) and to data simulated from the one-factor model at the observed coordination with a heavy-tailed spread of pair effects.
2  Reference bias: drop pairs with a member in Galloanserae (closest to chicken); relate each pair's contribution to its distance from chicken on the tree.
3  Mechanisms, distinguishing predictions:
   M1 moving recombination landscape (crossovers start at the tips; the central dip deepens with chromosome length, Haenel et al. 2018): |shift| grows with chromosome length; agreement among the largest chromosomes at least as high as among the smallest.
   M3 assembly artefact at the very ends: shift should vanish when the two end windows are dropped (slope from windows at 1/4, 1/2, 3/4 only).
   M5 selection on gene-dense ends, varying with effective population size: the sister with the larger body (smaller Ne) loses relatively more at gene-dense ends of chicken-like chromosomes; pair's mean shift against the log body-mass ratio (AVONET)."""
import importlib, numpy as np, pandas as pd, scipy.stats as st, warnings; warnings.filterwarnings("ignore"); N2 = importlib.import_module("132_nets_test"); S = N2.S; rng = np.random.default_rng(7); out = []
R = lambda **k: (out.append(k), print({a: (round(float(b), 4) if isinstance(b, (float, np.floating)) else b) for a, b in k.items()}, flush=True))
D = pd.read_csv("tables/nets_pair_windows.csv.gz"); Q = D[~D.control]; B0 = N2.shifts(Q, "loss"); g = [h.d.values for _, h in B0.groupby("pair")]; g = [x / np.sqrt(np.mean(x ** 2)) for x in g]
con = lambda x: (x.sum() ** 2 - (x ** 2).sum()) / (len(x) - 1); stat = lambda G: sum(con(x) for x in G) / sum(map(len, G))
def trim(G, k=3): c = np.array([con(x) for x in G]); keep = np.argsort(c)[: len(G) - k]; return stat([G[i] for i in keep])
o = trim(g); nu = np.array([trim([x * rng.choice([-1, 1], len(x)) for x in g]) for _ in range(5000)]); R(step=1, what="coordination after dropping top 3 pairs; null = same trimming of sign-flipped data", value=o, null_mean=nu.mean(), p=(1 + np.sum(nu >= o)) / 5001)
rho = stat(g); sims = []
for _ in range(2000):
    t = rng.standard_t(3, len(g)); t = t / np.sqrt(np.mean(t ** 2)); r_ = np.clip(rho * t ** 2, 0, .95); G = [np.sqrt(r) * rng.standard_normal() + np.sqrt(1 - r) * rng.standard_normal(len(x)) for r, x in zip(r_, g)]; G = [x / np.sqrt(np.mean(x ** 2)) for x in G]; sims.append((stat(G), trim(G)))
sims = np.array(sims); R(step=1, what="one-factor model, heavy-tailed pair effects: full / trimmed coordination (medians)", value=np.median(sims[:, 0]), trimmed=np.median(sims[:, 1]), frac_trimmed_below_observed=np.mean(sims[:, 1] <= o))
pr = Q.groupby("pair")[["a", "b"]].first(); gall = pr.index[pr.a.isin(["CotJap2", "AnaPla1"]) | pr.b.isin(["MelGal5", "MesUni1"]) & pr.a.isin(["CotJap2", "AnaPla1"])]
r = S.test(B0[~B0.pair.isin(gall)], B=10000, seed=1); R(step=2, what="without pairs that contain Galloanserae", **r)
T, nm, _ = N2.birdpairs(); V = T.vcv([nm[c] for c in list(pr.a)] + ["Gallus_gallus"]) if "Gallus_gallus" in T.ix else None
if V is not None:
    t = np.diag(V); dist = t[:-1] + t[-1] - 2 * V[:-1, -1]; c = np.array([con(x) for x in g]); R(step=2, what="pair contribution against tree distance to chicken (Spearman)", value=st.spearmanr(dist, c)[0], p=st.spearmanr(dist, c)[1])
L = dict(N2.N.GG); B0["len"] = B0.chrom.map(L); B0["z"] = B0.groupby("pair").d.transform(lambda v: np.abs(v) / np.sqrt(np.mean(v ** 2)))
rr = st.spearmanr(B0.len, B0.z); R(step="M1", what="|shift| (scaled within pair) against chromosome length (Spearman)", value=rr[0], p=rr[1])
order = sorted(L, key=L.get); small, large = order[:8], order[8:]
for lab, cs in (("8 largest chromosomes", large), ("8 smallest chromosomes", small)): r = S.test(B0[B0.chrom.isin(cs)], B=10000, seed=1); R(step="M1", what=lab, **r)
q = Q[Q.u.between(.2, .8)]; Bi = N2.shifts(q, "loss", mn=3); r = S.test(Bi, B=10000, seed=1); R(step="M3", what="end windows dropped (1/4, 1/2, 3/4 only)", **r)
av = pd.read_csv("/home/claude/results/phase2/data/avonet.csv"); col = [c for c in av.columns if c.lower().startswith("species")][0]; av["k"] = av[col].str.replace(" ", "_"); mass = av.set_index("k")["Mass"]
bm = np.array([np.log(mass.get(nm[a], np.nan) / mass.get(nm[b], np.nan)) for a, b in zip(pr.a, pr.b)]); ms = B0.groupby("pair").d.mean().reindex(pr.index).values; k = np.isfinite(bm + ms)
R(step="M5", what="pair mean loss shift against log body-mass ratio (Pearson)", value=np.corrcoef(bm[k], ms[k])[0, 1], p=st.pearsonr(bm[k], ms[k])[1], pairs=int(k.sum()))
pd.DataFrame(out).to_csv("tables/loss_mechanisms.csv", index=False)
