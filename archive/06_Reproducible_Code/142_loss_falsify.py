"""142_loss_falsify.py -- EXPLORATORY attempts to break the frozen bird result W2 (placement of DNA loss agrees across chromosomes). All from stored window tables; no new requests.
A  reproduce W2; direction agreement (fraction of chromosome pairs with the same sign, per bird pair); how many chromosomes of each pair go the majority way (unanimity).
B  influence: leave one pair out; drop the most influential pairs; leave one chromosome out; macro (chicken chr1-5) against the rest.
C  reference and age: does a pair's contribution depend on divergence time or on the pair being close to chicken (Galloanserae)?
D  a global difference in loss RATE passing as placement: pair's log ratio of total loss against its mean shift; shifts recomputed with other pseudocounts, without pseudocount (windows with >= 2 kb lost in both), and after subtracting each pair's global ratio.
E  coverage: windows covered >= 95% by both.
F  another null: positions shuffled within each chromosome (keeps every value, breaks position).
G  pair-level link to gene-based placement: does the bird pair's mean loss shift follow the difference of the two species' gene-based indices?"""
import importlib, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore"); N2 = importlib.import_module("132_nets_test"); S = N2.S; rng = np.random.default_rng(42)
D = pd.read_csv("tables/nets_pair_windows.csv.gz"); Q = D[~D.control].copy(); out = []; R = lambda **k: (out.append(k), print({a: (round(float(b), 4) if isinstance(b, (float, np.floating)) else b) for a, b in k.items()}, flush=True))
def W2(Q, col="loss", B=10000): B_ = N2.shifts(Q, col); r = S.test(B_, B=B, seed=1); return r, B_
def agree(B_):
    v = []; u = []
    for _, h in B_.groupby("pair"):
        n = len(h); k = (h.d > 0).sum(); v.append(1 - 2 * k * (n - k) / (n * (n - 1))); u.append(max(k, n - k))
    return np.array(v), np.array(u)
r, B0 = W2(Q); R(step="A", what="W2 reproduced", **r)
v, u = agree(B0); sim = [agree(B0.assign(d=B0.d * rng.choice([-1, 1], len(B0))))[0].mean() for _ in range(20000)]; R(step="A", what="direction agreement", value=v.mean(), p=(1 + np.sum(np.array(sim) >= v.mean())) / 20001, pairs=len(v))
R(step="A", what="chromosomes going the majority way, per pair (median, max of 16)", value=float(np.median(u)), max=int(u.max()), unanimous=int((u == 16).sum()))
contrib = {}
for k in sorted(Q.pair.unique()):
    r = S.test(N2.shifts(Q[Q.pair != k], "loss"), B=2000, seed=1); contrib[k] = r["coordination"]
c = pd.Series(contrib); R(step="B", what="leave one pair out: range of coordination", value=c.min(), max=c.max()); worst = (c).nsmallest(3).index.tolist()
r = S.test(N2.shifts(Q[~Q.pair.isin(worst)], "loss"), B=10000, seed=1); R(step="B", what="drop the 3 most influential pairs " + ",".join(Q[Q.pair.isin(worst)].groupby("pair").a.first()), **r)
cc = {}
for ch in sorted(Q.chrom.unique()): rr = S.test(B0[B0.chrom != ch], B=2000, seed=1); cc[ch] = (rr["coordination"], rr["p"])
cc = pd.DataFrame(cc, index=["coordination", "p"]).T; R(step="B", what="leave one chromosome out: coordination range / largest P", value=cc.coordination.min(), max=cc.coordination.max(), p_max=cc.p.max())
macro = B0.chrom.isin(["chr1", "chr2", "chr3", "chr4", "chr5"])
for lab, m in (("macro chr1-5 only", macro), ("chr6 and smaller only", ~macro)): r = S.test(B0[m], B=10000, seed=1) if m.sum() else {}; R(step="B", what=lab, **r)
pc = []
for k, h in B0.groupby("pair"):
    x = h.d.values / np.sqrt(np.mean(h.d.values ** 2)); pc.append(dict(pair=k, contribution=(x.sum() ** 2 - (x ** 2).sum()) / (len(x) - 1), mean_shift=h.d.mean()))
pc = pd.DataFrame(pc).merge(Q.groupby("pair")[["a", "b", "time"]].first().reset_index()); gall = pc.a.isin(["CotJap2", "AnaPla1"])
from scipy import stats
R(step="C", what="contribution against divergence time (Spearman)", value=stats.spearmanr(pc.time, pc.contribution)[0], p=stats.spearmanr(pc.time, pc.contribution)[1])
R(step="C", what="contribution, pairs with a member in Galloanserae vs rest", value=pc.contribution[gall].mean(), rest=pc.contribution[~gall].mean())
gl = Q.groupby("pair").apply(lambda h: np.log(h.lossX.sum() / h.lossY.sum()), include_groups=False); pc["global"] = pc.pair.map(gl)
R(step="D", what="pair mean loss shift against log ratio of total loss (Pearson)", value=np.corrcoef(pc["global"], pc.mean_shift)[0, 1], p=stats.pearsonr(pc["global"], pc.mean_shift)[1])
for ps in (0, 100, 2000, 5000):
    q = Q.copy(); q = q[(q.lossX + q.lossY > 0)] if ps == 0 else q; q = q[(q.lossX > 0) & (q.lossY > 0)] if ps == 0 else q; q["l2"] = np.log((q.lossX + ps) / (q.lossY + ps)); r = S.test(N2.shifts(q, "l2"), B=10000, seed=1); R(step="D", what=f"pseudocount {ps}" + (" (windows with loss in both)" if ps == 0 else ""), **r)
q = Q[(Q.lossX >= 2000) & (Q.lossY >= 2000)].copy(); q["l2"] = np.log(q.lossX / q.lossY); r = S.test(N2.shifts(q, "l2"), B=10000, seed=1); R(step="D", what="no pseudocount, >=2 kb lost in both", **r)
q = Q.copy(); q["l2"] = q.loss - q.pair.map(gl); r = S.test(N2.shifts(q, "l2"), B=10000, seed=1); R(step="D", what="global ratio subtracted (cannot change slopes; check)", **r)
q = Q[Q["cov"] >= .95]; r = S.test(N2.shifts(q, "loss"), B=10000, seed=1); R(step="E", what="windows covered >= 95%", **r)
o = r = None; nu = []
for i in range(300):
    q = Q.copy(); q["u"] = q.groupby(["pair", "chrom"]).u.transform(lambda s: rng.permutation(s.values)); nu.append(S.test(N2.shifts(q, "loss"), B=10, seed=1)["coordination"])
o = S.test(B0, B=10, seed=1)["coordination"]; R(step="F", what="positions shuffled within chromosome", value=o, null_95=np.percentile(nu, 95), p=(1 + np.sum(np.array(nu) >= o)) / 301)
T = pd.read_csv("tables/trait_species.csv"); T = T[T.group.isin(["birds", "birds_new"])].groupby("species").E.mean(); nm = {k: N2.ALIAS.get(v, v) for k, v in N2.N.BIRDS.items()}
pc["gene_diff"] = [T.get(nm[a], np.nan) - T.get(nm[b], np.nan) for a, b in zip(pc.a, pc.b)]; g = pc.dropna(subset=["gene_diff"])
if len(g) > 4: R(step="G", what="pair mean loss shift against gene-based index difference", value=np.corrcoef(g.gene_diff, g.mean_shift)[0, 1], p=stats.pearsonr(g.gene_diff, g.mean_shift)[1], pairs=len(g))
pd.DataFrame(out).to_csv("tables/loss_falsification.csv", index=False); pc.to_csv("tables/loss_pairs.csv", index=False); cc.to_csv("tables/loss_by_chromosome_left_out.csv")
