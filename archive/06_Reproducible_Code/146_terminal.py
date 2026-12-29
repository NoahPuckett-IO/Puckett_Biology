"""146_terminal.py -- EXPLORATORY, after 145 found that the bird loss result vanishes without the two terminal windows.
For each pair and chromosome: contrast of window u (0, 0.25, 0.75, 1) against the centre (0.5), for net, loss, gain and fragmentation. Agreement across chromosomes for each contrast (sign flips as in W2). Do the two ends of one chromosome agree with each other? Same in the same-species controls."""
import importlib, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore"); N2 = importlib.import_module("132_nets_test"); S = N2.S; out = []
D = pd.read_csv("tables/nets_pair_windows.csv.gz")
W = pd.DataFrame([dict(code=a, chrom=c, u=u, fills=int((X.level == 1).sum())) for a in list(N2.N.BIRDS) + sum(map(list, N2.N.CONTROL), []) for c, s, u, tr, X in pd.read_pickle(f"inputs/nets/{a}.pkl") if not tr and len(X)])
D = D.merge(W.rename(columns=dict(code="a", fills="fa")), on=["a", "chrom", "u"], how="left").merge(W.rename(columns=dict(code="b", fills="fb")), on=["b", "chrom", "u"], how="left"); D["frag"] = np.log((D.fa + 1) / (D.fb + 1))
def contrast(D, col, u):
    P = D.pivot_table(index=["pair", "chrom"], columns="u", values=col); return pd.DataFrame(dict(pair=P.index.get_level_values(0), chrom=P.index.get_level_values(1), d=(P[u] - P[.5]).values)).dropna()
def test(B):
    B = B[B.groupby("pair").d.transform("size") >= 8]
    return S.test(B, B=10000, seed=1) if len(B) and (B.d != 0).any() else {}
for lab, Q in (("birds", D[~D.control]), ("control", D[D.control])):
    for col in ("loss", "net", "gain", "frag"):
        for u in (0., .25, .75, 1.):
            r = test(contrast(Q, col, u)); out.append(dict(set=lab, quantity=col, window=u, **r)); print(lab, col, u, {k: round(v, 4) for k, v in r.items()} if r else "-", flush=True)
        a, b = contrast(Q, col, 0.), contrast(Q, col, 1.); m = a.merge(b, on=["pair", "chrom"]); m = m[(m.d_x != 0) | (m.d_y != 0)]
        if len(m) > 5:
            z = m.groupby("pair")[["d_x", "d_y"]].transform(lambda v: v / np.sqrt(np.mean(v ** 2))); r = np.corrcoef(z.d_x, z.d_y)[0, 1]; rng = np.random.default_rng(1); nu = [np.corrcoef(z.d_x, z.d_y * rng.choice([-1, 1], len(z)))[0, 1] for _ in range(5000)]
            out.append(dict(set=lab, quantity=col, window="two ends of one chromosome", coordination=r, p=(1 + np.sum(np.array(nu) >= r)) / 5001)); print(lab, col, "two ends agree", round(r, 4), out[-1]["p"], flush=True)
pd.DataFrame(out).to_csv("tables/terminal_windows.csv", index=False)
# --- added after the first run: is the terminal (u = 1) loss contrast an assembly effect? (two-ends agreement above is built in by the shared centre window and is not interpreted)
Q = D[~D.control]; a = contrast(Q, "loss", 1.).rename(columns=dict(d="loss")).merge(contrast(Q, "frag", 1.).rename(columns=dict(d="frag")), on=["pair", "chrom"]).merge(contrast(Q, "net", 1.).rename(columns=dict(d="net")), on=["pair", "chrom"])
w = a.groupby("pair")[["loss", "frag", "net"]].transform(lambda v: v - v.mean()); r = np.corrcoef(w.loss, w.frag)[0, 1]; rng = np.random.default_rng(3)
nu = [np.corrcoef(w.loss, w.frag.groupby(a.pair).transform(lambda v: rng.permutation(v.values)))[0, 1] for _ in range(4000)]
out.append(dict(set="birds", quantity="loss vs fragmentation, u = 1 contrast, within pairs", coordination=r, p=(1 + np.sum(np.abs(nu) >= abs(r))) / 4001)); print(out[-1])
for k, h in a.groupby("pair"):
    X = np.c_[np.ones(len(h)), h.frag]; a.loc[h.index, "res"] = h.loss - X[:, 1:] @ np.linalg.lstsq(X, h.loss, rcond=None)[0][1:]
r = test(a[["pair", "chrom"]].assign(d=a.res)); out.append(dict(set="birds", quantity="loss, u = 1 contrast, fragmentation regressed out", window=1., **r)); print(out[-1])
pm = a.groupby("pair")[["loss", "frag"]].mean(); out.append(dict(set="birds", quantity="pair means, u = 1: loss against fragmentation", coordination=np.corrcoef(pm.loss, pm.frag)[0, 1])); print(out[-1])
pd.DataFrame(out).to_csv("tables/terminal_windows.csv", index=False)
