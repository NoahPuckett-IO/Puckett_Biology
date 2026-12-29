"""11_ratio_total_data.py -- the divergence-free test applied to every pair set from the first two studies, with the noise floor bounded."""
import sys, json, ratiototal as Q, numpy as np, pandas as pd; R0 = __import__("os").environ.get("PHASE1", "/home/claude/results"); sys.path.insert(0, R0 + "/phase2/code"); rows = []
def edf(g): return g
def add(nm, U, s2, n, tau=0., shrink=1.):
    U, s2, n = map(lambda a: np.asarray(a, float), (U, s2, n)); s = s2 - tau; k = s > 0; r = Q.test(U[k], s[k], np.maximum((n[k] - 1) * shrink, 2), B=1999); rows.append(dict(data=nm, floor=tau, df_factor=shrink, **r)); print({a: (round(b, 3) if isinstance(b, float) else b) for a, b in rows[-1].items()}, flush=True)
lep = pd.read_csv(R0 + "/tables/lepidoptera_pairs.csv"); ver = pd.read_csv(R0 + "/tables/vertebrate_pairs.csv"); x1 = pd.read_csv(R0 + "/phase2/tables/x1_pairs.csv")
for sh in (1., .3):
    for tau in (0., .017 ** 2 * 2): add("Lepidoptera, homologous chromosomes", lep.U, lep.s2, lep.n, tau, sh)
    for g, v in ver.groupby("grp"):
        if len(v) >= 25: add("Vertebrates: " + g, v.U, v.s2, v.n, 0., sh)
d = x1.drop_duplicates(); add("Bird bodies, all designs", d.U, d.s2, np.full(len(d), 6), 0., 1.)
import p2lib as L; S, X = L.species()
for g in ("Lepidoptera", "Plants", "Fungi", "Vertebrates", "Other animals", "Other insects"):
    q = L.table(S, X, L.pair_up(S, np.random.default_rng(77))); q = q[(q.group == g)]; add("Congeners, size-ranked: " + g, q.U, q.s2, q.n, 0., .3)
pd.DataFrame(rows).to_csv("tables/ratio_total_data.csv", index=False)
