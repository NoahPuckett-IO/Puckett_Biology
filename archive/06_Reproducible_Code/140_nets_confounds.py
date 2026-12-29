"""140_nets_confounds.py -- EXPLORATORY follow-ups to the frozen alignment test, all decided after it was opened.
1. Contiguity (required by the plan if W2 passed): from each species' own net, per window, the number of separate top-level fills (more = more broken assembly) and unknown bases (N) inside gaps. A contiguity shift is computed per pair and chromosome like the loss shift. Is it itself shared across chromosomes? Does the pair's loss or gain shift follow it? Does W2 survive when the contiguity shift is regressed out chromosome by chromosome?
2. Why did the net-length control fail? Same contiguity measures in the three same-species control pairs.
3. Inheritance (W4) in the 26 species never used before in this project only.
GC of windows was not fetched; contiguity is the assembly measure used."""
import importlib, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore"); N2 = importlib.import_module("132_nets_test"); N = N2.N; S = N2.S; rng = np.random.default_rng(5)
rows = []
for a in list(N.BIRDS) + sum(map(list, N.CONTROL), []):
    for c, s, u, tr, D in pd.read_pickle(f"inputs/nets/{a}.pkl"):
        if tr or not len(D): continue
        f = D[D.level == 1]; g = D[(D.level == 2) & (D.type == "gap")]; rows.append(dict(code=a, chrom=c, u=u, fills=len(f), qN=np.maximum(g.qN, 0).sum()))
W = pd.DataFrame(rows); P = pd.read_csv("tables/nets_pair_windows.csv.gz")
P = P.merge(W.rename(columns=dict(code="a", fills="fa", qN="qa")), on=["a", "chrom", "u"], how="left").merge(W.rename(columns=dict(code="b", fills="fb", qN="qb")), on=["b", "chrom", "u"], how="left"); P["frag"] = np.log((P.fa + 1) / (P.fb + 1)); P["qn"] = np.log((P.qa + 1e3) / (P.qb + 1e3))
out = []; Q = P[~P.control]; K = P[P.control]
for lab, D in (("birds", Q), ("control", K)):
    for col in ("frag", "qn"): B_ = N2.shifts(D.dropna(subset=[col]), col); r = S.test(B_, B=10000, seed=1) if len(B_) and (B_.d != 0).any() else dict(pairs=B_.pair.nunique() if len(B_) else 0, coordination=0.); out.append(dict(test=f"{lab}: {col} shift shared across chromosomes", **r))
m = lambda col: N2.shifts(Q, col).groupby("pair").d.mean()
for y in ("loss", "gain", "net"):
    for x in ("frag", "qn"):
        a, b = m(y).align(m(x), join="inner"); r = np.corrcoef(a, b)[0, 1]; nu = [np.corrcoef(a, b * rng.choice([-1, 1], len(b)))[0, 1] for _ in range(4000)]; out.append(dict(test=f"pair mean {y} shift against {x} shift", coordination=r, p=(1 + np.sum(np.abs(nu) >= abs(r))) / 4001, pairs=len(a)))
for y in ("loss", "gain", "net"):
    B = N2.shifts(Q, y).merge(N2.shifts(Q, "frag"), on=["pair", "chrom"], suffixes=("", "_f")).merge(N2.shifts(Q, "qn"), on=["pair", "chrom"], suffixes=("", "_q"))
    for k, h in B.groupby("pair"):
        X = np.c_[np.ones(len(h)), h.d_f, h.d_q]; B.loc[h.index, "d"] = h.d - X[:, 1:] @ np.linalg.lstsq(X, h.d, rcond=None)[0][1:]
    r = S.test(B[["pair", "chrom", "d"]], B=10000, seed=1); out.append(dict(test=f"{y} shift, contiguity regressed out per pair", **r))
used = set("Anas_platyrhynchos Balearica_regulorum Calypte_anna Chlamydotis_macqueenii Columba_livia Colius_striatus Corvus_cornix Coturnix_japonica Cuculus_canorus Falco_cherrug Falco_peregrinus Ficedula_albicollis Gavia_stellata Haliaeetus_albicilla Leptosomus_discolor Meleagris_gallopavo Melopsittacus_undulatus Opisthocomus_hoazin Pelecanus_crispus Phalacrocorax_carbo Dryobates_pubescens Pseudopodoces_humilis Serinus_canaria Struthio_camelus Tauraco_erythrolophus Zonotrichia_albicollis".split())
full = dict(N.BIRDS); N.BIRDS.clear(); N.BIRDS.update({k: v for k, v in full.items() if v not in used}); r = N2.inherit(rng); out.append(dict(test="W4, never-used species only", **r)); r = N2.inherit(rng, sizeout=True); out.append(dict(test="W5, never-used species only", **r)); N.BIRDS.clear(); N.BIRDS.update(full)
O = pd.DataFrame(out); O.to_csv("tables/nets_confounds.csv", index=False); print(O.round(4).to_string())
print(K.groupby(["a", "b"])[["frag", "qn"]].agg(lambda v: np.abs(v).mean()).round(3), Q[["frag", "qn"]].abs().mean().round(3))
