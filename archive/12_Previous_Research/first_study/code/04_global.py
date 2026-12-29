#!/usr/bin/env python3
"""04_global.py HALF LEVEL OUT.csv -- concertedness (C, Psi) and spread exponent (theta) by group.
HALF: explore | confirm;  LEVEL: genus | family (one random species per genus, pairs within family)."""
import sys, zlib
import numpy as np, pandas as pd
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import pairs as PR

D = __file__.rsplit("/", 2)[0] + "/data"
NPAIR = 200


def group(l):
    for k, g in (("Lepidoptera", "Lepidoptera"), ("Hexapoda", "Other insects"), ("Vertebrata", "Vertebrates"),
                 ("Viridiplantae", "Plants"), ("Fungi", "Fungi"), ("Metazoa", "Other animals")):
        if k in str(l):
            return g
    return "Protists"


def load(half=None, min_n=5, placed=0.9, n50=1e5):
    S = pd.read_csv(D + "/species.csv.gz", low_memory=False)
    S = S[(S.n_auto >= min_n) & (S.placed >= placed) & (S.placed <= 1.001) & (S.contig_n50 >= n50)]
    S = S.drop_duplicates("species")
    if half:
        S = S[S.half == half]
    S = S.set_index("assembly")
    S["group"] = [group(l) for l in S.lineage]
    H = pd.read_csv(D + "/chromosomes.csv.gz")
    H = H[(H.kind == "auto") & H.assembly.isin(S.index)]
    X = {a: np.sort(np.log(g.values)) for a, g in H.groupby("assembly").length}
    return S, X


class Pairs:
    """caches the rank-matching bias curve of every karyotype"""

    def __init__(self, X):
        self.X, self.cv, self.row = X, {}, {}

    def curve(self, a):
        if a not in self.cv:
            self.cv[a] = PR.rank_bias_curve(self.X[a], np.random.default_rng(zlib.crc32(a.encode())), 25)
        return self.cv[a]

    def get(self, a, b):
        if a > b:
            a, b = b, a
        if (a, b) not in self.row:
            x, y = self.X[a], self.X[b]
            z = y - x
            s2 = z.var(ddof=1)
            self.row[(a, b)] = (len(z), z.mean(), s2, PR.correct(s2, (self.curve(a) + self.curve(b)) / 2),
                                x.std(ddof=1), y.std(ddof=1), x.mean(), y.mean())
        return (a, b) + self.row[(a, b)]


COLS = "a b n U s2r s2 sda sdb gma gmb".split()


def draw(S, P, level, rng):
    if level == "genus":
        key = S.genus.astype(str) + "|" + S.n_auto.astype(str)
        key = key[S.genus.notna()]
    else:
        T = S[S.family.notna() & S.genus.notna()]
        T = T.iloc[rng.permutation(len(T))].drop_duplicates("genus")
        key = T.family + "|" + T.n_auto.astype(str)
    Q = pd.DataFrame([P.get(a, b) for a, b in PR.random_pairing(key, rng)], columns=COLS)
    Q["cl"] = S.loc[Q.a, level].values
    Q["group"] = S.loc[Q.a, "group"].values
    return Q


def stats(q):
    cr, pr = PR.C_psi(q.U, q.s2r, q.n)
    cc, pc = PR.C_psi(q.U, q.s2, q.n)
    return [cr, pr, cc, pc, PR.theta(q), np.sqrt((q.U ** 2).mean()), np.sqrt(q.s2r.mean()), np.sqrt(q.s2.mean())]


NAMES = "C_rank Psi_rank C Psi theta sd_shared sd_spec_rank sd_spec".split()


def run(S, P, level, n=NPAIR, seed=1):
    rng = np.random.default_rng(seed)
    pt, bs, npr, ncl = {}, {}, {}, {}
    for _ in range(n):
        Q = draw(S, P, level, rng)
        for g, q in [("All", Q)] + list(Q.groupby("group")):
            if len(q) < 5:
                continue
            pt.setdefault(g, []).append(stats(q))
            npr.setdefault(g, []).append(len(q))
            ncl.setdefault(g, []).append(q.cl.nunique())
            u, inv = np.unique(q.cl.values.astype(str), return_inverse=True)
            ix = [np.where(inv == k)[0] for k in range(len(u))]
            for _ in range(5):
                j = np.concatenate([ix[k] for k in rng.integers(0, len(u), len(u))])
                bs.setdefault(g, []).append(stats(q.iloc[j]))
    out = []
    for g in pt:
        m = np.mean(pt[g], axis=0)
        lo, hi = np.nanpercentile(bs[g], [2.5, 97.5], axis=0)
        r = dict(group=g, pairs=round(np.mean(npr[g])), clusters=round(np.mean(ncl[g])))
        for k, nm in enumerate(NAMES):
            r[nm], r[nm + "_lo"], r[nm + "_hi"] = m[k], lo[k], hi[k]
        out.append(r)
    return pd.DataFrame(out)


if __name__ == "__main__":
    half, level, out = sys.argv[1:4]
    S, X = load(None if half == "all" else half)
    R = run(S, Pairs(X), level)
    R.to_csv(out, index=False)
    print(half, level)
    print(R[["group", "pairs", "clusters", "C_rank", "C", "C_lo", "C_hi", "Psi", "Psi_lo", "Psi_hi", "theta", "theta_lo", "theta_hi", "sd_shared", "sd_spec"]].round(3).to_string(index=False))
