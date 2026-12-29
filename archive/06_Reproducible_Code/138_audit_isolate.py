"""138_audit_isolate.py -- why do the external audit's shares differ from ours by up to 7.1 points? The audit's own functions (09_Statistical_Audits/external_audit/audit.py: frames, calc, fit, signcheck, copied by reading its source, unchanged) are run on four inputs:
 1 as published by the audit: all single-copy genes shared by the two species;
 2 the same, but only genes single-copy in at least 70% of the species of the set (our rule);
 3 OUR gene positions, the auditor's code;
 4 OUR slopes and sampling variances, the auditor's optimiser (so only the optimiser differs from 116).
Squamates and amphibians have no such rule in our pipeline."""
import importlib, re, numpy as np, pandas as pd, gzip, glob, os, warnings; warnings.filterwarnings("ignore"); C = importlib.import_module("116_components"); C6 = C.C6; G = C.G
src = open("../09_Statistical_Audits/external_audit/audit.py").read(); body = src[src.index("def frames"):src.index("allp=[]")]; from scipy.optimize import minimize; ns = dict(np=np, pd=pd, minimize=minimize, rng=np.random.default_rng(2342)); exec(body, ns); frames, calc, fit, sign = (ns[k] for k in ("frames", "calc", "fit", "signcheck"))
s = pd.read_csv(G.R0 + "/data/species.csv", low_memory=False); lookup = dict(zip(s.taxid, s.species)); pairs = pd.read_csv("tables/episodic_pairs_named.csv"); c = pd.read_csv("tables/components.csv").set_index("group")
def genes(g):
    f = [x for x in glob.glob(f"{os.environ.get('BF', '..')}/**/{g}.genes.tsv.gz", recursive=True) + glob.glob(f"{G.R0}/**/{g}.genes.tsv.gz", recursive=True)][0]; D = {}
    for line in gzip.open(f):
        if line.count(b"\t") != 7: continue
        t, gid, k, label, ch, x, y, _ = line.decode().rstrip("\r\n").split("\t")
        if not (x.isdigit() and y.isdigit() and t.isdigit() and ch) or int(t) not in lookup or not ch.startswith("NC_") or label in ("", "Un", "MT") or "|" in label: continue
        d = D.setdefault(int(t), {})
        if k not in d: d[k] = (ch, (int(x) + int(y)) / 2, gid)
        elif d[k] and d[k][-1] != gid: d[k] = None
    return {k: {u: v[:2] for u, v in d.items() if v} for k, d in D.items()}
def share(D, g):
    P = [h for r in pairs[pairs.group == g].itertuples() for h in [calc(frames(D.get(r.a, {}), D.get(r.b, {})))] if h]; return (fit(P, 1), *sign(P), len(P)) if P else (np.nan,) * 4
rows = []
for g in ["fishes", "fishes_new", "birds", "birds_new", "mammals", "mammals_new", "squamates", "amphibians"]:
    D0 = genes(g); byname = {}
    for t in sorted(D0):
        if len(D0[t]) > len(byname.get(lookup[t], {})): byname[lookup[t]] = D0[t]
    a = share(byname, g); r = dict(group=g, ours=c.share[g], audit=a[0], audit_sign=a[1], audit_sign_p=a[2], pairs=a[3])
    if g not in ("squamates", "amphibians"):
        sp2 = {}
        for t in sorted(D0): sp2.setdefault("_".join(lookup[t].split()[:2]), t)
        cnt = pd.Series([k for t in sp2.values() for k in D0[t]]).value_counts(); good = set(cnt.index[cnt >= .7 * len(sp2)]); b = share({lookup[t]: {k: v for k, v in D0[t].items() if k in good} for t in sp2.values()}, g); p = C6.load(g)[1]; own = {}
        for n, h in p.groupby("species"): own[n.replace("_", " ")] = own[n] = {k: (ch, m) for k, ch, m in zip(h.gene, h.chrom, h.mid)}
        e = share(own, g); r.update(audit_our_markers=b[0], sign_our_markers=b[1], sign_our_markers_p=b[2], audit_on_our_positions=e[0], pairs3=e[3])
    P = C.comp(C.FR[g]); r["audit_optimiser_on_our_slopes"] = fit([(x / np.sqrt(v2), v / v2) for x, v, v2 in P], 1); rows.append(r); print({k: round(float(v), 4) if not isinstance(v, str) else v for k, v in r.items()}, flush=True)
d = pd.DataFrame(rows); d.to_csv("tables/audit_isolation.csv", index=False)
for a in ("audit", "audit_our_markers", "audit_on_our_positions", "audit_optimiser_on_our_slopes"): print(a, "largest gap from ours, points:", round(100 * (d[a] - d.ours).abs().max(), 2))
