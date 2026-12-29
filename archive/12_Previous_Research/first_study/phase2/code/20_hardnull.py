"""20_hardnull.py -- hardest Brownian null for the Lepidoptera set point: strongly uneven branch rates shared by all chromosomes + the observed correlation among chromosomes; and leave-one-family-out."""
import os, sys, json, warnings; warnings.filterwarnings("ignore"); H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [H, H + "/../../code"]
exec(open(H + "/13_setpoint.py").read().split("res = {}")[0]); V0, D0, RV = V.copy(), D.copy(), R.values
def dA(M, k=None):
    global V, D
    k = np.arange(len(sp)) if k is None else k; V = V0[np.ix_(k, k)]; t = np.diag(V); D = t[:, None] + t[None] - 2 * V; tr = list(M[k].T); return fit("BM", tr)[1] - fit("OU", tr)[1]
C = R.corr().values; w, E = np.linalg.eigh(C); S = E * np.sqrt(np.clip(w, 0, None)); rng = np.random.default_rng(5); ix = {n["n"]: i for i, n in enumerate(tree) if not n["c"]}; ss = []
for r in range(40):
    v = np.zeros((len(tree), RV.shape[1]))
    for i, n in enumerate(tree):
        if n["p"] >= 0: v[i] = v[n["p"]] + np.sqrt(.0197 * rng.lognormal(-1.125, 1.5) * n["l"]) * (S @ rng.normal(size=RV.shape[1]))
    M = v[[ix[a] for a in sp]] + np.sqrt(.0025) * rng.normal(size=RV.shape); M[~np.isfinite(RV)] = np.nan; ss.append(dA(M))
obs = dA(RV); print("observed %.1f; hard null median %.1f, 95%% %.1f, max %.1f" % (obs, np.median(ss), np.percentile(ss, 95), max(ss)), flush=True)
fam = pd.read_csv(L.ROOT + "/data/species.csv", low_memory=False).drop_duplicates("genus").set_index("genus").family; f = np.array([str(fam.get(a.split("_")[0])) for a in sp]); lo = {}
for g in pd.Series(f).value_counts().index[:8]: lo[g] = dA(RV, np.where(f != g)[0]); print("without", g, (f == g).sum(), round(lo[g], 1), flush=True)
json.dump(dict(observed=obs, null=ss, leave_family_out=lo), open(L.ROOT + "/phase2/tables/setpoint_hardnull.json", "w"), indent=1, default=float)
