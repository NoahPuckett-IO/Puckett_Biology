"""14_setpoint_robust.py -- can outliers, branch-length error, family imbalance or uneven rates fake the set point?"""
import os, sys, json, importlib, warnings, io, contextlib; warnings.filterwarnings("ignore"); H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [H, H + "/../../code"]
src = open(H + "/13_setpoint.py").read().split("res = {}")[0]; exec(src)
def dA(tr): return fit("BM", tr)[1] - fit("OU", tr)[1]
base = R.copy(); V0, D0 = V.copy(), D.copy(); out = {}
def run(nm, M, v=None, keep=None):
    global V, D
    k = np.arange(len(sp)) if keep is None else keep; vv = (V0 if v is None else v)[np.ix_(k, k)]; V = vv; t = np.diag(vv); D = t[:, None] + t[None] - 2 * vv; m = M.values[k]; tr = [c for c in m.T if np.isfinite(c).sum() > 10]
    l1, a1, x1 = fit("BM", tr); l2, a2, x2 = fit("OU", tr); out[nm] = dict(dAIC=a1 - a2, half_life=float(np.log(2) / np.exp(x2[2])), n=len(k)); print(nm, "dAIC %.1f half-life %.3f n=%d" % (a1 - a2, out[nm]["half_life"], len(k)), flush=True)
sd = 1.4826 * base.abs().median(); run("winsorised at 2.5 robust SD", base.clip(-2.5 * sd, 2.5 * sd, axis=1))
bad = (base.abs() / sd > 4).sum(axis=1); run("species with no outlying chromosome", base, keep=np.where(bad == 0)[0])
run("all branches equal weight (sqrt of distance to root)", base, v=np.sqrt(V0))
rng = np.random.default_rng(1)
for i in range(2): h = np.sort(rng.permutation(len(sp))[: len(sp) // 2]); run(f"random half of species {i+1}", base, keep=h)
big = base[[c for c in base if cc[c] > 0]]; run("larger chromosomes only", big); run("smaller chromosomes only", base[[c for c in base if cc[c] <= 0]])
# simulated Brownian evolution with heavy-tailed jumps and rate variation among branches
def simtree(kind):
    val = np.zeros((len(tree), R.shape[1])); s0, t0 = .0197, .0025
    for i, n in enumerate(tree):
        if n["p"] < 0: continue
        r = rng.lognormal(-.5, 1) if kind == "rates" else 1.; e = rng.normal(size=R.shape[1]) if kind != "jumps" else rng.standard_t(3, R.shape[1]) / 3 ** .5; val[i] = val[n["p"]] + np.sqrt(s0 * r * n["l"]) * e
    ix = {n["n"]: i for i, n in enumerate(tree) if not n["c"]}; M = val[[ix[x] for x in sp]]; M = M + np.sqrt(t0) * (rng.normal(size=M.shape) if kind != "jumps" else rng.standard_t(3, M.shape) / 3 ** .5); M[~np.isfinite(base.values)] = np.nan; return pd.DataFrame(M)
V, D = V0, D0
for k in ("rates", "jumps"):
    v = [dA([c for c in simtree(k).values.T]) for _ in range(6)]; out["null: " + k] = dict(dAIC_max=max(v), dAIC=v); print("null with", k, "dAIC", np.round(v, 1), flush=True)
json.dump(out, open(L.ROOT + "/phase2/tables/setpoint_robust.json", "w"), indent=1, default=float)
