"""143_factor_theory.py -- one-factor model of chromosome shifts, and what it implies for the three statistics we report.
Model: within a species pair, chromosome c has observed shift z_c = sqrt(rho) F + sqrt(1-rho) e_c (standardised; F shared, e_c independent).
1. Sheppard: two chromosomes have the same sign with probability 1/2 + arcsin(rho)/pi. So mean direction agreement A = 1/2 + E[arcsin(rho_p)]/pi; the coordination statistic estimates E[rho_p].
2. Unanimity: P(all n same sign) = 2 * Integral Phi(sqrt(rho/(1-rho)) f)^n phi(f) df. With rho near 0.05 and n = 16 it is tiny, so "no pair is unanimous" is EXPECTED, not evidence against the model.
3. Distribution of the number of chromosomes going the majority way, model against data (birds, loss), with rho fitted by the coordination and allowed to vary between pairs (beta-distributed, mean fixed).
4. Shared part against the gap between the two halves in dense maps. An exponential fit of total(g) = A + C exp(-g/l) was tried first and was degenerate (A -> 0): the total keeps falling, so the share with local clusters fully removed cannot be estimated; only a lower bound is reported."""
import numpy as np, pandas as pd, scipy.stats as st, scipy.optimize as so, scipy.integrate as si
rows = []
def unanimity(rho, n): s = np.sqrt(rho / (1 - rho)); return 2 * si.quad(lambda f: st.norm.cdf(s * f) ** n * st.norm.pdf(f), -10, 10)[0]
def majority_pmf(rho, n, M=4001):
    f = np.linspace(-8, 8, M); w = st.norm.pdf(f); w /= w.sum(); p = st.norm.cdf(np.sqrt(rho / (1 - rho)) * f); k = np.arange(n + 1); pk = (st.binom.pmf(k[:, None], n, p[None]) * w).sum(1); m = np.zeros(n + 1)
    for kk in k: m[max(kk, n - kk)] += pk[kk]
    return m
L = pd.read_csv("tables/loss_falsification.csv"); rho = float(L.query("what=='W2 reproduced'").coordination.iloc[0]); A_obs = float(L.query("what=='direction agreement'").value.iloc[0])
rows.append(dict(item="birds loss: coordination (estimates mean rho)", value=rho)); rows.append(dict(item="Sheppard: predicted direction agreement", value=.5 + np.arcsin(rho) / np.pi)); rows.append(dict(item="observed direction agreement", value=A_obs))
for r in (rho, .1, .2, .4): rows.append(dict(item=f"P(all 16 chromosomes same sign) at rho = {r:.3f}", value=unanimity(r, 16)))
rows.append(dict(item="expected unanimous pairs among 26 at fitted rho", value=26 * unanimity(rho, 16)))
B = pd.read_csv("tables/loss_pairs.csv"); import importlib; N2 = importlib.import_module("132_nets_test"); D = pd.read_csv("tables/nets_pair_windows.csv.gz"); Sh = N2.shifts(D[~D.control], "loss"); obs = Sh.groupby("pair").d.apply(lambda d: max((d > 0).sum(), (d < 0).sum())).value_counts().reindex(range(17), fill_value=0)
for lab, conc in (("constant rho", None), ("rho varies, beta with concentration 2", 2.)):
    if conc is None: m = majority_pmf(max(rho, 1e-4), 16)
    else: a = max(rho, 1e-3) * conc; b = (1 - max(rho, 1e-3)) * conc; qs = st.beta.ppf((np.arange(200) + .5) / 200, a, b).clip(1e-5, .98); m = np.mean([majority_pmf(q, 16) for q in qs], 0)
    e = 26 * m; k = np.arange(8, 17); x2 = st.chisquare(np.r_[obs[8:11].sum(), obs[11:].sum()], np.r_[e[8:11].sum(), e[11:].sum()] * obs.sum() / e.sum())
    rows.append(dict(item=f"majority count 11-16 of 16: observed / expected ({lab})", value=float(obs[11:].sum()), expected=float(e[11:].sum()), p=x2.pvalue))
print("observed majority counts 8..16:", obs[8:].tolist())
d = pd.read_csv("tables/dense_share.csv"); g = d.gap.values; tot = d.total_var.values; sh = d.shared_var.mean()
rows.append(dict(item="dense maps: total variance keeps falling with the gap (first, last)", value=float(tot[0]), expected=float(tot[-1])))
rows.append(dict(item="dense maps: no plateau within 15 regions, so the limit is not identifiable; lower bound = share at the largest gap", value=float(sh / tot[-1])))
O = pd.DataFrame(rows); print(O.round(5).to_string()); O.to_csv("tables/factor_theory.csv", index=False)
