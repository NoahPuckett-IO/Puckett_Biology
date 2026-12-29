"""36_figure_I.py -- figure I (coverage across lineages; the bird loss result against calibrated nulls; the same-species controls), drawn only from tables/."""
import os, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = os.environ.get("BF", "/home/claude/Biology_Findings"); T = R + "/06_Reproducible_Code/tables/"; OUT = R + "/07_Figures_and_Visualizations/"; t = lambda n: pd.read_csv(T + n + ".csv")
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "axes.titlelocation": "left", "axes.titleweight": "normal", "savefig.dpi": 400, "savefig.bbox": "tight"})
B, O, K, G = "#0B6FA4", "#C8501E", "#6B6B6B", "#2E7D32"
nm = dict(lep="Butterflies, moths", fishes="Fishes", fishes_new="Fishes, set 2", birds="Birds", birds_new="Birds, set 2", mammals="Mammals", mammals_new="Mammals, set 2", squamates="Lizards, snakes", amphibians="Amphibians", plants="Land plants", insects="Other insects", sharks="Sharks, rays", reptiles3="Reptiles (new)", amphibians3="Amphibians, set 3", invertebrates="Other invertebrates", fungi="Fungi")
tg = t("terminal_or_gradient"); tg = tg[tg.regions == "all"].set_index("group"); lt = t("lineages_test").set_index("test"); pt = t("plants_test").set_index("test"); ft = t("fungi_test").set_index("test")
rows = []
for g in nm:
    if g == "fungi": q = ft.loc["U1"]
    elif g in ("sharks", "reptiles3", "amphibians3", "invertebrates"): q = lt.loc[f"L1-4 position, {g}"]
    elif g == "plants": q = pt.loc["P1 position"]
    else: q = tg.loc[g]
    rows.append(dict(g=g, c=q.coordination, lo=q.lo, hi=q.hi, mde=2.49 * q.null_sd, pairs=int(q.pairs), kind="fungi" if g == "fungi" else ("plants" if g == "plants" else "animals")))
F = pd.DataFrame(rows).sort_values("c").reset_index(drop=True)
f = plt.figure(figsize=(6.6, 6.0)); gs = f.add_gridspec(2, 2, wspace=1.05, hspace=.95, width_ratios=[1.05, 1]); ax = [f.add_subplot(gs[:, 0]), f.add_subplot(gs[0, 1]), f.add_subplot(gs[1, 1])]
st = dict(animals=(B, "o"), plants=(G, "s"), fungi=(O, "^"))
for i, r in F.iterrows():
    c, m = st[r.kind]; ax[0].plot([r.lo, r.hi], [i, i], color=c, lw=1); ax[0].plot(r.c, i, m, color=c, ms=4.5); ax[0].plot(r.mde, i, "|", color=K, ms=7, mew=1)
for k, (c, m) in st.items(): ax[0].plot([], [], m, color=c, ms=4.5, label=k.capitalize())
ax[0].plot([], [], "|", color=K, ms=7, mew=1, label="Detectable with\n80% power")
ax[0].axvline(0, color=K, lw=.8); ax[0].set_yticks(range(len(F)), [f"{nm[g]} ({p})" for g, p in zip(F.g, F.pairs)]); ax[0].set(xlabel="Agreement of placement shifts\nacross chromosomes", title="Gene placement by set"); ax[0].legend(loc="upper center", bbox_to_anchor=(0.3, -0.12), ncol=2, handletextpad=.3, fontsize=7.5)
P = t("pseudocount_null"); V = t("third_audit_verification"); W = t("nets_test").set_index("test"); sd = W.loc["W2", "null_sd"]
b = V[V.what.str.startswith("conditional null")].iloc[0]
N = [("Sign flips (frozen)", 0.0, 1.645 * sd, 0.04934), ("Beta split (audit-style)", float(b.null_mean), float(b.null_95), 0.04934)]
for k in (3, 5, 10): r = P[(P.part == "pseudocount null") & (P.strata == k)].iloc[0]; N.append((f"Share permutation, {k} strata", r.null_mean, r.null_95, r.observed))
r = P[P.part.str.startswith("no pseudocount")].iloc[0]; N.append(("No pseudocount, 5 strata", r.null_mean, r.null_95, r.observed))
for i, (lab, mu, q95, obs) in enumerate(N): ax[1].plot([mu, q95], [i, i], color=K, lw=2.2, solid_capstyle="butt"); ax[1].plot(mu, i, "o", color=K, ms=3.5); ax[1].plot(obs, i, "D", color=B, ms=4.5)
ax[1].plot([], [], "-", color=K, lw=2.2, label="Null mean to 95th pct"); ax[1].plot([], [], "D", color=B, ms=4.5, label="Observed")
ax[1].set_yticks(range(len(N)), [n[0] for n in N]); ax[1].set_ylim(len(N) - .5, -.5); ax[1].axvline(0, color=K, lw=.6, ls=":"); ax[1].set(xlabel="Agreement of loss shifts (birds)", title="Bird loss is marginal once\nthe null is calibrated"); ax[1].legend(loc="upper center", bbox_to_anchor=(0.4, -0.27), ncol=2, fontsize=7, handlelength=1.2)
C = V[V.check == "4 controls"]; ctl = ["CanFam4/CanFam6", "Mm10/Mm39", "Rn6/Rn7"]; lab = dict(zip(ctl, ["Dog", "Mouse", "Rat"]))
net = [float(C[C.what == f"{c} net"].value.iloc[0]) for c in ctl]; loss = [float(C[C.what == f"{c} loss"].value.iloc[0]) for c in ctl]; pn = [float(C[C.what == f"{c} net"].p.iloc[0]) for c in ctl]
x = np.arange(3); ax[2].bar(x - .19, net, .36, color=O, label="Net length"); ax[2].bar(x + .19, loss, .36, color=B, label="Loss"); ax[2].axhline(0, color=K, lw=.8)
for i, p in enumerate(pn): ax[2].text(x[i] - .19, net[i] + (.02 if net[i] >= 0 else -.06), f"P={p:.2f}", ha="center", fontsize=7)
ax[2].set_xticks(x, [lab[c] for c in ctl]); ax[2].set(ylabel="Agreement", title="Same-species controls: mouse drives\nthe failed net control"); ax[2].legend(loc="upper right", fontsize=7.5); ax[2].set_ylim(-.2, .85)
for q, l, dx in zip(ax, "abc", (-.62, -1.05, -.3)): q.text(dx, 1.06, l, transform=q.transAxes, fontweight="bold", fontsize=11)
# Shows: Coverage and controls: dot plot of placement agreement by set (animals and plants positive, fungi negative); bird loss W2 0.049 sits near the 95th percentile of calibrated nulls; mouse net control 0.43 (P 0.02), loss controls negative.
# Methods:
# 1. Panel a: precision-weighted (or frozen-plan) agreement of gene-placement shifts across chromosomes per set, with pair-bootstrap 95% intervals; number of species pairs in brackets; grey ticks mark 2.49 x the sign-flip null SD, the agreement detectable with 80% power at one-sided 5%.
# 2. Panel b: bird alignment loss statistic W2 against five nulls: frozen sign flips (normal approximation, mean 0, 95th percentile 1.645 SD); a Beta split of each window's total with a constant share per pair; permutation of each pair's loss shares among windows of similar local total (3, 5, 10 strata, 1,000 permutations); the same with no pseudocount on windows lost in both species.
# 3. Panel c: agreement of net-length and loss shifts across chromosomes for the three same-species assembly pairs, one-sided sign-flip P for net length.
f.savefig(OUT + "figure_I_coverage_and_calibration.png")
import builtins; chk = getattr(builtins, "CHECK", None)
if chk: chk(f, OUT + "figure_I_coverage_and_calibration.png")
plt.close(f)
