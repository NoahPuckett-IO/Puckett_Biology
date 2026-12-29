#!/usr/bin/env python3
"""06_figures.py -- the three manuscript figures, from tables/ only."""
import os, json
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "/home/claude/results/code"
T, O = HERE + "/../tables/", HERE + "/../"
plt.rcParams.update({"font.size": 8, "axes.titlesize": 9, "axes.labelsize": 9, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 8,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "savefig.dpi": 400, "savefig.bbox": "tight", "axes.titlelocation": "left"})
BL, OR, GR, DK = "#1F5FA8", "#C8551B", "#8A8A8A", "#222222"
J = json.load(open(T + "results.json"))


def letter(ax, s):
    ax.text(-.16, 1.06, s, transform=ax.transAxes, fontweight="bold", fontsize=10)


# ---------------------------------------------------------------- Figure 1
E = pd.read_csv(T + "lepidoptera_elasticity.csv"); L = pd.read_csv(T + "lepidoptera_pairs.csv")
fig1, ax = plt.subplots(1, 2, figsize=(7.0, 2.9)); fig1.subplots_adjust(wspace=.35)
a = ax[0]; o = np.argsort(L.U.values); x = np.arange(len(L)); sd = np.sqrt(L.s2.values[o])
a.vlines(x, L.U.values[o] - 2 * sd, L.U.values[o] + 2 * sd, color=BL, lw=1.6, alpha=.6); a.plot(x, L.U.values[o], ".", color=DK, ms=3)
a.axhline(0, color=GR, lw=.7); a.set(xlabel="89 independent species pairs, sorted", ylabel="Log change in chromosome length", title="Homologous chromosomes change together"); a.margins(.04)
a.text(.04, .92, "dot: mean over chromosomes\nbar: ±2 SD among chromosomes", transform=a.transAxes, va="top")
letter(a, "a"); a = ax[1]
a.errorbar(E.rel_repeat, E.elasticity, yerr=[E.elasticity - E.lo, E.hi - E.elasticity], fmt="o", ms=3.5, color=BL, ecolor="#9DB9DC", lw=.8)
g = np.array([.8, 1.5]); a.plot(g, g, "--", color=OR, lw=1.5); a.plot(g, [1, 1], "-", color=DK, lw=1)
a.text(1.27, 1.43, "copies stay\non their\nchromosome", color="#A8430F", ha="right", va="center"); a.set_ylim(.66, 1.53); a.text(1.5, .71, "line at 1: copies scatter by target length", ha="right", va="top")
a.set(xlabel="Repeat density relative to the genome", ylabel="Growth elasticity of chromosome", title="Repeat-rich chromosomes grow no faster"); letter(a, "b")

# ---------------------------------------------------------------- Figure 2
fig2, ax = plt.subplots(1, 2, figsize=(7.0, 3.1), sharey=True); fig2.subplots_adjust(wspace=.08)
order = ["Lepidoptera", "Plants", "Other animals", "Other insects", "Fungi", "Vertebrates", "All"]
for k, (h, c, mk) in enumerate((("explore", GR, "o"), ("confirm", BL, "s"))):
    D = pd.read_csv(T + f"global_{h}_genus.csv").set_index("group").loc[order]; y = np.arange(len(order))[::-1] + (.14 if k == 0 else -.14)
    lab = "exploration half" if k == 0 else "confirmation half"
    for a, v in ((ax[0], "C"), (ax[1], "theta")):
        a.errorbar(D[v], y, xerr=[D[v] - D[v + "_lo"], D[v + "_hi"] - D[v]], fmt=mk, color=c, ms=4, lw=1, label=lab)
ax[0].set_yticks(np.arange(len(order))[::-1], ["Lepidoptera", "Plants", "Other animals", "Other insects", "Fungi", "Vertebrates", "All groups"])
ax[0].axvline(.5, color=DK, lw=.7, ls=":"); ax[0].set(xlim=(-.06, 1.02), xlabel="Shared fraction of size change, C", title="Concerted in most groups, not all"); ax[0].legend(loc="upper left", bbox_to_anchor=(-.02, -.2), ncol=2)
ax[1].axvline(0, color=DK, lw=.9); ax[1].axvline(-1, color=OR, lw=1.2, ls="--"); ax[1].set(xlim=(-1.5, 1), xlabel="Spread exponent, θ", title="Nearer proportional than equal overall")
ax[1].text(-.97, -.62, "equal increments", color="#A8430F", ha="left", va="bottom"); ax[1].text(.04, -.62, "proportional", ha="left", va="bottom"); ax[0].set_ylim(-.7, 6.5)
letter(ax[0], "a"); ax[1].text(-.07, 1.06, "b", transform=ax[1].transAxes, fontweight="bold", fontsize=10)

# ---------------------------------------------------------------- Figure 3
Q = pd.read_csv(T + "congener_pairs_one_draw.csv"); V = pd.read_csv(T + "vertebrate_pairs.csv"); rp = pd.read_csv(T + "replicate_pairs.csv")
fig3, ax = plt.subplots(1, 2, figsize=(7.0, 3.0)); fig3.subplots_adjust(wspace=.36); a = ax[0]


def binned(U, s2, k):
    u = np.abs(U); b = pd.qcut(u, k, labels=False); rg = np.random.default_rng(0); o = []
    for i in range(k):
        v = s2[b == i]; m = [np.sqrt(np.median(rg.choice(v, len(v)))) for _ in range(500)]; o.append((np.median(u[b == i]), np.sqrt(np.median(v)), *np.percentile(m, [2.5, 97.5])))
    return np.array(o)


for (U, s2, k, c, mk, lab) in ((Q[Q.half == "explore"].U.values, Q[Q.half == "explore"].s2r.values, 8, GR, "o", "congeners, exploration"), (Q[Q.half == "confirm"].U.values, Q[Q.half == "confirm"].s2r.values, 8, BL, "s", "congeners, confirmation"), (V.U.values, V.s2.values, 6, OR, "^", "vertebrates, true homologues")):
    B = binned(U, s2, k); a.errorbar(B[:, 0], B[:, 1], yerr=[B[:, 1] - B[:, 2], B[:, 3] - B[:, 1]], fmt=mk + "-", color=c, ms=4, lw=1, label=lab)
B = binned(Q[Q.half == "confirm"].U.values, Q[Q.half == "confirm"].s2r.values, 8); g = np.array([.09, .45]); a.plot(g, B[-1, 1] * g / B[-1, 0], ":", color=DK, lw=1.3)
a.text(.085, .0175, "slope if a fixed\nfraction of growth", ha="right", va="center")
a.set(xscale="log", yscale="log", xlabel="Genome-wide log size change, |U|", ylabel="Chromosome-specific SD", title="Local change lags genome-wide change", xlim=(.006, .6), ylim=(.012, .7)); a.set_xticks([.01, .03, .1, .3], ["0.01", "0.03", "0.1", "0.3"]); a.set_yticks([.02, .05, .1, .2], ["0.02", "0.05", "0.1", "0.2"]); a.minorticks_off(); a.legend(loc="upper left", handlelength=1.6); letter(a, "a")
a = ax[1]
for f, c, mk, lab in (("lepidoptera", BL, "s", "Lepidoptera"), ("vertebrates", OR, "^", "vertebrates")):
    M = pd.read_csv(T + f"spectrum_{f}.csv"); x = np.array([float(i) for i in M.columns]) / 1e6; X = M.values; rg = np.random.default_rng(0)
    m = np.nanmedian(X, 0); b = np.array([np.nanmedian(X[rg.integers(0, len(X), len(X))], 0) for _ in range(500)]); a.errorbar(x, m, yerr=[m - np.percentile(b, 2.5, 0), np.percentile(b, 97.5, 0) - m], fmt=mk + "-", color=c, ms=4, lw=1, label=lab)
m = np.nanmedian(pd.read_csv(T + "spectrum_lepidoptera.csv").values, 0)[0]; g = np.array([.03, .5]); a.plot(g, m * .03 / g, ":", color=DK, lw=1.3); a.text(.028, .0042, "slope if events\nare independent", ha="left", va="center")
u2 = J["spectrum"]["lep_U2_med"]; a.plot([400], [u2], "s", color=BL, ms=7, mfc="white", mew=1.6); a.text(400, u2 / 1.35, "whole genome\n(Lepidoptera)", ha="center", va="top", color="#174A85")
a.set(xscale="log", yscale="log", xlabel="Window size (Mb)", ylabel="Variance of log expansion", title="Growth evens out with scale", xlim=(.018, 2500)); a.set_xticks([.1, 1, 10, 100], ["0.1", "1", "10", "100"]); a.set_yticks([.003, .01, .03, .1], ["0.003", "0.01", "0.03", "0.1"]); a.set_ylim(.0015, .25); a.minorticks_off(); a.legend(loc="upper right"); letter(a, "b")
for f, n in ((fig1, "fig1_lockstep"), (fig2, "fig2_global"), (fig3, "fig3_growth_law")):
    f.savefig(O + n + ".png")
