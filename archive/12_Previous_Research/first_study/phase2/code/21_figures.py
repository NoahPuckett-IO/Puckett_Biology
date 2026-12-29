"""21_figures.py -- Phase II figures from saved tables (plain matplotlib)."""
import os, json, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
P = os.environ.get("P2", os.path.dirname(os.path.dirname(os.path.abspath(globals().get("__file__", "code/x"))))); T = P + "/tables/"
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "axes.titlelocation": "left"})
BL, OR, GR, GY = "#0B6FA4", "#C8501E", "#3B7D4F", "#6B6B6B"; let = lambda ax, s: ax.text(-.16, 1.06, s, transform=ax.transAxes, fontweight="bold", fontsize=11)
figs = {}
# fig4
f, ax = plt.subplots(1, 2, figsize=(7.2, 3.2)); c = pd.read_csv(T + "theory_curves.csv", index_col=0)
for k, ls, col in zip(c, ("-", "--", "-.", ":"), (GY, BL, GR, OR)): ax[0].plot(c.index, c[k], ls=ls, color=col, lw=1.8, label=k)
ax[0].set(xscale="log", yscale="log", xlabel="Net change between two species, |U|", ylabel="Expected variance among parts\n(in units of its average)", title="One constant ratio, four mixes of divergence"); ax[0].set_xticks([.03, .1, .3, 1, 3], ["0.03", "0.1", "0.3", "1", "3"]); ax[0].set_yticks([.3, 1, 3, 10], ["0.3", "1", "3", "10"]); ax[0].set_ylim(.2, 12); ax[0].legend(loc="upper left", title="Divergence of pairs")
b = pd.read_csv(T + "x1_curve.csv"); ax[1].errorbar(b.u, b.s2, 1.96 * b.se, fmt="o", color="#222222", ms=4, lw=1, label="Birds: 9,535 species pairs"); ax[1].plot(b.u, b.theory, "-", color=BL, lw=1.8, label="Constant-ratio theory"); ax[1].set(xlabel="Net change in body measurements, |U|", ylabel="Variance among six measurements", title="The same curve in bird bodies", ylim=(0, None)); ax[1].legend(loc="upper left")
let(ax[0], "a"); let(ax[1], "b"); f.tight_layout(w_pad=2.2); figs["fig4_artefact.png"] = f
# fig5
f, ax = plt.subplots(1, 2, figsize=(7.2, 3.5), gridspec_kw=dict(width_ratios=[1, 1.05])); a = pd.read_csv(T + "audit_exponents.csv").query("group=='All'"); lab = [("mean", False, "gamma", "As first used, no filter"), ("mean", True, "gamma", "As first used, outliers dropped"), ("mean", True, "median", "Robust fit"), ("trim", True, "gamma", "Extreme chromosomes trimmed"), ("median", True, "gamma", "Median-based"), ("split", True, "gamma", "Separate chromosome sets"), ("total", True, "gamma", "Total genome length")]
for h, dy, col, mk in (("explore", .15, OR, "s"), ("confirm", -.15, BL, "o")):
    for i, (d, fl, l, _) in enumerate(lab): v = a[(a.definition == d) & (a.filtered == fl) & (a.loss == l) & (a.half == h)].p; lo, m, hi = np.percentile(v, [2.5, 50, 97.5]); ax[0].plot([lo, hi], [i + dy] * 2, color=col, lw=1.5); ax[0].plot(m, i + dy, mk, color=col, ms=5, label=("Exploration half" if h == "explore" else "Confirmation half") if i == 0 else None)
ax[0].set_yticks(range(len(lab)), [l[3] for l in lab]); ax[0].invert_yaxis(); ax[0].set(xlabel="Fitted exponent p", title="Same data, different choices", xlim=(0, 5.3)); ax[0].legend(loc="center right", bbox_to_anchor=(1.02, .5))
e = pd.read_csv(T + "group_exponents.csv"); G = ["Plants", "Other animals", "Lepidoptera", "Fungi", "Vertebrates", "Other insects"]
for i, g in enumerate(G):
    for h, dy, col, mk in (("explore", .15, OR, "s"), ("confirm", -.15, BL, "o")): v = e[(e.group == g) & (e.half == h)].p; lo, m, hi = np.percentile(v, [10, 50, 90]); ax[1].plot([lo, hi], [i + dy] * 2, color=col, lw=1.5); ax[1].plot(m, i + dy, mk, color=col, ms=5)
ax[1].set_yticks(range(6), G); ax[1].invert_yaxis(); ax[1].set(xlabel="Fitted exponent p", title="Group ranking does not repeat", xlim=(0, 2.6))
f.tight_layout(w_pad=1.5)
for x, s in zip(ax, "ab"): x.text(-.04, 1.06, s, transform=x.transAxes, fontweight="bold", fontsize=11, ha="right")
figs["fig5_audit.png"] = f
# fig6
f, ax = plt.subplots(1, 3, figsize=(7.2, 3.1), gridspec_kw=dict(width_ratios=[1.15, 1, 1])); d = pd.read_csv(T + "distance_curve.csv"); d = d[d.n >= 20]; S = json.load(open(T + "setpoint.json")); x = np.linspace(.03, 1.05, 200); bm, ou = S["relative sizes|BM"]["par"], S["relative sizes|OU"]["par"]
ax[0].plot(d.d, d.s2, "o", color="#222222", ms=4.5, label="Observed"); ax[0].plot(x, bm[0] * x + 2 * bm[1], "--", color=OR, lw=1.8, label="Free drift"); ax[0].plot(x, 2 * ou[0] * (1 - np.exp(-ou[2] * x)) + 2 * ou[1], "-", color=BL, lw=1.8, label="Set point"); ax[0].set(xlabel="Branch length between species", ylabel="Variance of relative\nchromosome size", title="Butterflies and moths", ylim=(0, .03)); ax[0].legend(loc="upper left")
h = json.load(open(T + "setpoint_hardnull.json")); ax[1].hist(h["null"], bins=12, color="#B9B9B9", edgecolor="white"); ax[1].axvline(h["observed"], color=BL, lw=2); ax[1].set(xlabel="Support for a set point\n(AIC units)", ylabel="Simulated datasets", title="Against the hardest null"); ax[1].text(h["observed"] - 6, ax[1].get_ylim()[1] * .9, "Observed", color=BL, ha="right")
b = pd.read_csv(T + "bird_distance_curve.csv"); ax[2].plot(b.d, b.s2, "o-", color="#222222", ms=4.5, lw=1); ax[2].set(xlabel="Time since split (Myr)", ylabel="Variance of relative\nchromosome size", title="Birds: test failed", ylim=(0, .085))
for q, s in zip(ax, "abc"): q.text(-.22, 1.08, s, transform=q.transAxes, fontweight="bold", fontsize=11)
f.tight_layout(w_pad=1.2); figs["fig6_setpoint.png"] = f
for k, v in figs.items(): v.savefig(P + "/" + k, dpi=300)
