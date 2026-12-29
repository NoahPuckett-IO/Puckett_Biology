"""31_figures.py -- figure D (coordination by position), drawn only from tables/."""
import os, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = os.environ.get("BF", "/home/claude/Biology_Findings"); T = R + "/06_Reproducible_Code/tables/"; OUT = R + "/07_Figures_and_Visualizations/"
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "axes.titlelocation": "left", "savefig.dpi": 400, "savefig.bbox": "tight"})
a = pd.read_csv(T + "shift_axes.csv"); a = a[a.slope == "pos"].set_index("group"); o = pd.read_csv(T + "other_groups.csv"); o = o[o.slope == "pos"].set_index("group"); rows = [("Butterflies, moths", a.loc["lep"], 0), ("Fishes", a.loc["fishes"], 0), ("Fishes, set 2", a.loc["fishes_new"], 0), ("Birds", a.loc["birds"], 0), ("Birds, set 2", a.loc["birds_new"], 0), ("Mammals", a.loc["mammals"], 0), ("Mammals, set 2", a.loc["mammals_new"], 0), ("Insects (frozen)", o.loc["insect orders pooled"], 1), ("Amphibians (frozen)", o.loc["amphibians"], 1)]
if os.path.exists(T + "plants_test.csv"): q = pd.read_csv(T + "plants_test.csv").set_index("test"); rows.append(("Land plants (frozen)", q.loc["P1 position"], 1))
f, ax = plt.subplots(2, 2, figsize=(7.2, 6.6), gridspec_kw=dict(hspace=.55, wspace=.5)); ax = ax.ravel(); B, O, K = "#0B6FA4", "#C8501E", "#6B6B6B"
for i, (n, r, fz) in enumerate(rows): c = O if fz else B; ax[0].plot([r.lo, r.hi], [i, i], color=c, lw=1.6); ax[0].plot(r.coordination, i, "D" if fz else "o", color=c, ms=5)
ax[0].axvline(0, color=K, lw=.9); ax[0].set_yticks(range(len(rows)), [x[0] for x in rows]); ax[0].set_ylim(len(rows) - .4, -.6); ax[0].set(xlabel="Correlation between chromosomes", title="End shifts coincide across chromosomes")
p = pd.read_csv(T + "shift_profile_all.csv").set_index("group"); x = (np.arange(8) + .5) / 16
for g, l, c, m, ls in (("lep", "Butterflies, moths", B, "o", "-"), ("fishes_new", "Fishes, set 2", O, "s", "--")): ax[1].plot(x, p.loc[g, [f"f{i}" for i in range(8)]].astype(float), ls, color=c, marker=m, ms=4.5, lw=1.5, label=l)
ax[1].axhline(0, color=K, lw=.8); ax[1].set(xlabel="Position (0 = end, 0.5 = centre)", ylabel="Shared pattern (loading)", title="A gradient, not only the tips"); ax[1].legend(loc="upper right")
s = pd.read_csv(T + "fused_ends_summary.csv"); v = pd.read_csv(T + "fused_vertebrates.csv"); v = v[v.group == "pooled"]; G_ = [("Old fusion\n(M17+M20)", s[s.fusions.str.startswith("M17")]), ("Other\nfusions", s[s.fusions == "all other fusions"]), ("Fishes, birds\n(frozen)", v)]
for i, (n, d) in enumerate(G_):
    for q, dx, c, m, l in (("cur", -.12, B, "o", "Current position"), ("anc", .12, O, "s", "Ancestral position")): r = d[d.position == q].iloc[0]; ax[2].plot([i + dx] * 2, [r.lo, r.hi], color=c, lw=1.6); ax[2].plot(i + dx, r.response, m, color=c, ms=5.5, mfc=c if m == "o" else "white", label=l if i == 0 else None)
ax[2].axhline(0, color=K, lw=.8); ax[2].axhline(1, color=K, lw=.8, ls=":"); ax[2].set_xticks(range(3), [g[0] for g in G_]); ax[2].set_xlim(-.5, 2.5); ax[2].set_ylim(-.8, 3.6); ax[2].set(ylabel="Response to the shared shift", title="After fusion: moths only"); ax[2].legend(loc="upper right"); ax[2].tick_params(axis="x", labelsize=8)
h = pd.read_csv(T + "shift_share.csv").set_index("group"); gs = ["lep", "fishes", "fishes_new", "birds", "birds_new", "mammals", "mammals_new"]; nm = [r[0] for r in rows[:7]]
for i, g in enumerate(gs): ax[3].plot(h.end_middle_share[g] * 100, i, "o", color=B, ms=5.5, label="End-minus-middle difference" if i == 0 else None); ax[3].plot(h.region_share[g] * 100, i, "s", color=O, ms=5, mfc="white", label="Single regions" if i == 0 else None)
ax[3].axvline(0, color=K, lw=.8); ax[3].set_yticks(range(7), nm); ax[3].set_ylim(8.6, -.6); ax[3].set_xlim(-1.5, 18); ax[3].set(xlabel="Variance predicted from other chromosomes (%)", title="The shared part is small"); ax[3].legend(loc="lower right")
for k, l in zip(ax, "abcd"): k.text(-.2, 1.07, l, transform=k.transAxes, fontweight="bold", fontsize=11)
# Shows: Coordination by position: four panels. Shift correlation between chromosomes by group; shared pattern along chromosomes; response of fused chromosomes; variance predicted by other chromosomes.
# Methods:
# 1. For disjoint pairs of species, the log ratio of each region's length was regressed, inside each chromosome, on region length and on closeness to the end.
# 2. Panel a: correlation of the closeness slope between different chromosomes, with 95% bootstrap intervals over species pairs; diamonds are tests planned in advance.
# 3. Panel b: first shared pattern in the cross-chromosome covariance of eight position bins.
# 4. Panel c: in fused chromosomes, response to the shift measured on unfused chromosomes, by current and by ancestral position.
# 5. Panel d: share of variance predicted for each chromosome from the others of the same species pair.
f.savefig(OUT + "figure_D_coordination.png")
import builtins; chk = getattr(builtins, "CHECK", None)
if chk: chk(f, OUT + "figure_D_coordination.png")
plt.close(f)
