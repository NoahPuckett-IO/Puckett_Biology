"""33_figure_F.py -- figure F (placement is an inherited, genome-wide property), drawn only from tables/."""
import os, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = os.environ.get("BF", "/home/claude/Biology_Findings"); T = R + "/06_Reproducible_Code/tables/"; OUT = R + "/07_Figures_and_Visualizations/"
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "axes.titlelocation": "left", "savefig.dpi": 400, "savefig.bbox": "tight"})
B, O, K, Gn = "#0B6FA4", "#C8501E", "#6B6B6B", "#1B7F5C"; f, ax = plt.subplots(3, 2, figsize=(7.2, 10.4), gridspec_kw=dict(hspace=.45, wspace=.5, height_ratios=[1, 1.5, 1])); ax = ax.ravel(); D = pd.read_csv(T + "figF_halves.csv"); z = lambda v: (v - v.mean()) / v.std()
for gs, c, m, l in ((["lep"], B, "o", "Moths, butterflies"), (["fishes_new"], O, "s", "Fishes, set 2"), (["mammals_new"], Gn, "^", "Mammals, set 2")): h = D[D.group.isin(gs)]; ax[0].plot(z(h.half1), z(h.half2), m, color=c, ms=3.4, mec="none", alpha=.75, label=l)
ax[0].plot([-3, 4], [-3, 4], color=K, lw=.9); ax[0].set(xlabel="Index, half of the chromosomes (SD)", ylabel="Index, other half (SD)", title="Half a genome predicts the other half"); ax[0].legend(loc="upper left", handletextpad=.2, borderpad=0); ax[0].set_ylim(-4, 7.5)
P = pd.read_csv(T + "cross_set_species.csv")
for g, c, m, l in (("fishes", O, "s", "Fishes"), ("birds", B, "o", "Birds"), ("mammals", Gn, "^", "Mammals")): h = P[P.group == g]; ax[1].plot(z(h.predicted), z(h.observed), m, color=c, ms=3.8, mec="none", alpha=.75, label=l)
ax[1].plot([-3, 3], [-3, 3], color=K, lw=.9); ax[1].set(xlabel="Predicted from relatives (SD)", ylabel="Observed (SD)", title="Other species, other genes"); ax[1].legend(loc="upper left", handletextpad=.2, borderpad=0); ax[1].set_ylim(-3.4, 5.8)
C = pd.read_csv(T + "components.csv"); nm = dict(lep="Butterflies, moths", fishes="Fishes", fishes_new="Fishes, set 2", birds="Birds", birds_new="Birds, set 2", mammals="Mammals", mammals_new="Mammals, set 2", squamates="Lizards, snakes", amphibians="Amphibians", plants="Land plants", insects="Other insects", sharks="Sharks, rays", reptiles3="Reptiles", amphibians3="Amphibians, set 2", invertebrates="Invertebrates"); rows = [(nm[r.group], r.share, r.lo, r.hi) for r in C.itertuples()]
if os.path.exists(T + "fungi_share.csv"): q = pd.read_csv(T + "fungi_share.csv").iloc[0]; rows.append(("Fungi (frozen)", q.share, q.lo, q.hi))
p = pd.read_csv(T + "share_pooled.csv").iloc[0]; ax[2].axvspan(p.lo, p.hi, color=B, alpha=.15, lw=0); ax[2].axvline(p.share, color=B, lw=1)
for i, (n, s, lo, hi) in enumerate(rows): c = O if "frozen" in n else B; ax[2].plot([lo, hi], [i, i], color=c, lw=1.5); ax[2].plot(s, i, "D" if "frozen" in n else "o", color=c, ms=4.5)
ax[2].set_yticks(range(len(rows)), [r[0] for r in rows]); ax[2].set_ylim(len(rows) - .4, -.6); ax[2].set_xlim(-.02, 1); ax[2].set(xlabel="Share of a chromosome's true shift", title="Shared by the whole genome")
a, b, s = pd.read_csv(T + "cross_set.csv").set_index("group"), pd.read_csv(T + "cross_set_strict.csv").set_index("group"), pd.read_csv(T + "size_confound.csv"); s = s[s["index"] != "raw"].set_index("group"); lab = ["Other\nspecies", "+ other\nchromosomes", "+ size\nremoved", "Shuffled\npositions"]
for g, c, m, ls in (("fishes", O, "s", "--"), ("birds", B, "o", "-"), ("mammals", Gn, "^", ":")): y = [a.r[g], b.r[g], s.r[g], b.shuffled_mean[g]]; ax[3].plot(range(4), y, ls=ls, marker=m, color=c, ms=5, lw=1.4, label=g.capitalize())
ax[3].axhline(0, color=K, lw=.8); ax[3].set_xticks(range(4), lab, fontsize=7); ax[3].set_xlim(-.35, 3.35); ax[3].set_ylim(-.15, 1.12); ax[3].set(ylabel="Correlation, predicted and observed", title="Prediction under stricter conditions"); ax[3].legend(loc="upper right")
for i, (gs, c, m, l, t) in enumerate(((["birds", "birds_new"], B, "o", "Birds", 4), (["lep"], O, "s", "Moths, butterflies", 5))): h = D[D.group.isin(gs)]; h = h.assign(size2=h.size2 - h.groupby("group").size2.transform("mean")); ax[t].plot(h.size2, h.half1, m, color=c, ms=3.6, mec="none", alpha=.75); k = np.polyfit(h.size2, h.half1, 1); x = np.array([h.size2.min(), h.size2.max()]); ax[t].plot(x, np.polyval(k, x), color="black", lw=1); ax[t].axhline(0, color=K, lw=.7); ax[t].set(xlabel="Region length, other chromosomes (log)", ylabel="Placement index", title=("Birds: longer regions, fuller ends" if t == 4 else "Moths and butterflies: no such link"))
for q, l, y in zip(ax, "abcdef", (1.07, 1.07, 1.04, 1.04, 1.07, 1.07)): q.text(-.24, y, l, transform=q.transAxes, fontweight="bold", fontsize=11)
# Shows: Placement of DNA between chromosome ends and middles as a species trait: six panels. Half-genome agreement, prediction from relatives, shared part of a chromosome's shift by group, prediction under stricter conditions, and links to genome expansion in birds and moths.
# Methods:
# 1. Placement index of a species: slope of relative log region length on closeness to the chromosome end, with region length held constant; positive when DNA sits near the ends.
# 2. Panel a: index from one random half of the chromosomes against the other half, one point per species, in standard deviations.
# 3. Panel b: index of set-2 species against its prediction from set-1 relatives under Brownian motion on the tree; the sets share no species and no gene.
# 4. Panel c: part of the true shift of a chromosome, sampling noise removed, that is common to the genome; bars are 95% bootstrap intervals over species pairs, the band is the random-effects mean.
# 5. Panel d: correlation of predicted and observed index when, step by step, chromosomes are disjoint and genome size and chromosome number are removed; shuffled positions as a control.
# 6. Panels e and f: index from one half of the chromosomes against mean relative region length on the other half; lines are ordinary least squares, the tests in the text use the tree.
f.savefig(OUT + "figure_F_inherited_placement.png")
import builtins; chk = getattr(builtins, "CHECK", None)
if chk: chk(f, OUT + "figure_F_inherited_placement.png")
plt.close(f)
