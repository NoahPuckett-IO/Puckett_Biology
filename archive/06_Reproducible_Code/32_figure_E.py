"""32_figure_E.py -- figure E (a shared shift that comes in episodes), drawn only from tables/."""
import os, numpy as np, pandas as pd, scipy.stats as st, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = os.environ.get("BF", "/home/claude/Biology_Findings"); T = R + "/06_Reproducible_Code/tables/"; OUT = R + "/07_Figures_and_Visualizations/"
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "axes.titlelocation": "left", "savefig.dpi": 400, "savefig.bbox": "tight"})
B, O, K = "#0B6FA4", "#C8501E", "#6B6B6B"; f, ax = plt.subplots(3, 2, figsize=(7.2, 10.8), gridspec_kw=dict(hspace=.42, wspace=.5, height_ratios=[1.6, 1, 1])); ax = ax.ravel()
nm = dict(lep="Butterflies, moths", fishes="Fishes", fishes_new="Fishes, set 2", birds="Birds", birds_new="Birds, set 2", mammals="Mammals", mammals_new="Mammals, set 2", squamates="Lizards, snakes", amphibians="Amphibians", plants="Land plants", insects="Other insects"); p = pd.read_csv(T + "precision.csv").set_index("group"); rows = [(nm[g], p.line[g], p.line_lo[g], p.line_hi[g], 0) for g in nm]
L = pd.read_csv(T + "lineages_test.csv").set_index("test"); rows += [(n, *L.loc["L1-4 position, " + g, ["coordination", "lo", "hi"]], 1) for g, n in (("sharks", "Sharks, rays (new)"), ("reptiles3", "Reptiles (new)"), ("amphibians3", "Amphibians (new)"), ("invertebrates", "Invertebrates (new)")) if "L1-4 position, " + g in L.index]
for i, (n, m, lo, hi, z) in enumerate(rows): c = O if z else B; ax[0].plot([lo, hi], [i, i], color=c, lw=1.6); ax[0].plot(m, i, "D" if z else "o", color=c, ms=4.5)
ax[0].axvline(0, color=K, lw=.9); ax[0].set_yticks(range(len(rows)), [r[0] for r in rows]); ax[0].set_ylim(len(rows) - .4, -.6); ax[0].set(xlabel="Correlation between chromosomes", title="Shifts coincide across chromosomes")
s = pd.read_csv(T + "spatial_scale.csv"); s = s[s.k < 100]
for kind, c, m, ls in (("between species", B, "o", "-"), ("same species", O, "s", "--")): h = s[s.kind == kind]; ax[1].errorbar(h.kb, h.coordination, [h.coordination - h.lo, h.hi - h.coordination], color=c, marker=m, ls=ls, ms=4.5, lw=1.5, label=("Different species (32 pairs)" if kind[0] == "b" else "Same species, two\nassemblies (12 pairs)"))
ax[1].set_xscale("log"); ax[1].set_xticks([50, 150, 500, 1500], ["50", "150", "500", "1.5k"]); ax[1].minorticks_off(); ax[1].set_ylim(-.06, .38); ax[1].axhline(0, color=K, lw=.8); ax[1].set(xlabel="Median region length (kb)", ylabel="Correlation between chromosomes", title="Absent between assemblies"); ax[1].legend(loc="upper right")
P = pd.read_csv(T + "figE_profiles.csv"); lab = {"clumpus": "Lumpfish, stickleback", "csemilaevis": "Tongue sole, turbot", "gmorhua": "Cod, soldierfish", "nnaja": "Cobra, wall lizard", "btaurus": "Two cattle assemblies"}; sty = {"clumpus": (B, "o", "-"), "csemilaevis": ("#1B7F5C", "s", "--"), "gmorhua": ("#8A5A00", "^", "-."), "nnaja": (O, "D", ":"), "btaurus": ("black", "", "-")}
for a, (c, m, ls) in sty.items(): h = P[P.a == a]; ax[2].errorbar(h.pos, h["mean"], h.se, color=c, marker=m or None, ls=ls, ms=4, lw=1.5, label=lab[a])
ax[2].set_ylim(-.5, 1.15); ax[2].set_xlim(0, .5); ax[2].set(xlabel="Position (0 = end, 0.5 = centre)", ylabel="Relative change in log length", title="Large shifts, smooth gradients"); ax[2].legend(loc="upper right", labelspacing=.25)
D = pd.read_csv(T + "episodic_pairs.csv"); k = pd.read_csv(T + "episodic.csv").k_steady[0]; z = np.sort(np.abs(D.m) / np.sqrt(D.V + k * D.s2)); q = st.halfnorm.ppf((np.arange(len(z)) + .5) / len(z)); ax[3].plot(q, z, "o", color=B, ms=3.5, mec="none"); ax[3].plot([0, 3.2], [0, 3.2], color=K, lw=1); ax[3].text(2.0, 1.15, "steady\nfraction", color=K, fontsize=8); ax[3].set(xlabel="Expected if the share were steady", ylabel="Observed size of shared shift", title="Too many small and too many large"); ax[3].margins(.04)
g = pd.read_csv(T + "figE_genes_gaps.csv"); ax[4].plot(g.gene, g.gap, "o", color=B, ms=3.5, mec="none", alpha=.6); ax[4].axhline(0, color=K, lw=.8); ax[4].axvline(0, color=K, lw=.8); ax[4].set(xlabel="Shift in gene length (pair mean)", ylabel="Shift in gaps between genes", title="Genes and gaps shift together")
c = pd.read_csv(T + "gc_pairs.csv"); ax[5].plot(c.gc, c["size"], "o", color=B, ms=4, mec="none", alpha=.7); ax[5].axhline(0, color=K, lw=.8); ax[5].axvline(0, color=K, lw=.8); ax[5].set(xlabel="Shift in base composition (pair mean)", ylabel="Shift in region length", title="Not linked to base composition")
for a, l, y in zip(ax, "abcdef", (1.04, 1.04, 1.07, 1.07, 1.07, 1.07)): a.text(-.24, y, l, transform=a.transAxes, fontweight="bold", fontsize=11)
# Shows: A shift shared by the chromosomes of a species pair: six panels. Correlation between chromosomes by group and by region length; length change along chromosomes in four pairs with large shifts; shift sizes against a steady share; links to gene length and base composition.
# Changed: the word episode was removed; the data are the same.
# Methods:
# 1. For disjoint species pairs, the log ratio of region lengths was regressed, inside each chromosome, on region length and closeness to the end; the closeness slope is the shift, weighted by its precision.
# 2. Panel a: correlation of shifts between different chromosomes with 95% bootstrap intervals over species pairs; diamonds are tests planned in advance in lineages never used before.
# 3. Panel b: the same from full Ensembl gene maps thinned to longer regions, for different species and for two assemblies of one species.
# 4. Panel c: mean change in log region length by position, relative to the chromosome mean and adjusted for region length; bars are standard errors over chromosomes.
# 5. Panel d: size of each pair's mean shift divided by its spread under a steady shared fraction, against half-normal quantiles.
# 6. Panels e and f: pair means over chromosomes, for gene lengths against gaps in vertebrates, and for gene base composition against region length.
f.savefig(OUT + "figure_E_shared_shift.png")
import builtins; chk = getattr(builtins, "CHECK", None)
if chk: chk(f, OUT + "figure_E_shared_shift.png")
plt.close(f)
