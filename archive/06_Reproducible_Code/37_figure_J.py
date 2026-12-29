"""37_figure_J.py -- figure J (final attacks): amount-preserving null per set (160), signal to noise per set (159), bird loss W2 against calibrated nulls (155, 153). Drawn only from tables/."""
import os, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = os.environ.get("BF", "/home/claude/Biology_Findings"); T = R + "/06_Reproducible_Code/tables/"; OUT = R + "/07_Figures_and_Visualizations/"; t = lambda n: pd.read_csv(T + n + ".csv")
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "axes.titlelocation": "left", "axes.titleweight": "normal", "savefig.dpi": 400, "savefig.bbox": "tight"})
B, O, K, G = "#0B6FA4", "#C8501E", "#6B6B6B", "#2E7D32"
nm = dict(lep="Butterflies, moths", fishes="Fishes", fishes_new="Fishes, set 2", birds="Birds", birds_new="Birds, set 2", mammals="Mammals", mammals_new="Mammals, set 2", squamates="Lizards, snakes", amphibians="Amphibians", plants="Land plants", insects="Other insects", sharks="Sharks, rays", reptiles3="Reptiles (new)", amphibians3="Amphibians, set 3", invertebrates="Other invertebrates", fungi="Fungi")
col = lambda g: O if g == "fungi" else (G if g == "plants" else B)
A = t("amount_null").set_index("set"); A = A.loc[[g for g in nm if g in A.index]].sort_values("observed")
f = plt.figure(figsize=(6.6, 7.4)); gs = f.add_gridspec(2, 2, wspace=1.05, hspace=.5, width_ratios=[1.05, 1], height_ratios=[1.9, 1]); ax = [f.add_subplot(gs[:, 0]), f.add_subplot(gs[0, 1]), f.add_subplot(gs[1, 1])]
for i, (g, r) in enumerate(A.iterrows()):
    ax[0].plot([r.null_mean, r.null_95], [i, i], color=K, lw=2.2, solid_capstyle="butt"); ax[0].plot(r.observed, i, "D" if g != "fungi" else "^", color=col(g), ms=4.5)
ax[0].plot([], [], "-", color=K, lw=2.2, label="Null mean to 95th pct"); ax[0].plot([], [], "D", color=B, ms=4.5, label="Observed")
ax[0].axvline(0, color=K, lw=.6, ls=":"); ax[0].set_yticks(range(len(A)), [nm[g] for g in A.index]); ax[0].set(xlabel="Agreement of placement shifts\nacross chromosomes", title="Amount-preserving null"); ax[0].legend(loc="upper center", bbox_to_anchor=(0.3, -0.09), ncol=2, fontsize=7.5)
E_ = t("fungal_exception"); S_ = E_[E_.test == "signal to noise"].set_index("set"); S_ = S_.loc[[g for g in nm if g in S_.index]].sort_values("share_abs_t_over_2")
ax[1].barh(range(len(S_)), S_.share_abs_t_over_2, color=[col(g) for g in S_.index], height=.7); ax[1].axvline(0.0455, color=K, lw=.8, ls="--"); ax[1].text(0.2, 0.5, "dashed line: noise alone", fontsize=7, color=K, va="center")
ax[1].set_yticks(range(len(S_)), [nm[g] for g in S_.index], fontsize=7); ax[1].set(xlabel="Chromosomes with |shift| > 2 SE", title="Signal above noise")
P = t("pseudocount_null"); V = t("third_audit_verification"); W = t("nets_test").set_index("test"); sd = W.loc["W2", "null_sd"]; b = V[V.what.str.startswith("conditional null")].iloc[0]
N = [("Sign flips (frozen)", 0.0, 1.645 * sd, 0.04934), ("Beta split", float(b.null_mean), float(b.null_95), 0.04934)]
for k in (3, 5, 10): r = P[(P.part == "pseudocount null") & (P.strata == k)].iloc[0]; N.append((f"Share permutation, {k} strata", r.null_mean, r.null_95, r.observed))
r = P[P.part.str.startswith("no pseudocount")].iloc[0]; N.append(("No pseudocount", r.null_mean, r.null_95, r.observed))
for i, (lab, mu, q95, obs) in enumerate(N): ax[2].plot([mu, q95], [i, i], color=K, lw=2.2, solid_capstyle="butt"); ax[2].plot(mu, i, "o", color=K, ms=3.5); ax[2].plot(obs, i, "D", color=B, ms=4.5)
ax[2].set_yticks(range(len(N)), [n[0] for n in N], fontsize=7); ax[2].set_ylim(len(N) - .5, -.5); ax[2].axvline(0, color=K, lw=.6, ls=":"); ax[2].set(xlabel="Agreement of loss shifts (birds)", title="Bird loss against calibrated nulls")
for q, l, dx in zip(ax, "abc", (-.62, -1.05, -1.05)): q.text(dx, 1.06, l, transform=q.transAxes, fontweight="bold", fontsize=11)
# Shows: Final attacks: observed placement agreement far above an amount-preserving null in every animal and plant set, fungi near it; fungi have the fewest chromosomes above noise; bird loss W2 near calibrated nulls' 95th percentiles.
# Methods:
# 1. Panel a: per set, the coordination of standardised placement shifts (85 slopes, 50_shift statistic) and its null when region-length ratios are permuted within each pair among regions of the same region-length quintile (100 permutations; 50 for Lepidoptera); bars run from the null mean to its 95th percentile.
# 2. Panel b: share of chromosomes whose position slope exceeds twice its standard error; the dashed line is the share expected from noise alone (4.55%).
# 3. Panel c: bird alignment loss statistic W2 against the frozen sign-flip null (normal approximation), a Beta split of window totals, share permutations within strata of local total, and the same without a pseudocount.
f.savefig(OUT + "figure_J_final_attacks.png")
import builtins; chk = getattr(builtins, "CHECK", None)
if chk: chk(f, OUT + "figure_J_final_attacks.png")
plt.close(f)
