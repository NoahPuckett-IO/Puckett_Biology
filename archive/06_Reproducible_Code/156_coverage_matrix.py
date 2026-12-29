"""156_coverage_matrix.py -- the cross-lineage coverage matrix: one row per tested set, from tables already written by earlier scripts (no new data, no network).
Columns: what kind of evidence (gene placement on chromosomes, region lengths, or whole-genome alignment nets), pairs and species, mean chromosomes per pair, the frozen or primary coordination statistic with its sign-flip P, sign agreement, the share of regional variance that is shared across chromosomes, whether agreement survives dropping the outer 10% of each chromosome (gradient) or vanishes (terminal), and a power proxy: the smallest coordination detectable with 80% power at one-sided 5%, 2.49 x the sign-flip null SD (normal approximation; 1.645 + 0.842).
Writes tables/coverage_matrix.csv."""
import numpy as np, pandas as pd
T = lambda f: pd.read_csv(f"tables/{f}")
SA = T("sign_agreement.csv").set_index("group"); CO = T("components.csv").set_index("group"); TG = T("terminal_or_gradient.csv"); LT = T("lineages_test.csv").set_index("test"); PT = T("plants_test.csv").set_index("test"); FT = T("fungi_test.csv").set_index("test"); DT = T("dense_terminal.csv"); NT = T("nets_test.csv"); PN = T("pseudocount_null.csv")
TAXA = dict(lep="Lepidoptera (moths, butterflies)", fishes="ray-finned fishes, set 1", fishes_new="ray-finned fishes, set 2", birds="birds, set 1", birds_new="birds, set 2", mammals="mammals, set 1", mammals_new="mammals, set 2", squamates="lizards and snakes", amphibians="amphibians, set 1", plants="flowering plants", insects="other insects (flies, bees, wasps, ants, beetles)", sharks="sharks, rays, chimaeras", reptiles3="lizards, snakes, turtles, crocodiles (new)", amphibians3="amphibians, set 3 (new)", invertebrates="other invertebrates pooled (arachnids, crustaceans, molluscs, cnidarians, echinoderms, worms, sponges)")
rows = []
def tg(g):
    h = TG[TG.group == g].set_index("regions")
    if "all" not in h.index: return {}
    a, d = h.loc["all"], h.loc["drop outer 10%"] if "drop outer 10%" in h.index else None
    out = dict(coordination=a.coordination, p=a.p, null_sd=a.null_sd, mde80=2.49 * a.null_sd, chromosomes=a.chromosomes)
    if d is not None: out.update(coord_drop10=d.coordination, p_drop10=d.p, pattern="gradient" if d.p < .05 else "terminal or too sparse")
    return out
for g in SA.index:
    r = dict(set=g, taxa=TAXA.get(g, g), evidence="placement of genes and of the regions between them (genome annotations)", pairs=int(SA.loc[g, "pairs"]), species=2 * int(SA.loc[g, "pairs"]), sign_agreement=SA.loc[g, "agreement"], p_agreement=SA.loc[g, "p"])
    if g in CO.index: r.update(shared_share=CO.loc[g, "share"], shared_lo=CO.loc[g, "lo"], shared_hi=CO.loc[g, "hi"])
    r.update(tg(g))
    k = {"sharks": "L1-4 position, sharks", "reptiles3": "L1-4 position, reptiles3", "amphibians3": "L1-4 position, amphibians3", "invertebrates": "L1-4 position, invertebrates"}.get(g)
    if k: q = LT.loc[k]; r.update(coordination=q.coordination, p=q.p, null_sd=q.null_sd, mde80=2.49 * q.null_sd, chromosomes=q.chromosomes, frozen="FROZEN_PLAN_LINEAGES L1-L4 (Holm over four)")
    if g == "plants": q = PT.loc["P1 position"]; r.update(coordination=q.coordination, p=q.p, null_sd=q.null_sd, mde80=2.49 * q.null_sd, chromosomes=q.chromosomes, frozen="frozen plant plan P1")
    rows.append(r)
q = FT.loc["U1"]; rows.append(dict(set="fungi", taxa="fungi (ascomycetes, basidiomycetes)", evidence="placement of genes (genome annotations)", pairs=int(q.pairs), species=2 * int(q.pairs), coordination=q.coordination, p=q.p, null_sd=q.null_sd, mde80=2.49 * q.null_sd, chromosomes=q.chromosomes, frozen="frozen fungal plan U1: FAILED (opposite sign)"))
for kind, lab in (("between species", "dense mammal maps (Ensembl), between species"), ("same species", "dense mammal maps (Ensembl), same species: control")):
    h = DT[DT.kind == kind].set_index("regions"); a, d = h.loc["all"], h.loc["drop outer 10%"]
    rows.append(dict(set=lab, taxa="mammals", evidence="placement of genes, dense annotation", pairs=int(a.pairs), species=np.nan, coordination=a.coordination, p=a.p, null_sd=a.null_sd, mde80=2.49 * a.null_sd, chromosomes=a.chromosomes, coord_drop10=d.coordination, p_drop10=d.p, pattern="gradient" if d.p < .05 else "none"))
w = NT.set_index(NT.columns[0])
for lab in w.index:
    if str(lab) in ("W1", "W2", "W3", "control W1", "control W2"):
        x = w.loc[lab]; rows.append(dict(set="bird alignment nets: " + str(lab) + " (" + str(x.what) + ")", taxa="birds (on chicken)", evidence="whole-genome alignment nets: bases lost and gained per window (UCSC)", pairs=x.get("pairs", np.nan), coordination=x.get("coordination", np.nan), p=x.get("p", np.nan), null_sd=x.get("null_sd", np.nan), mde80=2.49 * x.get("null_sd", np.nan) if pd.notna(x.get("null_sd", np.nan)) else np.nan, frozen="FROZEN_PLAN_ALIGNMENTS"))
p5 = PN[(PN.part == "pseudocount null") & (PN.strata == 5)].iloc[0]
rows.append(dict(set="bird alignment nets: W2 against the calibrated pseudocount null (155)", taxa="birds (on chicken)", evidence="as above; null keeps each pair's totals and rate difference, permutes shares within pair and quintile of local total", coordination=p5.observed, p=p5.p, frozen="post hoc, after the third audit"))
rows.append(dict(set="mammal alignment nets (hg38)", taxa="mammals", evidence="whole-genome alignment nets (UCSC)", frozen="FROZEN_PLAN_MAMMAL_ALIGNMENTS + addendum: NOT YET RUN (UCSC allowance)"))
M = pd.DataFrame(rows); M.to_csv("tables/coverage_matrix.csv", index=False)
with pd.option_context("display.width", 250, "display.max_columns", 30): print(M[["set", "pairs", "coordination", "p", "mde80", "coord_drop10", "p_drop10", "pattern", "shared_share", "sign_agreement"]].round(4).to_string())
