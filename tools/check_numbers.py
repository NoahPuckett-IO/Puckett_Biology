"""Check the numbers quoted in README.md, findings/ and attempted/ against the stored tables, and check that every
frozen plan still has the hash it was given. Python 3 standard library only.

    python tools/check_numbers.py

This shows that the text matches the tables and that the plans are unchanged since they were hashed. It does not
rerun the analysis: archive/06_Reproducible_Code/run_all.sh does that.
"""
import csv, hashlib, pathlib, re, sys
ROOT = pathlib.Path(__file__).resolve().parent.parent
ARCHIVE = ROOT / "archive"
CODE, PLANS = ARCHIVE / "06_Reproducible_Code", ARCHIVE / "08_Independent_Validation"
bad = []


def table(name):
    with open(CODE / "tables" / f"{name}.csv", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def row(name, **where):
    r = [r for r in table(name) if all(r[k] == v for k, v in where.items())]
    assert len(r) == 1, (name, where, len(r))
    return r[0]


def check(what, found, quoted, digits):
    ok = round(float(found), digits) == quoted
    print(f"{'ok ' if ok else 'BAD'} {what}: table {float(found):.5g}, text {quoted}")
    if not ok:
        bad.append(what)


# Finding 1
sign = [r for r in table("coverage_matrix") if r["sign_agreement"] and not r["set"].startswith(("dense", "fungi"))]
check("1 data sets", len(sign), 15, 0)
# one plant pair is in the frozen agreement test (30 pairs) and not in the direction count (29)
check("1 species pairs", sum(float(r["pairs"]) for r in sign if r["set"] != "plants")
      + float(row("plants_test", test="P1 position")["pairs"]), 447, 0)
check("1 same direction, weighted by pairs",
      sum(float(r["sign_agreement"]) * float(r["pairs"]) for r in sign) / sum(float(r["pairs"]) for r in sign), 0.56, 2)
check("1 lowest set", min(float(r["sign_agreement"]) for r in sign), 0.519, 3)
check("1 highest set", max(float(r["sign_agreement"]) for r in sign), 0.631, 3)
check("1 smallest coordination", min(float(r["coordination"]) for r in sign), 0.016, 3)
check("1 largest coordination", max(float(r["coordination"]) for r in sign), 0.296, 3)
check("1 dense maps", row("sign_agreement_dense", kind="between species")["agreement"], 0.60, 2)
check("1 same species", row("sign_agreement_dense", kind="same species")["agreement"], 0.49, 2)
for s, v, p, d in (("sharks", .065, .0006, 4), ("reptiles3", .089, .0005, 4), ("amphibians3", .296, .0001, 4), ("invertebrates", .156, .008, 3)):
    r = row("lineages_test", test=f"L1-4 position, {s}")
    check(f"1 frozen, {s}", r["coordination"], v, 3)
    check(f"1 frozen, {s}, P", r["p"], p, d)
check("1 frozen, plants", row("plants_test", test="P1 position")["coordination"], .157, 3)
check("1 frozen, insects", row("coverage_matrix", set="insects")["coordination"], .083, 3)
check("1 shared part, low", row("noise_free_share_pooled", design="alternate")["share"], .34, 2)
check("1 shared part, high", row("noise_free_share_pooled", design="blocks5gap")["share"], .44, 2)
r = row("independent_js", group="pooled")
check("1 second program", r["same_sign"], .531, 3)
check("1 second program, pairs", r["pairs"], 180, 0)
r = row("mammal_test", test="M3 net")
check("1 net length without genes", r["coordination"], .217, 3)
check("1 net length without genes, P", r["p"], .0001, 4)
# Finding 2
for g, v, h in (("fishes", .74, .006), ("birds", .67, .007), ("mammals", .60, .006)):
    r = row("cross_set_strict", group=g)
    check(f"2 strict prediction, {g}", r["r"], v, 2)
    check(f"2 strict prediction, {g}, corrected P", r["holm"], h, 3)
half = {r["group"]: float(r["split_half_r"]) for r in table("trait_tests")}
check("2 half of a genome, moths", half.pop("lep"), .91, 2)
check("2 half of a genome, lowest vertebrate set", min(half.values()), .74, 2)
check("2 half of a genome, highest vertebrate set", max(half.values()), .90, 2)
aic = [float(r["AIC_WN"]) - float(r["AIC_BM"]) for r in table("trait_models")]
check("2 AIC gain, smallest", min(aic), 42, 0)
check("2 AIC gain, largest", max(aic), 186, 0)
check("2 second program, P", table("independent_js_inheritance_pooled")[0]["p"], .001, 3)
# Finding 3
for g, v in (("birds", .73), ("birds_new", .77)):
    r = row("placement_size_share", group=g, model="intercepts")
    check(f"3 slope, {g}", r["slope"], v, 2)
    check(f"3 growth at the ends, {g}", r["end_growth"], 1.4, 1)
    check(f"3 growth at the centres, {g}", r["centre_growth"], .6, 1)
# Finding 6
r = row("gc_test", test="G1 GC shifts coincide, between species")
check("6 GC between species", r["coordination"], .20, 2)
check("6 GC between species, pairs", r["pairs"], 40, 0)
check("6 GC within species", row("gc_test", test="G3 GC shifts, same species")["coordination"], .009, 3)
# Finding 7
check("7 comparisons won by the continuum", sum(float(r["continuum_over_classes"]) > 0 for r in table("class_or_continuum")), 4, 0)
# Failed tests
r = row("fungi_test", test="U1")
check("fungi", r["coordination"], -.078, 3)
check("fungi, P", r["p"], .97, 2)
r = row("mammal_test", test="M1 loss")
check("mammal loss", r["coordination"], .051, 3)
check("mammal loss, corrected P", 3 * float(r["p"]), .065, 3)
check("bird loss, P", row("nets_test", test="W2")["p"], .0057, 4)
check("repeats, first track", row("repeats_test", test="R1, R2 interspersed repeats")["p_one_sided"], .21, 2)
check("repeats, second track", row("repeats_modeler_test", test="R1, R2 interspersed repeats")["p_one_sided"], .67, 2)
check("two rates, D1", row("two_dials", test="D1")["p"], .15, 2)
check("fusions in fishes and birds, P", row("fused_vertebrates", group="pooled", position="cur")["p"], .27, 2)
check("both ends, Q", table("two_ends")[0]["Q"], .45, 2)

# Frozen plans
n = 0
for sums in sorted(PLANS.glob("*.sha256")):
    for line in sums.read_text(encoding="utf-8").splitlines():
        m = re.match(r"([0-9a-f]{64})\s+\*?(\S+)", line)
        if not m:
            continue
        name = pathlib.PurePosixPath(m[2])
        file = next((f for f in ((PLANS / name).resolve(), CODE / name.name) if f.is_file()), None)
        n += 1
        if file is None or hashlib.sha256(file.read_bytes()).hexdigest() != m[1]:
            bad.append(f"{sums.name}: {name}")
            print("BAD hash", sums.name, name)
print(f"{n} hashes of frozen plans and their scripts checked")
print("All good." if not bad else f"{len(bad)} problem(s): {bad}")
sys.exit(bool(bad))
