# Adversarial review of "Genome size change is mostly shared by all chromosomes where genomes change most"

Written by the same system that did the work, so it is a self-assessment and not independent review.

**Recommendation: major revision.** The Lepidoptera result is strong. The eukaryote-wide claim is sound only in its restricted form, and the mechanism is open.

## Strongest objections

| Objection | What was done | Verdict |
|---|---|---|
| Proportional growth was already known (Li 2011, Wright 2024) | Credited; the new parts are the variance split, κ and the exponent | Partly valid. The proportionality result alone would be incremental |
| Assembly technology shifts whole genomes and fakes a shared signal | 816 same-species replicates; single-pipeline subset gives C = 0.67 | Answered for most groups. **Not answered for vertebrates** |
| Rank matching hides chromosome-specific change | Calibrated on known homology; conservative correction; gene-based homology in vertebrates | Largely answered. Corrected values are approximate |
| C is high whenever genomes differ in size, so it restates divergence | The exponent tests this: a fixed local share would give p = 2; p is about 0.7 | Answered, but C should never be quoted without the size of U |
| p < 2 could come from a noise floor | The model includes a floor; simulated p = 2 data return about 1.7 | Mostly answered. A more complex noise structure is possible |
| κ near 0 does not prove that copies scatter | Stated: κ = 0 also arises when λ = v/u | Valid. Needs insertion-age data |
| Selection on genome size could produce the same pattern | Not tested | **Valid and open** |
| Pairs are not phylogenetically independent | Species used once; genera resampled; Lepidoptera use a true tree | Partly valid for the global data |
| The plan was not registered externally | Hash and time recorded; the added hypothesis is labelled | Valid limitation |

## Scoreboard of written hypotheses

| | Prediction | Result |
|---|---|---|
| H1 | C > 0.5 and Ψ > 10 in every major group | **Failed** (vertebrates refuted; other insects Ψ = 8; fungi C = 0.43) |
| H2 | θ interval within ±0.5 in every group, excluding −1 | **Mixed**: pooled data pass; several groups do not |
| H3 | Vertebrates with true homology: C > 0.5, Ψ > 10 | **Inconclusive** for C (0.70, interval 0.46–0.82); passes for Ψ (42, 16–85) |
| H4 | Vertebrate local variance falls more slowly than −1, with a genome-wide excess | **Partly**: −0.75 at 2–16 Mb, not the planned range; no excess in the median pair |
| H5 | Sex chromosomes change more | **Failed** in vertebrates; held for the lepidopteran Z (exploratory) |
| H6 | p < 2 (upper limit < 1.6) | **Passed**: 0.69 (0.47–1.09) |
| H7 | Congeners differ more than replicates in each group | **Passed except vertebrates** (p = 0.10) |

## Experiments that would change the verdict

1. Estimate κ in a monocentric group with repeat annotation, such as grasses or beetles. A value near 1 would confine the mechanism to Lepidoptera.
2. Date insertions to separate λ from v/u.
3. Repeat the analysis with flow-cytometry genome sizes.
4. Use dense gene maps in vertebrates to test 0.2–2 Mb.

## Does it meet the brief?

It offers a quantified pattern, a simple law and one confirmed new prediction. It does **not** amount to a field-changing discovery on present evidence: the mechanism is untested outside Lepidoptera, and several predictions failed.
