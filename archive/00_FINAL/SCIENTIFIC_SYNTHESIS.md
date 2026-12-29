# Scientific synthesis

## The strongest defensible conclusion

> In animals and land plants, when related species differ in how DNA is distributed between chromosome ends and interiors, the chromosomes of a genome tend to differ in the same direction. A third to a half of each chromosome's shift is shared by the genome. This genome-level placement behaves as a heritable trait that can be predicted from relatives. In most groups it is not reducible to genome size. It has not been detected in fungi, and its cause is unknown.

It rests on:
- 15 data sets, six of them tested under frozen plans in new lineages;
- negative same-species assembly controls;
- agreement between two annotation sources;
- a second program;
- an amount-preserving null.

Net length in mammal alignments, which uses no genes, also agrees (0.217; supporting evidence). The conclusion does **not** rest on DNA loss, which failed its frozen test in mammals. Every check was made by AI systems; there is no human replication yet.

## 1. Observed phenomena (data, with effect sizes)

| Phenomenon | Effect size | Confidence |
|---|---|---|
| Placement shifts agree across chromosomes of a species pair | 56% same direction (51.9–63% by set; 60% in dense maps); coordination 0.016–0.30 | High within our pipeline; replicated in new lineages under frozen plans |
| Same-species assemblies do not agree | 49%; −0.010 | High |
| Shared part of a chromosome's shift | 34–52% (definition-dependent) | Moderate |
| Shift is a gradient along chromosomes where resolution allows | Dense maps without outer 10%: 0.110 | Moderate |
| Genome-wide placement index is predictable from relatives | Frozen cross-set r = 0.60–0.74; half-genome r = 0.74–0.91 | High within our pipeline |
| Index partly tracks region length (birds) | About 1/3 of index evolution | Moderate |
| No detectable agreement in fungi | −0.078 (P = 0.97 one-sided); shifts near noise | Moderate (low power) |
| Net length agrees across chromosomes in mammal alignments (no genes) | 0.217; 61% same direction | Moderate (no pass rule in the plan) |
| Loss placement agrees across chromosomes | Birds 0.049, one end only; mammals 0.051, one pair | **Not supported** (birds marginal; mammals failed) |
| Introns and gaps shift together; GC shifts in step | ρ = 0.46; 0.20 | Moderate |
| Size change is mostly local | Neighbour correlation 0.20–0.51, about 1% of the genome | Moderate |

## 2. Proposed mechanisms (none established)

| Mechanism | Prediction | Status |
|---|---|---|
| Lineage-specific landscapes of DNA loss | Loss placement agrees across chromosomes; long-read assemblies keep it | Not supported: marginal in birds, failed in mammals |
| Movement of recombination toward or away from ends | Loss and GC follow recombination; stronger on long chromosomes | GC and length do not co-vary as required (G2 failed); length prediction not seen |
| Repeats with positional preference | The end that grew holds more young repeats | Frozen R1–R3 failed (power 36–74%) |
| Two global rates on one shared landscape | Rates at centres predict shifts | Frozen D1–D3 failed |
| Genome-size growth on a fixed landscape | Shifts follow total growth | Rejected in 10 of 11 groups; partly true in birds |
| Centromere drive or centromere-proximal change | Shift concentrated at centromeric end | Plants: gene-poor end carries more (exploratory); vertebrates undecided |
| Selection varying with population size | Larger species lose more at gene-dense ends | Opposite sign |

## 3. Mathematical results

These come from manuscript B and `04_Mathematical_Theory`:
- **Range of curves.** A constant ratio between the change of a part and that of the whole can produce any conditional-variance curve a + c|U|^p with 0 ≤ p ≤ 2, and none above. That is the exact exponent range for normal scale mixtures.
- **The ratio is hidden.** The curve does not reveal the ratio.
- **A test.** A ratio–total test for proportional change in comparative data.
- **One-factor model.** The 52% direction agreement in birds is what a weak shared factor predicts. Under it, unanimity of all 16 chromosomes has probability 0.0004, and none occurred.
- **Pseudocount bias.** A rate difference passed through log((pT + c)/((1 − p)T + c)) creates position dependence whenever totals vary with position. This is why loss tests need calibrated nulls.

Status: the computations have been checked; the proofs await a probabilist. Monotonicity is established in the literature (Cambanis et al. 2000).

## 4. Unresolved questions

1. **Mechanism.** What process moves DNA toward or away from ends in the same direction on all chromosomes?
2. **Loss.** Is DNA loss the component that moves? The mammal test failed, with low power. More pairs and long-read assemblies would be needed.
3. **Fungi.** Is the trait absent, too small to see, or obscured by rearrangement? Is the weak negative tendency real?
4. **Effect size.** Why does it vary tenfold, from birds to amphibians?
5. **Ends.** Do both ends take part, or only one (centromere positions needed)?
6. **Replication.** Is it robust to independent pipelines and to telomere-to-telomere assemblies made by different groups?
7. **Other eukaryotes.** Most lineages, including protists and algae, remain untested.
