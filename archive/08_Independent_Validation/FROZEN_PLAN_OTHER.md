# Frozen plan: coordination in amphibians, beetles, flies, and bees and wasps

Written 20 December 2026, before this statistic was computed in any of these groups. Only counts were printed (`56_design_other.py`).

**How blind is it?** Amphibian and beetle region lengths have never been analysed here. Fly and bee/wasp regions were once tried with the older, normalised statistic. It gave no usable answer (6 and 18 end regions), but the attempt was seen.

**Method.** `57_other_groups.py`: the same code as the plant plan, 10,000 sign flips.

**Sample.** Amphibians: 7 usable pairs, 90 chromosome units. Insects pooled: 37 usable pairs, 324 units (beetles 45, flies 83, bees and wasps 196).

| | Prediction | Passes if |
|---|---|---|
| O1 | Insects pooled: position slopes coincide across chromosomes | one-sided p < 0.025 |
| O2 | Amphibians: the same | one-sided p < 0.025 |
| O3 | Length slopes coincide in both | one-sided p < 0.05 each, secondary |

**Power, from the spread of the null.** Standard error about 0.03 for insects and 0.04 for amphibians. A fish-like effect (0.10) would be found in most cases, a bird-like one (0.03) usually not. A failure is therefore no proof of absence, and the upper 95% limit will be reported. Single orders are descriptive only.
