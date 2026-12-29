# Frozen plan: chromosome ends in squamate reptiles
Written 20 December 2026, after the power check below and before the contrast was computed.
**Data:** 20 squamate species, 688 regions. Gene positions were downloaded for the first study, which compared whole chromosomes in close pairs. Region lengths have never been analysed.
**Prediction (R1):** regions in the outer 15% of chromosomes change relative size together on *different* chromosomes. End–end minus end–middle correlation has a 95% bootstrap interval above 0.
**Must also hold (R2)** after removing trends with region length and chromosome length.
**Secondary:** R3, neighbour correlation above 0. R4, variance-ratio interval not entirely below 1.
**Settings:** `16_ends.py` and `06_coherence.py` unchanged; at least 12 species per pair of regions, fixed now because only 20 species exist.
**Power** (`41_power_reptiles.py`, 40 simulations each on the real regions and gaps): no effect, 0% false positives; mammal-like effect, 60%; fish-like effect, 100%.
**Reading a failure:** rules out a fish-like effect; does not rule out a weak one.
