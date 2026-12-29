# Reproduction check, 20 December 2026 (second round)
The archive was copied to an empty folder. Generated files were deleted, third-party inputs were fetched again, and every step of `run_all.sh` was run.

- **All 74 result tables were reproduced**, every number to within 0.1%. All four figures were redrawn.
- The steps were run in parallel groups to save time, not as one unbroken call.
- **The rebuild found one fault.** The plant test looked for raw download files that the archive stores only in merged form. `run_all.sh` now unpacks the merged file first. The test script itself was not changed, so its frozen hash still verifies.
- `62_compensation_bound.py` takes about half of the total time.

**External parts.** Not in the archive, and fetched by `05_Data_and_Provenance/fetch_external.sh`: four trees and tables from GitHub. One file, the Lepidoptera BUSCO table of Wright et al. 2024, must be downloaded by hand; the script says where. In this rebuild that one file was copied from our earlier download. If any of these sources disappears, the parts that use them cannot be rebuilt.

This shows that the code gives the reported numbers. It does not show that the analysis is right.

# Third round, 20 December 2026: the new analyses

The archive was copied to an empty folder. The result tables made in this round were deleted, the Ensembl tables were unpacked from the slim copy, and the new scripts were run again.

- **All 63 new tables that this covers were reproduced**, every number to within 0.1%. Figure E was redrawn. The two repeat tests run in seconds from the stored window table and are in `run_all.sh`.
- **It found two faults, now fixed.** Script 83 needs the output of 92, so it had to run later. Its stored result had still used the starling–squirrel mix-up. The corrected version removes the error estimate for birds, and the text was changed to say so.
- The older steps were not run again in this round. None of their scripts was changed.
- Three things are not rebuilt from scratch: the downloads (scripts 86, 93, 104, 106), the plant recombination maps (fetch by hand), and the Lepidoptera table named above.

# Fourth round, 20 December 2026: placement as a trait

The archive was copied to an empty folder, the Ensembl tables were unpacked from the slim copy, the new result tables were deleted, and scripts 85, 88, 110–114, 116–124, both clean-room programs and figures E and F were run again in the order of `run_all.sh`.

- **All 30 tables compared were reproduced**, every number to within 0.1%.
- The fungal tests (`115`, `125`) and the sequencing-centre test (`126`) were then rebuilt from the stored gene positions: identical. The fungal power simulation was not run a second time.
- Not run again: the older steps, whose scripts were not changed, and the downloads.

# Fifth round, 20 December 2026: the response to the audit

The archive was copied to an empty folder, the 17 tables made in this round were deleted, and scripts 130, 133, 134, 135, 136, 138 and 139 were run again.

- **All 15 tables compared agree with the delivered ones**, every number to within 0.1% (`cross_set_strict_splits.csv.gz` included).
- The alignment summaries need the raw nets, which are not redistributed; `132 open`, `137 open`, `140` and `141` run in seconds from the stored window tables.
- The external audit's `audit.py` was rerun on the delivered archive: identical output apart from the twelfth digit onward.

# Sixth round, 20 December 2026: attacks, mechanisms, terminal zones
The archive was copied to an empty folder, the 12 tables made in this round were deleted, and scripts 140–143, 145–148 and 152 were run again. **All 12 tables agree with the delivered ones to within 0.1%.** Power simulations (149) were not rerun; they take several minutes and depend on their seed. The frozen mammal scripts (150, 151) have not been run on mammal data.

# Ninth round, 21 December 2026: third audit, calibrated nulls, coverage
The archive was copied to an empty folder and the 6 tables made in this round were deleted, along with figure I. Then `153`, `155`, `157`, `158`, `156`, `36_figure_I.py` and `154 selftest` were run again.
- **All 6 tables are identical to the delivered ones** (every number, at relative tolerance 1e-9).
- Figure I was rebuilt.
- The self-test passed.

The third audit's own scripts (`bird_check.py`, `power_sensitivity.py`, `mammal_checks.py selftest`) were also rerun isolated on a scratch copy. Their outputs match the audit's files apart from Windows line endings.
