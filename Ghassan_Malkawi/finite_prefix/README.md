# Conditional finite-prefix audit: R56–R59

These folders contain byte-preserved selected original project-developed audit/capture source, proof notes and aggregate QA records, released as a code-only companion. They are separate from the original R55 public snapshot. No new search or horizon is reported. The original full canonical archives and operand captures are required for the full checks; the selected public R55 subset is not a substitute for those exact inputs. No private Drive URLs, raw third-party records or full witness arrays are distributed here. Do not disable assertions with `-O`. The original recorded environment was Python 3.13.5 and NumPy 2.3.5.

## Method lineage
- R56: independent 112-bit directed integer arithmetic for raw-flow inequalities and exact PWM pulse geometry, conditional on the stored start/command hypotheses.
- R57: independently implemented local affine-map and pilot aggregate checks; exact logged centers and operands are required.
- R58: full aggregate, carrier residual and C011 alternative fixed-witness checks.
- R59: signed PV, carrier endpoint and pair/DC map linkage, with the unchanged conditional fixed prefixes. The 23,646 accepted slabs are not 23,646 independent experiments.

For full replay, obtain the authorized original archives listed in `SOURCE_IDENTITIES.json`, verify SHA-256 and internal manifests, extract the original R55–R59 packages and separate operand archives in a fresh writable workspace. The public source tree is only a selected subset. Do not overwrite originals. Example commands (paths are illustrative):

```sh
python R56/code/independent_raw_audit.py p55 results
python R57/code/audit_affine_r57.py p55 p56 operands/full output/full --workers 4
python R58/code/audit_aggregate_r58.py p55 p56 operands/full operands/full_aggregate output/aggregate --workers 2
python R59/code/audit_signed_pv_r59.py p55 p56 output/full
python R59/code/audit_carrier_endpoint_r59.py p55 p56 operands/full_aggregate output/full --workers 2
python R59/code/audit_pair_dc_r59.py p55 operands/full_aggregate pair_operands/full output/full --workers 2
```

R56 additionally requires the exact captured records, R57 the local operand captures, R58 the full aggregate captures, R59 the pair/DC capture and inherited links. Consult the original authorized package instructions. The capture programs use shared parent arithmetic; they are not independent flow generation. The proof notes and historical QA JSONs record the original conditional check scope. No independent full-plant feedback validation, arbitrary full-state or whole-cycle certificate is asserted. This release is not a new manuscript or physical validation.
