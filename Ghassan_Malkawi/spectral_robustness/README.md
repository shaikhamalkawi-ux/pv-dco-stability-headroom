# Spectral Stability Decisions and Static Operating Headroom Optimization in Grid-Connected Photovoltaic Systems with Direct-Current Optimizers

## Selected reproducibility resources: sparse spectral search, task-aware routing and group-preserving tangent robustness

This release supplements the existing repository and browser application. The original research implementations are preserved byte-for-byte. It provides selected source code, protocols and aggregate computational outcomes for the R62–R64 studies (Supplementary Sections S17–S18), plus independent, synthetic verification examples. It does not redistribute the underlying third-party IV curves, environmental records, source-derived rosters, per-record fit parameters, complete matrix operands, candidate-vector arrays, unpublished manuscripts, or the complete reviewer archive. No new reuse or redistribution license is implied; original source/provider terms and applicable rights remain. The public code and aggregate summaries alone cannot replay the complete historical experiment.

- `r62/`: sparse generic LU and block-Schur shift-invert, numerical bracket checks and chart verification; aggregate original summary. Zero shift targets proximity to zero, not universally rightmost eigenvalues. The four-shift block implementation was slower than generic LU in the original comparison.
- `r63/`: count-guided staging, equal-output comparison, stored-route scorer, synthetic decision guards and aggregate route/replay summaries. Counts are floating-point checked, not validated interval certificates. 339 staged locator calls versus 984 fixed-four calls across 246 grouped model points; 246 brackets admitted. The full pass and timing panel are distinct, and timings are machine-specific.
- `r64/`: outward modal bounds, independently implemented exact-dyadic verifier, historical driver and parent builder, synthetic guard tests and a new synthetic fixture generator. The historical aggregate results cover a fixed-equilibrium, group-preserving diagonal-tangent family, not arbitrary symmetry-breaking or physical uncertainty. 14 of 17 points have positive verified count-preserving radii, 3 are HOLD. Exact verification of 182 inequalities and 10 witness budgets used controlled operands. The published summary is not a substitute for those operands. The synthetic demonstration exercises the verifier independently of any provider data and is not evidence of plant validation.

## Run public checks
Tested with Python 3.13-compatible NumPy/SciPy/pandas dependencies; use `python -m pip install -r requirements.txt`. Run from the directory containing this README:

```sh
sha256sum -c SHA256SUMS.txt
python r63/test_guards.py
python r64/guard_audit.py r64
python r64/synthetic_replay.py new_synthetic_results
```

The last command requires a new output directory. It generates two synthetic diagonal matrices and tests both the nominal/positive-radius conditions and a count-changing witness. The public guard/synthetic tests are not a rerun of the original environmental experiments.

## Historical replay (controlled inputs required)
Obtain authorized original inputs from the providers/project data-access route; verify the registered source-archive SHA-256 values against the project record. The R16 original evidence archive (SHA-256 `4d3ba60dbe0ab8b66e1a319720a452a8e8950fd357da59295faedfa8c7570ac1`) includes the roster builder, `climate_model.py`, `structured_count.py`, the original evaluator and source inputs; expand the embedded evaluator into `r16/app` and copy `r16/inputs/transient_gridframe.py` there. Rebuild the roster according to the original source protocol. The R13A reviewer evidence archive (SHA-256 `aea6ff41377d0e02faed43b9bb662bed864a2af968ad0bdb1ea5940cbea61c4a`) contains the IV-shape audit code and controlled records required by the R64 driver. The underlying datasets remain subject to their providers' conditions. See the manuscript and supplementary provenance for source citations and the controlled archive for exact input identities, full configuration and logs. For R64, place the authorized R63 archive under `WORK/parent`, R16 under `WORK/r16` and R13A under `WORK/a` retaining `PV32_R13A_IVShape_Audit` within the last directory. The original R63 parent is identified by SHA-256 `4beb0abc494694c5028c719eced273f9cd9ae8891e85c6646fb924a901381c01`. From this release directory:

```sh
python r62/benchmark.py WORK/r16 NEW_R62
python r62/verify_coordinate.py WORK/r16 NEW_R62
python r62/bracket.py WORK/r16 NEW_R62
python r62/verify_results.py NEW_R62
python r63/task_eval.py WORK/r16 NEW_R63
python r63/strong_control.py WORK/r16 NEW_R63
python r63/verify_executed.py WORK/r16 NEW_R63
python r64/run.py WORK NEW_R64
python r64/exact_verify.py NEW_R64
```

For controlled historical output already generated, `python r64/exact_verify.py CONTROLLED_RESULTS_COPY` verifies stored exact operands and witnesses without the historical model builder. The complete results, source-dependent figure-generation inputs and archived manifests are not included here. Use copies of existing records: the checker writes its output ledger in the supplied directory. Contact the corresponding author for the controlled evidence and permitted access; provision of third-party material depends on applicable rights. No new physical validation, general structured-radius optimality or universal algorithmic superiority is claimed.
