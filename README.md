# PV-DCO stability and operating headroom

Public computational companion for **Stability-Decision Fidelity and Operating Headroom in Grid-Connected Photovoltaic Systems with DC Optimizers**. The manuscript baseline and the later mathematical extension are distinguished: R26 is the adopted manuscript; R55 is a conditional finite-horizon research result, not a newly adopted manuscript.

## Start here — HTML application (primary interface)

- **[Open the interactive HTML application](https://shaikhamalkawi-ux.github.io/pv-dco-stability-headroom/)** — primary public interface. No account, installation, Python, server or external API is needed. The repository’s [Pages build and deployment](https://github.com/shaikhamalkawi-ux/pv-dco-stability-headroom/actions/runs/47636156912) completed successfully on 6 December 2026.
- **[Download the standalone HTML application](https://github.com/shaikhamalkawi-ux/pv-dco-stability-headroom/raw/5562b50ac6176c21aa6fe8871432877d8aac155d/docs/index.html)** — immutable offline copy; save and open it in a modern browser. No network access is required after download. [View HTML source](https://github.com/shaikhamalkawi-ux/pv-dco-stability-headroom/blob/5562b50ac6176c21aa6fe8871432877d8aac155d/docs/index.html).
- Try the one-click **C011, 0.25 µs, 2 ms** example (covered by the stored prefix), then **C083, 0.25 µs, 2 ms** (HOLD). These are stored model-specific evidence decisions, not operating authorizations.
- [Frozen evidence summary](docs/evidence.json), [mathematical proof](proof/PROOF_R55.md), [scientific report](proof/REPORT_R55.md), [QA](qa/R55_FINAL_QA.json).

The static calculator evaluates the necessary source-side headroom ceiling from the manuscript; the finite-horizon tool checks whether a requested duration lies inside a stored accepted prefix. No browser full-order eigenvalue solver or arbitrary-plant certification is claimed. For a simple example, choose C011, both steps, and a required 2 ms. The result is HOLD; selecting the finer step alone changes the stored-evidence coverage decision, not the physical plant. The archived 360-condition roster ceiling is 3.140343%; its 5% target is excluded under the stated fixed-source assumptions.

## Run the original interval code (scientific reproduction only)

The HTML application is the primary interface. Python and the [optional reproduction notebook](notebooks/PV_DCO_Quick_Start.ipynb) are reserved for scientific reproduction. Python 3.10+ and NumPy, from repository root. Do not run Python with optimization (`-O`), which disables assertions. The original source was archived with Python 3.13.5 and NumPy 2.3.5; other versions are not exhaustively tested.

```sh
python -m pip install -r requirements.txt
sha256sum -c SHA256SUMS.txt
python code/quick_replay.py --case C011 --step-us 0.50 --horizon-us 10
python code/quick_replay.py --case C083 --step-us 0.50 --horizon-us 10
```

`code/quick_replay.py` is a new wrapper; original R55 computational modules are byte-preserved. `inputs/` provides the two original R35 modeled matrix files, the original numerical circuit source and the lossless `radii[:3]` subsets of both R38 input archives; see `inputs/PROVENANCE.json`. The original `source_data` uses only these radius slices. These are generated model inputs, not raw measured datasets. The portable short searches have been executed using the public subset.

For the four full R55 searches, create writable `results/` and `qa/` directories (already present) and run `python code/r55.py`. This produces the full certificate and compressed witness files, potentially requiring substantial computation. Then run `python code/verify_r55.py results/R55_WIT_*.json.gz` (shared arithmetic) and `python code/audit_stored_gates.py results/R55_CERT_*.json` (independent stored-gate consequences, not independent flow). `python code/audit_projection.py`, `python code/check_r55.py` and `python code/audit_cross_grams.py` reproduce finite algebra checks. The historical comparison/pilot/audit scripts that take canonical parent archives are retained as source but those archives are not included in this public snapshot. See `DATA_AND_SCOPE.md`.

## Interpretation

| Case | Step 0.50 µs | Step 0.25 µs | Both-step common prefix |
|---|---:|---:|---:|
| C011 | 1756 µs | 2259.75 µs | 1756 µs |
| C083 | 1554.5 µs | 1996.5 µs | 1554.5 µs |

R55 checks the exact projected 160-coordinate affine family of a three-group representative ideal switched plant. These are finite prefixes, not maximal safe times. A HOLD reflects an inconclusive outer enclosure; it does not establish an observed physical violation. No claim covers all 1971 full-reference states, the full 20 ms cycle, field data, or independent native MATLAB/Simscape validation. Verification is conditional on the model and proof arithmetic.

## Rights and manuscript status

The public repository intentionally excludes raw third-party datasets, original downloaded publications, private reviewer materials, private archive links, unpublished manuscript files and author communications. Public visibility alone does not grant an open-source license; explicit code/data licensing and coauthor approval remain to be confirmed. The historic public code snapshot [a49774a](https://github.com/shaikhamalkawi-ux/pv-weak-grid-false-stable-boundaries/tree/a49774ab3b8efc0b349260f119e698e66d91880f) is retained separately as earlier provenance. No submission or publication is claimed.
