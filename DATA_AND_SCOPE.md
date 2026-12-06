# Public data and scope register

Source research archive: PV32_R55_Exact_Projected_Basis_RESEARCH_ONLY.zip, SHA-256 `6d90e6b0c539663b51db1a75badab47af3434592d2ecc517e977ece98125b6a2`. Full archive retained by the authors; public companion is a selected snapshot, not that original archive. R26 title: Stability-Decision Fidelity and Operating Headroom in Grid-Connected Photovoltaic Systems with DC Optimizers.

| Public material | Origin and limit |
|---|---|
| `code/` | Original Python interval/model modules from R55, byte-exact except new `quick_replay.py`. Archived audit scripts requiring parents are not standalone here. |
| `inputs/*matrix.npz`, `inputs/*.cpp` | Original modeled inputs/circuit code, byte-exact, no raw measured datasets. |
| `inputs/*window.npz` | Lossless `radii[:3]` only; source and derived digests and shape in PROVENANCE.json; full windows excluded. |
| `docs/evidence.json` | Summary fields and 50-microsecond block extrema of the four stored R55 certificate ledgers; records source SHA-256. Not a substitute for the full exact witnesses. |
| `qa/` | Selected archived audit outcomes plus new short public-snapshot smoke results. |
| `proof/` | Mathematical proof and report selected from research archive, without private acquisition links. |
| `docs/`, `notebooks/` | New explanatory and computational application; not an independent validation. |

Reproducibility: exact binary inputs and lossless radius slices permit fresh generation of the four R55 searches; full historical witnesses and ancestor archives remain in the authors' controlled evidence collection. No third-party raw files or redistribution of published papers. Derived summaries do not confer rights over their upstream inputs. See README for commands. License scope pending author/coauthor confirmation; citation and rights still apply. No whole-cycle certificate or operational approval.
