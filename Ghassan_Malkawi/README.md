# Ghassan_Malkawi — PV-DCO computational research companion

Research attribution: Ghassan Malkawi and the PV-DCO project collaborators. This is a project directory in the existing repository, not a different GitHub account or a change of paper authorship.

## Start here
- [Public English V4 practitioner application](https://shaikhamalkawi-ux.github.io/pv-dco-stability-headroom/Ghassan_Malkawi/) — standalone HTML, example/blank Excel and local batch audit. [Archived V2](https://shaikhamalkawi-ux.github.io/pv-dco-stability-headroom/v2/)
- [Original R55 public scientific source](https://github.com/shaikhamalkawi-ux/pv-dco-stability-headroom/tree/7759bb68e3460ace236cfbd1059e190a60476825)
- [Earlier false-stable-boundary companion](https://github.com/shaikhamalkawi-ux/pv-weak-grid-false-stable-boundaries/tree/a49774ab3b8efc0b349260f119e698e66d91880f)
- [Core reference, static headroom and transition code](core_reference/README.md): R12 numerical structured counting and exact-group reference source, R23 PCC-reference feasibility, R24 headroom, and R26 transitions.
- [Mathematical checks](mathematics/README.md): exact grouped-spectrum and common-voltage pole-count algebra, static current-cap identities, projection and isolated-network scope.
- [Finite-prefix audit R56–R59](finite_prefix/README.md): original conditional map checkers, proof notes and aggregate historical QA.
- [Excel source component](applications/excel_source/README.md), [ContinuousWind code-only preview](applications/continuous_wind/README.md), [INFINITY source-only audit](applications/infinity_source/README.md): separate optional utilities, not new validated plant results.

## Interpretation and release boundary
The core benchmark uses 40 parallel strings of ten optimizers, with 1,971 constrained tangent coordinates. Exact grouping retains the transverse modes; the scalar determinant identity retains local pole orders. Numerical classifications are not interval-verified root counts. The recorded four R55 finite prefixes are 1.756 and 2.25975 ms for C011, 1.5545 and 1.9965 ms for C083 (two step ceilings); they do not establish 20-ms full-family coverage. R56–R59 supply independent checks of specified map families on inherited operands, not an independent flow search. The isolated-network symbolic result has its own symmetric floating-neutral assumptions. Static operating headroom is distinct from dynamic or trajectory acceptance.

The public source-only extension is curated for research inspection and synthetic checks. It does not include unpublished manuscript PDFs/TeX, editorial correspondence, private reviewer archives, raw source measurements, third-party publications, proprietary native binaries, source credentials, or private acquisition links. Exact large operand archives remain controlled inputs. The public V4 application uses synthetic teaching inputs, archived evidence and explicitly bounded calculations; all historical scientific files remain unchanged. No new simulations, no new scientific baseline adoption, and no journal submission or acceptance are claimed. Publication of selected code does not grant an open-source license or imply institutional/coauthor approval of a new license. See [original rights and scope](../DATA_AND_SCOPE.md). Preserve negative results and unresolved states.

`PROVENANCE.json` records the source origin and exact-byte status of each selected file, including the core reference companion. `SHA256SUMS.txt` verifies this complete directory (excluding itself); the core reference companion also has its own manifest. The repository root checksum manifest includes the V4 application files; this named source directory retains its separate integrity manifest.
