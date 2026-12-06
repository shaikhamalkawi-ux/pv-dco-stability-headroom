# R55 — Exact-constraint projected basis and fresh certificates

**Research-only; R26 remains the adopted manuscript.** This is a source-scope correction, not a new solver mechanism or a duration improvement. Parent R53 and R54 archives matched their frozen SHA-256 values and all 107 manifest entries. All original NPZ inputs are retained without changes.

## Exact constraint admission

Apply the R54 weighted-total-preserving projection $A_*=PA$ directly to exact rational scaled rows. For both cases $HA_*=0$, rank $A_*=160$, and rank $[A,A_*]=162$. The original center is exactly constrained; original coordinate radii are preserved. The projected set is not a subset of the R53 offset-preserving family. The maximal capacitor-coordinate corrections are 1.4192310476341195e-17 V (C011) and 1.9789756097745643e-17 V (C083). All projected normalized row norms obey the inherited initial box guard. The correction is never rounded back to binary64. The original normalized coefficient representation remains the basis for the conditional proof. The representative three weighted strings of ten independent members each are not arbitrary perturbations of the full 1971-state reference. See PROOF_R55.

## Full fresh searches

| Case | Step (us) | R53 original-family prefix (us) | R55 projected-family prefix (us) | R55 max current upper (pu) | Next PV lower enclosure (V) |
|---|---:|---:|---:|---:|---:|
| C011 | 0.25 | 2259.75 | 2259.75 | 0.998530721 | -0.005138125 |
| C011 | 0.50 | 1756 | 1756 | 0.998609449 | -1.070038478 |
| C083 | 0.25 | 1996.5 | 1996.5 | 0.960413615 | -0.080187540 |
| C083 | 0.50 | 1554.5 | 1554.5 | 0.960394738 | -0.125028145 |

Same four prefixes as R53 on a mathematically distinct set; both-step common durations 1756 and 1554.5 us, respectively. Requested horizon 20 ms, not achieved. All four stops are PV-domain outer-enclosure HOLDs, not actual physical violations. All 23,646 matched records are distinct from the earlier witnesses at the dyadic level; no automatic certificate transfer. The R53 source correction was admitted before the four searches; a separate retrospective fixed-parent-tube pilot through 200 us at both steps recomputes projected endpoints rather than merely accepting old witnesses. It passed all four branches.

## Verification

| Test | Count |
|---|---:|
| fresh searches | 4 |
| replays | 4 |
| replay slabs | 23646 |
| replay checks | 1442406 |
| independent stored gate checks | 212980 |
| projection checks | 108162 |
| aggregate identity checks | 25130 |
| cross gram checks | 7440 |
| retrospective pilot slabs | 2400 |
| retrospective pilot checks | 144000 |
| exact parent manifest entries | 107 |
| exact inherited objects | 15 |
| intentionally changed core files | 2 |

Independent rational tests establish projection, row/Gram containment and finite integral identities. Shared-arithmetic replay establishes reproducibility of the new stored accepted witnesses, not an independent flow solver. The independent gate audit establishes consequences of stored enclosures, not containment or first-failure propagation. The two intentional inherited code changes and exact unchanged dependencies are recorded in R53_TO_R55.patch and qa/R55_SOURCE_PARITY.json. All other model and controller inputs are unchanged. R37 native return folder was checked; no new native run was present. No field validation or universal safety claim.

## Next decision

The exact projected-set source admission is closed for these frozen cases. R53/R54 remain protected. Before a journal-facing integrated manuscript, independently audit the inherited hybrid sample/guard implementation and continuous-tube induction, then consolidate only the strongest results with the corrected scope. The R47 finite simulation evidence retains its original scope; it is not reclassified as a projected-family simulation. No cosmetic extension. R26 remains unchanged.
