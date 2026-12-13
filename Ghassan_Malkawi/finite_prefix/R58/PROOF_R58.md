# R58 proof and admission notes

## Aggregate maps
The R57 conditional mean-value and common-ball Gram proof is retained verbatim in `PROOF_R57_PARENT.md`. This release extends its independent verifier to all accepted slabs with the same input family and mathematical operations. Logger extraction is shared arithmetic and matches the original records; it is not independent flow generation. The independent checker imports no parent numerical module. It links each local snapshot and the actual force intersection to the full R57 local capture. `dc_finish` still takes the endpoint produced by upstream carrier, pair and aggregate diameter maps as a hypothesis.

## AC additive residuals
For each held-duty carrier beginning at t0, use the stored sample start (v0, i0, theta0) and admitted duty and frequency intervals. For a partial slab h, the displacements are bounded by (previous displacement + [0,h] times pointwise derivative) intersected with the raw tube minus the carrier start. The exact nonnegative pulse integral gives the average gate coefficients. If b is any bounded time-dependent factor, the integral of gate*b lies in total gate area times its interval: nonnegativity is essential. Accumulate independently:

* `ri = integral(sum gate_j c_j Delta_v - v_source - R_t i)` and `rac = integral(sum gate_j c_j Delta_v - v_source - R_t Delta_i)`;
* `rv = integral(I_line - (3/2) sum gate_j c_j dot Delta_i)`;
* `rpp = integral((1-lambda) rotated source + R_g' rotated current + sum gate_j lambda [rotated c_j at actual angle * Delta_v + rotation difference * v0])`.

The trigonometric difference is bounded in signed coordinates via cos(delta)-1 and sin(delta); rotation by the sample angle is factored outside. This is a direct identity, not a first-order truncation. For partial carriers, exact nested PWM area from 0 to tau provides the leading source term; intersect the cumulative derivative increment with `(area*v0+ri)/L_t` for current and `(rv-(3/2)i0 dot area)/C_d` for DC-link. Then intersect with the raw endpoint minus the carrier start. Use no later narrowed endpoint in this displacement recursion. At each actual complete carrier transition, the vector `(rv/C_d, 6 zeros, rac/L_t, rpp/T_A)` is an enclosure independently reconstructed in 112-bit directed arithmetic. Containment of this enclosure in the exact logged additive vector establishes the operand under the stated upstream assumptions. The stored vector itself is not a premise of the reconstruction. All 150 actual transitions pass. No endpoint or command-map proof beyond this operand claim is made here.

## C011 simplification
The exact stage activity ledger shows `inherited_endpoint == local_pre` on all C011 accepted slabs. The raw Cartesian norm bound passes the original rated-current gate on every such slab, including when the original directional bound was strictly smaller. A wrapper replaces only the directional layer by the raw gate and an identity endpoint. The shared fixed-witness replay independently from the prior stored result selection (but NOT independent numerical arithmetic) reproduces every other state/row/command field exactly at both resolutions. This permits a simpler C011 conditional certificate construction for the same fixed tubes and accepted horizons; it does not establish a new maximal horizon, remove other refinements, or justify changing any numerical result in R55. The corresponding extra stage is active in C083 and is not ablated there.

## Claim boundary
Full proof still depends on inherited effective non-affine endpoint/command refinements and the prior raw-tube induction. Fixed-record checks and conditional arithmetic do not establish field/native validation. All full-cycle and 1971-state claims remain HOLD. Preserve all source and witness lineage.
