# R53 — joint signed DC-link enclosure (research-only)

## Scope and assumptions
The model, state manifold, original normalized 160-dimensional affine balls, weights, parameter interpretation, controller, current and electrical domain gates, 0.50/0.25 us slab steps and 20-ms *requested* horizon are inherited unchanged from R52. This is a refinement of the outer enclosure, not of the circuit or physical response. The parent proofs of outward arithmetic, continuous tube containment, local member-wise off-current models, and aggregate output-capacitor identity are required. All new arithmetic uses inherited outward 80-bit dyadic intervals, with input binary64 values interpreted as exact rationals. No floating-point gate decision is added.

## Exact three-state mean update
For each group g define b_g to be the exact slab mean of the ten members' off-current products q_gn i_gn, and define U = sum_g w_g mean_n(u_gn)/4. Write I for DC-line current, V for inverter-side DC voltage, C=4 C_out, L=2 L_line, R=2 R_line and C_d=C_dc. With J the inverter-side DC sink, the inherited physical ODE implies

    C U' = sum_g w_g b_g(t) - I,
    L I' = U - V - R I,
    C_d V' = I - J.

Here b_g(t) denotes the instantaneous mean, not its slab mean. Integration on a slab of length h gives the exact update

    U1 = U0 + h (sum_g w_g b_g - Ibar)/C,
    I1 = I0 + h (Ubar - Vbar - R Ibar)/L,
    V1 = V0 + h (Ibar - Jbar)/C_d.

For any absolutely continuous scalar x with derivative in D on the slab (including piecewise PWM switching),

    xbar - x0 = (1/h) integral_0^h (h-s) x'(s) ds in (h/2) D.

The identity follows by changing the order of integration; the kernel is nonnegative. Intersect with Y_x - X_x, where the raw continuous tube Y_x and starting interval X_x contain the actual path and start. For U the pointwise derivative comes from the weighted group off-current tube and line tube; for I,V use the original Plant.rhs. Jbar is bounded by the exact nonnegative gate-average intervals times the pointwise AC-current tube, with the unchanged Clarke coefficients and factor 3/2. This leaves the AC load as an interval residual, so the method is *not* a fully joint AC/DC affine representation.

## Shared perturbation and Gram support
Let R_g be the five scaled original basis rows averaged across the ten actual members of group g. R_line and R_dc are original rows 150 and 151. For the actual initial perturbation z with norm at most rho, form the fixed 17-row matrix M = stack(R_0,R_1,R_2,R_line,R_dc). Carry each aggregate state as x = a M z + e, where interval coefficients and additive residual contain the exact coefficients and residual. U0 has coefficient w_g/4 in capacitor row of each group, I0 and V0 select their original rows. Exact initial offsets come from the frozen initial array. The R52 group mean models have exactly the same original-coordinate dependence, so embed their 5-row coefficients into the 17-row representation. Each average state has the same leading coefficient and the residual augmented by the rigorously bounded mean displacement above. Apply the integrated three-state identity using signed affine addition/scaling. For any enclosed coefficient vector a, use the exact Gram G=M M^T and outward interval evaluation of a G a^T to bound the affine term by rho sqrt(upper). Intersect each result with the independent parent endpoint. Residual contraction e intersect (endpoint minus full affine support) is sound. Interval coefficients permit a set of possible coefficients; no cancellation of unknown residuals is assumed.

For member n of group m, the original other-member force is the signed combination of the other groups' means, nine other members' mean in m, and -Ibar/40. The latter has the joint 17-row representation. Append five exact rows for the leave-one-out mean to M (22 rows total); build a separate exact Gram for every actual excluded member, then use its entrywise hull across the ten members. The actual Gram lies in this hull (the hull itself need not be PSD). Evaluate the combined signed row once, adding all signed residuals. Intersect with the valid R52 independent force. This retains dependence of the line's *full-group* mean rows even when the local force uses a distinct leave-one-out mean; substituting leave-one-out rows for the line's full-group rows would not be justified. The tested code explicitly retains both. The new aggregate endpoint is also intersected with the inherited R52 aggregate U, and the parent valid within-group diameter/offset bound is applied to capacitor endpoints. Update all quantities before member transitions, then retain all old intersections. Induction follows from parent initial/tube containment and exact integral relations; a new intersection of two true outer bounds remains an outer bound. A failed gate is HOLD, not a physical violation.

## Fixed-tube pilot and finite checks
The 400-us, 0.50-us pilot reconstructs all original R52 local endpoints exactly and tests candidate aggregate, line-mean and force intersections on these fixed tubes. Candidate local forces are not fed into that pilot. Fresh searches use the new bounds in the actual recurrence; fixed witness replay shares the arithmetic implementation. Independent finite exact-rational tests exercise dense Gram entries, squared support, signed force identity, piecewise-linear mean displacement and integral balance. They are not a second independently implemented flow solver or native physical validation. No measured uncertainty distribution, physical safety, or 20-ms extrapolation is claimed.
