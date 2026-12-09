# Solidification with First-Order Kinetics and Latent-Heat Feedback: Numerical Study of ∂T/∂t = T_xx + λ φ_t for λ ∈ [0, 20]

## Problem Description

The system describes one-dimensional cooling of an initially undercooled-neutral medium (T = 0, φ = 0) by a wall held at T = −1. A solid fraction φ ∈ [0,1) grows locally according to first-order (Avrami/Johnson–Mehl-type) kinetics, ∂φ/∂t = (1−φ)·max(−T, 0). Solidification releases latent heat, which enters the heat equation as the source λ ∂φ/∂t. The model is nondimensional, with diffusivity, cooling scale and kinetic rate constant all set to one. The only free parameter is the dimensionless latent heat λ ≥ 0, a Stefan-number-like quantity (the Stefan number is 1/λ).

It helps to use θ = −T ≥ 0 and ψ = 1−φ. Then θ_t = θ_xx − λψθ and ψ_t = −ψθ. This is diffusion of undercooling with a self-depleting sink. The sink is strongest where the medium is still liquid (ψ ≈ 1) and undercooled.

Several exact properties are used throughout:
- The enthalpy e = T − λφ obeys e_t = T_xx, so d/dt ∫e dx = −T_x(0,t) + T_x(L,t).
- φ = 1 − exp(∫T dt) wherever T < 0.
- The comparison principle gives T ≤ 0 for all time. The T ≥ 0 branch of the kinetics is therefore active only at t = 0.
- At the wall, φ(0,t) = 1 − e^{−t} exactly.

The limiting regimes are as follows.
- **λ = 0.** The problem decouples. On a semi-infinite domain T = −erfc(x/2√t), and φ = 1 − exp[−4t·i²erfc(x/2√t)]. The wall flux is 1/√(πt).
- **Large λ.** The sink confines the undercooling ahead of the solidifying region to a precursor, θ ~ e^{−√λ x}, of width λ^{−1/2}. For t ≫ 1 the front is sharp relative to its distance from the wall. The problem should then approach the one-phase Stefan problem with melting temperature 0 and Stefan number 1/λ. The Neumann solution gives s(t) = 2β√t with β√π e^{β²} erf β = 1/λ, so s ≈ √(2t/λ) for large λ. The formulation's alternative ln t/√λ law is not supported by the quasi-steady argument, and the results below test this directly.
- **Long time.** T → −1 and φ → 1 everywhere.

The main idealizations are:
- The kinetic rate is fixed at one, so there is no similarity structure for λ > 0.
- The corner T(0,0) = 0 versus T(0,t>0) = −1 is resolved by imposing −1 for t > 0, which produces an erfc-type singularity.
- The right boundary is insulated. The domain is extended well beyond L = 1 so that the semi-infinite behaviour can be examined for as long as possible.

## Numerical Method

**Space.** I use a cell-centred finite-volume discretisation with second-order central fluxes.
- The Dirichlet value at x = 0 enters as a half-cell flux, 2(T₁+1)/h₁.
- The Neumann condition at x = L is a zero face flux.
- The mesh is geometrically graded: h₁ = 10⁻⁵, growth ratio 1.05, capped at h_max = 0.005, then uniform.

Grading is needed because the erfc layer has thickness 2√t. At t ~ 10⁻⁶ it is far thinner than any uniform mesh could resolve cheaply. It is the only feature that requires clustering. The precursor width λ^{−1/2} ≥ 0.22 is covered by dozens of cells at h_max = 0.005. Extending the domain (L = 13 for the λ-sweep, L = 6 for the λ = 10 scaling run) costs only uniform cells.

**Time.** I use a conservative ϑ-scheme written in enthalpy form. The unknown is T^{n+1}, and the φ increment is the exact integral of ψ_t = −ψθ with θ frozen at its ϑ-weighted average:

φ^{n+1} − φ^n = ψ^n (1 − exp(Δt T̄)), with T̄ clipped to ≤ 0.

The same increment is inserted into the heat equation as λ(φ^{n+1} − φ^n). This is the central design choice, for three reasons:
- Discrete enthalpy conservation then holds to Newton tolerance, rather than only to O(Δt) as with a source λψ^{n+1}θ^{n+1}.
- 0 ≤ φ < 1 and monotonicity of φ hold for any Δt.
- Eliminating φ leaves one nonlinear tridiagonal system per step. Its Newton Jacobian has an extra positive diagonal term, so it is an M-matrix. It is solved by the Thomas algorithm in 2–4 iterations to a tolerance of 10⁻¹² on the update.

Time stepping starts at Δt = 10⁻⁶ and grows by 5% per step up to Δt_max. The first four steps are backward Euler, then Crank–Nicolson (CN). The BE start-up is Rannacher-style damping. CN is A-stable but not L-stable, so the discontinuous initial data would otherwise leave undamped oscillations in the 10⁻⁵-wide wall cell, where Δt/h₁² ~ 10⁷.

Explicit schemes are excluded. The diffusion limit Δt ≲ h²/2 ~ 10⁻⁵ would make the long runs (t ≈ 34) prohibitively expensive, and the sink adds further stiffness for λ ≤ 20. The model is smooth (the switch is inactive for t > 0), so no enthalpy-method or front-tracking machinery is needed. The front position is a post-processed diagnostic, the linear interpolation of the φ = 0.5 crossing between cell centres.

**Run design.** The earlier L = 1 baseline cannot separate the stages of the dynamics. With L = 1 the front reaches the wall around t ≈ λ/2. At the wall, φ ≥ 0.99 requires t ≥ ln 100 ≈ 4.6, by which time φ(L) has already passed 0.5. The production runs therefore use L = 13 for the profile and λ-sweep figures, with t_end ≈ 33.8. The λ = 10 scaling run uses L = 6. At λ = 10 the front reaches only x ≈ 2.5 by t_end, and the precursor tail 6/√λ ≈ 1.9 still ends well inside the domain, so the right wall does not influence it. Both choices keep a liquid region ahead of the front for the whole run, except for λ = 0, which is discussed below.

## Verification Summary

Verification used the L = 1, λ = 2, t_end = 3 baseline and covered four groups of checks.

1. **Residue checks (A1).** The stored states satisfy the discrete scheme, the exact kinetics (≈1e-16) and a continuous-PDE consistency test.
   - The strict relative tolerances were flagged. The absolute residues are at the Newton floor (~1e-12) in the active region, and the relative excess sits only in the far-field tail, where T ranges from 1e-20 down to 1e-289. There the latent term is computed as 1 − exp(Δt T), which cancels to zero, while the stored φ increment uses expm1. This is a cosmetic inconsistency on quantities of order 1e-100.
   - A 3.5e-3 versus 2e-3 excess in the nodal-stencil comparison is confined to the two cells at the graded-to-uniform mesh junction, where the growth ratio changes irregularly. It reflects a legitimate ~1% difference between a nodal stencil and the FV stencil at a mesh kink, not a consistency defect.
2. **λ = 0 against the exact series (A2).**
   - Maximum errors were 6.7×10⁻⁶ in T and 2.1×10⁻⁶ in φ (tolerance 5×10⁻⁵).
   - Observed orders under joint (h, Δt) refinement were 2.06 and 2.04 for T, and 1.96 and 1.98 for φ.
   - For λ = 2, the self-convergence orders of ∫φ and ∫T were 1.77 and 1.85.
3. **Enthalpy balance (A3).** The per-step error is about 6×10⁻¹⁵ and the cumulative error about 2.8×10⁻¹³ on an O(1) total, so the scheme is conservative to round-off, as designed.
4. **Qualitative properties (A4).** All of the following hold:
   - −1 ≤ T ≤ 0 and 0 ≤ φ < 1;
   - φ is monotone in t and x, and T is monotone in t and x;
   - the comparison in λ holds (T_{λ=2} ≥ T_{λ=0}, φ_{λ=2} ≤ φ_{λ=0});
   - the wall value matches 1 − e^{−t} to 3×10⁻⁶.

One residual weakness was identified. For λ = 0 at late times there is a weakly damped CN even/odd mode in the wall cell, with amplitude about 10⁻⁹ in T₁. It enters the wall flux at about 10⁻⁴, which would be a roughly 10% error once the flux has decayed to 10⁻³. It does not affect the fields or any integral quantity. The λ = 0 flux in the production runs is accordingly masked below 10⁻³.

![Baseline λ = 2 profiles with the wall marker 1−e^{−t}: monotone, ring-free, zero slope at x = 1, and φ(0,t) on the exact markers.](test_plots/B1_profiles_lambda2.png)

![λ = 0 numerical solution (markers) against the exact finite-domain series (lines), with pointwise errors below about 7×10⁻⁶ and no spike at the mesh junction.](test_plots/B2_lambda0_vs_series.png)

## Results

### Temperature and solid-fraction evolution at λ = 2

![Temperature and solid-fraction profiles for λ = 2 on L = 13 at t = 0.346, 1.7, 6.76, 16.9 and 33.8.](plots/profiles_T_phi.png)

The profiles show the three stages of the dynamics.
- **Early times (t = 0.346).** T(x) is an erfc-like boundary layer, and φ(0) = 0.29. This equals 1 − e^{−0.346} = 0.293, the exact wall law.
- **Later times.** T relaxes towards a nearly linear profile, from −1 at the wall to about 0 at the front. This is the quasi-steady conduction profile of a Stefan problem. By t = 33.8 the slope is about −1/5, consistent with a front near x ≈ 5.
- **Solid fraction.** φ develops a plateau at 1 behind the front, and the transition region (the φ = 0.5 crossings sit at x ≈ 0.6, 2.0, 3.5 and 5.1 at t = 1.7, 6.76, 16.9 and 33.8) has an O(1) width. The mushy zone does not sharpen quickly at λ = 2, since λ^{−1/2} ≈ 0.7.

### Interface motion at λ = 2

![Interface position x_f(t) (first φ ≤ 0.5) for λ = 2 on L = 13.](plots/interface_position_vs_time.png)

The interface is defined only after φ(0) > 0.5, that is t > ln 2, and the plot uses snapshots with a well-defined crossing from t ≈ 4.7. It rises from 1.6 to 5.17 at t = 33.8, with a smooth concave shape. The mean local exponent over this window is ln(5.17/1.6)/ln(33.8/4.7) ≈ 0.59, higher than the asymptotic 0.5.

The Neumann coefficient for λ = 2 is β ≈ 0.47, so the sharp-interface front is s ≈ 0.94√t. That gives 2.0 at t = 4.7 and 5.5 at t = 33.8. The numerical front lags this by about 0.4 at t = 4.7 and 0.3 at t = 33.8. The approach to the Stefan prediction from below is what a finite-width mushy zone should produce. Since λ = 2 is not large, this offset is a large fraction of the front position at early times, which accounts for the elevated exponent.

### λ sweep

![Sweep over λ at t = 33.8: T(x), φ(x), interface position and solidified mass for λ = 0, 5, 10, 15, 20.](plots/lambda_sweep.png)

Increasing λ monotonically slows the thermal front and sharpens the φ transition.
- **Profiles.** At t = 33.8 the temperature profiles are nearly linear ramps of length about 3.5–6 for λ = 5–20. φ drops from 1 to 0 over a progressively narrower band. The λ = 20 band is visibly thinner than the λ = 5 band, consistent with the λ^{−1/2} scaling of the precursor width.
- **Fronts.** At t = 33.8, x_f ≈ 3.4, 2.5, 2.0 and 1.75 for λ = 5, 10, 15, 20. The sharp-interface prediction scales as 1/√λ, which gives ratios close to the observed ones. For example, the observed x_f(5)/x_f(20) ≈ 1.9 against a predicted √4 = 2.
- **Solidified mass.** The mass ∫φ dx tracks the front position plus a small precursor contribution: 3.5, 2.5, 2.1 and 1.8 for λ = 5–20.
- **λ = 0.** This case is qualitatively different. Its front is much faster than for any λ > 0 and appears nearly linear in t over the plotted window, which is faster than √t because the kinetics integrate T over time at fixed rate. It reaches the insulated wall at t ≈ 23, and its valid-snapshot curve ends there. At t = 33.8, φ(L) = 0.92 and T(L) ≈ −0.23, so this curve is no longer semi-infinite and the right boundary is active. Only the finite-L λ = 0 solution is compared with the series (see the verification section). The λ = 0 curves in this figure should not be read as semi-infinite results at late times. The λ > 0 curves are unaffected, since their fronts stay far from x = 13.

### Stefan scaling at λ = 10

![Log–log fit of the λ = 10 interface position on L = 6, using only late-time snapshots (t = 12.7–33.8), with the Stefan estimate √(2t/λ).](plots/stefan_scaling_lambda10.png)

Earlier (grey) snapshots are shown but excluded from the fit. They are pre-asymptotic: the precursor width λ^{−1/2} ≈ 0.32 is not small compared with the front position (about 1) until t ≈ 10. The fit is restricted to the later snapshots, t = 12.7–33.8, a time ratio of about 2.7. It gives

x_f ≈ 0.369 t^{0.541}.

The fitted exponent is 0.541, about 8% above the classical Stefan value of 0.5. The fit is clean visually, but no formal uncertainty is available and the range spans under a decade. The exponent should therefore be read as 0.54 ± a few hundredths, not as a precise determination.

The Neumann solution for λ = 10 gives β ≈ 0.22, so s ≈ 0.44√t, against the prefactor 0.369 and exponent 0.541 fitted here. The numerical front lies below the Stefan curve by about 0.07 at t = 12.7 (1.50 vs 1.57) and 0.08 at t = 33.8 (2.48 vs 2.56). This near-constant lag corresponds to a mushy-zone offset δ of order λ^{−1/2}/4. A front x_f ≈ s(t) − δ has local exponent 0.5(1 + δ/x_f), about 0.53 here, close to the fitted 0.54. So the √t law is recovered with a systematic, explainable deviation that decays slowly. A very long run would approach 0.5 only as δ/x_f → 0.

The ln t/√λ law suggested in the formulation is not supported. A logarithmic front would give exponent near 0 on this range, far from 0.54.

### Wall flux

![Wall flux |T_x(0,t)| versus t for λ = 0, 5, 10, 15, 20 (λ = 0 masked below 10⁻³), with the semi-infinite reference 1/√(πt).](plots/wall_flux_vs_time.png)

The λ = 0 flux follows 1/√(πt) closely over the whole window, since L = 13 is effectively semi-infinite for the wall flux until the late stages. The masking threshold of 10⁻³ removes the CN wall-mode noise described above, but the plotted λ = 0 curve stays above 0.09 and is not affected by it.

The λ > 0 curves show two regimes.
- **Early plateau.** The flux plateaus at about √λ (≈ 2.3, 3.05 and 4.3 for λ = 5, 10, 20, against √λ = 2.24, 3.16, 4.47). This agrees with the precursor profile θ ~ e^{−√λ x} having slope √λ at the wall.
- **Late decay.** The flux decays as roughly 1/s(t), the quasi-steady linear-profile estimate, which is slower than the λ = 0 diffusive decay. For example, at t = 33.8 the numerical front gives 1/3.4 ≈ 0.29 for λ = 5 and 1/2.48 ≈ 0.40 for λ = 10, against plotted values near 0.29 and 0.40. For λ = 20 the Stefan front gives 1/1.84 ≈ 0.54, against about 0.55 plotted.

At every time the flux increases with λ. This is the same comparison-principle ordering verified in A4.

### Synthesis and limitations

The picture is consistent across figures:
1. At early times the dynamics are diffusive and corner-dominated, and the flux is set by √λ for λ > 0 versus 1/√(πt) for λ = 0.
2. For t ≳ 1 and λ ≳ 5, the T profile becomes a nearly linear ramp, and the front moves as √t, with the Stefan prefactor 2β ≈ √(2/λ) setting its speed. The λ = 10 fit gives exponent 0.54 and a prefactor about 16% below 0.44.
3. The systematic lag behind the sharp-interface front is the mushy-zone offset, O(λ^{−1/2}), which causes the fitted exponent to exceed 0.5 over a finite window.

Remaining limitations:
- The λ = 10 fit window spans a factor of only 2.7 in time. This is enough to see the trend but not to separate an exponent of 0.54 from a slowly drifting 0.5 with a constant offset.
- The λ = 0 late-time results are affected by the insulated wall.
- The L = 13 and L = 6 production runs were not themselves checked for L-independence or refined in h, Δt. The convergence evidence comes from the L = 1 baseline and the same mesh design.