import Mathlib.Tactic
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
noncomputable section
namespace Entropic.AppQ
open Real
def bH : ℝ := Real.log 2 / (2 * π)

theorem two_pi_b : 2 * π * bH = Real.log 2 := by unfold bH; field_simp

/-- C15-50: K(θ) = e^{−bθ} is a semigroup and K(2π) = 1/2 (ρ_h = I/2). -/
theorem hinge_semigroup (a c : ℝ) :
    Real.exp (-bH * a) * Real.exp (-bH * c) = Real.exp (-bH * (a + c)) ∧ Real.exp (-bH * (2 * π)) = 1/2 := by
  refine ⟨by rw [← Real.exp_add]; ring_nf, ?_⟩
  rw [show -bH * (2 * π) = -Real.log 2 by rw [← two_pi_b]; ring, Real.exp_neg, Real.exp_log (by norm_num)]
  norm_num

/-- C15-51: angles summing to 2π − δ give hinge trace 2e^{−b(2π−δ)} = e^{bδ}, and N channels give e^{bNδ}. -/
theorem hinge_trace (δ : ℝ) (N : ℕ) :
    2 * Real.exp (-bH * (2 * π - δ)) = Real.exp (bH * δ) ∧ Real.exp (bH * δ) ^ N = Real.exp (bH * N * δ) := by
  constructor
  · rw [show -bH * (2 * π - δ) = -(2 * π * bH) + bH * δ by ring, two_pi_b, Real.exp_add, Real.exp_neg,
      Real.exp_log (by norm_num)]; ring
  · rw [← Real.exp_nat_mul]; ring_nf
theorem port_parity (V E : ℕ) (h : 2 * E ≤ 4 * V) : Even (4 * V - 2 * E) := by
  refine ⟨2 * V - E, by omega⟩

theorem odd_mixed (n : ℕ) (h : Even (1 + 3 * n)) : Odd n := by
  rcases Nat.even_or_odd n with hn | hn
  · exfalso; obtain ⟨k, hk⟩ := hn; obtain ⟨m, hm⟩ := h; omega
  · exact hn

/-- C15-66, C15-68: √(4α − 1)/√3 = n/m ⇔ α = (1 + 3(n/m)²)/4 (for α ≥ 1/4, n/m ≥ 0); n/m = 3 gives α = 7. -/
theorem cdt_asymmetry {α r : ℝ} (hα : 1/4 ≤ α) (hr : 0 ≤ r) :
    Real.sqrt (4 * α - 1) / Real.sqrt 3 = r ↔ α = (1 + 3 * r ^ 2) / 4 := by
  have h3 : 0 < Real.sqrt 3 := Real.sqrt_pos.mpr (by norm_num)
  rw [div_eq_iff h3.ne']
  constructor
  · intro h
    have := congrArg (· ^ 2) h
    simp only [mul_pow, Real.sq_sqrt (show (0:ℝ) ≤ 4 * α - 1 by linarith), Real.sq_sqrt (show (0:ℝ) ≤ 3 by norm_num)] at this
    linarith
  · intro h
    rw [← Real.sqrt_sq hr, ← Real.sqrt_mul (sq_nonneg r)]
    congr 1; rw [h]; ring

theorem alpha_seven : (1 + 3 * (3:ℝ) ^ 2) / 4 = 7 := by norm_num
end Entropic.AppQ
end

/-!
# Count content of the host couplings (Appendix J.12)

On a closed causal triangulation of `S¹ × S³` with one channel per spacelike triangle and `r` channels
per timelike triangle, the hinge traces give `ln 2 (N₂^SL + r N₂^TL)`. With the counting identities
`N₂^SL = N₄₁` and `N₂^TL = 2N₀ + N₄₁ + 2N₃₂` (Dehn–Sommerville relations, Ambjørn–Jurkiewicz–Loll 2001;
checked on twenty triangulations in `02 Research/Einstein weight as a count 2026-11-18`), every
per-simplex scalar factor leaves the coefficient of `N₀` at `2r ln 2`.

Matching to `S_E = −(κ₀+6Δ)N₀ + (κ₄+2Δ)N₄₁ + (κ₄+Δ)N₃₂`:

* `einstein_coefficient`: `κ₀ + 6Δ = 2r ln 2`, whatever the per-simplex factors `c₄₁, c₃₂`;
* `delta_from_amplitude`: with the angular factors `c_σ = −(b'/b) ln 2 · S_σ`,
  `Δ = ln 2 [(r − 1) − (b'/b)(S₃₂ − S₄₁)]`;
* `centring_shift`: a term `−x N₄₁/2` in `S_E` shifts `(κ₀, Δ, κ₄)` by `(3x, −x/2, x/2)` and
  leaves `κ₀ + 6Δ` unchanged;
* `alpha_seven`: `r = 3` is the bundle of `α = 7` (`r² = (4α − 1)/3`).

The coverage sums `S₄₁ = 4.5013`, `S₃₂ = 6.0308` (dihedral angles at `α = 7`) are numerical inputs.
-/

noncomputable section
namespace Entropic.Extensions20261119.HostCount

/-- Log-weight of the hinge traces and per-simplex factors. -/
def logW (r c41 c32 N41 N32 N2SL N2TL : ℝ) : ℝ :=
  Real.log 2 * (N2SL + r * N2TL) + c41 * N41 + c32 * N32

/-- With the counting identities, the log-weight is linear in `(N₀, N₄₁, N₃₂)` with `N₀`-coefficient
`2r ln 2`. -/
theorem logW_counts (r c41 c32 N0 N41 N32 N2SL N2TL : ℝ)
    (hSL : N2SL = N41) (hTL : N2TL = 2 * N0 + N41 + 2 * N32) :
    logW r c41 c32 N41 N32 N2SL N2TL =
      2 * r * Real.log 2 * N0 + ((1 + r) * Real.log 2 + c41) * N41 + (2 * r * Real.log 2 + c32) * N32 := by
  unfold logW; rw [hSL, hTL]; ring

/-- Couplings `(κ₀, Δ, κ₄)` whose action `−S_E` equals the log-weight on every count triple have
`κ₀ + 6Δ = 2r ln 2`, independently of the per-simplex factors. -/
theorem einstein_coefficient (r c41 c32 k0 D k4 : ℝ)
    (hmatch : ∀ N0 N41 N32 : ℝ,
      (k0 + 6 * D) * N0 - (k4 + 2 * D) * N41 - (k4 + D) * N32 =
        2 * r * Real.log 2 * N0 + ((1 + r) * Real.log 2 + c41) * N41 + (2 * r * Real.log 2 + c32) * N32) :
    k0 + 6 * D = 2 * r * Real.log 2 ∧
    D = (r - 1) * Real.log 2 + c32 - c41 ∧
    k4 = -(2 * r * Real.log 2 + c32) - D := by
  have h0 := hmatch 1 0 0; have h1 := hmatch 0 1 0; have h2 := hmatch 0 0 1
  refine ⟨by linarith, by linarith, by linarith⟩

/-- Angular factors `c_σ = −(b'/b) ln 2 · S_σ` give `Δ = ln 2 [(r−1) − (b'/b)(S₃₂ − S₄₁)]`. -/
theorem delta_from_amplitude (r ρ S41 S32 k0 D k4 : ℝ)
    (hmatch : ∀ N0 N41 N32 : ℝ,
      (k0 + 6 * D) * N0 - (k4 + 2 * D) * N41 - (k4 + D) * N32 =
        2 * r * Real.log 2 * N0 + ((1 + r) * Real.log 2 + (-ρ * Real.log 2 * S41)) * N41 +
          (2 * r * Real.log 2 + (-ρ * Real.log 2 * S32)) * N32) :
    D = Real.log 2 * ((r - 1) - ρ * (S32 - S41)) ∧ k0 + 6 * D = 2 * r * Real.log 2 := by
  obtain ⟨h1, h2, -⟩ := einstein_coefficient r _ _ k0 D k4 hmatch
  exact ⟨by rw [h2]; ring, h1⟩

/-- A term `−x N₄₁/2` in `S_E` (so `+x N₄₁/2` in `−S_E`) shifts the couplings by `(3x, −x/2, x/2)`. -/
theorem centring_shift (k0 D k4 x N0 N41 N32 : ℝ) :
    ((k0 + 3 * x) + 6 * (D - x / 2)) * N0 - ((k4 + x / 2) + 2 * (D - x / 2)) * N41 -
        ((k4 + x / 2) + (D - x / 2)) * N32 =
      (k0 + 6 * D) * N0 - (k4 + 2 * D) * N41 - (k4 + D) * N32 + x * N41 / 2 ∧
    (k0 + 3 * x) + 6 * (D - x / 2) = k0 + 6 * D := by
  constructor <;> ring

/-- The bundle `r = 3` belongs to `α = 7`: `r² = (4α − 1)/3`. -/
theorem alpha_seven : (3:ℝ) ^ 2 = (4 * 7 - 1) / 3 := by norm_num

/-- At `α = 7` the coefficient of `N₀` is `6 ln 2`. -/
theorem six_ln_two (k0 D k4 c41 c32 : ℝ)
    (hmatch : ∀ N0 N41 N32 : ℝ,
      (k0 + 6 * D) * N0 - (k4 + 2 * D) * N41 - (k4 + D) * N32 =
        2 * 3 * Real.log 2 * N0 + ((1 + 3) * Real.log 2 + c41) * N41 + (2 * 3 * Real.log 2 + c32) * N32) :
    k0 + 6 * D = 6 * Real.log 2 := by
  have := (einstein_coefficient 3 c41 c32 k0 D k4 hmatch).1; linarith

end Entropic.Extensions20261119.HostCount

end

/- Conditional arithmetic for the equal-edge, paired, unsliced experiment.
   All incidence relations below are hypotheses. No Monte Carlo conclusion. -/
noncomputable section
namespace NativeCompatibility
open Real Entropic.AppQ Entropic.Extensions20261119.HostCount

theorem unit_branch :
    Real.sqrt (4 * (1 : ℝ) - 1) / Real.sqrt 3 = 1 ∧ Odd (1 : ℕ) := by
  constructor
  · exact (cdt_asymmetry (α := 1) (r := 1) (by norm_num) (by norm_num)).mpr (by norm_num)
  · exact odd_mixed 1 ⟨2, by norm_num⟩

/-- W counts spatial tetrahedra. Each is shared twice and owns four triangles.
    K11 is excluded. Each remaining K1j has one such wall, each K2j has zero. -/
theorem spatial (W F K12 K13 K14 : ℕ)
    (walls : 2 * W = K12 + K13 + K14) (paired : 4 * W = 2 * F) :
    F = K12 + K13 + K14 ∧ (F = K14 ↔ K12 + K13 = 0) := by omega

/-- Zero Euler characteristic, all tetrahedra paired, vertex-link Euler sum zero. -/
theorem totals (V E F T M : ℝ) (euler : V - E + F - T + M = 0)
    (walls : 2*T = 5*M) (links : 2*E - 3*F + 4*T - 5*M = 0) :
    F = 2*V + 2*M := by linarith

/-- Use P,Q as effective grouping variables, not literal counts of CDT blocks. -/
theorem grouped (V M P Q S T c : ℝ) (partition : P + Q = M)
    (spatialCount : S = P) (totalCount : S + T = 2*V + 2*M) :
    logW 1 c c P Q S T = 2 * Real.log 2 * V + (2 * Real.log 2 + c) * M := by
  have ht : T = 2 * V + P + 2 * Q := by linarith
  rw [logW_counts 1 c c V P Q S T spatialCount ht, ← partition]
  ring

theorem log_four : Real.log 4 = 2 * Real.log 2 := by
  rw [show (4 : ℝ) = 2 * 2 by norm_num, Real.log_mul (by norm_num) (by norm_num)]
  ring

/-- Equal dihedral angle t, total of ten hinge incidences per four-simplex. -/
theorem angular (V M F t : ℝ) (count : F = 2*V + 2*M) :
    bH * (2 * π * F - 10*t*M) =
      Real.log 4 * V + (2 * Real.log 2 - 10 * bH * t) * M := by
  rw [count, log_four]
  linear_combination (2 * V + 2 * M) * two_pi_b

/-- At common M the same arbitrary volume-only term on both sides cancels. -/
theorem fixed_volume (v w M t : ℝ) (control : ℝ → ℝ) :
    (bH * (2 * π * (2*v+2*M) - 10*t*M) + control M) -
    (bH * (2 * π * (2*w+2*M) - 10*t*M) + control M) =
    Real.log 4 * (v - w) := by
  rw [angular v M _ t rfl, angular w M _ t rfl]
  ring

#print axioms unit_branch
#print axioms spatial
#print axioms totals
#print axioms grouped
#print axioms angular
#print axioms fixed_volume
end NativeCompatibility
end