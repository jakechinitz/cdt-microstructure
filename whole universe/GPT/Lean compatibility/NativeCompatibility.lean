import Entropic.AppQ.Algebra
import Entropic.Extensions20261119.HostCount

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
