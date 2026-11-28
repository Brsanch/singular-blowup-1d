/-
# PhaseWeights.lean — two pointwise identities/inequalities used in the energy estimates

1. `phase_cancellation_norm`: for nonzero complex `m₁, m₂` and real `ξ, η`,
     `‖I (ξ-η) (m₂/m₁) - I ξ conj(m₁/m₂)‖ = |(ξ-η) ‖m₂‖/‖m₁‖ - ξ ‖m₁‖/‖m₂‖|`,
   i.e. the common unimodular phase of the two terms factors out. (A pointwise identity of the kind that makes the energy
   estimates independent of the phase of the multiplier.)
2. `hierarchical_u_dissipation_H3`, `hierarchical_u_dissipation_H4`: for `u ≥ 0` and the weights
   `(64,16,4,1)` resp. `(1296,216,36,6,1)`,
     `∑_m c_m u ((∂_z - 1/2)^m v) (∂_z^m v) ≥ (1/2) ∑_m c_m u (∂_z^m v)²`,
   written with `v_m` standing for `∂_z^m v`.

Nothing here is an operator or PDE statement; these are pointwise algebraic facts.
-/
import Mathlib

namespace SingularBlowup.PhaseWeights

open Complex Real

noncomputable section


/-! ### Phase-cancellation identity -/

/-- **Phase-cancellation identity.** For any nonzero complex numbers `m₁, m₂` and real
frequencies `ξ, η`, the oscillatory phases of `m₂ / m₁` and `conj(m₁ / m₂)` are identical and
factor out with modulus `1`, leaving a purely amplitude-ratio expression. -/
theorem phase_cancellation_norm (m₁ m₂ : ℂ) (hm₁ : m₁ ≠ 0) (hm₂ : m₂ ≠ 0) (ξ η : ℝ) :
    ‖Complex.I * ((ξ - η : ℝ) : ℂ) * (m₂ / m₁) - Complex.I * (ξ : ℂ) * star (m₁ / m₂)‖ =
      |(ξ - η) * (‖m₂‖ / ‖m₁‖) - ξ * (‖m₁‖ / ‖m₂‖)| := by
  have h1 : (‖m₁‖ : ℝ) ≠ 0 := norm_ne_zero_iff.mpr hm₁
  have h2 : (‖m₂‖ : ℝ) ≠ 0 := norm_ne_zero_iff.mpr hm₂
  have h1c : ((‖m₁‖ : ℝ) : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr h1
  have h2c : ((‖m₂‖ : ℝ) : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr h2
  -- Unit phase factor u = (m₂ / ‖m₂‖) * (conj m₁ / ‖m₁‖)
  set u : ℂ := (m₂ / (‖m₂‖ : ℂ)) * (star m₁ / (‖m₁‖ : ℂ)) with hu_def
  have hu_norm : ‖u‖ = 1 := by
    rw [hu_def, norm_mul, norm_div, norm_div, Complex.norm_real, Complex.norm_real,
        norm_star, Real.norm_of_nonneg (norm_nonneg m₂), Real.norm_of_nonneg (norm_nonneg m₁),
        div_self h2, div_self h1, mul_one]
  -- Express m₂ / m₁ = u * (‖m₂‖ / ‖m₁‖)
  have hm_mul_star₁ : m₁ * star m₁ = ((‖m₁‖ : ℝ) : ℂ) ^ 2 := by
    change m₁ * starRingEnd ℂ m₁ = _
    rw [Complex.mul_conj, Complex.normSq_eq_norm_sq, Complex.ofReal_pow]
  have hm_mul_star₂ : m₂ * star m₂ = ((‖m₂‖ : ℝ) : ℂ) ^ 2 := by
    change m₂ * starRingEnd ℂ m₂ = _
    rw [Complex.mul_conj, Complex.normSq_eq_norm_sq, Complex.ofReal_pow]
  have h_ratio₁ : m₂ / m₁ = u * (((‖m₂‖ / ‖m₁‖ : ℝ) : ℂ)) := by
    rw [hu_def, Complex.ofReal_div]
    have hmul : m₂ / m₁ = (m₂ * star m₁) / (m₁ * star m₁) := by
      rw [mul_div_mul_right _ _ (star_ne_zero.mpr hm₁)]
    rw [hmul, hm_mul_star₁]
    field_simp [h1c, h2c]
  -- Express star (m₁ / m₂) = u * (‖m₁‖ / ‖m₂‖)
  have h_ratio₂ : star (m₁ / m₂) = u * (((‖m₁‖ / ‖m₂‖ : ℝ) : ℂ)) := by
    rw [hu_def, Complex.ofReal_div, star_div₀]
    have hmul : star m₁ / star m₂ = (m₂ * star m₁) / (m₂ * star m₂) := by
      rw [mul_div_mul_left _ _ hm₂]
    rw [hmul, hm_mul_star₂]
    field_simp [h1c, h2c]
  have h_factor :
      Complex.I * ((ξ - η : ℝ) : ℂ) * (m₂ / m₁) - Complex.I * (ξ : ℂ) * star (m₁ / m₂) =
        (Complex.I * u) * (((ξ - η) * (‖m₂‖ / ‖m₁‖) - ξ * (‖m₁‖ / ‖m₂‖) : ℝ) : ℂ) := by
    rw [h_ratio₁, h_ratio₂]
    push_cast
    ring
  rw [h_factor, norm_mul, norm_mul, Complex.norm_I, hu_norm, one_mul, one_mul,
      Complex.norm_real, Real.norm_eq_abs]

/-! ### Hierarchical `u`-dissipation coercivity -/

/-- **Pointwise `H³` hierarchical `u`-dissipation coercivity.**
Since `∂_z(u) = -(1/2) u`, `∂_z^m(u v) = u (∂_z - 1/2)^m v`. With weights
`(c₀, c₁, c₂, c₃) = (64, 16, 4, 1)`, the quadratic form is strictly coercive with margin `1/2`
for every `u ≥ 0` and every `(v₀, v₁, v₂, v₃) ∈ ℝ⁴`. -/
theorem hierarchical_u_dissipation_H3 (u v₀ v₁ v₂ v₃ : ℝ) (hu : 0 ≤ u) :
    64 * (u * v₀) * v₀
      + 16 * (u * (v₁ - (1 / 2 : ℝ) * v₀)) * v₁
      + 4 * (u * (v₂ - v₁ + (1 / 4 : ℝ) * v₀)) * v₂
      + 1 * (u * (v₃ - (3 / 2 : ℝ) * v₂ + (3 / 4 : ℝ) * v₁ - (1 / 8 : ℝ) * v₀)) * v₃
      ≥ (1 / 2 : ℝ) * (64 * u * v₀ ^ 2 + 16 * u * v₁ ^ 2 + 4 * u * v₂ ^ 2 + 1 * u * v₃ ^ 2) := by
  -- Factor out u ≥ 0; the remaining quadratic form in (v₀, v₁, v₂, v₃) is an explicit sum of squares
  have hq :
      0 ≤ 32 * v₀ ^ 2 - 8 * v₀ * v₁ + 8 * v₁ ^ 2 + v₀ * v₂ - 4 * v₁ * v₂ + 2 * v₂ ^ 2
          - (1 / 8 : ℝ) * v₀ * v₃ + (3 / 4 : ℝ) * v₁ * v₃ - (3 / 2 : ℝ) * v₂ * v₃
          + (1 / 2 : ℝ) * v₃ ^ 2 := by
    have hsos :
        32 * v₀ ^ 2 - 8 * v₀ * v₁ + 8 * v₁ ^ 2 + v₀ * v₂ - 4 * v₁ * v₂ + 2 * v₂ ^ 2
            - (1 / 8 : ℝ) * v₀ * v₃ + (3 / 4 : ℝ) * v₁ * v₃ - (3 / 2 : ℝ) * v₂ * v₃
            + (1 / 2 : ℝ) * v₃ ^ 2
          = (1 / 2 : ℝ) * (v₃ - (3 / 2 : ℝ) * v₂ + (3 / 4 : ℝ) * v₁ - (1 / 8 : ℝ) * v₀) ^ 2
            + (7 / 8 : ℝ) * (v₂ - (23 / 14 : ℝ) * v₁ + (13 / 28 : ℝ) * v₀) ^ 2
            + (75 / 14 : ℝ) * (v₁ - (46 / 75 : ℝ) * v₀) ^ 2
            + (17873 / 600 : ℝ) * v₀ ^ 2 := by ring
    rw [hsos]
    positivity
  have hmul := mul_nonneg hu hq
  linarith

/-- **Pointwise `H⁴` hierarchical `u`-dissipation coercivity.**
With weights `(c₀, c₁, c₂, c₃, c₄) = (1296, 216, 36, 6, 1)` (`c_m = 6^{4-m}`), the quadratic form
for `∂_z^m(u v) = u (∂_z - 1/2)^m v` is strictly coercive with margin `1/2` for every `u ≥ 0`
and every `(v₀, v₁, v₂, v₃, v₄) ∈ ℝ⁵`. -/
theorem hierarchical_u_dissipation_H4 (u v₀ v₁ v₂ v₃ v₄ : ℝ) (hu : 0 ≤ u) :
    1296 * (u * v₀) * v₀
      + 216 * (u * (v₁ - (1 / 2 : ℝ) * v₀)) * v₁
      + 36 * (u * (v₂ - v₁ + (1 / 4 : ℝ) * v₀)) * v₂
      + 6 * (u * (v₃ - (3 / 2 : ℝ) * v₂ + (3 / 4 : ℝ) * v₁ - (1 / 8 : ℝ) * v₀)) * v₃
      + 1 * (u * (v₄ - 2 * v₃ + (3 / 2 : ℝ) * v₂ - (1 / 2 : ℝ) * v₁ + (1 / 16 : ℝ) * v₀)) * v₄
      ≥ (1 / 2 : ℝ) * (1296 * u * v₀ ^ 2 + 216 * u * v₁ ^ 2 + 36 * u * v₂ ^ 2
          + 6 * u * v₃ ^ 2 + 1 * u * v₄ ^ 2) := by
  have hq :
      0 ≤ 648 * v₀ ^ 2 - 108 * v₀ * v₁ + 108 * v₁ ^ 2 + 9 * v₀ * v₂ - 36 * v₁ * v₂ + 18 * v₂ ^ 2
          - (3 / 4 : ℝ) * v₀ * v₃ + (9 / 2 : ℝ) * v₁ * v₃ - 9 * v₂ * v₃ + 3 * v₃ ^ 2
          + (1 / 16 : ℝ) * v₀ * v₄ - (1 / 2 : ℝ) * v₁ * v₄ + (3 / 2 : ℝ) * v₂ * v₄
          - 2 * v₃ * v₄ + (1 / 2 : ℝ) * v₄ ^ 2 := by
    have hsos :
        648 * v₀ ^ 2 - 108 * v₀ * v₁ + 108 * v₁ ^ 2 + 9 * v₀ * v₂ - 36 * v₁ * v₂ + 18 * v₂ ^ 2
            - (3 / 4 : ℝ) * v₀ * v₃ + (9 / 2 : ℝ) * v₁ * v₃ - 9 * v₂ * v₃ + 3 * v₃ ^ 2
            + (1 / 16 : ℝ) * v₀ * v₄ - (1 / 2 : ℝ) * v₁ * v₄ + (3 / 2 : ℝ) * v₂ * v₄
            - 2 * v₃ * v₄ + (1 / 2 : ℝ) * v₄ ^ 2
          = (1 / 2 : ℝ) * (v₄ - 2 * v₃ + (3 / 2 : ℝ) * v₂ - (1 / 2 : ℝ) * v₁ + (1 / 16 : ℝ) * v₀) ^ 2
            + (v₃ - 3 * v₂ + (7 / 4 : ℝ) * v₁ - (5 / 16 : ℝ) * v₀) ^ 2
            + (63 / 8 : ℝ) * (v₂ - (11 / 7 : ℝ) * v₁ + (25 / 56 : ℝ) * v₀) ^ 2
            + (9561 / 112 : ℝ) * (v₁ - (7155 / 12748 : ℝ) * v₀) ^ 2
            + (63172875 / 101984 : ℝ) * v₀ ^ 2 := by ring
    rw [hsos]
    positivity
  have hmul := mul_nonneg hu hq
  linarith

end

end SingularBlowup.PhaseWeights
