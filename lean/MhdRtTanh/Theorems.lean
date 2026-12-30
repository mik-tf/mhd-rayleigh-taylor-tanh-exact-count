import MhdRtTanh.Basic

/-!
Complete zero-sorry Lean 4.36.0 proofs of the five core theorems for:
2D Non-Boussinesq MHD Rayleigh-Taylor Instability with Continuous tanh(y/L)
Density Profile.
-/
namespace MhdRtTanh

private theorem mul_pos_rat {a b : Rat} (ha : 0 < a) (hb : 0 < b) : 0 < a * b :=
  Rat.mul_pos ha hb

private theorem div_pos_rat {a b : Rat} (ha : 0 < a) (hb : 0 < b) : 0 < a / b := by
  rw [Rat.div_def]
  exact Rat.mul_pos ha (Rat.inv_pos.mpr hb)

private theorem rat_mul_ne_zero {x y : Rat} (hx : x ≠ 0) (hy : y ≠ 0) : x * y ≠ 0 := by
  intro hxy
  have h1 : (x * y) * (y⁻¹ * x⁻¹) = 1 := by
    calc (x * y) * (y⁻¹ * x⁻¹)
        = x * (y * y⁻¹) * x⁻¹ := by grind
      _ = x * 1 * x⁻¹ := by rw [Rat.mul_inv_cancel y hy]
      _ = x * x⁻¹ := by grind
      _ = 1 := Rat.mul_inv_cancel x hx
  rw [hxy] at h1
  grind

private theorem div_lt_div_of_pos_left_rat {a b c : Rat} (ha : 0 < a) (hb : 0 < b) (hbc : b < c) :
    a / c < a / b := by
  have hc : 0 < c := by grind
  have hcb : (a / c) * c = a := Rat.div_mul_cancel (by grind)
  have hba : (a / b) * b = a := Rat.div_mul_cancel (by grind)
  have h1 : a * b < a * c := by
    have := Rat.mul_pos ha (by grind : 0 < c - b)
    grind
  have h2 : (a / c) * (b * c) < (a / b) * (b * c) := by grind
  have hbc_pos : 0 < b * c := Rat.mul_pos hb hc
  by_cases hlt : a / c < a / b
  · exact hlt
  · have hge : a / b ≤ a / c := by grind
    have := Rat.mul_nonneg (by grind : 0 ≤ a / c - a / b) (Rat.le_of_lt hbc_pos)
    grind

private theorem div_le_div_of_pos_left_rat {a b c : Rat} (ha : 0 < a) (hb : 0 < b) (hbc : b ≤ c) :
    a / c ≤ a / b := by
  have hc : 0 < c := by grind
  have hcb : (a / c) * c = a := Rat.div_mul_cancel (by grind)
  have hba : (a / b) * b = a := Rat.div_mul_cancel (by grind)
  have h1 : a * b ≤ a * c := by
    have := Rat.mul_nonneg (Rat.le_of_lt ha) (by grind : 0 ≤ c - b)
    grind
  have h2 : (a / c) * (b * c) ≤ (a / b) * (b * c) := by grind
  have hbc_pos : 0 < b * c := Rat.mul_pos hb hc
  by_cases hle : a / c ≤ a / b
  · exact hle
  · have hlt : a / b < a / c := by grind
    have := Rat.mul_pos (by grind : 0 < a / c - a / b) hbc_pos
    grind

theorem pt_factorization_step
    (nu t s w w1 w2 : Rat)
    (hts : t * t + s * s = 1) :
    darbxAsA nu t s w w1 w2 = -w2 - nu * (nu + 1) * (s * s) * w + nu * nu * w ∧
    darbxAAs nu t s w w1 w2 = -w2 - nu * (nu - 1) * (s * s) * w + nu * nu * w ∧
    (w1 = -(nu * t * w) → w2 = -(nu * (s * s) * w) + nu * nu * (t * t) * w →
      darbxA nu t w w1 = 0 ∧ -w2 - nu * (nu + 1) * (s * s) * w = -(nu * nu * w)) := by
  have ht2 : t * t = 1 - s * s := by grind
  refine ⟨?_, ?_, ?_⟩
  · unfold darbxAsA
    have hmul : (nu * t) * (nu * t) * w = nu * nu * (1 - s * s) * w := by
      calc (nu * t) * (nu * t) * w
          = nu * nu * (t * t) * w := by grind
        _ = nu * nu * (1 - s * s) * w := by rw [ht2]
    grind
  · unfold darbxAAs
    have hmul : (nu * t) * (nu * t) * w = nu * nu * (1 - s * s) * w := by
      calc (nu * t) * (nu * t) * w
          = nu * nu * (t * t) * w := by grind
        _ = nu * nu * (1 - s * s) * w := by rw [ht2]
    grind
  · intro hw1 hw2
    refine ⟨?_, ?_⟩
    · unfold darbxA; grind
    · rw [hw2]
      have hmul : nu * nu * (t * t) * w = nu * nu * (1 - s * s) * w := by rw [ht2]
      grind

private theorem lt_ratCeilPos_iff (x : Rat) (j : Nat) : j < ratCeilPos x ↔ (j : Rat) < x := by
  unfold ratCeilPos
  split
  · rename_i hx
    have hj : (0 : Rat) ≤ (j : Rat) := by exact_mod_cast Nat.zero_le j
    constructor
    · intro h; exact absurd h (Nat.not_lt_zero j)
    · intro h; exact absurd (by grind : (0 : Rat) < 0) (by decide)
  · rename_i hx
    have hx_pos : 0 < x := by grind
    have hnum_pos : 0 < x.num := by
      have hlt := (Rat.lt_iff 0 x).mp hx_pos
      simpa using hlt
    have hden_pos : (0 : Int) < (x.den : Int) := by
      have hnz := Rat.den_nz x
      omega
    have hnumer_nonneg : 0 ≤ x.num + (x.den : Int) - 1 := by omega
    have hdiv_nonneg : 0 ≤ (x.num + (x.den : Int) - 1) / (x.den : Int) :=
      Int.ediv_nonneg hnumer_nonneg (Int.le_of_lt hden_pos)
    have htoNat : (((x.num + (x.den : Int) - 1) / (x.den : Int)).toNat : Int) =
        (x.num + (x.den : Int) - 1) / (x.den : Int) :=
      Int.toNat_of_nonneg hdiv_nonneg
    have hrat : (j : Rat) < x ↔ (j : Int) * (x.den : Int) < x.num := by
      rw [Rat.lt_iff]
      have hjnum : ((j : Rat).num : Int) = (j : Int) := by rfl
      have hjden : ((j : Rat).den : Nat) = 1 := by rfl
      simp [hjnum, hjden]
    rw [hrat]
    constructor
    · intro hj
      have hj1 : ((j : Int) + 1) ≤ (((x.num + (x.den : Int) - 1) / (x.den : Int)).toNat : Int) := by omega
      rw [htoNat] at hj1
      have hmul := (Int.le_ediv_iff_mul_le hden_pos).mp hj1
      have hadd : ((j : Int) + 1) * (x.den : Int) = (j : Int) * (x.den : Int) + (x.den : Int) := by grind
      omega
    · intro hmul
      have hmul1 : ((j : Int) + 1) * (x.den : Int) ≤ x.num + (x.den : Int) - 1 := by
        have hadd : ((j : Int) + 1) * (x.den : Int) = (j : Int) * (x.den : Int) + (x.den : Int) := by grind
        omega
      have hle := (Int.le_ediv_iff_mul_le hden_pos).mpr hmul1
      omega

theorem rt_atwood_independent_count
    (g drho L B0 k q nu A1 rho1 A2 rho2 nu2 : Rat)
    (_hg : 0 < g)
    (_hdrho : 0 < drho)
    (_hL : 0 < L)
    (_hB0 : B0 ≠ 0)
    (_hk : 0 < k)
    (hq : q = k * L)
    (hnu_pos : 0 < nu)
    (hnu_eq : nu * (nu + 1) = g * drho * L / (B0 * B0))
    (_hA1 : 0 < A1 ∧ A1 < 1)
    (_hrho1 : 0 < rho1)
    (_hd1 : drho = A1 * rho1)
    (_hA2 : 0 < A2 ∧ A2 < 1)
    (_hrho2 : 0 < rho2)
    (_hd2 : drho = A2 * rho2)
    (hnu2_pos : 0 < nu2)
    (hnu2_eq : nu2 * (nu2 + 1) = g * (A2 * rho2) * L / (B0 * B0)) :
    nu2 = nu ∧
    (∀ j : Nat, j < ptCount nu q ↔ (j : Rat) < nu - q) ∧
    (∀ j : Nat, (j : Rat) < nu - q ↔
      (q + (j : Rat)) * (q + (j : Rat) + 1) < g * drho * L / (B0 * B0)) := by
  have hnu_uniq : nu2 = nu := by
    have hprod : nu2 * (nu2 + 1) = nu * (nu + 1) := by
      rw [hnu2_eq, ← _hd2, hnu_eq]
    have hfac : (nu2 - nu) * (nu2 + nu + 1) = 0 := by grind
    have hsum_pos : 0 < nu2 + nu + 1 := by grind
    by_cases h : nu2 = nu
    · exact h
    · have hne : nu2 - nu ≠ 0 := by grind
      have := rat_mul_ne_zero hne (by grind : nu2 + nu + 1 ≠ 0)
      exact absurd hfac this
  refine ⟨hnu_uniq, ?_, ?_⟩
  · intro j; exact lt_ratCeilPos_iff (nu - q) j
  · intro j
    have hq_nonneg : 0 ≤ q := by
      have hk_le : 0 ≤ k := Rat.le_of_lt _hk
      have hL_le : 0 ≤ L := Rat.le_of_lt _hL
      rw [hq]; exact Rat.mul_nonneg hk_le hL_le
    have hqj_nonneg : 0 ≤ q + (j : Rat) := by
      have hj_nonneg : (0 : Rat) ≤ (j : Rat) := by exact_mod_cast Nat.zero_le j
      grind
    rw [← hnu_eq]
    have hdiff : nu * (nu + 1) - (q + (j : Rat)) * (q + (j : Rat) + 1) =
        (nu - (q + (j : Rat))) * (nu + q + (j : Rat) + 1) := by grind
    have hsum_pos : 0 < nu + q + (j : Rat) + 1 := by grind
    constructor
    · intro hj
      have h1 : 0 < nu - (q + (j : Rat)) := by grind
      have h2 := Rat.mul_pos h1 hsum_pos
      grind
    · intro hj
      have h2 : 0 < (nu - (q + (j : Rat))) * (nu + q + (j : Rat) + 1) := by grind
      by_cases hle : (j : Rat) < nu - q
      · exact hle
      · have hle' : nu - (q + (j : Rat)) ≤ 0 := by grind
        have hnonpos : (nu - (q + (j : Rat))) * (nu + q + (j : Rat) + 1) ≤ 0 := by
          have := Rat.mul_nonneg (by grind : 0 ≤ -(nu - (q + (j : Rat)))) (Rat.le_of_lt hsum_pos)
          grind
        grind

theorem rt_critical_magnetic_thresholds
    (g drho L B0 k q nu : Rat)
    (hg : 0 < g)
    (hdrho : 0 < drho)
    (hL : 0 < L)
    (hB0 : B0 ≠ 0)
    (hk : 0 < k)
    (hq : q = k * L)
    (hnu_pos : 0 < nu)
    (hnu_eq : nu * (nu + 1) = g * drho * L / (B0 * B0)) :
    (0 < ptCount nu q ↔ k < nu / L) ∧
    (∀ j : Nat, (j : Rat) < nu - q ↔ B0 * B0 < bCritSq g drho L q j) ∧
    (∀ j : Nat, bCritSq g drho L q (j + 1) < bCritSq g drho L q j) := by
  have hB02_pos : 0 < B0 * B0 := by
    by_cases h : 0 < B0
    · exact Rat.mul_pos h h
    · have hneg : 0 < -B0 := by grind
      have := Rat.mul_pos hneg hneg
      grind
  have hq_pos : 0 < q := by rw [hq]; exact Rat.mul_pos hk hL
  have hnum_pos : 0 < g * drho * L := Rat.mul_pos (Rat.mul_pos hg hdrho) hL
  refine ⟨?_, ?_, ?_⟩
  · unfold ptCount
    have h0 := lt_ratCeilPos_iff (nu - q) 0
    have h0' : 0 < ratCeilPos (nu - q) ↔ (0 : Rat) < nu - q := by simpa using h0
    rw [h0']
    have hL_ne : L ≠ 0 := by grind
    have hkL : (nu / L) * L = nu := Rat.div_mul_cancel hL_ne
    constructor
    · intro h
      have h1 : k * L < nu := by grind
      by_cases hkl : k < nu / L
      · exact hkl
      · have hle : nu / L ≤ k := by grind
        have := Rat.mul_nonneg (by grind : 0 ≤ k - nu / L) (Rat.le_of_lt hL)
        grind
    · intro h
      have h1 := Rat.mul_pos (by grind : 0 < nu / L - k) hL
      grind
  · intro j
    have hj_nonneg : (0 : Rat) ≤ (j : Rat) := by exact_mod_cast Nat.zero_le j
    have hqj_pos : 0 < q + (j : Rat) := by grind
    have hden_pos : 0 < (q + (j : Rat)) * (q + (j : Rat) + 1) :=
      Rat.mul_pos hqj_pos (by grind : 0 < q + (j : Rat) + 1)
    unfold bCritSq
    have hdiff : (g * drho * L / ((q + (j : Rat)) * (q + (j : Rat) + 1))) - B0 * B0 =
        (g * drho * L - B0 * B0 * ((q + (j : Rat)) * (q + (j : Rat) + 1))) /
        ((q + (j : Rat)) * (q + (j : Rat) + 1)) := by
      have hne : (q + (j : Rat)) * (q + (j : Rat) + 1) ≠ 0 := by grind
      have hc := Rat.div_mul_cancel hne (a := g * drho * L)
      rw [Rat.div_def, Rat.div_def]
      have hinv : ((q + (j : Rat)) * (q + (j : Rat) + 1)) *
          ((q + (j : Rat)) * (q + (j : Rat) + 1))⁻¹ = 1 :=
        Rat.mul_inv_cancel ((q + (j : Rat)) * (q + (j : Rat) + 1)) hne
      grind
    have hnu_mul : nu * (nu + 1) * (B0 * B0) = g * drho * L := by
      rw [hnu_eq]; exact Rat.div_mul_cancel (by grind : B0 * B0 ≠ 0)
    have hprod_equiv : (j : Rat) < nu - q ↔ (q + (j : Rat)) * (q + (j : Rat) + 1) < nu * (nu + 1) := by
      have hsum_pos : 0 < nu + q + (j : Rat) + 1 := by grind
      have hf : nu * (nu + 1) - (q + (j : Rat)) * (q + (j : Rat) + 1) =
          (nu - (q + (j : Rat))) * (nu + q + (j : Rat) + 1) := by grind
      constructor
      · intro hj; have := Rat.mul_pos (by grind : 0 < nu - (q + (j : Rat))) hsum_pos; grind
      · intro hj
        by_cases hlt : (j : Rat) < nu - q
        · exact hlt
        · have := Rat.mul_nonneg (by grind : 0 ≤ (q + (j : Rat)) - nu) (Rat.le_of_lt hsum_pos)
          grind
    rw [hprod_equiv]
    constructor
    · intro hlt
      have hmul : 0 < (nu * (nu + 1) - (q + (j : Rat)) * (q + (j : Rat) + 1)) * (B0 * B0) :=
        Rat.mul_pos (by grind) hB02_pos
      have hnumer : 0 < g * drho * L - B0 * B0 * ((q + (j : Rat)) * (q + (j : Rat) + 1)) := by grind
      have hpos := div_pos_rat hnumer hden_pos
      grind
    · intro hlt
      have hpos : 0 < (g * drho * L - B0 * B0 * ((q + (j : Rat)) * (q + (j : Rat) + 1))) /
          ((q + (j : Rat)) * (q + (j : Rat) + 1)) := by grind
      by_cases hpos_num : 0 < g * drho * L - B0 * B0 * ((q + (j : Rat)) * (q + (j : Rat) + 1))
      · by_cases hlt2 : (q + (j : Rat)) * (q + (j : Rat) + 1) < nu * (nu + 1)
        · exact hlt2
        · have := Rat.mul_nonneg (by grind : 0 ≤ (q + (j : Rat)) * (q + (j : Rat) + 1) - nu * (nu + 1))
            (Rat.le_of_lt hB02_pos)
          grind
      · have hnonpos : g * drho * L - B0 * B0 * ((q + (j : Rat)) * (q + (j : Rat) + 1)) ≤ 0 := by grind
        have hinv_pos : 0 < ((q + (j : Rat)) * (q + (j : Rat) + 1))⁻¹ := Rat.inv_pos.mpr hden_pos
        have := Rat.mul_nonneg (by grind : 0 ≤ -(g * drho * L - B0 * B0 * ((q + (j : Rat)) * (q + (j : Rat) + 1))))
          (Rat.le_of_lt hinv_pos)
        rw [Rat.div_def] at hpos
        grind
  · intro j
    unfold bCritSq
    have hj_nonneg : (0 : Rat) ≤ (j : Rat) := by exact_mod_cast Nat.zero_le j
    have hd1 : 0 < (q + (j : Rat)) * (q + (j : Rat) + 1) :=
      Rat.mul_pos (by grind) (by grind)
    have hcast : ((j + 1 : Nat) : Rat) = (j : Rat) + 1 := by simp
    rw [hcast]
    have hd_lt : (q + (j : Rat)) * (q + (j : Rat) + 1) <
        (q + ((j : Rat) + 1)) * (q + ((j : Rat) + 1) + 1) := by
      have h1 : 0 < q + (j : Rat) + 1 := by grind
      grind
    exact div_lt_div_of_pos_left_rat hnum_pos hd1 hd_lt

theorem rt_nonboussinesq_sandwich
    (A rho0 M M0 Wneg s2 U k Bcrit2 B0 : Rat)
    (hA : 0 < A ∧ A < 1)
    (hrho0 : 0 < rho0)
    (hM0 : 0 < M0)
    (hM_lo : (1 - A) * M0 ≤ M)
    (hM_hi : M ≤ (1 + A) * M0)
    (hW : 0 < Wneg)
    (hs2 : s2 = Wneg / M)
    (hU : U = Wneg / M0)
    (hk : 0 < k) :
    U / (1 + A) ≤ s2 ∧
    s2 ≤ U / (1 - A) ∧
    (0 < bousSq k Bcrit2 B0 rho0 ↔ B0 * B0 < Bcrit2) := by
  have h1mA : 0 < 1 - A := by grind
  have h1pA : 0 < 1 + A := by grind
  have hM_pos : 0 < M := by
    have := Rat.mul_pos h1mA hM0
    grind
  have hdiv_1pA : U / (1 + A) = Wneg / ((1 + A) * M0) := by
    rw [hU, Rat.div_def, Rat.div_def, Rat.div_def]
    have hne1 : M0 ≠ 0 := by grind
    have hne2 : 1 + A ≠ 0 := by grind
    have hinv : ((1 + A) * M0)⁻¹ = M0⁻¹ * (1 + A)⁻¹ := by
      have ha : ((1 + A) * M0) * (M0⁻¹ * (1 + A)⁻¹) = 1 := by
        calc ((1 + A) * M0) * (M0⁻¹ * (1 + A)⁻¹)
            = (1 + A) * (M0 * M0⁻¹) * (1 + A)⁻¹ := by grind
          _ = (1 + A) * 1 * (1 + A)⁻¹ := by rw [Rat.mul_inv_cancel M0 hne1]
          _ = (1 + A) * (1 + A)⁻¹ := by grind
          _ = 1 := Rat.mul_inv_cancel (1 + A) hne2
      have hb : ((1 + A) * M0) * ((1 + A) * M0)⁻¹ = 1 :=
        Rat.mul_inv_cancel ((1 + A) * M0) (by grind : (1 + A) * M0 ≠ 0)
      have hne12 : (1 + A) * M0 ≠ 0 := by grind
      calc ((1 + A) * M0)⁻¹
          = (((1 + A) * M0) * (M0⁻¹ * (1 + A)⁻¹)) * ((1 + A) * M0)⁻¹ := by rw [ha]; grind
        _ = (M0⁻¹ * (1 + A)⁻¹) * (((1 + A) * M0) * ((1 + A) * M0)⁻¹) := by grind
        _ = M0⁻¹ * (1 + A)⁻¹ := by rw [hb]; grind
    rw [hinv]; grind
  have hdiv_1mA : U / (1 - A) = Wneg / ((1 - A) * M0) := by
    rw [hU, Rat.div_def, Rat.div_def, Rat.div_def]
    have hne1 : M0 ≠ 0 := by grind
    have hne2 : 1 - A ≠ 0 := by grind
    have hinv : ((1 - A) * M0)⁻¹ = M0⁻¹ * (1 - A)⁻¹ := by
      have ha : ((1 - A) * M0) * (M0⁻¹ * (1 - A)⁻¹) = 1 := by
        calc ((1 - A) * M0) * (M0⁻¹ * (1 - A)⁻¹)
            = (1 - A) * (M0 * M0⁻¹) * (1 - A)⁻¹ := by grind
          _ = (1 - A) * 1 * (1 - A)⁻¹ := by rw [Rat.mul_inv_cancel M0 hne1]
          _ = (1 - A) * (1 - A)⁻¹ := by grind
          _ = 1 := Rat.mul_inv_cancel (1 - A) hne2
      have hb : ((1 - A) * M0) * ((1 - A) * M0)⁻¹ = 1 :=
        Rat.mul_inv_cancel ((1 - A) * M0) (by grind : (1 - A) * M0 ≠ 0)
      calc ((1 - A) * M0)⁻¹
          = (((1 - A) * M0) * (M0⁻¹ * (1 - A)⁻¹)) * ((1 - A) * M0)⁻¹ := by rw [ha]; grind
        _ = (M0⁻¹ * (1 - A)⁻¹) * (((1 - A) * M0) * ((1 - A) * M0)⁻¹) := by grind
        _ = M0⁻¹ * (1 - A)⁻¹ := by rw [hb]; grind
    rw [hinv]; grind
  refine ⟨?_, ?_, ?_⟩
  · rw [hdiv_1pA, hs2]
    exact div_le_div_of_pos_left_rat hW hM_pos hM_hi
  · rw [hdiv_1mA, hs2]
    exact div_le_div_of_pos_left_rat hW (Rat.mul_pos h1mA hM0) hM_lo
  · unfold bousSq
    have hk2 : 0 < k * k := Rat.mul_pos hk hk
    have hinv : 0 < rho0⁻¹ := Rat.inv_pos.mpr hrho0
    constructor
    · intro hpos
      rw [Rat.div_def] at hpos
      by_cases hlt : B0 * B0 < Bcrit2
      · exact hlt
      · have hle : Bcrit2 - B0 * B0 ≤ 0 := by grind
        have h1 : k * k * (Bcrit2 - B0 * B0) ≤ 0 := by
          have := Rat.mul_nonneg (Rat.le_of_lt hk2) (by grind : 0 ≤ -(Bcrit2 - B0 * B0))
          grind
        have h2 : k * k * (Bcrit2 - B0 * B0) * rho0⁻¹ ≤ 0 := by
          have := Rat.mul_nonneg (by grind : 0 ≤ -(k * k * (Bcrit2 - B0 * B0))) (Rat.le_of_lt hinv)
          grind
        grind
    · intro hlt
      exact div_pos_rat (Rat.mul_pos hk2 (by grind : 0 < Bcrit2 - B0 * B0)) hrho0

theorem rt_boussinesq_and_sharp_limits
    (g drho L B0 k nu A rho0 s2hat Uhat : Rat)
    (hg : 0 < g)
    (hdrho : 0 < drho)
    (hL : 0 < L)
    (hB0 : 0 < B0)
    (hk : 0 < k)
    (hnu_pos : 0 < nu)
    (hnu_eq : nu * (nu + 1) = g * drho * L / (B0 * B0))
    (hA : 0 < A ∧ A < 1)
    (_hrho0 : drho = A * rho0)
    (hUhat : 0 < Uhat)
    (hs_lo : Uhat / (1 + A) ≤ s2hat)
    (hs_hi : s2hat ≤ Uhat / (1 - A)) :
    (s2hat - Uhat ≤ (A / (1 - A)) * Uhat ∧ Uhat - s2hat ≤ (A / (1 - A)) * Uhat) ∧
    (nu / L = (g * drho / (B0 * B0)) / (1 + nu) ∧
      nu / L < g * drho / (B0 * B0) ∧
      g * drho / (B0 * B0) - nu / L < (g * drho / (B0 * B0)) * (g * drho / (B0 * B0)) * L) ∧
    (bCritSq g drho L (k * L) 0 = (g * drho / k) / (1 + k * L) ∧
      0 < g * drho / k - bCritSq g drho L (k * L) 0 ∧
      g * drho / k - bCritSq g drho L (k * L) 0 < g * drho * L) ∧
    (∀ j : Nat, 1 ≤ j → bCritSq g drho L (k * L) j < g * drho * L / 2) := by
  have h1mA : 0 < 1 - A := by grind
  have h1pA : 0 < 1 + A := by grind
  have hB02 : 0 < B0 * B0 := Rat.mul_pos hB0 hB0
  have hkc_pos : 0 < g * drho / (B0 * B0) := div_pos_rat (Rat.mul_pos hg hdrho) hB02
  refine ⟨?_, ?_, ?_, ?_⟩
  · have hhi_diff : Uhat / (1 - A) - Uhat = (A / (1 - A)) * Uhat := by
      have hne : 1 - A ≠ 0 := by grind
      have h1 : (Uhat / (1 - A)) * (1 - A) = Uhat := Rat.div_mul_cancel hne
      have h2 : (A / (1 - A)) * (1 - A) = A := Rat.div_mul_cancel hne
      have hmul : (Uhat / (1 - A) - Uhat - (A / (1 - A)) * Uhat) * (1 - A) = 0 := by grind
      by_cases heq : Uhat / (1 - A) - Uhat = (A / (1 - A)) * Uhat
      · exact heq
      · exact absurd hmul (rat_mul_ne_zero (by grind) hne)
    have hlo_diff : Uhat - Uhat / (1 + A) = (A / (1 + A)) * Uhat := by
      have hne : 1 + A ≠ 0 := by grind
      have h1 : (Uhat / (1 + A)) * (1 + A) = Uhat := Rat.div_mul_cancel hne
      have h2 : (A / (1 + A)) * (1 + A) = A := Rat.div_mul_cancel hne
      have hmul : (Uhat - Uhat / (1 + A) - (A / (1 + A)) * Uhat) * (1 + A) = 0 := by grind
      by_cases heq : Uhat - Uhat / (1 + A) = (A / (1 + A)) * Uhat
      · exact heq
      · exact absurd hmul (rat_mul_ne_zero (by grind) hne)
    have hA_comp : A / (1 + A) ≤ A / (1 - A) :=
      div_le_div_of_pos_left_rat hA.1 h1mA (by grind : 1 - A ≤ 1 + A)
    have hU_nonneg : 0 ≤ Uhat := Rat.le_of_lt hUhat
    have hAU_le : (A / (1 + A)) * Uhat ≤ (A / (1 - A)) * Uhat := by
      have := Rat.mul_nonneg (by grind : 0 ≤ A / (1 - A) - A / (1 + A)) hU_nonneg
      grind
    refine ⟨by grind, by grind⟩
  · have hkc_eq : nu / L = (g * drho / (B0 * B0)) / (1 + nu) := by
      have hL_ne : L ≠ 0 := by grind
      have h1pnu_ne : 1 + nu ≠ 0 := by grind
      have hB02_ne : B0 * B0 ≠ 0 := by grind
      have h1 : (nu / L) * L = nu := Rat.div_mul_cancel hL_ne
      have h2 : ((g * drho / (B0 * B0)) / (1 + nu)) * (1 + nu) = g * drho / (B0 * B0) :=
        Rat.div_mul_cancel h1pnu_ne
      have h3 : (g * drho / (B0 * B0)) * (B0 * B0) = g * drho := Rat.div_mul_cancel hB02_ne
      have h4 : (g * drho * L / (B0 * B0)) * (B0 * B0) = g * drho * L := Rat.div_mul_cancel hB02_ne
      have hnu_kc : nu * (nu + 1) = (g * drho / (B0 * B0)) * L := by
        have hmul : (nu * (nu + 1) - (g * drho / (B0 * B0)) * L) * (B0 * B0) = 0 := by
          rw [hnu_eq]; grind
        by_cases heq : nu * (nu + 1) = (g * drho / (B0 * B0)) * L
        · exact heq
        · exact absurd hmul (rat_mul_ne_zero (by grind) hB02_ne)
      have hmul : (nu / L - (g * drho / (B0 * B0)) / (1 + nu)) * (L * (1 + nu)) = 0 := by
        calc (nu / L - (g * drho / (B0 * B0)) / (1 + nu)) * (L * (1 + nu))
            = ((nu / L) * L) * (1 + nu) - ((g * drho / (B0 * B0)) / (1 + nu)) * (1 + nu) * L := by grind
          _ = nu * (1 + nu) - (g * drho / (B0 * B0)) * L := by rw [h1, h2]
          _ = 0 := by grind
      by_cases heq : nu / L = (g * drho / (B0 * B0)) / (1 + nu)
      · exact heq
      · exact absurd hmul (rat_mul_ne_zero (by grind) (by grind : L * (1 + nu) ≠ 0))
    have hlt_kc : nu / L < g * drho / (B0 * B0) := by
      rw [hkc_eq]
      have hdiv1 : (g * drho / (B0 * B0)) / (1 : Rat) = g * drho / (B0 * B0) := by grind
      calc (g * drho / (B0 * B0)) / (1 + nu)
          < (g * drho / (B0 * B0)) / (1 : Rat) := div_lt_div_of_pos_left_rat hkc_pos (by grind) (by grind)
        _ = g * drho / (B0 * B0) := hdiv1
    have hnu_lt_kcL : nu < (g * drho / (B0 * B0)) * L := by
      have h1 := Rat.mul_pos (by grind : 0 < g * drho / (B0 * B0) - nu / L) hL
      have h2 : (nu / L) * L = nu := Rat.div_mul_cancel (by grind)
      grind
    have hdiff_eq : g * drho / (B0 * B0) - nu / L = (g * drho / (B0 * B0)) * nu / (1 + nu) := by
      rw [hkc_eq]
      have hne : 1 + nu ≠ 0 := by grind
      have h1 : ((g * drho / (B0 * B0)) / (1 + nu)) * (1 + nu) = g * drho / (B0 * B0) :=
        Rat.div_mul_cancel hne
      have h2 : (((g * drho / (B0 * B0)) * nu) / (1 + nu)) * (1 + nu) = (g * drho / (B0 * B0)) * nu :=
        Rat.div_mul_cancel hne
      have hmul : (g * drho / (B0 * B0) - (g * drho / (B0 * B0)) / (1 + nu) -
          (g * drho / (B0 * B0)) * nu / (1 + nu)) * (1 + nu) = 0 := by grind
      by_cases heq : g * drho / (B0 * B0) - (g * drho / (B0 * B0)) / (1 + nu) =
          (g * drho / (B0 * B0)) * nu / (1 + nu)
      · exact heq
      · exact absurd hmul (rat_mul_ne_zero (by grind) hne)
    have herr_lt : g * drho / (B0 * B0) - nu / L < (g * drho / (B0 * B0)) * (g * drho / (B0 * B0)) * L := by
      rw [hdiff_eq]
      have hnum_lt : (g * drho / (B0 * B0)) * nu < (g * drho / (B0 * B0)) * ((g * drho / (B0 * B0)) * L) := by
        have := Rat.mul_pos hkc_pos (by grind : 0 < (g * drho / (B0 * B0)) * L - nu)
        grind
      have hdiv_lt : (g * drho / (B0 * B0)) * nu / (1 + nu) < (g * drho / (B0 * B0)) * nu := by
        have hpos_n : 0 < (g * drho / (B0 * B0)) * nu := Rat.mul_pos hkc_pos hnu_pos
        have h1 := div_lt_div_of_pos_left_rat hpos_n (by grind : (0 : Rat) < 1) (by grind : (1 : Rat) < 1 + nu)
        have hdiv1 : ((g * drho / (B0 * B0)) * nu) / (1 : Rat) = (g * drho / (B0 * B0)) * nu := by grind
        rw [hdiv1] at h1
        exact h1
      grind
    exact ⟨hkc_eq, hlt_kc, herr_lt⟩
  · have hq_pos : 0 < k * L := Rat.mul_pos hk hL
    have hk_ne : k ≠ 0 := by grind
    have hL_ne : L ≠ 0 := by grind
    have h1pkL_ne : 1 + k * L ≠ 0 := by grind
    have hbc0 : bCritSq g drho L (k * L) 0 = (g * drho / k) / (1 + k * L) := by
      unfold bCritSq
      have h0 : ((0 : Nat) : Rat) = 0 := by rfl
      rw [h0]
      have hd_ne : (k * L + 0) * (k * L + 0 + 1) ≠ 0 := by grind
      have h1 : (g * drho * L / ((k * L + 0) * (k * L + 0 + 1))) * ((k * L + 0) * (k * L + 0 + 1)) = g * drho * L :=
        Rat.div_mul_cancel hd_ne
      have h2 : ((g * drho / k) / (1 + k * L)) * (1 + k * L) = g * drho / k :=
        Rat.div_mul_cancel h1pkL_ne
      have h3 : (g * drho / k) * k = g * drho := Rat.div_mul_cancel hk_ne
      have hmul : (g * drho * L / ((k * L + 0) * (k * L + 0 + 1)) - (g * drho / k) / (1 + k * L)) *
          ((k * L) * (1 + k * L)) = 0 := by
        calc (g * drho * L / ((k * L + 0) * (k * L + 0 + 1)) - (g * drho / k) / (1 + k * L)) *
              ((k * L) * (1 + k * L))
            = (g * drho * L / ((k * L + 0) * (k * L + 0 + 1))) * ((k * L + 0) * (k * L + 0 + 1)) -
                ((g * drho / k) / (1 + k * L)) * (1 + k * L) * k * L := by grind
          _ = g * drho * L - (g * drho / k) * k * L := by rw [h1, h2]
          _ = g * drho * L - g * drho * L := by rw [h3]
          _ = 0 := by grind
      by_cases heq : g * drho * L / ((k * L + 0) * (k * L + 0 + 1)) = (g * drho / k) / (1 + k * L)
      · exact heq
      · exact absurd hmul (rat_mul_ne_zero (by grind) (by grind : (k * L) * (1 + k * L) ≠ 0))
    have hgd_k : 0 < g * drho / k := div_pos_rat (Rat.mul_pos hg hdrho) hk
    have hlt0 : bCritSq g drho L (k * L) 0 < g * drho / k := by
      rw [hbc0]
      have h1 := div_lt_div_of_pos_left_rat hgd_k (by grind : (0 : Rat) < 1) (by grind : (1 : Rat) < 1 + k * L)
      have hdiv1 : (g * drho / k) / (1 : Rat) = g * drho / k := by grind
      rw [hdiv1] at h1
      exact h1
    have herr0 : g * drho / k - bCritSq g drho L (k * L) 0 < g * drho * L := by
      rw [hbc0]
      have hdiff : g * drho / k - (g * drho / k) / (1 + k * L) =
          (g * drho * L) / (1 + k * L) := by
        have h1 : ((g * drho / k) / (1 + k * L)) * (1 + k * L) = g * drho / k :=
          Rat.div_mul_cancel h1pkL_ne
        have h2 : ((g * drho * L) / (1 + k * L)) * (1 + k * L) = g * drho * L :=
          Rat.div_mul_cancel h1pkL_ne
        have h3 : (g * drho / k) * k = g * drho := Rat.div_mul_cancel hk_ne
        have hmul : (g * drho / k - (g * drho / k) / (1 + k * L) - (g * drho * L) / (1 + k * L)) *
            (1 + k * L) = 0 := by
          calc (g * drho / k - (g * drho / k) / (1 + k * L) - (g * drho * L) / (1 + k * L)) * (1 + k * L)
              = (g * drho / k) * (1 + k * L) - ((g * drho / k) / (1 + k * L)) * (1 + k * L) -
                  ((g * drho * L) / (1 + k * L)) * (1 + k * L) := by grind
            _ = (g * drho / k) * (k * L) - g * drho * L := by rw [h1, h2]; grind
            _ = ((g * drho / k) * k) * L - g * drho * L := by grind
            _ = 0 := by rw [h3]; grind
        by_cases heq : g * drho / k - (g * drho / k) / (1 + k * L) = (g * drho * L) / (1 + k * L)
        · exact heq
        · exact absurd hmul (rat_mul_ne_zero (by grind) h1pkL_ne)
      rw [hdiff]
      have hgdl : 0 < g * drho * L := Rat.mul_pos (Rat.mul_pos hg hdrho) hL
      have h1 := div_lt_div_of_pos_left_rat hgdl (by grind : (0 : Rat) < 1) (by grind : (1 : Rat) < 1 + k * L)
      have hdiv1 : (g * drho * L) / (1 : Rat) = g * drho * L := by grind
      rw [hdiv1] at h1
      exact h1
    exact ⟨hbc0, by grind, herr0⟩
  · intro j hj
    unfold bCritSq
    have hq_pos : 0 < k * L := Rat.mul_pos hk hL
    have hj_ge1 : (1 : Rat) ≤ (j : Rat) := by exact_mod_cast hj
    have hd_gt2 : (2 : Rat) < (k * L + (j : Rat)) * (k * L + (j : Rat) + 1) := by
      have ha : 0 < k * L + (j : Rat) - 1 := by grind
      have hb : 0 < k * L + (j : Rat) + 2 := by grind
      have hpos := Rat.mul_pos ha hb
      have heq : (k * L + (j : Rat)) * (k * L + (j : Rat) + 1) =
          (k * L + (j : Rat) - 1) * (k * L + (j : Rat) + 2) + 2 := by grind
      grind
    have hgdl : 0 < g * drho * L := Rat.mul_pos (Rat.mul_pos hg hdrho) hL
    exact div_lt_div_of_pos_left_rat hgdl (by grind : (0 : Rat) < 2) hd_gt2

end MhdRtTanh
