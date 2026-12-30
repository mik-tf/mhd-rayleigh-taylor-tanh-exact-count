/-!
Compact statement-audit boundary (`MT-434`) for:
2D Non-Boussinesq MHD Rayleigh-Taylor Instability with Continuous tanh(y/L)
Density Profile: Exact Instability Count and Growth-Rate Sandwich.
-/
namespace MhdRtTanh

def darbxA (nu t w w1 : Rat) : Rat :=
  w1 + nu * t * w

def darbxAs (nu t w w1 : Rat) : Rat :=
  -w1 + nu * t * w

def darbxAsA (nu t s w w1 w2 : Rat) : Rat :=
  -(w2 + nu * (s * s) * w + nu * t * w1) + nu * t * (w1 + nu * t * w)

def darbxAAs (nu t s w w1 w2 : Rat) : Rat :=
  (-w2 + nu * (s * s) * w + nu * t * w1) + nu * t * (-w1 + nu * t * w)

def ratCeilPos (x : Rat) : Nat :=
  if x ≤ 0 then 0
  else ((x.num + (x.den : Int) - 1) / (x.den : Int)).toNat

def ptCount (nu q : Rat) : Nat :=
  ratCeilPos (nu - q)

def bCritSq (g drho L q : Rat) (j : Nat) : Rat :=
  g * drho * L / ((q + (j : Rat)) * (q + (j : Rat) + 1))

def bousSq (k Bcrit2 B0 rho0 : Rat) : Rat :=
  k * k * (Bcrit2 - B0 * B0) / rho0

theorem pt_factorization_step
    (nu t s w w1 w2 : Rat)
    (hts : t * t + s * s = 1) :
    darbxAsA nu t s w w1 w2 = -w2 - nu * (nu + 1) * (s * s) * w + nu * nu * w ∧
    darbxAAs nu t s w w1 w2 = -w2 - nu * (nu - 1) * (s * s) * w + nu * nu * w ∧
    (w1 = -(nu * t * w) → w2 = -(nu * (s * s) * w) + nu * nu * (t * t) * w →
      darbxA nu t w w1 = 0 ∧ -w2 - nu * (nu + 1) * (s * s) * w = -(nu * nu * w)) := by
  sorry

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
  sorry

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
  sorry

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
  sorry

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
  sorry

end MhdRtTanh
