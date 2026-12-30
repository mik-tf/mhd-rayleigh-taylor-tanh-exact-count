/-!
Shared rational definitions for the 2D non-Boussinesq MHD Rayleigh-Taylor
instability with continuous tanh(y/L) density profile.
-/
namespace MhdRtTanh

/-- Pointwise Darboux operator A_nu w = w' + nu * t * w, where t = tanh(y/L). -/
def darbxA (nu t w w1 : Rat) : Rat :=
  w1 + nu * t * w

/-- Pointwise adjoint Darboux operator A_nu^* w = -w' + nu * t * w. -/
def darbxAs (nu t w w1 : Rat) : Rat :=
  -w1 + nu * t * w

/-- Pointwise composition A_nu^* (A_nu w) using t' = s^2 and s = sech(y/L). -/
def darbxAsA (nu t s w w1 w2 : Rat) : Rat :=
  -(w2 + nu * (s * s) * w + nu * t * w1) + nu * t * (w1 + nu * t * w)

/-- Pointwise composition A_nu (A_nu^* w) using t' = s^2. -/
def darbxAAs (nu t s w w1 w2 : Rat) : Rat :=
  (-w2 + nu * (s * s) * w + nu * t * w1) + nu * t * (-w1 + nu * t * w)

/-- Exact positive ceiling max(0, ceil(x)) on Rat. -/
def ratCeilPos (x : Rat) : Nat :=
  if x ≤ 0 then 0
  else ((x.num + (x.den : Int) - 1) / (x.den : Int)).toNat

/-- Exact Poschl-Teller instability count N_RT = max(0, ceil(nu - q)). -/
def ptCount (nu q : Rat) : Nat :=
  ratCeilPos (nu - q)

/-- Exact critical magnetic field squared B_{crit, j}^2 = g * Drho * L / ((q+j)(q+j+1)). -/
def bCritSq (g drho L q : Rat) (j : Nat) : Rat :=
  g * drho * L / ((q + (j : Rat)) * (q + (j : Rat) + 1))

/-- Exact Boussinesq growth-rate benchmark U_j = k^2 * (B_{crit, j}^2 - B_0^2) / rho_0. -/
def bousSq (k Bcrit2 B0 rho0 : Rat) : Rat :=
  k * k * (Bcrit2 - B0 * B0) / rho0

end MhdRtTanh
