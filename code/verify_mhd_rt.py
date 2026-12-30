#!/usr/bin/env python3
"""
Fast deterministic Python checks (exact fractions + boundary scan + sabotage)
for 2D Non-Boussinesq MHD Rayleigh-Taylor instability with rho(y) = rho_0 (1 + A tanh(y/L)).
"""
import argparse
from fractions import Fraction
import math


def run_exact_rational():
    print("=== Exact Rational Verification (fractions.Fraction) ===")
    # Test integer-nu exact Poeschl-Teller identities: nu = 3 => c = 12
    # Parameters: L = 3, rho0 = 2, A = 1/2 => Drho = 1, g = 4, B0 = 1 => c = 4*1*3/1 = 12 = 3*4
    L = Fraction(3)
    rho0 = Fraction(2)
    A = Fraction(1, 2)
    Drho = A * rho0
    g = Fraction(4)
    B0 = Fraction(1)
    nu = Fraction(3)
    assert nu * (nu + 1) == g * Drho * L / (B0 * B0)
    # Test k = 1/3 => q = 1 => nu - q = 2 => exact N_RT = 2 (j=0, 1; j=2 is neutral threshold!)
    k = Fraction(1, 3)
    q = k * L
    assert q == 1
    assert nu - q == 2
    n_rt = math.ceil(nu - q)
    assert n_rt == 2
    for j in range(4):
        Bcrit2 = g * Drho * L / ((q + j) * (q + j + 1))
        if j < n_rt:
            assert B0 * B0 < Bcrit2
            Uj = k * k * (Bcrit2 - B0 * B0) / rho0
            assert Uj > 0
            assert Uj / (1 + A) < Uj < Uj / (1 - A)
            print(f"  Exact rational mode j={j}: Bcrit2={Bcrit2} > B0^2={B0*B0}, Uj={Uj}, sandwich=[{Uj/(1+A)}, {Uj/(1-A)}]")
        else:
            assert Bcrit2 <= B0 * B0
            print(f"  Exact rational mode j={j}: Bcrit2={Bcrit2} <= B0^2={B0*B0} (neutral/stable)")

    # Verify analytic Darboux rational identities at rational points
    for nu_r in [Fraction(3, 2), Fraction(7, 3)]:
        for t_r in [Fraction(3, 5), Fraction(-4, 5)]:
            s2_r = 1 - t_r * t_r
            w, w1, w2 = Fraction(5, 4), Fraction(-2, 3), Fraction(7, 5)
            asaw = -(w2 + nu_r * s2_r * w + nu_r * t_r * w1) + nu_r * t_r * (w1 + nu_r * t_r * w)
            tnu = -w2 - nu_r * (nu_r + 1) * s2_r * w + nu_r * nu_r * w
            assert asaw == tnu
            a_asw = (-w2 + nu_r * s2_r * w + nu_r * t_r * w1) + nu_r * t_r * (-w1 + nu_r * t_r * w)
            tnum1 = -w2 - nu_r * (nu_r - 1) * s2_r * w + nu_r * nu_r * w
            assert a_asw == tnum1
    print("EXACT RATIONAL CHECKS: PASS")


def run_boundary_scan():
    import mpmath as mp
    print("=== Adversarial Boundary-Hypothesis Scan ===")
    mp.mp.dps = 50
    # 1. Integer nu - q boundary (neutral mode j = nu - q excluded)
    nu = mp.mpf(3); q = mp.mpf(1)
    assert int(mp.ceil(nu - q)) == 2  # j=2 has E_2 = -(3-2)^2 = -1 = -q^2 (neutral, s^2=0)
    # 2. Near-A=1 extreme non-Boussinesq limit A = 0.999
    A = mp.mpf("0.999"); rho0 = mp.mpf("1.36") / A
    c = mp.mpf("9.0") * (A * rho0) * mp.mpf("2.5") / (mp.mpf("1.5")**2)
    nu_val = (-1 + mp.sqrt(1 + 4 * c)) / 2
    assert int(mp.ceil(nu_val - mp.mpf("0.6") * mp.mpf("2.5"))) == 2
    # 3. Near-A=0+ Boussinesq limit A = 1e-6 at fixed Drho = 1.36
    A_sm = mp.mpf("1e-6"); rho0_sm = mp.mpf("1.36") / A_sm
    c_sm = mp.mpf("9.0") * (A_sm * rho0_sm) * mp.mpf("2.5") / (mp.mpf("1.5")**2)
    assert abs(c_sm - c) < mp.mpf("1e-45")
    # 4. Small-L Chandrasekhar limit L = 1e-6
    L_sm = mp.mpf("1e-6")
    c_L = mp.mpf("9.0") * mp.mpf("1.36") * L_sm / (mp.mpf("1.5")**2)
    nu_L = (-1 + mp.sqrt(1 + 4 * c_L)) / 2
    kc_L = nu_L / L_sm
    kc_ch = mp.mpf("9.0") * mp.mpf("1.36") / (mp.mpf("1.5")**2)
    assert 0 < kc_ch - kc_L < (kc_ch**2) * L_sm
    print(f"  Integer threshold nu-q=2 => N_RT=2 (neutral j=2 excluded): PASS")
    print(f"  Extreme A=0.999 & A=1e-6 Atwood invariance: PASS")
    print(f"  Small-L=1e-6 Chandrasekhar cutoff err={mp.nstr(kc_ch - kc_L, 6)} < kc_Ch^2*L: PASS")
    print("BOUNDARY SCAN: PASS")


def run_sabotage():
    print("=== Fast Sabotage Controls ===")
    L = Fraction(3); rho0 = Fraction(2); A = Fraction(1, 2); Drho = A * rho0
    g = Fraction(4); B0 = Fraction(1); k = Fraction(1, 3); q = k * L; nu = Fraction(3)
    n_rt = math.ceil(nu - q)
    assert n_rt == 2
    print("FAST CONTROL: PASS (N_RT=2)")

    # Mutant: drop 1/L => nu_bad*(nu_bad+1) = g*Drho/B0^2 = 4 < 12
    c_bad = g * Drho / (B0 * B0)
    assert c_bad != nu * (nu + 1)
    print("FAST MUTANT 1 (missing_1_over_L): REJECTED")

    # Mutant: include neutral endpoint j=2 in unstable set
    Bcrit2_2 = g * Drho * L / ((q + 2) * (q + 3))
    assert not (B0 * B0 < Bcrit2_2)
    print("FAST MUTANT 2 (neutral_endpoint_included): REJECTED")
    print("FAST SABOTAGE: PASS")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exact", action="store_true")
    ap.add_argument("--scan", action="store_true")
    ap.add_argument("--sabotage", action="store_true")
    args = ap.parse_args()
    if args.exact:
        run_exact_rational()
    if args.scan:
        run_boundary_scan()
    if args.sabotage:
        run_sabotage()
    if not any([args.exact, args.scan, args.sabotage]):
        run_exact_rational()
        run_boundary_scan()
        run_sabotage()


if __name__ == "__main__":
    main()
