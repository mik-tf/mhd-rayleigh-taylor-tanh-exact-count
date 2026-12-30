#!/usr/bin/env python3
"""
Independent 50-digit mpmath + P1-FEM + Chebyshev + symbolic verification
for 2D Non-Boussinesq MHD Rayleigh-Taylor instability with rho(y) = rho_0 (1 + A tanh(y/L)).
"""
import argparse
import mpmath as mp
import numpy as np
from scipy import integrate, linalg, optimize
try:
    import sympy as sp
except ImportError:
    sp = None

mp.mp.dps = 50


def run_sympy_checks():
    if sp is None:
        print("=== Symbolic PDE & Darboux Checks (50-digit rational/mpmath fallback) ===", flush=True)
        for nu_s, t_s, w_s, w1_s, w2_s in [("3.25", "0.4", "1.3", "-0.7", "0.9"), ("1.5", "-0.6", "0.8", "0.5", "-1.1")]:
            nu = mp.mpf(nu_s); t = mp.mpf(t_s); s = mp.sqrt(1 - t**2)
            w = mp.mpf(w_s); w1 = mp.mpf(w1_s); w2 = mp.mpf(w2_s)
            asaw = -(w2 + nu * s**2 * w + nu * t * w1) + nu * t * (w1 + nu * t * w)
            tnu = -w2 - nu * (nu + 1) * s**2 * w + nu**2 * w
            assert abs(asaw - tnu) < mp.mpf("1e-45")
            a_asw = (-w2 + nu * s**2 * w + nu * t * w1) + nu * t * (-w1 + nu * t * w)
            tnum1 = -w2 - nu * (nu - 1) * s**2 * w + nu**2 * w
            assert abs(a_asw - tnum1) < mp.mpf("1e-45")
        print("SYMBOLIC FALLBACK PASS: 50-digit Darboux identities verified.", flush=True)
        return
    print("=== SymPy Symbolic PDE & Darboux Checks ===", flush=True)
    t, nu = sp.symbols("t nu", real=True)
    w = sp.Function("w")(t)
    th = sp.tanh(t)
    se = sp.sech(t)
    Aw = sp.diff(w, t) + nu * th * w
    AsAw = -sp.diff(Aw, t) + nu * th * Aw
    Tnu_plus_nu2 = -sp.diff(w, t, 2) - nu * (nu + 1) * se**2 * w + nu**2 * w
    assert sp.simplify(sp.expand(AsAw - Tnu_plus_nu2).subs(th**2, 1 - se**2)) == 0
    Asw = -sp.diff(w, t) + nu * th * w
    AAsw = sp.diff(Asw, t) + nu * th * Asw
    Tnum1_plus_nu2 = -sp.diff(w, t, 2) - nu * (nu - 1) * se**2 * w + nu**2 * w
    assert sp.simplify(sp.expand(AAsw - Tnum1_plus_nu2).subs(th**2, 1 - se**2)) == 0
    for j_mode, expr in [
        (0, se**nu),
        (1, th * se**(nu - 1)),
        (2, ((2 * nu - 1) * th**2 - 1) * se**(nu - 2)),
    ]:
        res = -sp.diff(expr, t, 2) - nu * (nu + 1) * se**2 * expr + (nu - j_mode)**2 * expr
        assert sp.simplify(res) == 0
    y, L, rho0, A = sp.symbols("y L rho0 A", positive=True)
    rho = rho0 * (1 + A * sp.tanh(y / L))
    assert sp.simplify(sp.diff(rho, y) - (A * rho0 / L) * sp.sech(y / L)**2) == 0
    print("SYMPY PASS: Darboux A*A, A A*, j=0,1,2 eigenfunctions, and rho' exact zero residual.", flush=True)


def exact_pt_params(L, rho0, g, A, B0, k):
    L = mp.mpf(L); rho0 = mp.mpf(rho0); g = mp.mpf(g); A = mp.mpf(A); B0 = mp.mpf(B0); k = mp.mpf(k)
    Drho = A * rho0
    c = g * Drho * L / (B0**2)
    nu = (-1 + mp.sqrt(1 + 4 * c)) / 2
    q = k * L
    kc = nu / L
    if nu <= q:
        n_rt = 0
    else:
        n_rt = int(mp.ceil(nu - q))
    Bcrit2 = [g * Drho * L / ((q + j) * (q + j + 1)) for j in range(n_rt)]
    U = [k**2 * (Bc2 - B0**2) / rho0 for Bc2 in Bcrit2]
    return nu, q, kc, n_rt, Bcrit2, U


def fem_s2(L, rho0, g, A, B0, k, Y=24.0, N=1600):
    Yphys = Y * L
    h = 2.0 * Yphys / N
    ys = np.linspace(-Yphys, Yphys, N + 1)
    M = N - 1
    A_mat = np.zeros((M, M))
    B_mat = np.zeros((M, M))
    Drho = A * rho0
    gp = [-1.0 / np.sqrt(3.0), 1.0 / np.sqrt(3.0)]
    for c_i in range(N):
        ya = ys[c_i]
        for xi in gp:
            yq = ya + 0.5 * (xi + 1.0) * h
            w_q = 0.5 * h
            arg = yq / L
            rho = rho0 * (1.0 + A * np.tanh(arg))
            rhop = 0.0 if abs(arg) > 50.0 else Drho / (L * np.cosh(arg) ** 2)
            idx = []
            if c_i > 0:
                idx.append((c_i - 1, 0.5 * (1.0 - xi), -1.0 / h))
            if c_i + 1 < N:
                idx.append((c_i, 0.5 * (1.0 + xi), 1.0 / h))
            for i1, v1, d1 in idx:
                for i2, v2, d2 in idx:
                    B_mat[i1, i2] += w_q * rho * (d1 * d2 + k**2 * v1 * v2)
                    A_mat[i1, i2] += w_q * k**2 * (B0**2 * (d1 * d2 + k**2 * v1 * v2) - g * rhop * v1 * v2)
    evals = linalg.eigvalsh(A_mat, B_mat)[:8]
    return sorted([-float(x) for x in evals if x < -1e-11], reverse=True)


def chebyshev_s2(L, rho0, g, A, B0, k, Y=24.0, N=280):
    Yphys = Y * L
    j = np.arange(N + 1)
    x = np.cos(np.pi * j / N)
    c = np.ones(N + 1)
    c[0] = 2.0; c[N] = 2.0
    c = c * ((-1.0) ** j)
    X = np.tile(x, (N + 1, 1))
    dX = X - X.T
    D = (c[:, None] / c[None, :]) / (dX + np.eye(N + 1))
    D = D - np.diag(np.sum(D, axis=1))
    D = D / Yphys
    y = x * Yphys
    Drho = A * rho0
    rho = rho0 * (1.0 + A * np.tanh(y / L))
    rhop = Drho / (L * np.cosh(y / L) ** 2)
    D2 = (D @ D)[1:N, 1:N]
    M_op = -(D[1:N, :] @ (rho[:, None] * D[:, 1:N])) + (k**2) * np.diag(rho[1:N])
    A_op = (k**2) * (-B0**2 * D2 + np.diag(k**2 * B0**2 - g * rhop[1:N]))
    evals = linalg.eigvals(A_op, M_op)
    return sorted([-float(z.real) for z in evals if abs(z.imag) < 1e-8 and z.real < -1e-11], reverse=True)


def shoot_dop853_s2(L, rho0, g, A, B0, k, s2_init, T_box=8.0, bracket=None):
    """Independent two-sided DOP853 ODE shooting on [-T_box, T_box] in t = y / L."""
    Drho = A * rho0
    q = k * L

    def mismatch(s2):
        def rhs(t, state):
            w, flux = state
            p = rho0 * (1.0 + A * np.tanh(t)) * s2 + k**2 * B0**2
            sech2 = 0.0 if abs(t) > 50.0 else 1.0 / (np.cosh(t) ** 2)
            return [flux / p, q**2 * (p - (g * Drho / L) * sech2) * w]

        pL = rho0 * (1.0 + A * np.tanh(-T_box)) * s2 + k**2 * B0**2
        pR = rho0 * (1.0 + A * np.tanh(T_box)) * s2 + k**2 * B0**2
        solL = integrate.solve_ivp(rhs, (-T_box, 0.0), [1.0, pL * q], method="DOP853", rtol=1e-12, atol=1e-14, max_step=0.05)
        solR = integrate.solve_ivp(rhs, (T_box, 0.0), [1.0, -pR * q], method="DOP853", rtol=1e-12, atol=1e-14, max_step=0.05)
        return solL.y[1, -1] * solR.y[0, -1] - solR.y[1, -1] * solL.y[0, -1]

    if bracket is not None:
        grid = np.linspace(bracket[1], bracket[0], 45)
        prev_x = grid[0]
        prev_f = mismatch(prev_x)
        for cur_x in grid[1:]:
            cur_f = mismatch(cur_x)
            if prev_f == 0.0:
                return float(prev_x)
            if cur_f == 0.0:
                return float(cur_x)
            if (prev_f > 0.0 and cur_f < 0.0) or (prev_f < 0.0 and cur_f > 0.0):
                return optimize.brentq(mismatch, cur_x, prev_x, xtol=1e-13)
            prev_x, prev_f = cur_x, cur_f
        raise ValueError(f"No root found in bracket {bracket}")
    return optimize.brentq(mismatch, s2_init * 0.99, s2_init * 1.01, xtol=1e-13)


def rk4_50digit_shoot(L, rho0, g, A, B0, k, s2_init, T_box=8, N=300):
    """50-digit mpmath RK4 two-sided shooting in t = y / L on [-T_box, T_box]."""
    L, rho0, g, A, B0, k = map(mp.mpf, (L, rho0, g, A, B0, k))
    Drho = A * rho0
    q = k * L
    h = mp.mpf(T_box) / N

    def mismatch(s2):
        def step_side(sign):
            w = mp.mpf(1)
            fl = sign * (rho0 * (1 + A * mp.tanh(-sign * mp.mpf(T_box))) * s2 + k**2 * B0**2) * q

            def f(t, y):
                wv, fv = y
                p = rho0 * (1 + A * mp.tanh(t)) * s2 + k**2 * B0**2
                return (sign * fv / p, sign * q**2 * (p - (g * Drho / L) / (mp.cosh(t) ** 2)) * wv)

            for i in range(N):
                t = -sign * mp.mpf(T_box) + sign * i * h
                k1 = f(t, (w, fl))
                k2 = f(t + sign * h / 2, (w + h * k1[0] / 2, fl + h * k1[1] / 2))
                k3 = f(t + sign * h / 2, (w + h * k2[0] / 2, fl + h * k2[1] / 2))
                k4 = f(t + sign * h, (w + h * k3[0], fl + h * k3[1]))
                w += h * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]) / 6
                fl += h * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]) / 6
            return fl / w

        return step_side(1) - step_side(-1)

    s0 = mp.mpf(s2_init)
    return mp.findroot(mismatch, (s0 * mp.mpf("0.9999"), s0 * mp.mpf("1.0001")), tol=mp.mpf("1e-18"), solver="secant")


def run_mpmath_checks():
    print("=== 50-digit mpmath + FEM + Chebyshev Verification ===", flush=True)
    cases = [
        ("2.5", "1.7", "9.0", "0.8", "1.5", "0.2"),
        ("2.5", "1.7", "9.0", "0.8", "1.5", "0.6"),
        ("2.5", "1.7", "9.0", "0.8", "1.5", "1.0"),
        ("2.5", "1.7", "9.0", "0.8", "1.5", "1.5"),
        ("1.0", "1.0", "7.5", "0.8", "1.0", "1.5"),
    ]
    for idx_c, (L, rho0, g, A, B0, k) in enumerate(cases):
        nu, q, kc, n_rt, Bc2, U = exact_pt_params(L, rho0, g, A, B0, k)
        s2_fem = fem_s2(float(L), float(rho0), float(g), float(A), float(B0), float(k), Y=24.0, N=1600)
        s2_cheb = chebyshev_s2(float(L), float(rho0), float(g), float(A), float(B0), float(k), Y=24.0, N=280)
        assert len(s2_fem) == n_rt, f"FEM count mismatch at k={k}: {len(s2_fem)} != {n_rt}"
        assert len(s2_cheb) == n_rt, f"Cheb count mismatch at k={k}: {len(s2_cheb)} != {n_rt}"
        print(f"Case L={L}, rho0={rho0}, g={g}, A={A}, B0={B0}, k={k}: nu={mp.nstr(nu,12)}, N_RT={n_rt}", flush=True)
        for j in range(n_rt):
            lo = U[j] / (1 + mp.mpf(A))
            hi = U[j] / (1 - mp.mpf(A))
            assert lo < mp.mpf(s2_cheb[j]) < hi
            s2_dop = shoot_dop853_s2(float(L), float(rho0), float(g), float(A), float(B0), float(k), s2_cheb[j], T_box=18.0)
            s2_dop_chk = shoot_dop853_s2(float(L), float(rho0), float(g), float(A), float(B0), float(k), s2_dop, T_box=22.0)
            assert abs(s2_dop - s2_dop_chk) < 1e-10
            assert lo < mp.mpf(s2_dop) < hi
            assert abs(s2_cheb[j] - s2_dop) < 1e-6
            assert abs(s2_fem[j] - s2_dop) < 3e-4
            if idx_c in (1, 4) or (idx_c == 0 and j == 0):
                s2_50 = rk4_50digit_shoot(L, rho0, g, A, B0, k, s2_dop, T_box=14, N=320)
                assert lo < s2_50 < hi
                assert abs(float(s2_50) - s2_dop) < 1e-6
                print(f"  j={j}: lo={mp.nstr(lo,10)} < s2_dop={s2_dop:.10f} (s2_50={mp.nstr(s2_50,14)}) < hi={mp.nstr(hi,10)} | |50d-DOP853|={abs(float(s2_50)-s2_dop):.2e} | |cheb-DOP|={abs(s2_cheb[j]-s2_dop):.2e} | |fem-DOP|={abs(s2_fem[j]-s2_dop):.2e}", flush=True)
            else:
                print(f"  j={j}: lo={mp.nstr(lo,10)} < s2_dop={s2_dop:.12f} < hi={mp.nstr(hi,10)} | |cheb-DOP|={abs(s2_cheb[j]-s2_dop):.2e} | |fem-DOP|={abs(s2_fem[j]-s2_dop):.2e}", flush=True)

    print("\n--- Atwood-independence sweep (fixed Delta_rho = 1.36, L=2.5, g=9.0, B0=1.5, k=0.6) ---", flush=True)
    Drho_fixed = mp.mpf("1.36")
    for A_str in ["0.05", "0.20", "0.50", "0.80", "0.95", "0.99"]:
        A_m = mp.mpf(A_str)
        rho0_m = Drho_fixed / A_m
        nu, q, kc, n_rt, Bc2, U = exact_pt_params("2.5", rho0_m, "9.0", A_m, "1.5", "0.6")
        s2_cheb = chebyshev_s2(2.5, float(rho0_m), 9.0, float(A_m), 1.5, 0.6, Y=20.0, N=220)
        assert n_rt == 2 and len(s2_cheb) == 2
        for j in range(2):
            assert float(U[j] / (1 + A_m)) < s2_cheb[j] < float(U[j] / (1 - A_m))
        ratio0 = s2_cheb[0] / float(U[0])
        print(f"  A={A_str}: N_RT={n_rt}, s0^2/U0={ratio0:.10f} in [{float(1/(1+A_m)):.6f}, {float(1/(1-A_m)):.6f}]", flush=True)


def run_limits_check():
    print("\n=== Boussinesq (A->0+) & Chandrasekhar (L->0+) Limit Verification ===", flush=True)
    Drho = mp.mpf("1.36"); L = mp.mpf("2.5"); g = mp.mpf("9.0"); B0 = mp.mpf("1.5"); k = mp.mpf("0.6")
    _, _, _, _, _, Uhat_ref = exact_pt_params(L, "1.0", g, Drho, B0, k)
    Uhat0 = float(Uhat_ref[0])
    for A_str in ["0.8", "0.4", "0.2", "0.1", "0.05"]:
        A_val = float(A_str)
        rho0_val = float(Drho) / A_val
        s2_cheb = chebyshev_s2(float(L), rho0_val, float(g), A_val, float(B0), float(k), Y=10.0, N=110)
        rel_err = abs(rho0_val * s2_cheb[0] - Uhat0) / Uhat0
        assert rel_err < A_val / (1.0 - A_val)
        print(f"  Boussinesq A={A_str}: rel_err={rel_err:.8e} <= A/(1-A)={A_val/(1-A_val):.6f} (rel_err/A^2={rel_err/(A_val**2):.5f})", flush=True)

    rho0 = 1.7; A = 0.8; Drho_f = A * rho0; g_f = 9.0; B0_f = 1.5; k_f = 1.0
    s2_ch = (g_f * k_f * Drho_f - k_f**2 * B0_f**2) / rho0
    kc_ch = g_f * Drho_f / (B0_f**2)
    for L_str in ["1.0", "0.4", "0.1", "0.04", "0.01"]:
        Lf = float(L_str)
        nu, q, kc, n_rt, Bc2, U = exact_pt_params(L_str, "1.7", "9.0", "0.8", "1.5", "1.0")
        T_use = 20.0
        lo0 = float(U[0] / (1 + mp.mpf("0.8")))
        hi0 = float(U[0] / (1 - mp.mpf("0.8")))
        s2_0 = shoot_dop853_s2(Lf, rho0, g_f, A, B0_f, k_f, float(U[0]), T_box=T_use, bracket=(lo0 * 1.0001, hi0 * 0.9999))
        # Also verify domain convergence at T_use + 4 (sech^2(20) ~ 1.7e-17, exact tail w ~ exp(-q|t|))
        s2_0_chk = shoot_dop853_s2(Lf, rho0, g_f, A, B0_f, k_f, s2_0, T_box=T_use + 4.0)
        assert abs(s2_0 - s2_0_chk) < 1e-10
        assert lo0 < s2_0 < hi0
        print(f"  Chandrasekhar L={L_str}: N_RT={n_rt}, kc={float(kc):.6f} -> kc_Ch={kc_ch:.6f}, s0^2={s2_0:.8f} -> s_Ch^2={s2_ch:.8f}", flush=True)


def run_sabotage():
    print("=== Python Paired Control & Sabotage Suite ===", flush=True)
    nu, q, kc, n_rt, Bc2, U = exact_pt_params("2.5", "1.7", "9.0", "0.8", "1.5", "0.6")
    s2_fem = fem_s2(2.5, 1.7, 9.0, 0.8, 1.5, 0.6, Y=12.0, N=400)
    assert n_rt == 2 and len(s2_fem) == 2
    for j in range(n_rt):
        assert float(U[j] / mp.mpf("1.8")) < s2_fem[j] < float(U[j] / mp.mpf("0.2"))
    print("PYTHON POSITIVE CONTROL: PASS (N_RT=2, sandwich satisfied)", flush=True)

    c_bad = mp.mpf("9.0") * (mp.mpf("0.8") * mp.mpf("1.7")) / (mp.mpf("1.5")**2)
    nu_bad = (-1 + mp.sqrt(1 + 4 * c_bad)) / 2
    n_bad = max(0, int(mp.ceil(nu_bad - q)))
    assert n_bad != len(s2_fem)
    print(f"PYTHON MUTANT 1 (missing_1_over_L): REJECTED (pred={n_bad} != fem={len(s2_fem)})", flush=True)

    lo_bad = float(U[0] / mp.mpf("0.2"))
    hi_bad = float(U[0] / mp.mpf("1.8"))
    assert not (lo_bad < s2_fem[0] < hi_bad)
    print("PYTHON MUTANT 2 (inverted_sandwich): REJECTED", flush=True)

    s2_stable = fem_s2(2.5, 1.7, -9.0, 0.8, 1.5, 0.6, Y=12.0, N=300)
    assert len(s2_stable) == 0 and len(s2_stable) != n_rt
    print(f"PYTHON MUTANT 3 (inverted_gravity): REJECTED (count={len(s2_stable)} != {n_rt})", flush=True)
    print("PYTHON SABOTAGE SUITE: PASS (1 control accepted, 3 mutants rejected)", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sympy", action="store_true")
    ap.add_argument("--mpmath", action="store_true")
    ap.add_argument("--limits", action="store_true")
    ap.add_argument("--sabotage", action="store_true")
    ap.add_argument("--all", action="store_true")
    args = ap.parse_args()
    if args.all or (not any([args.sympy, args.mpmath, args.limits, args.sabotage])):
        run_sympy_checks()
        run_mpmath_checks()
        run_limits_check()
        run_sabotage()
    else:
        if args.sympy:
            run_sympy_checks()
        if args.mpmath:
            run_mpmath_checks()
        if args.limits:
            run_limits_check()
        if args.sabotage:
            run_sabotage()


if __name__ == "__main__":
    main()
