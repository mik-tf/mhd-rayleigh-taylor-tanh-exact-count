#!/usr/bin/env python3
"""
Generate publication-grade Annals figures for:
2D Non-Boussinesq MHD Rayleigh-Taylor Instability with Continuous tanh(y/L) Density Profile.
Uses Okabe-Ito colorblind-safe palette.
"""
from pathlib import Path
import numpy as np
from scipy import linalg
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = Path(__file__).resolve().parent

# Okabe-Ito palette
BLUE = "#0072B2"
VERMILION = "#D55E00"
GREEN = "#009E73"
AMBER = "#E69F00"
PURPLE = "#CC79A7"
SKY = "#56B4E9"
BLACK = "#111111"

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.labelsize": 10,
    "axes.titlesize": 10.5,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.linewidth": 0.8,
    "lines.linewidth": 1.6,
})


def fem_s2(L, rho0, g, A, B0, k, Y=12.0, N=400):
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
            rho = rho0 * (1.0 + A * np.tanh(yq / L))
            rhop = Drho / (L * np.cosh(yq / L) ** 2)
            idx = []
            if c_i > 0:
                idx.append((c_i - 1, 0.5 * (1.0 - xi), -1.0 / h))
            if c_i + 1 < N:
                idx.append((c_i, 0.5 * (1.0 + xi), 1.0 / h))
            for i1, v1, d1 in idx:
                for i2, v2, d2 in idx:
                    B_mat[i1, i2] += w_q * rho * (d1 * d2 + k**2 * v1 * v2)
                    A_mat[i1, i2] += w_q * k**2 * (B0**2 * (d1 * d2 + k**2 * v1 * v2) - g * rhop * v1 * v2)
    evals = linalg.eigvalsh(A_mat, B_mat)[:6]
    return sorted([-float(x) for x in evals if x < -1e-10], reverse=True)


def make_fig1():
    L = 2.5; g = 9.0; B0 = 1.5; Drho = 1.36
    c = g * Drho * L / (B0**2)
    nu = (-1.0 + np.sqrt(1.0 + 4.0 * c)) / 2.0
    kc = nu / L

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.1))

    # Panel (a): Exact staircase N_RT(k) and FEM counts at A=0.20 vs A=0.80
    ks = np.linspace(0.05, 1.55, 600)
    n_exact = np.maximum(0, np.ceil(nu - ks * L))
    ax1.step(ks, n_exact, where="post", color=BLACK, lw=1.8, label=r"Exact $N_{\mathrm{RT}} = \max(0, \lceil \nu - kL \rceil)$")

    k_samples = [0.15, 0.30, 0.50, 0.70, 0.90, 1.10, 1.35, 1.50]
    cnt_a02 = [len(fem_s2(L, Drho / 0.2, g, 0.2, B0, k)) for k in k_samples]
    cnt_a08 = [len(fem_s2(L, Drho / 0.8, g, 0.8, B0, k)) for k in k_samples]
    ax1.plot(k_samples, cnt_a02, "o", color=BLUE, ms=7.0, mfc="none", mew=1.8, label=r"FEM count ($A = 0.20$)")
    ax1.plot(k_samples, cnt_a08, "x", color=VERMILION, ms=6.0, mew=1.7, label=r"FEM count ($A = 0.80$)")

    for j in range(4):
        kj = (nu - j) / L
        if kj > 0:
            ax1.axvline(kj, color=GREEN if j == 0 else "#888888", ls="--" if j > 0 else "-.", lw=1.0, alpha=0.8)
    ax1.annotate(r"$k_c = \nu/L \approx 1.289$", xy=(kc, 0.35), xytext=(kc - 0.52, 0.65),
                 arrowprops=dict(arrowstyle="->", color=GREEN, lw=1.1),
                 color=GREEN, fontsize=8.5, fontweight="bold")
    ax1.set_xlim(0.05, 1.55)
    ax1.set_ylim(-0.2, 4.35)
    ax1.set_yticks([0, 1, 2, 3, 4])
    ax1.set_xlabel(r"Wavenumber $k$")
    ax1.set_ylabel(r"Unstable mode count $N_{\mathrm{RT}}$")
    ax1.set_title(r"(a) Atwood-independent instability count ($\Delta\rho = 1.36$)")
    ax1.grid(True, alpha=0.25, lw=0.6)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92)

    # Panel (b): Growth-rate sandwich across A in (0, 0.96] at k = 0.6
    k0 = 0.6
    q0 = k0 * L
    As_curve = np.linspace(0.01, 0.92, 200)
    lo_env = 1.0 / (1.0 + As_curve)
    hi_env = 1.0 / (1.0 - As_curve)
    ax2.fill_between(As_curve, lo_env, hi_env, color=GREEN, alpha=0.16, label=r"Sandwich $[1/(1+A),\, 1/(1-A)]$")
    ax2.plot(As_curve, lo_env, color=GREEN, lw=1.3, ls="-")
    ax2.plot(As_curve, hi_env, color=GREEN, lw=1.3, ls="-")
    ax2.axhline(1.0, color=BLACK, lw=1.0, ls="--", alpha=0.7, label=r"Boussinesq limit ($1$)")

    As_pts = np.array([0.05, 0.15, 0.30, 0.50, 0.70, 0.80, 0.90])
    r0_list, r1_list = [], []
    U0_hat = k0**2 * (g * Drho * L / (q0 * (q0 + 1.0)) - B0**2)
    U1_hat = k0**2 * (g * Drho * L / ((q0 + 1.0) * (q0 + 2.0)) - B0**2)
    for A_val in As_pts:
        rho0_val = Drho / A_val
        s2s = fem_s2(L, rho0_val, g, A_val, B0, k0, Y=12.0, N=450)
        r0_list.append((rho0_val * s2s[0]) / U0_hat)
        r1_list.append((rho0_val * s2s[1]) / U1_hat)

    ax2.plot(As_pts, r0_list, "o-", color=BLUE, ms=5.5, lw=1.3, label=r"Fundamental $j=0$: $s_0^2 / U_0$")
    ax2.plot(As_pts, r1_list, "s-", color=VERMILION, ms=5.0, lw=1.3, label=r"Overtone $j=1$: $s_1^2 / U_1$")
    ax2.set_xlim(0.0, 0.94)
    ax2.set_ylim(0.45, 3.2)
    ax2.set_xlabel(r"Atwood number $A$")
    ax2.set_ylabel(r"Normalized squared growth rate $s_j^2 / U_j$")
    ax2.set_title(r"(b) Two-sided non-Boussinesq sandwich ($k = 0.6$, $N_{\mathrm{RT}} = 2$)")
    ax2.grid(True, alpha=0.25, lw=0.6)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.92)

    plt.tight_layout()
    fig.savefig(OUT_DIR / "fig1_count_and_sandwich.pdf", bbox_inches="tight")
    fig.savefig(OUT_DIR / "fig1_count_and_sandwich.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def make_fig2():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.1))

    # Panel (a): Stratification, sech^2 well, and exact PT marginal eigenfunctions j=0,1,2
    ts = np.linspace(-4.0, 4.0, 400)
    nu = 3.2216
    psi0 = np.cosh(ts) ** (-nu)
    psi1 = np.tanh(ts) * np.cosh(ts) ** (-(nu - 1.0))
    psi1 = psi1 / np.max(np.abs(psi1)) * 0.85
    psi2 = ((2.0 * nu - 1.0) * np.tanh(ts) ** 2 - 1.0) * np.cosh(ts) ** (-(nu - 2.0))
    psi2 = psi2 / np.max(np.abs(psi2)) * 0.70

    ax1.fill_between(ts, 0.0, np.cosh(ts) ** (-2), color=AMBER, alpha=0.16, label=r"Buoyancy drive $\operatorname{sech}^2(y/L)$")
    ax1.plot(ts, np.cosh(ts) ** (-2), color=AMBER, lw=1.2)
    ax1.plot(ts, psi0, color=BLUE, lw=1.7, label=r"$j=0$ marginal mode $\psi_0$")
    ax1.plot(ts, psi1, color=VERMILION, lw=1.5, ls="--", label=r"$j=1$ marginal mode $\psi_1$")
    ax1.plot(ts, psi2, color=PURPLE, lw=1.4, ls="-.", label=r"$j=2$ marginal mode $\psi_2$")
    ax1.axhline(0.0, color=BLACK, lw=0.6, alpha=0.5)
    ax1.set_xlim(-4.0, 4.0)
    ax1.set_ylim(-0.95, 1.18)
    ax1.set_xlabel(r"Scaled vertical coordinate $t = y / L$")
    ax1.set_ylabel(r"Normalized mode amplitude / drive")
    ax1.set_title(r"(a) Exact Pöschl-Teller marginal modes ($\nu \approx 3.22$)")
    ax1.grid(True, alpha=0.25, lw=0.6)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=8.0)

    # Panel (b): Chandrasekhar sharp-interface limit L -> 0+
    rho0 = 1.7; A = 0.8; Drho = A * rho0; g = 9.0; B0 = 1.5; k = 1.0
    kc_ch = g * Drho / (B0**2)
    s2_ch = (g * k * Drho - k**2 * B0**2) / rho0

    Ls = np.array([1.2, 0.8, 0.5, 0.3, 0.15, 0.08, 0.04, 0.015])
    kc_vals, s0_vals = [], []
    for L_v in Ls:
        c_v = g * Drho * L_v / (B0**2)
        nu_v = (-1.0 + np.sqrt(1.0 + 4.0 * c_v)) / 2.0
        kc_vals.append(nu_v / L_v)
        T_dim = 20.0
        # Scaled coordinate t = y/L with exact asymptotic tail BC at |t| = 20 (sech^2(20) ~ 1.7e-17)
        from scipy import integrate, optimize
        def _shoot(Lv):
            q_v = k * Lv
            def mm(s2):
                def rhs(t, st):
                    w, fl = st
                    p = rho0 * (1.0 + A * np.tanh(t)) * s2 + k**2 * B0**2
                    sech2 = 0.0 if abs(t) > 50.0 else 1.0 / (np.cosh(t) ** 2)
                    return [fl / p, q_v**2 * (p - (g * Drho / Lv) * sech2) * w]
                pL = rho0 * (1.0 + A * np.tanh(-T_dim)) * s2 + k**2 * B0**2
                pR = rho0 * (1.0 + A * np.tanh(T_dim)) * s2 + k**2 * B0**2
                sL = integrate.solve_ivp(rhs, (-T_dim, 0.0), [1.0, pL * q_v], method="DOP853", rtol=1e-11, atol=1e-13)
                sR = integrate.solve_ivp(rhs, (T_dim, 0.0), [1.0, -pR * q_v], method="DOP853", rtol=1e-11, atol=1e-13)
                return sL.y[1, -1] * sR.y[0, -1] - sR.y[1, -1] * sL.y[0, -1]
            return optimize.brentq(mm, 0.5, s2_ch * 1.1, xtol=1e-11)
        s0_vals.append(_shoot(L_v))

    ax2.plot(Ls, kc_vals, "o-", color=BLUE, ms=5.0, label=r"Cutoff $k_c(L) = \nu / L$")
    ax2.axhline(kc_ch, color=BLUE, ls="--", lw=1.1, alpha=0.8, label=rf"Chandrasekhar $k_c^{{\mathrm{{Ch}}}} = {kc_ch:.2f}$")
    ax2.plot(Ls, s0_vals, "s-", color=VERMILION, ms=5.0, label=r"Growth rate $s_0^2(L)$")
    ax2.axhline(s2_ch, color=VERMILION, ls=":", lw=1.3, alpha=0.85, label=rf"Chandrasekhar $s_{{\mathrm{{Ch}}}}^2 \approx {s2_ch:.2f}$")
    ax2.set_xlim(0.0, 1.25)
    ax2.set_ylim(0.0, 6.6)
    ax2.set_xlabel(r"Interface thickness $L$")
    ax2.set_ylabel(r"Cutoff $k_c$ / squared growth rate $s_0^2$")
    ax2.set_title(r"(b) Sharp-interface limit $L \to 0^+$ ($A = 0.8$, $k = 1.0$)")
    ax2.grid(True, alpha=0.25, lw=0.6)
    ax2.legend(loc="lower left", frameon=True, framealpha=0.95, fontsize=8.0)

    plt.tight_layout()
    fig.savefig(OUT_DIR / "fig2_modes_and_limits.pdf", bbox_inches="tight")
    fig.savefig(OUT_DIR / "fig2_modes_and_limits.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    print("Generated fig1_count_and_sandwich and fig2_modes_and_limits.", flush=True)
