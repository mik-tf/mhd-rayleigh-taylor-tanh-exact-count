#!/usr/bin/env python3
"""
Generate companion introduction figure for:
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

BLUE = "#0072B2"
VERMILION = "#D55E00"
GREEN = "#009E73"
AMBER = "#E69F00"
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


def fem_s2(L, rho0, g, A, B0, k, Y=12.0, N=360):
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
    evals = linalg.eigvalsh(A_mat, B_mat)[:4]
    return sorted([-float(x) for x in evals if x < -1e-10], reverse=True)


def make_intro_fig():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.0))

    # Panel (a): Continuous density stratification rho(y) and buoyancy drive sech^2(y/L)
    t = np.linspace(-4.0, 4.0, 400)
    A = 0.8
    rho_norm = 1.0 + A * np.tanh(t)
    drive = np.cosh(t) ** (-2)

    ax1.plot(t, rho_norm, color=BLUE, lw=2.0, label=r"Density $\rho(y)/\rho_0 = 1 + A \tanh(y/L)$")
    ax1.fill_between(t, 0.0, drive, color=AMBER, alpha=0.20, label=r"Buoyancy well $\operatorname{sech}^2(y/L)$")
    ax1.plot(t, drive, color=AMBER, lw=1.4)
    ax1.axhline(1.0 + A, color=BLACK, ls=":", lw=0.9, alpha=0.6)
    ax1.axhline(1.0 - A, color=BLACK, ls=":", lw=0.9, alpha=0.6)
    ax1.text(-3.7, 1.84, r"Heavy top $(1+A)\rho_0$", fontsize=8.3, color=BLACK)
    ax1.text(-3.7, 0.06, r"Light bottom $(1-A)\rho_0$", fontsize=8.3, color=BLACK)
    ax1.set_xlim(-4.0, 4.0)
    ax1.set_ylim(0.0, 2.08)
    ax1.set_xlabel(r"Scaled height $y / L$")
    ax1.set_ylabel(r"Normalized density / buoyancy drive")
    ax1.set_title(r"(a) Smooth heavy-on-light layer ($A = 0.8$)")
    ax1.grid(True, alpha=0.25, lw=0.6)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=8.2)

    # Panel (b): True s_0^2 vs sandwich [U_0/(1+A), U_0/(1-A)] as k varies
    L = 2.5; rho0 = 1.7; g = 9.0; B0 = 1.5; Drho = A * rho0
    c = g * Drho * L / (B0**2)
    nu = (-1.0 + np.sqrt(1.0 + 4.0 * c)) / 2.0
    kc = nu / L
    ks = np.linspace(0.08, kc - 0.01, 140)
    U0 = np.array([k**2 * (g * Drho * L / ((k * L) * (k * L + 1.0)) - B0**2) / rho0 for k in ks])
    lo = U0 / (1.0 + A)
    hi = U0 / (1.0 - A)
    ax2.fill_between(ks, lo, hi, color=GREEN, alpha=0.16, label=r"Sandwich $[U_0/(1+A),\, U_0/(1-A)]$")
    ax2.plot(ks, lo, color=GREEN, lw=1.2)
    ax2.plot(ks, hi, color=GREEN, lw=1.2)
    ax2.plot(ks, U0, color=BLACK, ls="--", lw=1.1, label=r"Boussinesq curve $U_0(k)$")

    k_pts = np.linspace(0.15, 1.20, 10)
    s0_pts = [fem_s2(L, rho0, g, A, B0, kv)[0] for kv in k_pts]
    ax2.plot(k_pts, s0_pts, "o", color=VERMILION, ms=5.5, label=r"True growth rate $s_0^2(k)$")
    ax2.axvline(kc, color=BLUE, ls="-.", lw=1.2)
    ax2.annotate(r"Cutoff $k_c = \nu / L$", xy=(kc, 2.2), xytext=(kc + 0.03, 3.8),
                 arrowprops=dict(arrowstyle="->", color=BLUE, lw=1.1),
                 color=BLUE, fontsize=8.5, fontweight="bold")
    ax2.set_xlim(0.05, 1.75)
    ax2.set_ylim(0.0, 9.2)
    ax2.set_xlabel(r"Wavenumber $k$")
    ax2.set_ylabel(r"Squared growth rate $s_0^2$")
    ax2.set_title(r"(b) Fundamental growth rate inside variational sandwich")
    ax2.grid(True, alpha=0.25, lw=0.6)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=8.0)

    plt.tight_layout()
    fig.savefig(OUT_DIR / "fig1_rt_tanh_intro.pdf", bbox_inches="tight")
    fig.savefig(OUT_DIR / "fig1_rt_tanh_intro.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    make_intro_fig()
    print("Generated intro fig1_rt_tanh_intro.", flush=True)
