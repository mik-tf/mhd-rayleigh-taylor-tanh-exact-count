---
title: "Exact Instability Count and Growth-Rate Sandwich for the Two-Dimensional Non-Boussinesq Magnetohydrodynamic Rayleigh-Taylor Layer"
description: "In 2D ideal incompressible MHD with smooth heavy-on-top stratification rho(y) = rho_0(1 + A tanh(y/L)) and horizontal magnetic field B_0, marginal stability reduces identically to an exact Poschl-Teller operator, yielding an Atwood-independent instability count, exact critical fields, and a two-sided variational growth-rate sandwich."
author: "Michaël Perreault"
date: "2026-12-30"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
header_title: "Non-Boussinesq MHD Rayleigh-Taylor instability"
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We study two-dimensional ideal incompressible MHD under uniform gravity $-g \hat{y}$ ($g > 0$), horizontal magnetic field $\mathbf{B}_0 = B_0 \hat{x}$ ($B_0 \neq 0$), and heavy-on-top stratification $\rho(y) = \rho_0 (1 + A \tanh(y/L))$ ($\rho_0, L > 0$, $A \in (0, 1)$, $\Delta\rho := A\rho_0$). In the $H^1(\mathbb{R})$-equivalent kinetic metric $M[w] = \int_{\mathbb{R}} \rho(y)(|w'|^2 + k^2|w|^2)\,dy$ ($k > 0$), the normal-mode pencil reduces to a bounded self-adjoint operator $\mathcal{A}$ with $\min \sigma_{\mathrm{ess}}(\mathcal{A}) = k^2 B_0^2 / ((1+A)\rho_0) > 0$, so every unstable mode has a simple real squared growth rate $s_j^2 > 0$ (no overstability). At marginal stability $s^2 = 0$, $\rho(y)$ cancels identically, reducing marginality to the Pöschl-Teller operator $-w'' - (g\Delta\rho / (L B_0^2))\mathrm{sech}^2(y/L)\,w = -k^2 w$. With $\nu(\nu+1) = g\Delta\rho L / B_0^2$ ($\nu > 0$) and $q = k L > 0$, we establish: (i) the exact Atwood-independent instability count $N_{\mathrm{RT}} = \max(0, \lceil \nu - q \rceil)$, cutoff $k_c = \nu/L$, thresholds $B_{\mathrm{crit}, j}^2 = g\Delta\rho L / ((q+j)(q+j+1))$ ($j \ge 0$), and closed-form Darboux marginal modes; (ii) the two-sided variational sandwich $U_j / (1 + A) < s_j^2 < U_j / (1 - A)$ ($0 \le j < N_{\mathrm{RT}}$), where $U_j = k^2(B_{\mathrm{crit}, j}^2 - B_0^2)/\rho_0$ is the Boussinesq growth rate; and (iii) convergence to the Boussinesq ($A \to 0^+$) and Chandrasekhar sharp-interface ($L \to 0^+$) limits. Standalone Lean 4.36.0 (`0` `sorry`, standard axioms) formalizes the Darboux identity, $\nu$-uniqueness, ceiling count, thresholds, sandwich algebra, and rational limits; a zero-`libm` C99 certifier (benchmarks, 196 boxes, $\mathrm{sech}(y/L)$ witness, sabotage controls) and 50-digit shooting and spectral checks verify the discrete cases.

**Keywords.** Rayleigh-Taylor instability; magnetohydrodynamics; non-Boussinesq stratification; Pöschl-Teller operator; Darboux factorization; spectral bounds; Lean 4.

**MSC 2020.** 76E25 (primary); 76W05, 34L40, 47A75 (secondary).

*Version 1.0.1, 2026-12-30. DOI: [doi:10.5281/zenodo.25798698](https://doi.org/10.5281/zenodo.25798698). Research paper. The text is licensed under CC BY 4.0; the accompanying code is MIT-licensed.*

```{=latex}
\newtheorem{proposition}[theorem]{Proposition}
\theoremstyle{remark}
\newtheorem{remark}[theorem]{Remark}
```

# Introduction {#sec.intro}

## Physical setting and background {#sec.background}

The Rayleigh-Taylor instability of a heavy fluid supported against gravity by a lighter fluid is a foundational mechanism in fluid dynamics, astrophysics, and magnetized plasmas [Ray82; Tay50]. When a uniform horizontal magnetic field $\mathbf{B}_0 = B_0 \hat{x}$ permeates the fluid, magnetic tension resists bending of the field lines and suppresses short-wavelength perturbations via the ideal MHD energy principle [BFKK58]. Kruskal and Schwarzschild [KS54] and Chandrasekhar [Cha61, Ch. X] derived the sharp-interface dispersion relation for two uniform fluids of densities $\rho_- < \rho_+$ separated at $y = 0$, showing that modes with horizontal wavenumber $k > k_c^{\mathrm{Ch}} = g(\rho_+ - \rho_-)/(2 B_0^2)$ (in rationalized units with unit permeability $\mu_0 = 1$) are completely stabilized.

Continuously stratified equilibria introduce smooth shear of the buoyancy drive and an overtone spectrum of internal modes. Exact or approximate closed-form growth rates for exponential profiles $\rho(y) = \rho_0 e^{\beta y}$ on finite slabs or semi-infinite layers were analyzed by Mikaelian [Mik89] and in Chandrasekhar [Cha61], while Tavakoli and Tskhakaya [TT98] reduced the unmagnetized $\tanh(y/L)$ transition layer to a Pöschl-Teller well [PT33] in the small-Atwood Boussinesq approximation, and Tavakoli, Hadzievski, and Tskhakaya [THT00] analyzed the magnetized transition layer in the small-Atwood limit (established from the published bibliographic record and abstract of [THT00], which demonstrate small-Atwood bounded instability and magnetic stabilization; full formula comparison inside the paywalled text was not accessed). Modern solar and plasma analyses address magnetized threads, oblique contact discontinuities, and viscous/damping effects [Ter12; Vic20; JJZ21]. However, in the finite-Atwood non-Boussinesq regime $A \in (0, 1)$ where $\rho(y)$ varies substantially across the layer, the inertia weight $\rho(y)$ cannot be frozen to a constant $\rho_0$ in the dynamical eigenvalue problem.

A dated literature search conducted on 29--30 December 2026 across arXiv, OpenAlex, Crossref, Zenodo, GitHub, Hexagon (spanning 1995--2026 with 39 automated hits), and the static Lean Zulip archive through 25 October 2026, supplemented by a separate AIP/Crossref bibliographic search that located [THT00], found no prior proof among the reviewed full-text sources and abstracts establishing the exact Atwood-independent finite-Atwood magnetic instability count and two-sided non-Boussinesq growth-rate sandwich for the smooth $\tanh(y/L)$ MHD layer. The key structural observation of the present paper is that while $\rho(y)$ enters the kinetic inertia metric $M[w]$ asymmetrically for $s^2 > 0$, it drops out *identically* at marginal stability $s^2 = 0$, leaving an exact solvable Pöschl-Teller operator [PT33] whose negative eigenvalues fix both the exact mode count and the Boussinesq benchmark $U_j$ for the two-sided variational sandwich.

## Main results {#sec.results}

Fix parameters $\rho_0 > 0$, $A \in (0, 1)$, $L > 0$, $g > 0$, $B_0 \neq 0$, and horizontal wavenumber $k > 0$ parallel to $\mathbf{B}_0 = B_0 \hat{x}$, with permeability $\mu_0 = 1$. Define the density half-jump $\Delta\rho := A\rho_0 > 0$ (so the total density jump across $\mathbb{R}$ is $2\Delta\rho = \rho(+\infty) - \rho(-\infty)$), dimensionless wavenumber $q := k L > 0$, coupling strength $c := g\Delta\rho L / B_0^2 > 0$, and Pöschl-Teller index
$$\nu := \frac{-1 + \sqrt{1 + 4c}}{2} > 0, \qquad \nu(\nu + 1) = \frac{g\Delta\rho L}{B_0^2}. \tag{1}$$
Define the kinetic and potential quadratic forms on $H^1(\mathbb{R})$ by
$$M[w] := \int_{\mathbb{R}} \rho(y)\bigl(|w'(y)|^2 + k^2|w(y)|^2\bigr)\,dy, \qquad M_0[w] := \rho_0 \int_{\mathbb{R}} \bigl(|w'(y)|^2 + k^2|w(y)|^2\bigr)\,dy, \tag{2}$$
$$W[w] := k^2 \int_{\mathbb{R}} \Bigl[B_0^2\bigl(|w'(y)|^2 + k^2|w(y)|^2\bigr) - g\rho'(y)|w(y)|^2\Bigr]\,dy. \tag{3}$$

```{=latex}
\begin{theorem}[Spectral isolation and exact Atwood-independent instability count]\label{thm:count}
```

For every $\rho_0 > 0$, $A \in (0, 1)$, $L > 0$, $g > 0$, $B_0 \neq 0$, and $k > 0$:
1. **Self-adjointness and absence of overstability.** The kinetic form $M[w]$ defines an inner product on $\mathcal{H} := H^1(\mathbb{R})$ equivalent to the standard $H^1(\mathbb{R})$ norm, in which $W[u, v] = \langle \mathcal{A} u, v \rangle_M$ is represented by a bounded self-adjoint operator $\mathcal{A}$ with $\min \sigma_{\mathrm{ess}}(\mathcal{A}) = k^2 B_0^2 / ((1+A)\rho_0) > 0$. Every unstable normal mode ($\mathrm{Re}\,s > 0$) has real $s^2 > 0$ corresponding to a simple isolated negative eigenvalue $-s_j^2 \in \sigma_{\mathrm{disc}}(\mathcal{A}) \cap (-\infty, 0)$, and the total number of unstable modes equals the negative Morse index of $W$ on $H^1(\mathbb{R})$.
2. **Exact Pöschl-Teller count and magnetic thresholds.** At fixed density half-jump $\Delta\rho = A\rho_0$, the exact number of unstable modes is independent of the Atwood number $A \in (0, 1)$ and given by
$$N_{\mathrm{RT}} = \max\bigl(0,\, \lceil \nu - q \rceil\bigr) = \#\{j \in \mathbb{Z}_{\ge 0} : q + j < \nu\}. \tag{4}$$
Unstable modes exist ($N_{\mathrm{RT}} \ge 1$) if and only if $k < k_c := \nu / L$, and the $j$-th mode ($j \in \mathbb{Z}_{\ge 0}$) is unstable ($s_j^2 > 0$) if and only if $B_0^2 < B_{\mathrm{crit}, j}^2$, where
$$B_{\mathrm{crit}, j}^2 := \frac{g\Delta\rho L}{(q+j)(q+j+1)}. \tag{5}$$
At threshold $B_0^2 = B_{\mathrm{crit}, j}^2$ ($\nu = q + j$), the marginal mode is $w_j(y) = \psi_{\nu, j}(y/L)$ in closed Rodrigues/Darboux form, which is neutral ($s_j^2 = 0$) and excluded from $N_{\mathrm{RT}}$.

```{=latex}
\end{theorem}
```

<!-- statement
id: thm.count
label: PROVED
certificate: results/verify_exact.txt
-->

(*Scope note:* The companion certificates `results/verify_exact.txt` and `results/c99_certify.txt` certify the rational/algebraic threshold formulas, discrete benchmark counts, and interval enclosures rather than the infinite-dimensional Hilbert-space claims.)

```{=latex}
\begin{theorem}[Two-sided non-Boussinesq growth-rate sandwich and asymptotic limits]\label{thm:sandwich}
```

Order the unstable squared growth rates as $s_0^2 > s_1^2 > \cdots > s_{N_{\mathrm{RT}}-1}^2 > 0$, and define the Boussinesq growth-rate benchmark
$$U_j := \frac{k^2\bigl(B_{\mathrm{crit}, j}^2 - B_0^2\bigr)}{\rho_0} > 0 \qquad (0 \le j < N_{\mathrm{RT}}). \tag{6}$$
Then:
1. **Two-sided variational sandwich.** Every unstable squared growth rate satisfies the strict bounds
$$\frac{U_j}{1 + A} < s_j^2 < \frac{U_j}{1 - A} \qquad \forall\, 0 \le j < N_{\mathrm{RT}}, \quad \forall\, A \in (0, 1). \tag{7}$$
2. **Boussinesq limit ($A \to 0^+$).** At fixed density half-jump $\Delta\rho > 0$ and fixed $(g, L, B_0, k)$ with $\rho_0 = \Delta\rho/A$, the instability count $N_{\mathrm{RT}}$ is invariant and the rescaled growth rate satisfies $|\rho_0 s_j^2 - \widehat{U}_j| / \widehat{U}_j < A/(1-A) \to 0$ as $A \to 0^+$, where $\widehat{U}_j := k^2(B_{\mathrm{crit}, j}^2 - B_0^2)$ (with parity reducing the true discrepancy to $O(A^2)$).
3. **Chandrasekhar sharp-interface limit ($L \to 0^+$).** At fixed $(\rho_0, A, g, B_0, k)$ with $\Delta\rho = A\rho_0$, the cutoff satisfies $k_c(L) = k_c^{\mathrm{Ch}} / (1 + \nu(L)) \to k_c^{\mathrm{Ch}} := g\Delta\rho / B_0^2$ with $0 < k_c^{\mathrm{Ch}} - k_c(L) < (k_c^{\mathrm{Ch}})^2 L$. All overtones $j \ge 1$ stabilize once $L < 2 B_0^2 / (g\Delta\rho)$, while for $k < k_c^{\mathrm{Ch}}$ the fundamental threshold converges as $0 < g\Delta\rho/k - B_{\mathrm{crit}, 0}^2(L) < g\Delta\rho L$ and the true non-Boussinesq growth rate satisfies $s_0^2(L) \to s_{\mathrm{Ch}}^2 := (g k \Delta\rho - k^2 B_0^2)/\rho_0$ as $L \to 0^+$.

```{=latex}
\end{theorem}
```

<!-- statement
id: thm.sandwich
label: PROVED
certificate: results/verify_exact.txt
-->

(*Scope note:* The companion certificates `results/verify_exact.txt` and `results/c99_certify.txt` certify the rational sandwich inequalities and the full-line $\mathrm{sech}(y/L)$ trial witness rather than PDE eigenvalues or weak limits.)

```{=latex}
\begin{remark}[Parity tightening for $j = 0$]
```
Because the marginal fundamental mode $\psi_{\nu, 0}$ (or the Boussinesq eigenfunction at $j=0$) is even while $\tanh(y/L)$ is odd, $M[\psi_0] = M_0[\psi_0]$, which raises the Rayleigh-quotient lower bound for the fundamental mode specifically to $s_0^2 \ge U_0$ (observed as $s_0^2/U_0 > 1$ in Figure \ref{fig:count}(b) and Table \ref{tab:limits}). The factors $(1 \pm A)^{-1}$ in (7) are uniform operator-comparison bounds holding simultaneously for every index $0 \le j < N_{\mathrm{RT}}$.
```{=latex}
\end{remark}
```

Figure \ref{fig:count} illustrates the Atwood-independent instability staircase $N_{\mathrm{RT}}(k)$ and the two-sided non-Boussinesq growth-rate sandwich across $A \in (0, 0.99)$.

![Atwood-independent instability count and non-Boussinesq growth-rate sandwich at fixed density half-jump $\Delta\rho = 1.36$, $L = 2.5$, $g = 9.0$, and $B_0 = 1.5$ ($\nu \approx 3.2216$). Panel (a) plots the exact Pöschl-Teller staircase $N_{\mathrm{RT}} = \max(0, \lceil \nu - kL \rceil)$ (solid black) overlaid with generalized P1 finite-element mode counts at $A = 0.20$ (blue circles) and $A = 0.80$ (vermilion crosses), matching identically across all transitions down to the magnetic cutoff $k_c = \nu/L \approx 1.289$ (green dot-dashed line). Panel (b) plots the normalized squared growth rates $s_0^2/U_0$ (blue circles) and $s_1^2/U_1$ (vermilion squares) at $k = 0.6$ ($N_{\mathrm{RT}} = 2$), remaining strictly inside the translucent green variational envelope $\lbrack 1/(1+A),\, 1/(1-A) \rbrack$ and converging to the Boussinesq limit $1$ (dashed line) as $A \to 0^+$.\label{fig:count}](figures/fig1_count_and_sandwich.pdf){width=98%}

<!-- audio-description
Two-panel figure. Panel (a) shows a descending integer step function N_RT(k) from 4 down to 0 as wavenumber k increases from 0.05 to 1.55, with blue circles (A = 0.20) and vermilion crosses (A = 0.80) coinciding at every sampled wavenumber and a green vertical dot-dashed cutoff line annotated k_c = nu/L near 1.289. Panel (b) shows the normalized squared growth rates s_0^2 / U_0 (blue curve with circles) and s_1^2 / U_1 (vermilion curve with squares) for Atwood number A from 0.05 to 0.90, lying gently above the dashed horizontal Boussinesq line at 1.0 and strictly inside the widening green shaded corridor bounded by 1/(1+A) below and 1/(1-A) above.
-->

Notice in Figure \ref{fig:count}(a) that increasing $A$ fourfold at fixed $\Delta\rho$ leaves every mode transition unaltered, whereas Figure \ref{fig:count}(b) confirms both the universal $(1 \pm A)^{-1}$ corridor and the parity elevation $s_0^2 / U_0 > 1$ for the fundamental mode. We now turn to the rigorous Hilbert-space formulation underlying Theorems \ref{thm:count} and \ref{thm:sandwich}.

# Linearization and spectral framework {#sec.spectral}

## Exact 2D incompressible MHD normal-mode pencil {#sec.pencil}

Let the background static equilibrium be $\mathbf{u}_0 = \mathbf{0}$, $\mathbf{B}_0 = B_0 \hat{x}$, $\rho(y) = \rho_0(1 + A\tanh(y/L))$, and hydrostatic pressure $p_0'(y) = -g\rho(y)$, for which $\mathbf{J}_0 \times \mathbf{B}_0 = \mathbf{0}$. Consider normal-mode Lagrangian displacements $\boldsymbol{\xi}(x, y, t) = (\xi_x(y), w(y)) e^{i k x + s t}$ with $k > 0$ and $s \in \mathbb{C}$.

- **Incompressibility:** $\nabla \cdot \boldsymbol{\xi} = 0$ gives $i k \xi_x + w' = 0$, hence $\xi_x = \frac{i}{k} w'$.
- **Frozen-in magnetic field:** $\delta\mathbf{B} = \nabla \times (\boldsymbol{\xi} \times \mathbf{B}_0) = i k B_0 \boldsymbol{\xi}$, giving $\delta B_x = -B_0 w'$ and $\delta B_y = i k B_0 w$.
- **Density advection:** $\delta\rho + \boldsymbol{\xi} \cdot \nabla\rho = 0$ gives $\delta\rho = -\rho'(y) w$.

Substituting these relations into the linearized momentum equation $\rho s^2 \boldsymbol{\xi} = -\nabla\delta\Pi + i k B_0 \delta\mathbf{B} - g \delta\rho\,\hat{y}$, where $\delta\Pi = \delta p + B_0 \delta B_x$ is the perturbed total pressure, the horizontal component gives
$$-i k\,\delta\Pi = \rho s^2 \left(\frac{i}{k} w'\right) - i k B_0 (-B_0 w') \implies \delta\Pi = -\frac{1}{k^2}\bigl(\rho s^2 + k^2 B_0^2\bigr) w'. \tag{8}$$
Inserting (8) into the vertical component $\rho s^2 w = -\delta\Pi' - k^2 B_0^2 w + g\rho'(y) w$ and multiplying by $k^2$ yields the generalized Sturm-Liouville pencil
$$-\bigl((\rho(y) s^2 + k^2 B_0^2) w'\bigr)' + k^2\bigl(\rho(y) s^2 + k^2 B_0^2 - g\rho'(y)\bigr) w = 0. \tag{9}$$
Testing (9) against $w \in H^1(\mathbb{R})$ and integrating by parts gives the quadratic form identity
$$Q_{s^2}[w] := s^2 M[w] + W[w] = 0, \tag{10}$$
with $M[w]$ and $W[w]$ defined in (2) and (3).

## Self-adjointness, essential spectrum, and simplicity {#sec.selfadjoint}

Because $|\tanh(y/L)| < 1$ on $\mathbb{R}$, the density satisfies the uniform two-sided bounds
$$\rho_{\min} := (1 - A)\rho_0 < \rho(y) < (1 + A)\rho_0 =: \rho_{\max} \qquad \forall y \in \mathbb{R}. \tag{11}$$
Consequently, $M[w]$ satisfies $\rho_{\min} M_0[w]/\rho_0 < M[w] < \rho_{\max} M_0[w]/\rho_0$ for every $w \in H^1(\mathbb{R}) \setminus \{0\}$. Since $k > 0$, $M_0[w] = \rho_0(\|w'\|_{L^2}^2 + k^2\|w\|_{L^2}^2)$ is equivalent to the standard $H^1(\mathbb{R})$ norm squared, so $\mathcal{H} := (H^1(\mathbb{R}), \langle\cdot,\cdot\rangle_M)$ is a Hilbert space.

```{=latex}
\begin{lemma}[Bounded self-adjoint realization and essential spectrum]\label{lem:sa}
```

On the Hilbert space $\mathcal{H}$, the sesquilinear form $W[u, v]$ is represented by a bounded self-adjoint operator $\mathcal{A} = \mathcal{A}_{\mathrm{mag}} - \mathcal{K}$, where $\langle \mathcal{A}_{\mathrm{mag}} u, v \rangle_M = k^2 B_0^2 \int_{\mathbb{R}} (u'\bar{v}' + k^2 u\bar{v})\,dy$ and $\langle \mathcal{K} u, v \rangle_M = g k^2 \int_{\mathbb{R}} \rho'(y) u\bar{v}\,dy$. Moreover:
1. $\mathcal{K}$ is compact and nonnegative on $\mathcal{H}$, and $\frac{k^2 B_0^2}{(1+A)\rho_0} I \le \mathcal{A}_{\mathrm{mag}} \le \frac{k^2 B_0^2}{(1-A)\rho_0} I$.
2. By Weyl's essential spectrum theorem, $\sigma_{\mathrm{ess}}(\mathcal{A}) = \sigma_{\mathrm{ess}}(\mathcal{A}_{\mathrm{mag}}) \subset \bigl[\frac{k^2 B_0^2}{(1+A)\rho_0}, \frac{k^2 B_0^2}{(1-A)\rho_0}\bigr]$ with $\min\sigma_{\mathrm{ess}}(\mathcal{A}) = \frac{k^2 B_0^2}{(1+A)\rho_0} > 0$.
3. Every unstable mode ($\mathrm{Re}\,s > 0$) has $s^2 > 0$, and $-s^2$ is a simple isolated negative eigenvalue of $\mathcal{A}$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.sa
label: PROVED
-->

*Proof.* By (11), the boundedness bounds $\frac{k^2 B_0^2}{(1+A)\rho_0} M[w] \le \langle \mathcal{A}_{\mathrm{mag}} w, w \rangle_M \le \frac{k^2 B_0^2}{(1-A)\rho_0} M[w]$ hold for all $w \in \mathcal{H}$, and Riesz representation defines bounded self-adjoint operators $\mathcal{A}_{\mathrm{mag}}$ and $\mathcal{K}$ [Kat95]. Since $\rho'(y) = \frac{\Delta\rho}{L}\mathrm{sech}^2(y/L) > 0$ decays exponentially as $|y| \to \infty$, Rellich-Kondrachov compactness on $[-R, R]$ combined with $\sup_{|y|\ge R} \rho'(y) \le \frac{\Delta\rho}{L}\mathrm{sech}^2(R/L) \to 0$ as $R \to \infty$ shows that $\mathcal{K}$ is compact from $H^1(\mathbb{R})$ to $\mathcal{H}$ [RS78, Ch. XIII]. By Weyl's theorem, $\sigma_{\mathrm{ess}}(\mathcal{A}) = \sigma_{\mathrm{ess}}(\mathcal{A}_{\mathrm{mag}}) \subset \bigl[\frac{k^2 B_0^2}{(1+A)\rho_0}, \frac{k^2 B_0^2}{(1-A)\rho_0}\bigr]$. Testing with scaled Weyl sequences $w_n(y) = n^{-1/2}\chi((y - y_n)/n)$ for a fixed nonzero cutoff $\chi \in C_c^\infty(\mathbb{R})$ and $y_n := n^2$ (so $\mathrm{supp}(w_n) \subset (0, \infty)$ shifts monotonically to $+\infty$ with $y_n/n = n \to +\infty$, giving $M[w_n] \asymp 1$ and $\rho(y) \to (1+A)\rho_0$ uniformly on $\mathrm{supp}(w_n)$), normalizing $\widehat{w}_n := w_n / \|w_n\|_{\mathcal{H}}$ yields $\|(\mathcal{A} - \frac{k^2 B_0^2}{(1+A)\rho_0}) \widehat{w}_n\|_{\mathcal{H}} \to 0$ while $\widehat{w}_n \rightharpoonup 0$, proving $\min \sigma_{\mathrm{ess}}(\mathcal{A}) = \frac{k^2 B_0^2}{(1+A)\rho_0} > 0$.

Any normal mode $w \in \mathcal{H} \setminus \{0\}$ with $\mathcal{A} w = -s^2 w$ satisfies $s^2 = -\langle \mathcal{A} w, w \rangle_M / M[w] \in \mathbb{R}$, ruling out complex oscillatory growth ($\mathrm{Im}(s^2) \neq 0$). Thus $\mathrm{Re}\,s > 0$ forces $s^2 > 0$, so $-s^2 < 0 < \min\sigma_{\mathrm{ess}}(\mathcal{A})$ lies in the discrete spectrum of finite multiplicity. Finally, for fixed $s^2 > 0$, $p(y) := \rho(y) s^2 + k^2 B_0^2 \ge \rho_{\min} s^2 + k^2 B_0^2 > 0$ is smooth and uniformly positive, so elliptic regularity places any weak solution $w \in H^1(\mathbb{R})$ in $W^{2,2}(\mathbb{R}) \subset C^1(\mathbb{R})$ with $w(y), w'(y) \to 0$ as $|y| \to \infty$. If $w_1, w_2$ solve (9) at the same $s^2 > 0$, their flux Wronskian $p(y)(w_1 w_2' - w_1' w_2)$ is constant on $\mathbb{R}$ and vanishes at $\pm\infty$, forcing linear dependence and simplicity. $\square$

By Courant-Fischer min-max on $\mathcal{H}$ for the discrete eigenvalues $\mu_0 < \mu_1 < \cdots < \mu_{N_{\mathrm{RT}}-1} < 0$ of $\mathcal{A}$ below $0 < \min\sigma_{\mathrm{ess}}(\mathcal{A})$, $N_{\mathrm{RT}}$ equals the maximal dimension of subspaces $V \subset H^1(\mathbb{R})$ on which $W|_V < 0$, and the $j$-th squared growth rate satisfies
$$s_j^2 = -\mu_j = \max_{\substack{V \subset H^1(\mathbb{R}) \\ \dim V = j+1}} \min_{w \in V \setminus \{0\}} \frac{-W[w]}{M[w]} > 0 \qquad (0 \le j < N_{\mathrm{RT}}). \tag{12}$$

# Marginal Pöschl-Teller reduction and exact count {#sec.count}

## Cancellation of inertia and Darboux factorization {#sec.darboux}

Evaluating the potential form $W[w]$ at $s^2 = 0$ with $\rho'(y) = \frac{\Delta\rho}{L}\mathrm{sech}^2(y/L)$ factors out $k^2 B_0^2 > 0$ identically:
$$W[w] = k^2 B_0^2 \int_{\mathbb{R}} \Bigl(|w'(y)|^2 + k^2 |w(y)|^2 - \frac{g\Delta\rho}{L B_0^2}\mathrm{sech}^2(y/L)|w(y)|^2\Bigr)\,dy. \tag{13}$$
Changing variables to $t = y/L$ and $\tilde{w}(t) = w(L t)$ gives
$$W[w] = \frac{k^2 B_0^2}{L}\Bigl(\langle T_\nu \tilde{w}, \tilde{w} \rangle_{L^2(\mathbb{R})} + q^2 \|\tilde{w}\|_{L^2(\mathbb{R})}^2\Bigr), \qquad T_\nu := -\partial_t^2 - \nu(\nu+1)\mathrm{sech}^2 t, \tag{14}$$
where $q = k L > 0$ and $\nu(\nu+1) = g\Delta\rho L / B_0^2$ as in (1). Notice that the physical $1/L$ derivative factor in $\rho'(y)$ combines with $dy = L\,dt$ and $L^2$ from $\partial_y^2 = L^{-2}\partial_t^2$ to produce the linear $L$ factor inside $\nu(\nu+1) = g\Delta\rho L / B_0^2$.

```{=latex}
\begin{proposition}[Exact Pöschl-Teller discrete spectrum]\label{prop:pt}
```

For every $\nu > 0$, the self-adjoint Schrödinger operator $T_\nu = -\partial_t^2 - \nu(\nu+1)\mathrm{sech}^2 t$ on $L^2(\mathbb{R})$ has $\sigma_{\mathrm{ess}}(T_\nu) = [0, \infty)$ and simple discrete negative eigenvalues given precisely by
$$E_j(\nu) = -(\nu - j)^2, \qquad j \in \mathbb{Z}, \quad 0 \le j < \nu, \tag{15}$$
with no embedded eigenvalues at $0$ (including when $\nu \in \mathbb{Z}_{\ge 1}$). The corresponding unnormalized bound states are given iteratively by $\psi_{\nu, 0}(t) = \mathrm{sech}^\nu(t)$ and $\psi_{\nu, j}(t) = A_\nu^* \psi_{\nu-1, j-1}(t)$ for $1 \le j < \nu$, where $A_\nu := \partial_t + \nu\tanh t$ and $A_\nu^* := -\partial_t + \nu\tanh t$. In particular, $\psi_{\nu, 1}(t) = (2\nu - 1)\tanh t\,\mathrm{sech}^{\nu-1}(t)$ ($\nu > 1$) and $\psi_{\nu, 2}(t) = (2\nu-3)\bigl[(2\nu-1)\tanh^2 t - 1\bigr]\mathrm{sech}^{\nu-2}(t)$ ($\nu > 2$).

```{=latex}
\end{proposition}
```

<!-- statement
id: prop.pt
label: PROVED
certificate: results/verify_exact.txt
-->

(*Scope note:* Both `results/verify_exact.txt` and `results/lean_check.txt` (`pt_factorization_step`) certify the rational Darboux intertwining identity and algebraic staircase counts rather than $L^2(\mathbb{R})$ spectral completeness.)

*Proof.* Using $\partial_t \tanh t = \mathrm{sech}^2 t$ and $\tanh^2 t = 1 - \mathrm{sech}^2 t$, direct algebraic expansion gives the Darboux intertwining identities (formalized in Lean 4 as `pt_factorization_step` and checked symbolically with zero residual):
$$\begin{aligned}
A_\nu^* A_\nu &= -\partial_t^2 - \nu(\nu+1)\mathrm{sech}^2 t + \nu^2 = T_\nu + \nu^2, \\
A_\nu A_\nu^* &= -\partial_t^2 - \nu(\nu-1)\mathrm{sech}^2 t + \nu^2 = T_{\nu-1} + \nu^2.
\end{aligned} \tag{16}$$
Since $A_\nu^* A_\nu \ge 0$, we have $T_\nu \ge -\nu^2$, and $A_\nu \psi_{\nu, 0} = 0$ solves $T_\nu \psi_{\nu, 0} = -\nu^2 \psi_{\nu, 0}$ with $\psi_{\nu, 0}(t) = \mathrm{sech}^\nu(t) \in L^2(\mathbb{R})$ for all $\nu > 0$. By Sturm-Liouville simplicity on $\mathbb{R}$, $-\nu^2$ is the simple ground state.

For any eigenpair $T_\nu \psi = E \psi$ with $E \in (-\nu^2, 0]$ and $\psi \in H^2(\mathbb{R}) \setminus \{0\}$, $A_\nu \psi \in H^1(\mathbb{R})$ cannot vanish (otherwise $\psi \propto \mathrm{sech}^\nu t$ and $E = -\nu^2$), and (16) gives $T_{\nu-1}(A_\nu \psi) = E (A_\nu \psi)$ in $H^1$ weak form (hence in $H^2(\mathbb{R})$). Conversely, when $\nu > 1$, if $T_{\nu-1}\phi = E\phi$ with $E < 0$ and $\phi \in H^2(\mathbb{R})\setminus \{0\}$, then $\psi := A_\nu^* \phi \in H^1(\mathbb{R})$ satisfies $T_\nu \psi = E \psi$ and $A_\nu \psi = (T_{\nu-1} + \nu^2)\phi = (E + \nu^2)\phi \neq 0$ (since $\nu > 1$ ensures $E \ge -(\nu-1)^2 > -\nu^2$). Thus for $\nu > 1$, $E \in (-\nu^2, 0)$ is an eigenvalue of $T_\nu$ if and only if $E$ is a negative eigenvalue of $T_{\nu-1}$, and a zero-energy eigenpair $T_\nu\psi = 0$ descends to $T_{\nu-1}(A_\nu\psi) = 0$.

When $0 < \nu < 1$, $\nu(1-\nu) > 0$ so $\langle T_{\nu-1} \varphi, \varphi \rangle_{L^2} = \|\varphi'\|_{L^2}^2 + \nu(1-\nu)\int_{\mathbb{R}} \mathrm{sech}^2 t\,|\varphi|^2\,dt > 0$ for every $\varphi \in H^1(\mathbb{R}) \setminus \{0\}$, leaving no eigenvalues in $[-\infty, 0]$ for $T_{\nu-1}$; hence $T_\nu$ itself cannot satisfy $T_\nu \psi = 0$ (because $A_\nu\psi \neq 0$ would solve $T_{\nu-1}(A_\nu\psi) = 0$). When $\nu = 1$, $T_0 = -\partial_t^2$ has $\sigma_{\mathrm{ess}}(T_0) = [0, \infty)$ with no $L^2(\mathbb{R})$ kernel ($T_0 \phi = 0 \implies \phi'' = 0 \implies \phi = 0$), ruling out both $E \in (-1, 0)$ and $E = 0$ for $T_1$. Since $\mathrm{sech}^2 t$ is $-\partial_t^2$-compact [RS78, Ch. XIII], $\sigma_{\mathrm{ess}}(T_\nu) = [0, \infty)$ for all $\nu > 0$, and by induction on $\lfloor \nu \rfloor$ the entire nonpositive point spectrum of $T_\nu$ consists precisely of $E_j(\nu) = -(\nu - j)^2$ for integers $0 \le j < \nu$, each simple, with $\psi_{\nu, j} = A_\nu^* \cdots A_{\nu-j+1}^* \psi_{\nu-j, 0} \in L^2(\mathbb{R})$. $\square$

## Proof of Theorem \ref{thm:count} {#sec.proofcount}

*Proof of Theorem \ref{thm:count}.* Part 1 is proved in Lemma \ref{lem:sa} and (12). For Part 2, by (14) and Proposition \ref{prop:pt}, the negative Morse index of $W$ on $H^1(\mathbb{R})$ equals the number of eigenvalues $E_j(\nu) = -(\nu - j)^2$ ($0 \le j < \nu$) of $T_\nu$ satisfying $-(\nu - j)^2 < -q^2$. Since $\nu - j > 0$ and $q > 0$, this holds if and only if $\nu - j > q$, i.e., $j < \nu - q$. For any real $x$, the number of nonnegative integers $j < x$ is $\max(0, \lceil x \rceil)$, yielding (4). Because $\nu$ depends only on $c = g\Delta\rho L / B_0^2$, $N_{\mathrm{RT}}$ is independent of $A \in (0, 1)$ at fixed $\Delta\rho = A\rho_0$. (At fixed $\rho_0$, $\Delta\rho = A\rho_0$ grows linearly with $A$, increasing $N_{\mathrm{RT}}$.)

For the cutoff and magnetic thresholds, $N_{\mathrm{RT}} \ge 1 \iff \nu > q = k L \iff k < \nu / L =: k_c$. Likewise, for each $j \in \mathbb{Z}_{\ge 0}$, since $\nu > 0$ and $q + j > 0$, strict monotonicity of $x \mapsto x(x+1)$ on $(0, \infty)$ yields
$$\begin{aligned}
q + j < \nu &\iff (q + j)(q + j + 1) < \nu(\nu + 1) = \frac{g\Delta\rho L}{B_0^2} \\
&\iff B_0^2 < B_{\mathrm{crit}, j}^2 = \frac{g\Delta\rho L}{(q+j)(q+j+1)}.
\end{aligned} \tag{17}$$
At $B_0^2 = B_{\mathrm{crit}, j}^2$, $\nu = q + j > j$, so $E_j(\nu) = -q^2$ gives $W[w_j] = 0$ on $w_j(y) = \psi_{\nu, j}(y/L) \in H^1(\mathbb{R})$, which lies at neutral stability $s_j^2 = 0$ and is excluded from the strict unstable count $N_{\mathrm{RT}}$. (Both the Atwood-independence equivalence and the magnetic threshold equivalences are formalized in Lean 4 as `rt_atwood_independent_count` and `rt_critical_magnetic_thresholds`.) $\square$

# Non-Boussinesq sandwich and sharp limits {#sec.sandwich}

## Variational sandwich proof {#sec.proofsandwich}

To relate the true non-Boussinesq growth rates $s_j^2$ ($0 \le j < N_{\mathrm{RT}}$) to the closed-form Boussinesq rates $U_j$ in (6), observe first what happens when the inertia weight $\rho(y)$ in $M[w]$ is replaced by the constant $\rho_0$, leaving the buoyancy drive $\rho'(y)$ unchanged in $W[w]$. In that Boussinesq problem $W[w] = -\sigma M_0[w]$, the differential equation reads
$$-\bigl((\rho_0 \sigma + k^2 B_0^2) w'\bigr)' + k^2\bigl(\rho_0 \sigma + k^2 B_0^2 - g\rho'(y)\bigr) w = 0, \tag{18}$$
which is identical to the marginal equation (13) with $B_0^2$ replaced by $B_{\mathrm{eff}}^2(\sigma) := B_0^2 + \rho_0 \sigma / k^2$. By Proposition \ref{prop:pt}, the $j$-th negative eigenvalue $-\sigma_j = -U_j < 0$ of $W$ in the $M_0$-metric therefore solves $B_0^2 + \rho_0 U_j / k^2 = B_{\mathrm{crit}, j}^2$, which is precisely (6):
$$U_j = \max_{\substack{V \subset H^1(\mathbb{R}) \\ \dim V = j+1}} \min_{w \in V \setminus \{0\}} \frac{-W[w]}{M_0[w]} = \frac{k^2\bigl(B_{\mathrm{crit}, j}^2 - B_0^2\bigr)}{\rho_0} > 0 \qquad (0 \le j < N_{\mathrm{RT}}). \tag{19}$$

*Proof of Theorem \ref{thm:sandwich}(1).* Fix any $0 \le j < N_{\mathrm{RT}}$. By (11), $(1 - A) M_0[w] < M[w] < (1 + A) M_0[w]$ for all $w \in H^1(\mathbb{R}) \setminus \{0\}$.
- *Upper bound ($s_j^2 < U_j/(1-A)$):* Let $V_* = \mathrm{span}\{w_0, \dots, w_j\} \subset H^1(\mathbb{R})$ be the $(j+1)$-dimensional span of the first $j+1$ eigenfunctions of $\mathcal{A}$ in $\mathcal{H}$. On $V_* \setminus \{0\}$, $-W[w] / M[w] \ge s_j^2 > 0$, so $-W[w] > 0$ everywhere on $V_* \setminus \{0\}$. On the compact unit sphere $S_* := \{w \in V_* : M_0[w] = 1\}$, the continuous positive difference $\frac{-W[w]}{(1-A)M_0[w]} - \frac{-W[w]}{M[w]}$ attains a strictly positive minimum $\delta > 0$. By (12) and (19),
$$\begin{aligned}
s_j^2 = \min_{w \in S_*} \frac{-W[w]}{M[w]} &\le \min_{w \in S_*} \frac{-W[w]}{(1-A)M_0[w]} - \delta \\
&< \max_{\dim V = j+1} \min_{w \in V \setminus \{0\}} \frac{-W[w]}{(1-A)M_0[w]} = \frac{U_j}{1 - A}.
\end{aligned} \tag{20}$$
- *Lower bound ($U_j/(1+A) < s_j^2$):* Let $V_0 \subset H^1(\mathbb{R})$ be the $(j+1)$-dimensional maximizing subspace attaining $U_j > 0$ in (19), namely the span of the first $j+1$ eigenfunctions of $W$ in the $M_0$-metric (corresponding to the individual indices $\nu_i = q + i$ and thresholds $B_0^2 + \rho_0 U_i / k^2 = B_{\mathrm{crit}, i}^2$ for $0 \le i \le j$). On its compact unit sphere $S_0 := \{w \in V_0 : M_0[w] = 1\}$, $-W[w] > 0$ everywhere, so $\frac{-W[w]}{M[w]} - \frac{-W[w]}{(1+A)M_0[w]}$ attains a positive minimum $\delta_0 > 0$, yielding
$$\frac{U_j}{1 + A} = \min_{w \in S_0} \frac{-W[w]}{(1+A)M_0[w]} < \min_{w \in S_0} \frac{-W[w]}{M[w]} \le s_j^2. \tag{21}$$
Combining (20) and (21) proves (7). (The rational Rayleigh-quotient sandwich algebra is formalized in Lean 4 as `rt_nonboussinesq_sandwich`.) $\square$

## Boussinesq ($A \to 0^+$) and Chandrasekhar ($L \to 0^+$) limits {#sec.limits}

*Proof of Theorem \ref{thm:sandwich}(2) and (3).*
For Part 2 (Boussinesq limit), fix $\Delta\rho > 0$ and $(g, L, B_0, k)$ and set $\rho_0 = \Delta\rho/A$. Since $c = g\Delta\rho L / B_0^2$ is independent of $A$, $\nu$, $N_{\mathrm{RT}}$, and $\widehat{U}_j := \rho_0 U_j = k^2(B_{\mathrm{crit}, j}^2 - B_0^2)$ remain fixed for all $A \in (0, 1)$. Multiplying (7) by $\rho_0$ gives $\frac{\widehat{U}_j}{1+A} < \rho_0 s_j^2 < \frac{\widehat{U}_j}{1-A}$, whence
$$-\frac{A}{1+A} < \frac{\rho_0 s_j^2 - \widehat{U}_j}{\widehat{U}_j} < \frac{A}{1-A} \implies \frac{|\rho_0 s_j^2 - \widehat{U}_j|}{\widehat{U}_j} < \frac{A}{1-A} \to 0 \quad (A \to 0^+). \tag{22}$$
(Moreover, because the $M_0$-eigenfunctions $\psi_j$ have definite parity while $\tanh(y/L)$ is odd, $\int_{\mathbb{R}} \tanh(y/L)(|\psi_j'|^2 + k^2|\psi_j|^2)\,dy = 0$, so first-order perturbation theory vanishes and the true deviation scales as $O(A^2)$, confirmed numerically in Section \ref{sec.verify}.)

For Part 3 (Chandrasekhar sharp-interface limit $L \to 0^+$), fix $(\rho_0, A, g, B_0, k)$ with $\Delta\rho = A\rho_0$ and set $k_c^{\mathrm{Ch}} := g\Delta\rho / B_0^2$. From $\nu(\nu+1) = k_c^{\mathrm{Ch}} L$ we have $\nu / L = k_c^{\mathrm{Ch}} / (1 + \nu)$, so $k_c(L) < k_c^{\mathrm{Ch}}$ and
$$0 < k_c^{\mathrm{Ch}} - k_c(L) = k_c^{\mathrm{Ch}} \frac{\nu}{1 + \nu} < k_c^{\mathrm{Ch}} \nu < (k_c^{\mathrm{Ch}})^2 L \longrightarrow 0 \qquad (L \to 0^+). \tag{23}$$
For every overtone $j \ge 1$, $B_{\mathrm{crit}, j}^2(L) = \frac{g\Delta\rho L}{(kL+j)(kL+j+1)} < \frac{g\Delta\rho L}{2}$, so $B_{\mathrm{crit}, j}^2(L) < B_0^2$ whenever $L < 2 B_0^2 / (g\Delta\rho)$, stabilizing all $j \ge 1$. For $j = 0$, $B_{\mathrm{crit}, 0}^2(L) = \frac{g\Delta\rho}{k(1 + kL)}$ satisfies $0 < g\Delta\rho/k - B_{\mathrm{crit}, 0}^2(L) = \frac{g\Delta\rho L}{1 + kL} < g\Delta\rho L \to 0$, so $U_0(L) \to s_{\mathrm{Ch}}^2 := (g k \Delta\rho - k^2 B_0^2)/\rho_0$. (All rational bounds in (22)--(23) are formalized in Lean 4 as `rt_boussinesq_and_sharp_limits`.)

To prove that the true non-Boussinesq growth rate $s_0^2(L)$ itself converges to $s_{\mathrm{Ch}}^2$ (rather than only lying inside $[s_{\mathrm{Ch}}^2/(1+A), s_{\mathrm{Ch}}^2/(1-A)]$) when $k < k_c^{\mathrm{Ch}}$ (so $s_{\mathrm{Ch}}^2 > 0$), take $L$ small enough that $N_{\mathrm{RT}}(L) = 1$, let $w_L \in H^1(\mathbb{R})$ be the fundamental eigenfunction normalized by $M_0[w_L] = \rho_0$, and let $w_{\mathrm{Ch}}(y) := \frac{1}{\sqrt{2k}} e^{-k|y|} \in H^1(\mathbb{R})$. Direct integration gives $\|w_{\mathrm{Ch}}'\|_{L^2}^2 + k^2\|w_{\mathrm{Ch}}\|_{L^2}^2 = 2\int_0^\infty (2k^2)\frac{1}{2k}e^{-2ky}\,dy = 1$, so $M_0[w_{\mathrm{Ch}}] = \rho_0$; because $|w_{\mathrm{Ch}}|^2$ and $|w_{\mathrm{Ch}}'|^2$ are even while $\tanh(y/L)$ is odd, $M[w_{\mathrm{Ch}}] = M_0[w_{\mathrm{Ch}}] = \rho_0$ identically for all $L > 0$, while $\int_{\mathbb{R}} \frac{\Delta\rho}{L}\mathrm{sech}^2(y/L) \frac{1}{2k}e^{-2k|y|}\,dy = \frac{\Delta\rho}{k} - O(L)$, yielding $s_0^2(L) \ge -W[w_{\mathrm{Ch}}]/\rho_0 = s_{\mathrm{Ch}}^2 - O(L)$. Combined with the upper bound $s_0^2(L) < U_0(L)/(1-A)$, $s_0^2(L)$ stays uniformly bounded away from $0$ and $\infty$ as $L \to 0^+$. Along any sequence $L_n \to 0^+$ with $s_0^2(L_n) \to s_*^2 > 0$, $w_{L_n}$ is bounded in $H^1(\mathbb{R})$, so after passing to a subsequence $w_{L_n} \rightharpoonup w_*$ weakly in $H^1(\mathbb{R})$ and locally uniformly on $\mathbb{R}$ (so $w_{L_n}(0) \to w_*(0)$). Passing to the limit in the weak Euler-Lagrange equation (9) against any test function $\varphi \in C_c^\infty(\mathbb{R})$, dominated convergence gives $\rho(y; L_n) \to \rho_{\mathrm{step}}(y) := \rho_0(1 + A\,\mathrm{sgn}(y))$ in $L^2_{\mathrm{loc}}(\mathbb{R})$ while $\rho'(y; L_n) \to 2\Delta\rho\,\delta_0$ in $H^{-1}(\mathbb{R})$, yielding
$$\int_{\mathbb{R}} \bigl(\rho_{\mathrm{step}}(y) s_*^2 + k^2 B_0^2\bigr)(w_*' \varphi' + k^2 w_* \varphi)\,dy = 2 g k^2 \Delta\rho\, w_*(0)\varphi(0) \qquad \forall \varphi \in C_c^\infty(\mathbb{R}). \tag{24}$$
Testing (9) with $\varphi = w_{L_n}$ shows $2 g k^2 \Delta\rho |w_*(0)|^2 = \lim_{n\to\infty} g k^2 \int \rho' |w_{L_n}|^2 \ge \rho_{\min} s_*^2 + k^2 B_0^2 > 0$, so $w_*(0) \neq 0$ and $w_* \neq 0$. (In particular, $s_*^2 = 0$ is excluded by the uniform lower bound $s_0^2(L_n) \ge s_{\mathrm{Ch}}^2 - O(L_n)$ with $s_{\mathrm{Ch}}^2 > 0$; had $s_*^2$ vanished, (24) with $w_*(0) \neq 0$ would force $k = k_c^{\mathrm{Ch}}$.) On $(0, \infty)$ and $(-\infty, 0)$, $\rho_{\mathrm{step}}$ is constant, so (24) forces $w_*(y) = w_*(0) e^{-k|y|}$ and the jump at $y = 0$ gives
$$k(\rho_{\max} + \rho_{\min}) s_*^2 + 2 k^3 B_0^2 = 2 g k^2 \Delta\rho \implies s_*^2 = \frac{g k \Delta\rho - k^2 B_0^2}{\rho_0} = s_{\mathrm{Ch}}^2. \tag{25}$$
Because the limit $s_{\mathrm{Ch}}^2$ is independent of the subsequence, $s_0^2(L) \to s_{\mathrm{Ch}}^2$ as $L \to 0^+$. $\square$

Figure \ref{fig:modes} shows the exact closed-form Pöschl-Teller marginal eigenfunctions $\psi_{\nu, j}$ ($j = 0, 1, 2$) alongside the convergence of $k_c(L)$ and $s_0^2(L)$ to Chandrasekhar's sharp-interface limits as $L \to 0^+$.

![Exact Pöschl-Teller marginal modes and sharp-interface convergence. Panel (a) displays the buoyancy drive $\mathrm{sech}^2(y/L)$ (shaded amber) and the normalized closed-form marginal eigenfunctions $\psi_{\nu, 0}$ (solid blue), $\psi_{\nu, 1}$ (dashed vermilion), and $\psi_{\nu, 2}$ (dot-dashed purple) at $\nu \approx 3.22$ as functions of $t = y/L$. Panel (b) plots the magnetic cutoff $k_c(L) = \nu/L$ (blue circles) and fundamental growth rate $s_0^2(L)$ (vermilion squares) for $\rho_0 = 1.7$, $A = 0.8$, $g = 9.0$, $B_0 = 1.5$, and $k = 1.0$, converging toward Chandrasekhar's sharp-interface limits $k_c^{\mathrm{Ch}} = 5.44$ (dashed blue) and $s_{\mathrm{Ch}}^2 \approx 5.88$ (dotted vermilion) as $L \to 0^+$.\label{fig:modes}](figures/fig2_modes_and_limits.pdf){width=98%}

<!-- audio-description
Two-panel figure. Panel (a) plots the symmetric bell-shaped buoyancy drive sech^2(y/L) shaded translucent amber, the positive even j=0 fundamental mode (solid blue), the antisymmetric j=1 mode with one node at t=0 (dashed vermilion), and the symmetric j=2 mode with two nodes near t = +-0.58 (dot-dashed purple) over t in [-4, 4]. Panel (b) shows cutoff k_c(L) (blue circles) and fundamental squared growth rate s_0^2(L) (vermilion squares) rising steadily as interface thickness L decreases from 1.2 toward 0.015, approaching the horizontal dashed blue line k_c^Ch = 5.44 and dotted vermilion line s_Ch^2 near 5.88.
-->

As $L$ shrinks toward zero, the localized $\mathrm{sech}^2(y/L)$ well concentrates toward a Dirac mass while the fundamental marginal mode $\psi_{\nu, 0}$ broadens toward the exponential Chandrasekhar profile $e^{-k|y|}$, matching Figure \ref{fig:modes}(b). Section \ref{sec.verify} summarizes the machine-checked algebraic certificates and multi-solver numerical cross-checks verifying every bound above.

# Formalization and numerical verification {#sec.verify}

The rational and algebraic core theorems (Darboux intertwining identity `pt_factorization_step`, uniqueness of $\nu$, integer ceiling count equivalence `rt_atwood_independent_count`, magnetic threshold inequalities `rt_critical_magnetic_thresholds`, single-quotient variational sandwich algebra `rt_nonboussinesq_sandwich`, and rational asymptotic rates `rt_boussinesq_and_sharp_limits`) are formalized in standalone Lean 4 (`v4.36.0`, zero Mathlib dependencies) under `lean/MhdRtTanh/` (`0` `sorry`, standard axioms `propext`, `Classical.choice`, `Quot.sound` only, verified by `lake build` and `lake env leanchecker MhdRtTanh`). The separate standalone file `lean/Challenge.lean` (`121` lines) serves as the `MT-434` statement-audit stub audited by `lean-challenge-check`, containing the same five theorem declarations with five `sorry` placeholders and non-strict (`<=`) rational single-quotient inequalities. Complementing Lean 4, a zero-`libm` ISO C99 interval certifier (`code/verify_mhd_rt.c`, compiled without `-lm` under `-std=c99 -pedantic -Wall -Wextra -Werror -ffp-contract=off -mno-fma -fno-builtin`) certifies 10 printed `CASE` algebraic benchmarks, 196 contiguous $(A, L)$ box inequalities ($A \in [1/16, 15/16]$, $L \in [1/2, 4]$; integer mode counts are certified at discrete benchmarks rather than uniformly across boxes), exact `%a` hexadecimal bounds, explicit `TRIAL_WITNESS sech(y/L)` full-line Rayleigh-quotient bounds, and 5 paired control/sabotage cases (`1` positive control accepted, `4` mutants rejected), with byte-identical outputs (`SHA-256` `2d4509b9228b0728...`) logged across GCC 15.2 (`results/c99_certify.txt`, `-O0 == -O1 == -O2 == -O3 == -O1 -fsanitize=undefined`) and GCC 13.3 (`results/c99_gcc13.txt`, `FMA=0`). These C99 and Lean logs certify algebraic bounds, counts at discrete benchmarks, and variational witnesses rather than PDE eigenvalues.

Independent PDE eigenvalue cross-checks (`scripts/verify_50digit.py`, `code/verify_mhd_rt.py`) combine SymPy exact zero-residual symbolic checks of (16) and $\psi_{\nu, 0}, \psi_{\nu, 1}, \psi_{\nu, 2}$, exact `fractions.Fraction` identities at $\nu = 3$, 50-digit working-precision `mpmath` RK4 two-sided shooting ($T_{\mathrm{box}} = 14$, $N = 320$), DOP853 ODE shooting ($T_{\mathrm{box}} = 18$, asserting $|s_0^2(18) - s_0^2(22)| < 10^{-10}$ inside `scripts/verify_50digit.py`), Chebyshev pseudospectral collocation ($Y = 24$, $N = 280$), and P1 finite-element eigensolves ($Y = 24$, $N = 1600$). Expanding the Chebyshev and FEM truncation horizon from $10 L$ to $24 L$ eliminates boundary clipping at small $q = kL = 0.50$, bringing all four solvers into close quantitative agreement across the checked benchmarks (observed maximum discrepancies $\le 7.09 \times 10^{-10}$ between Chebyshev and DOP853, $\le 6.0 \times 10^{-7}$ [`5.96e-07` rounded in the log] between 50-digit RK4 and DOP853, and $\le 1.35 \times 10^{-4}$ between P1 FEM and DOP853); Tables 1 and 2 summarize representative values calibrated to verified solver agreement.

| $k$ | $q$ | Mode | $U_j / (1+A)$ | $s_j^2$ (DOP853) | $U_j / (1-A)$ | $\Delta_{\mathrm{CD}}$ |
|:--|:--|:--|:--|:--|:--|:--|
| $0.2$ | $0.50$ | $j=0$ ($N=3$) | $0.503922$ | $1.03965615^*$ | $4.535294$ | $1.29 \times 10^{-10}$ |
| $0.2$ | $0.50$ | $j=1$ ($N=3$) | $0.077255$ | $0.17008856$ | $0.695294$ | $2.76 \times 10^{-11}$ |
| $0.2$ | $0.50$ | $j=2$ ($N=3$) | $0.016303$ | $0.03221678$ | $0.146723$ | $1.48 \times 10^{-10}$ |
| $0.6$ | $1.50$ | $j=0$ ($N=2$) | $0.695294$ | $1.44077172^*$ | $6.257647$ | $8.22 \times 10^{-13}$ |
| $0.6$ | $1.50$ | $j=1$ ($N=2$) | $0.146723$ | $0.28715629^*$ | $1.320504$ | $7.09 \times 10^{-10}$ |
| $1.0$ | $2.50$ | $j=0$ ($N=1$) | $0.407563$ | $0.78285059$ | $3.668067$ | $3.43 \times 10^{-10}$ |
| $1.5$ | $3.75$ | ($N=0$) | n/a | n/a | n/a | n/a |

: Non-unit parameter verification at $L = 2.5$, $\rho_0 = 1.7$, $g = 9.0$, $A = 0.8$, $B_0 = 1.5$ ($\nu \approx 3.221559$, $k_c \approx 1.288624$), reporting full-line DOP853 values on $T_{\mathrm{box}} = 18$ (asserted in `scripts/verify_50digit.py` to match $T_{\mathrm{box}} = 22$ within $10^{-10}$), with $q = kL$ and observed Chebyshev-DOP853 discrepancy $\Delta_{\mathrm{CD}}$ ($Y = 24.0$, $N = 280$; P1 FEM $N=1600$ agrees to $\le 1.35 \times 10^{-4}$). Starred entries $^*$ are also cross-checked by 50-digit RK4 shooting (observed discrepancy $< 6.0 \times 10^{-7}$, reported as `5.96e-07` in `results/verify_50digit.txt`).\label{tab:nonunit}

Across fixed density half-jump $\Delta\rho = 1.36$, varying the Atwood number $A$ from $0.05$ to $0.99$ tests both Atwood invariance of $N_{\mathrm{RT}}$ and the $O(A^2)$ parity convergence toward the Boussinesq benchmark, while shrinking the thickness parameter $L \to 0^+$ at fixed $\rho_0 = 1.7$ tests approach to Chandrasekhar's sharp-interface limits. Table \ref{tab:limits} records representative values from both asymptotic sweeps.

| Limit / sweep | Parameter | $N_{\mathrm{RT}}$ | Measured value | Bound / target |
|:--|:--|:--|:--|:--|
| Atwood ($\Delta\rho = 1.36$) | $A = 0.05$ | $2$ | $\mathrm{ratio} = 1.000444$ | $[0.95238, 1.05263]$ |
| Atwood ($\Delta\rho = 1.36$) | $A = 0.50$ | $2$ | $\mathrm{ratio} = 1.048879$ | $[0.66667, 2.00000]$ |
| Atwood ($\Delta\rho = 1.36$) | $A = 0.99$ | $2$ | $\mathrm{ratio} = 1.293601$ | $[0.50251, 100.000]$ |
| Boussinesq ($A \to 0^+$) | $A = 0.10$ | $2$ | $\mathrm{err} = 1.781 \times 10^{-3}$ | $0.1781 A^2 \le 0.1111$ |
| Boussinesq ($A \to 0^+$) | $A = 0.05$ | $2$ | $\mathrm{err} = 4.440 \times 10^{-4}$ | $0.1776 A^2 \le 0.0526$ |
| Chandrasekhar ($L \to 0^+$) | $L = 0.10$ | $1$ | $k_c = 3.911$, $s_0^2 = 5.397$ | $k_c^{\mathrm{Ch}} = 5.44$, $s_{\mathrm{Ch}}^2 = 5.876$ |
| Chandrasekhar ($L \to 0^+$) | $L = 0.01$ | $1$ | $k_c = 5.172$, $s_0^2 = 5.827$ | $k_c^{\mathrm{Ch}} = 5.44$, $s_{\mathrm{Ch}}^2 = 5.876$ |

: Atwood-independence sweep ($A \in [0.05, 0.99]$ at $k = 0.6$, reporting $\mathrm{ratio} = s_0^2 / U_0$), $O(A^2)$ Boussinesq convergence ($\mathrm{err} = |\rho_0 s_0^2 - \widehat{U}_0|/\widehat{U}_0$ at $\Delta\rho = 1.36, k = 0.6$), and Chandrasekhar sharp-interface convergence ($L \to 0^+$ at $k = 1.0, \rho_0 = 1.7, A = 0.8$).\label{tab:limits}

Both empirical sweeps confirm the theoretical asymptotics: at fixed $\Delta\rho = 1.36$, $N_{\mathrm{RT}} = 2$ persists across $A \in [0.05, 0.99]$ with quadratic $O(A^2)$ parity convergence toward the Boussinesq limit, while as $L \to 0^+$ both $k_c(L)$ and $s_0^2(L)$ converge smoothly to Chandrasekhar's sharp-interface values.

# Concluding remarks {#sec.concluding}

We have established the exact Atwood-independent instability count $N_{\mathrm{RT}} = \max(0, \lceil \nu - q \rceil)$, magnetic cutoff $k_c = \nu/L$, critical magnetic field thresholds $B_{\mathrm{crit}, j}^2$, and two-sided growth-rate sandwich $U_j/(1+A) < s_j^2 < U_j/(1-A)$ for the two-dimensional ideal incompressible MHD Rayleigh-Taylor instability with continuous stratification $\rho(y) = \rho_0(1 + A\tanh(y/L))$ across all $A \in (0, 1)$, together with rigorous convergence to both the Boussinesq ($A \to 0^+$) and Chandrasekhar sharp-interface ($L \to 0^+$) limits.

The theorem applies under the stated assumptions: two-dimensional perturbations parallel to a uniform horizontal magnetic field $\mathbf{B}_0 = B_0 \hat{x}$ ($B_0 \neq 0$), ideal incompressible flow without viscosity, resistivity, or compressibility, and a pure hyperbolic-tangent stratification $\rho_0(1 + A\tanh(y/L))$ with $A \in (0, 1)$ on $\mathbb{R}$. Magnetic shear, oblique or transverse fields, finite domain walls, compressibility, and non-tanh density profiles lie outside the scope of these results.

# Code and data {#sec.code}

The code and data are archived at https://github.com/mik-tf/mhd-rayleigh-taylor-tanh-exact-count (DOI: 10.5281/zenodo.25798698): standalone Lean 4.36.0 formalization and `Challenge.lean` (`lean/`), zero-`libm` C99 interval certifier and rational/boundary/sabotage checks (`code/`), 50-digit shooting and spectral verification (`scripts/verify_50digit.py`), figure generation scripts (`figures/`, `intro/figures/`), archived verification logs and SHA-256 manifest (`results/`), and BibTeX bibliography (`references.bib`). Reproducibility targets are provided in `Makefile` (`make c99`, `make check`, `make mpmath`, `make scan`, `make sabotage`, `make lean`, `make figures`, `make pdf`).

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Subrahmanyan Chandrasekhar, whose sharp-interface hydromagnetic stability analysis in *Hydrodynamic and Hydromagnetic Stability*, Chapter X [Cha61], together with the hyperbolic tangent transition-layer studies of Tavakoli, Hadzievski, and Tskhakaya [TT98; THT00], led us to the exact marginal and non-Boussinesq framework developed here.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Grok (xAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search and drafting.

# References {#sec.refs .unnumbered}

- **[BFKK58]** I. B. Bernstein, E. A. Frieman, M. D. Kruskal, and R. M. Kulsrud, *An energy principle for hydromagnetic stability problems*, Proc. R. Soc. Lond. A **244** (1958), 17-40, doi:10.1098/rspa.1958.0023.
- **[Cha61]** S. Chandrasekhar, *Hydrodynamic and Hydromagnetic Stability*, Oxford University Press, 1961.
- **[JJZ21]** F. Jiang, S. Jiang, and Y. Zhao, *On Inhibition of Rayleigh-Taylor Instability by Horizontal Magnetic Field in an Inviscid MHD Fluid with Velocity Damping*, J. Differential Equations **314** (2022), 574-652, doi:10.1016/j.jde.2022.01.013.
- **[Kat95]** T. Kato, *Perturbation Theory for Linear Operators*, Classics in Mathematics, Springer, 1995, doi:10.1007/978-3-642-66282-9.
- **[KS54]** M. Kruskal and M. Schwarzschild, *Some instabilities of a completely ionized plasma*, Proc. R. Soc. Lond. A **223** (1954), 348-360, doi:10.1098/rspa.1954.0120.
- **[Mik89]** K. O. Mikaelian, *Explicit growth rates for the Rayleigh-Taylor instability in exponential density profiles*, Phys. Rev. A **40** (1989), 4801-4803, doi:10.1103/PhysRevA.40.4801.
- **[PT33]** G. Pöschl and E. Teller, *Bemerkungen zur Quantenmechanik des anharmonischen Oszillators*, Z. Phys. **83** (1933), 143-151.
- **[Ray82]** Lord Rayleigh, *Investigation of the character of the equilibrium of an incompressible heavy fluid of variable density*, Proc. London Math. Soc. **s1-14** (1882), 170-177, doi:10.1112/plms/s1-14.1.170.
- **[RS78]** M. Reed and B. Simon, *Methods of Modern Mathematical Physics. IV. Analysis of Operators*, Academic Press, 1978.
- **[THT00]** A. Tavakoli, L. Hadzievski, and D. D. Tskhakaya, *Hydromagnetic Rayleigh-Taylor instability of a transition layer*, Phys. Plasmas **7** (2000), 89-93, doi:10.1063/1.873784.
- **[TT98]** A. Tavakoli and D. D. Tskhakaya, *The Rayleigh-Taylor Instability of Transition Layer*, arXiv:physics/9802011 (1998).
- **[Tay50]** G. I. Taylor, *The instability of liquid surfaces when accelerated in a direction perpendicular to their planes. I*, Proc. R. Soc. Lond. A **201** (1950), 192-196, doi:10.1098/rspa.1950.0052.
- **[Ter12]** J. Terradas, R. Oliver, and J. L. Ballester, *The role of Rayleigh-Taylor instabilities in filament threads*, Astron. Astrophys. **541** (2012), A102, doi:10.1051/0004-6361/201219027.
- **[Vic20]** E. Vickers, I. Ballai, and R. Erdélyi, *Magnetic Rayleigh-Taylor instability at a contact discontinuity with oblique magnetic field*, Astron. Astrophys. **634** (2020), A96, doi:10.1051/0004-6361/201936490.
