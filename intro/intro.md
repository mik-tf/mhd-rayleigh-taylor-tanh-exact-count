---
title: "When Magnetic Tension Counts the Unstable Modes of a Smooth Heavy Fluid Layer"
description: "A plain-English companion to the exact instability count, critical magnetic thresholds, and growth-rate sandwich for the two-dimensional non-Boussinesq MHD Rayleigh-Taylor layer."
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
header_title: "Counting MHD Rayleigh-Taylor modes"
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** When a heavy fluid rests above a lighter fluid in a gravitational field, even a small ripple grows into rising plumes and sinking spikes unless a horizontal magnetic field holds the layer taut. For a sharp interface between two uniform fluids, Chandrasekhar gave the exact cutoff wavenumber above which magnetic tension stabilizes every field-parallel ripple. When the density changes smoothly over a finite transition thickness $L$, the heavy-to-light inertia asymmetry means growth rates at finite Atwood numbers $A \in (0, 1)$ do not admit the same closed-form Pöschl-Teller eigenvalue formula. This plain-English introduction explains why the density asymmetry disappears completely at the stability threshold for field-parallel perturbations, turning the instability count into an exact Pöschl-Teller quantum well problem and trapping every true growth rate inside a two-sided variational sandwich.

**Keywords.** Rayleigh-Taylor instability; magnetohydrodynamics; non-Boussinesq fluid; Pöschl-Teller well; magnetic stabilization; Lean 4.

*Version 1.0.1, 2026-12-30. DOI: [doi:10.5281/zenodo.25798698](https://doi.org/10.5281/zenodo.25798698). Companion introduction. The text is licensed under CC BY 4.0.*

# Heavy over light, held by magnetic strings {#sec.intro}

Place a layer of dense plasma or fluid smoothly above a lighter layer with density profile $\rho(y) = \rho_0 (1 + A \tanh(y/L))$, where $L > 0$ sets the thickness of the transition zone and the Atwood number $A \in (0, 1)$ measures the density contrast between top and bottom [Ray82; Tay50]. Gravity $-g \hat{y}$ pulls the heavy upper fluid downward, while a uniform horizontal magnetic field $\mathbf{B}_0 = B_0 \hat{x}$ threads the fluid like elastic strings [KS54; Cha61]. Any field-parallel vertical ripple of horizontal wavenumber $k > 0$ bends those magnetic strings, paying an energy penalty proportional to $k^2 B_0^2$, while tapping gravitational potential energy only where the density gradient $\rho'(y) = \frac{\Delta\rho}{L}\mathrm{sech}^2(y/L)$ is nonzero ($\Delta\rho = A\rho_0$).

In the small-contrast Boussinesq approximation ($A \ll 1$), one replaces $\rho(y)$ by the constant background $\rho_0$ in the kinetic energy, keeping $\Delta\rho$ only in the gravity term, as in unmagnetized and magnetized transition-layer studies by Tavakoli and Tskhakaya [TT98] and Tavakoli, Hadzievski, and Tskhakaya [THT00] (in [THT00], assessed from its bibliographic record and published abstract, small-Atwood magnetized instability and magnetic stabilization are analyzed; full formula comparison with the finite-$A$ bounds remains behind the publisher paywall). When $A$ is large (for instance $A = 0.8$, where the top fluid is nine times denser than the bottom fluid), the kinetic inertia $\rho(y)$ varies dramatically across the layer, and the full non-Boussinesq growth rates no longer obey the elementary Boussinesq formula.

![Smooth density stratification and variational growth-rate sandwich for $A = 0.8$. Panel (a) shows the normalized heavy-on-top density profile $\rho(y)/\rho_0 = 1 + A\tanh(y/L)$ (solid blue) approaching $1 + A$ above and $1 - A$ below, together with the localized $\mathrm{sech}^2(y/L)$ buoyancy drive (shaded amber). Panel (b) compares the true non-Boussinesq fundamental squared growth rate $s_0^2(k)$ (vermilion circles) and the Boussinesq approximation $U_0(k)$ (dashed black) inside the two-sided variational corridor between $U_0/(1+A)$ and $U_0/(1-A)$ (shaded green), terminating together at the exact magnetic cutoff $k_c = \nu/L$ for perturbations parallel to $\mathbf{B}_0$.\label{fig:intro}](figures/fig1_rt_tanh_intro.pdf){width=98%}

<!-- audio-description
Two-panel figure. Panel (a) plots the smooth S-shaped density curve rho(y)/rho_0 = 1 + 0.8 tanh(y/L) rising from 0.2 at the bottom to 1.8 at the top, superimposed on a symmetric amber-shaded bell curve sech^2(y/L) centered at y/L = 0. Panel (b) plots squared growth rate s_0^2 versus wavenumber k from 0.08 to 1.3, showing the vermilion circles of the true growth rate s_0^2(k) lying just above the dashed black Boussinesq curve U_0(k) and cleanly inside the translucent green corridor [U_0/1.8, U_0/0.2], all meeting zero at the vertical blue dot-dashed line marked Cutoff k_c = nu/L.
-->

Even at $A = 0.8$, where the heavy upper fluid is nine times denser than the lighter lower fluid, the true growth rate $s_0^2(k)$ tracks just above the Boussinesq baseline $U_0(k)$ and shuts off at the exact same critical wavenumber $k_c = \nu/L$.

# Why the density asymmetry vanishes at threshold {#sec.threshold}

The key observation of the accompanying paper is simple. For a disturbance growing like $e^{i k x + s t}$, the energy balance requires
$$s^2 \int_{\mathbb{R}} \rho(y)\bigl(|w'|^2 + k^2|w|^2\bigr)\,dy + k^2 \int_{\mathbb{R}} \Bigl[B_0^2(|w'|^2 + k^2|w|^2) - g\rho'(y)|w|^2\Bigr]\,dy = 0.$$
Notice where the full density $\rho(y)$ sits: it multiplies $s^2$! At the exact threshold of instability ($s^2 = 0$), that entire first integral disappears. Everything that decides whether a mode can grow depends only on the second integral, which reduces to the classic Pöschl-Teller quantum potential well [PT33]:
$$-w'' - \frac{g\Delta\rho}{L B_0^2}\mathrm{sech}^2(y/L)\,w = -k^2 w.$$
Factoring this operator with first-order Darboux ladder operators gives its complete discrete energy levels in closed form. Setting $\nu(\nu+1) = g\Delta\rho L / B_0^2$ and $q = k L$ for perturbations parallel to $\mathbf{B}_0$, the exact number of unstable modes is $N_{\mathrm{RT}} = \max(0, \lceil \nu - q \rceil)$, completely independent of $A \in (0, 1)$ at fixed $\Delta\rho$. Unstable modes exist precisely below the field-parallel cutoff $k_c = \nu/L$, and each overtone $j$ switches off at the exact magnetic field $B_{\mathrm{crit}, j}^2 = g\Delta\rho L / ((q+j)(q+j+1))$.

# Trapping the true growth rates in a sandwich {#sec.sandwich}

Even when $s_j^2 > 0$ and the full density $\rho(y)$ re-enters the kinetic energy, we know everywhere that $(1 - A)\rho_0 < \rho(y) < (1 + A)\rho_0$. Applying the Courant-Fischer min-max principle to the Rayleigh quotient immediately traps every true non-Boussinesq squared growth rate $s_j^2$ inside the two-sided sandwich
$$\frac{U_j}{1 + A} < s_j^2 < \frac{U_j}{1 - A}, \qquad U_j := \frac{k^2(B_{\mathrm{crit}, j}^2 - B_0^2)}{\rho_0},$$
where $U_j$ is the exact Boussinesq growth rate. As $A \to 0^+$ at fixed $\Delta\rho$, the relative sandwich width narrows linearly in $A$ toward $U_j$ (and parity symmetry makes the actual discrepancy $O(A^2)$). As the transition thickness $L \to 0^+$, all overtones $j \ge 1$ stabilize, the field-parallel cutoff converges to Chandrasekhar's sharp-interface value $k_c^{\mathrm{Ch}} = g\Delta\rho / B_0^2$, and for every unstable wavenumber $k < k_c^{\mathrm{Ch}}$ the fundamental growth rate $s_0^2(L)$ converges directly to Chandrasekhar's sharp-interface growth rate $(g k \Delta\rho - k^2 B_0^2)/\rho_0$.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Subrahmanyan Chandrasekhar, whose sharp-interface hydromagnetic stability analysis in *Hydrodynamic and Hydromagnetic Stability*, Chapter X [Cha61], together with the hyperbolic tangent transition-layer studies [TT98; THT00], led us to the exact framework on which the paper is built.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Grok (xAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

The full argument, including every theorem, self-adjointness proof, Lean 4 formalization, zero-libm C99 interval certificate, and reproducibility command, is given in the accompanying research paper *Exact Instability Count and Growth-Rate Sandwich for the Two-Dimensional Non-Boussinesq Magnetohydrodynamic Rayleigh-Taylor Layer*.

# References {#sec.refs .unnumbered}

- **[Cha61]** S. Chandrasekhar, *Hydrodynamic and Hydromagnetic Stability*, Oxford University Press, 1961.
- **[KS54]** M. Kruskal and M. Schwarzschild, *Some instabilities of a completely ionized plasma*, Proc. R. Soc. Lond. A **223** (1954), 348-360, doi:10.1098/rspa.1954.0120.
- **[PT33]** G. Pöschl and E. Teller, *Bemerkungen zur Quantenmechanik des anharmonischen Oszillators*, Z. Phys. **83** (1933), 143-151.
- **[Ray82]** Lord Rayleigh, *Investigation of the character of the equilibrium of an incompressible heavy fluid of variable density*, Proc. London Math. Soc. **s1-14** (1882), 170-177, doi:10.1112/plms/s1-14.1.170.
- **[THT00]** A. Tavakoli, L. Hadzievski, and D. D. Tskhakaya, *Hydromagnetic Rayleigh-Taylor instability of a transition layer*, Phys. Plasmas **7** (2000), 89-93, doi:10.1063/1.873784.
- **[TT98]** A. Tavakoli and D. D. Tskhakaya, *The Rayleigh-Taylor Instability of Transition Layer*, arXiv:physics/9802011 (1998).
- **[Tay50]** G. I. Taylor, *The instability of liquid surfaces when accelerated in a direction perpendicular to their planes. I*, Proc. R. Soc. Lond. A **201** (1950), 192-196, doi:10.1098/rspa.1950.0052.
