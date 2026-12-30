# Provenance

Author model family: Gemini (Google)
Referee model family: ChatGPT (OpenAI), Grok (xAI)
Priority auditor model family: ChatGPT (OpenAI)

## Timeline

| Date (UTC) | Step | Commit |
|---|---|---|
| 2026-12-29 | Stage 1 mathematical derivation and Stage 2 cross-family adversarial priority audit (`MT-433`, ChatGPT / OpenAI), restoring the exact physical $1/L$ factor in the marginal Pöschl-Teller strength. | worktree baseline |
| 2026-12-30 | Standalone Lean 4.36.0 development (`lean/MhdRtTanh/`, `lean/Challenge.lean` MT-434 statement boundary, `0 sorry`, standard axioms only, `leanchecker` exit `0`), zero-libm C99 interval certifier (`code/verify_mhd_rt.c`, `-O0 == -O1 == -O2 == -O3 == UBSan`, `FMA=0`, GCC 15.2 + GCC 13.3 byte-identical), 50-digit RK4/Chebyshev/FEM/DOP853 verification (`scripts/verify_50digit.py`), and Annals figures. | `fd6b3a13b` |
| 2026-12-30 | Cross-family Round 1 refereeing (`ChatGPT / OpenAI` `REVISE` and `Grok / xAI` `REVISE`), 1995-2026 expanded six-source search record, citation and honest scope update for [THT00], correction of $w_{\mathrm{Ch}}$ normalization, Proposition 3.1 Darboux kernel and $\psi_{\nu,2}$ fixes, DOP853 $L \to 0^+$ limit table fix, and two-sided sandwich terminology alignment. | `43029321d` |
| 2026-12-30 | Round 2-4 convergence (`ChatGPT / OpenAI` `ACCEPT` at `0/0/0`, `Grok / xAI` `ACCEPT` at `0/0/3`, `Qwen / Alibaba` `MT-45 PASS`): $Y=24$ Chebyshev/FEM convergence (`<= 7.09e-10`), C99 10-case + `sech(y/L)` trial witness (`GCC 13.3 == GCC 15.2`), Table 1 DOP853 consistency, and certificate scope notes. | `b1d8a4238` |

## Authorship

- Idea and mathematical direction: Michaël Perreault (with consent of all named authors).
- AI assistance: disclosed in the paper's `Use of AI` section using canonical product-family names (`Gemini (Google)`, `ChatGPT (OpenAI)`, `Grok (xAI)`, `Qwen (Alibaba)`), checked by independent cross-family referees (`MT-431`).

## Unformalized-Prose Lemma Inventory

| Lemma / Result | Status (new or cited) | Why not in Lean/C99 | Checked by independent referee family |
|---|---|---|---|
| Equivalence of kinetic metric $M[w]$ to $H^1(\mathbb{R})$ norm and bounded self-adjoint realization $\mathcal{A} = \mathcal{A}_{\mathrm{mag}} - \mathcal{K}$ | cited | Infinite-dimensional Sobolev spaces and Riesz representation ([Kat95]) outside zero-Mathlib Lean 4 kernel | ChatGPT (OpenAI), Grok (xAI) |
| Compactness of $\mathcal{K}$, Weyl essential spectrum $\min \sigma_{\mathrm{ess}}(\mathcal{A}) = k^2 B_0^2 / ((1+A)\rho_0) > 0$, and Wronskian simplicity of $s_j^2 > 0$ | new | Infinite-dimensional Rellich-Kondrachov compactness, Weyl sequences ([RS78]), and Sturm-Liouville elliptic regularity | ChatGPT (OpenAI), Grok (xAI) |
| Completeness of the Darboux ladder discrete spectrum $E_j(\nu) = -(\nu-j)^2$ ($0 \le j < \nu$) on $L^2(\mathbb{R})$ | cited | Infinite-dimensional $H^2(\mathbb{R})$ intertwining and $T_{\nu-1} \ge 0$ base case ([PT33]); rational Darboux algebraic identity `pt_factorization_step` formalized in Lean 4 | ChatGPT (OpenAI), Grok (xAI) |
| Courant-Fischer min-max sandwich $U_j/(1+A) < s_j^2 < U_j/(1-A)$ on $H^1(\mathbb{R})$ | new | Infinite-dimensional subspace min-max on $H^1(\mathbb{R})$; single-quotient sandwich algebra formalized in Lean 4 (`rt_nonboussinesq_sandwich`), benchmark intervals + `sech(y/L)` trial witness in C99, and multi-solver eigenvalues in Python | ChatGPT (OpenAI), Grok (xAI) |
| Strong-interface limit $s_0^2(L) \to s_{\mathrm{Ch}}^2$ as $L \to 0^+$ via $H^1(\mathbb{R})$ weak compactness | new | Weak $H^1(\mathbb{R})$ convergence and distributional $\mathrm{sech}^2(y/L)/(2L) \to \delta_0$ limit; rational cutoff/threshold rates formalized in Lean 4 (`rt_boussinesq_and_sharp_limits`) | ChatGPT (OpenAI), Grok (xAI) |

Note on `lean/Challenge.lean` and C99 certificate scope: the proved module tree is `lean/MhdRtTanh/` (`0 sorry`, standard axioms only, checked by `lake build` and `lake env leanchecker MhdRtTanh`), whereas `lean/Challenge.lean` is the separate `MT-434` statement-audit stub containing those five theorem declarations with five `sorry` placeholders and non-strict rational/single-quotient inequalities audited via `lean-challenge-check`. Likewise, `results/c99_certify.txt` (GCC 15.2) and `results/c99_gcc13.txt` (GCC 13.3) certify algebraic benchmark enclosures, 196 box inequalities (counting bounds are per benchmark rather than uniform within boxes), the exact full-line `sech(y/L)` trial witness, and paired sabotage controls, rather than PDE eigenvalues.

## Cross-Family Adversarial Priority Audit

- Auditor model family: ChatGPT (OpenAI)
- Literature check records: 2015-2026 automated API search (2026-12-29), 1995-2026 six-source search with 39 API hits plus manual `[THT00]` bibliographic entry (2026-12-30), and static Lean Zulip archive search through 25 October 2026.
- Adjacent works audited (full text or bibliographic/abstract record as stated): [Cha61] (Ch. X, Sec. 94, 97, sharp interface and continuous exponential layer on a finite slab), [KS54] (doi:10.1098/rspa.1954.0120), [TT98] (arXiv:physics/9802011, eqs. (13)-(19)), [THT00] (doi:10.1063/1.873784, Phys. Plasmas 7, 89-93, 2000), [Mik89] (doi:10.1103/PhysRevA.40.4801), [Ter12] (doi:10.1051/0004-6361/201219027), [Vic20] (arXiv:1911.12734), and [JJZ21] (doi:10.1016/j.jde.2022.01.013, arXiv:2105.06472).
- Scope note: Full proof bodies and intermediate estimates were inspected for the open-access works above ([TT98], [Cha61], [Mik89], [Ter12], [Vic20], [JJZ21], [KS54]). For [THT00], which was located separately from the 39-hit automated API query log via AIP/Crossref bibliographic records (`doi:10.1063/1.873784`), the paywalled publisher PDF was not accessed; the bibliographic record and published abstract were reviewed. Specifically verified:
  - [TT98] (eqs. (13)-(19)): reduces the unmagnetized $\tanh(y/L)$ transition layer to a Pöschl-Teller well in the small-Atwood Boussinesq approximation with an additional approximation, without magnetic field tension or finite-Atwood non-Boussinesq variational bounds.
  - [THT00] (bibliographic record & abstract, doi:10.1063/1.873784): treats the magnetized transition-layer instability and magnetic stabilization in the small-Atwood limit; full equation comparison inside the paywalled text remains unresolved, though the abstract reflects small-Atwood assumptions rather than finite-Atwood ($A \in (0, 1)$) kinetic-metric spectral isolation or the two-sided variational sandwich.
  - [Cha61] (Ch. X, Sec. 94, 97): solves the sharp-interface two-fluid problem ($k_c^{\mathrm{Ch}}$ and $s_{\mathrm{Ch}}^2$) and continuous exponential profiles on finite slabs, not the smooth $\tanh(y/L)$ magnetic overtone count on $\mathbb{R}$.
  - [Mik89], [Ter12], [Vic20], [JJZ21]: treat exponential slabs, coronal threads, oblique contact discontinuities, and viscous damping inhibition respectively, without proving the exact Atwood-independent finite-Atwood magnetic overtone count and two-sided growth-rate sandwich for $\rho_0(1+A\tanh(y/L))$.
- Verdict: PASS (no prior-art collision found among the reviewed full-text sources and abstracts after restoring the physical $1/L$ factor in $\rho'(y)$ and incorporating the paywall caveat for [THT00]).
