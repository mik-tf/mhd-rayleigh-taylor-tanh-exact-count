# Exact Instability Count and Growth-Rate Sandwich for the Two-Dimensional Non-Boussinesq Magnetohydrodynamic Rayleigh-Taylor Layer

Michaël Perreault, ORCID [0009-0003-0017-7658](https://orcid.org/0009-0003-0017-7658), Independent researcher.

Version 1.0.1, 2026-12-30. (DOI: [10.5281/zenodo.25798698](https://doi.org/10.5281/zenodo.25798698))

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25798698.svg)](https://doi.org/10.5281/zenodo.25798698)

Exact Atwood-independent instability count `N_RT = max(0, ceil(nu - k L))`, magnetic cutoff `k_c = nu / L`, critical magnetic field thresholds `B_{crit, j}^2`, and two-sided variational growth-rate sandwich `U_j / (1 + A) < s_j^2 < U_j / (1 - A)` for two-dimensional ideal incompressible MHD with smooth heavy-on-top stratification `rho(y) = rho_0 (1 + A tanh(y/L))`, `A in (0, 1)`.

## Main result

- **Exact marginal reduction:** In the `H^1(R)`-equivalent kinetic metric `M[w]`, the linearized growth-rate pencil yields a bounded self-adjoint operator whose essential spectrum is bounded strictly away from zero. At marginal stability `s^2 = 0`, `rho(y)` cancels identically, reducing marginality to the exact Poschl-Teller operator `-w'' - (g Delta_rho / (L B_0^2)) sech^2(y/L) w = -k^2 w` with `nu(nu + 1) = g Delta_rho L / B_0^2`.
- **Atwood-independent count and two-sided sandwich:** For fixed density half-jump `Delta_rho = A rho_0 > 0`, `N_RT = max(0, ceil(nu - k L))` and `B_{crit, j}^2 = g Delta_rho L / ((q + j)(q + j + 1))` are independent of `A in (0, 1)`, and every unstable squared growth rate `s_j^2` satisfies `U_j / (1 + A) < s_j^2 < U_j / (1 - A)` with `U_j = k^2 (B_{crit, j}^2 - B_0^2) / rho_0`, recovering both the Boussinesq (`A -> 0+`) and Chandrasekhar sharp-interface (`L -> 0+`) limits.

## Contents

| Path | What it is |
|:--|:--|
| `paper.md`, `mhd-rayleigh-taylor-tanh-exact-count.pdf` | the research paper |
| `intro/intro.md`, `intro/intro.pdf` | a plain-language introduction |
| `lean/` | standalone Lean 4.36.0 development (`0 sorry`, `Challenge.lean` verified) |
| `code/` | zero-libm C99 interval certifier and rational/boundary/sabotage Python verifier |
| `scripts/` | 50-digit `mpmath`, linear FEM, Chebyshev, and limit verification suite |
| `figures/` | publication figures (`fig1_count_and_sandwich`, `fig2_modes_and_limits`) |
| `results/` | archived C99, Python, SymPy, and Lean verification outputs |
| `references.bib` | BibTeX bibliography |
| `PROVENANCE.md` | authorship, verification boundaries, and priority audit record |

## Verification

```
pip install -r code/requirements.txt
make c99        # zero-libm strict C99 interval certifier (-O0 == -O2 == UBSan, FMA=0)
make check      # exact rational verification in Python fractions.Fraction
make mpmath     # 50-digit mpmath + FEM + Chebyshev + limit verification
make scan       # adversarial boundary-hypothesis scan
make sabotage   # paired positive + failing sabotage controls
make figures    # redraws PDF and PNG figures
make lean       # builds Lean 4.36.0 proofs and runs leanchecker
```

## Cite as

Michaël Perreault, *Exact Instability Count and Growth-Rate Sandwich for the Two-Dimensional Non-Boussinesq Magnetohydrodynamic Rayleigh-Taylor Layer*, research paper, version 1.0.1, 2026. See `CITATION.cff`.

## Licenses

The text and figures are licensed under CC BY 4.0 (`LICENSE-paper.md`). The code and Lean 4 development are licensed under the MIT License (`LICENSE`).
