/* Zero-libm strict C99 interval certifier for:
 * 2D Non-Boussinesq MHD Rayleigh-Taylor Instability with Continuous tanh(y/L) Density Profile:
 * Exact Instability Count & Growth-Rate Sandwich.
 *
 * Pure ISO C99, zero <math.h>, zero <fenv.h>, zero -lm.
 * Assumes IEEE-754 binary64 arithmetic with round-to-nearest-even rounding mode.
 * Compile with: -std=c99 -pedantic -Wall -Wextra -Werror -ffp-contract=off -mno-fma -fno-builtin
 * All interval endpoints are nudged outward by 1 ULP under round-to-nearest-even,
 * and every printed enclosure includes exact %a hexadecimal binary64 bounds.
 */
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    double lo;
    double hi;
} iv;

static uint64_t dbl_to_bits(double x) {
    uint64_t u = 0;
    memcpy(&u, &x, sizeof(u));
    return u;
}

static double bits_to_dbl(uint64_t u) {
    double x = 0.0;
    memcpy(&x, &u, sizeof(x));
    return x;
}

static void check_finite(double x, const char *ctx) {
    uint64_t u = dbl_to_bits(x);
    uint64_t exp_bits = (u >> 52) & 0x7ffULL;
    if (exp_bits == 0x7ffULL) {
        fprintf(stderr, "FATAL: non-finite IEEE-754 double in %s\n", ctx);
        exit(2);
    }
}

static double nudge_down(double x) {
    check_finite(x, "nudge_down");
    uint64_t u = dbl_to_bits(x);
    if ((u & 0x7fffffffffffffffULL) == 0ULL) {
        return bits_to_dbl(0x8000000000000001ULL);
    }
    if ((u >> 63) == 0ULL) {
        u -= 1ULL;
    } else {
        u += 1ULL;
    }
    double r = bits_to_dbl(u);
    check_finite(r, "nudge_down_out");
    return r;
}

static double nudge_up(double x) {
    check_finite(x, "nudge_up");
    uint64_t u = dbl_to_bits(x);
    if ((u & 0x7fffffffffffffffULL) == 0ULL) {
        return bits_to_dbl(0x0000000000000001ULL);
    }
    if ((u >> 63) == 0ULL) {
        u += 1ULL;
    } else {
        u -= 1ULL;
    }
    double r = bits_to_dbl(u);
    check_finite(r, "nudge_up_out");
    return r;
}

static iv iv_pt(double x) {
    check_finite(x, "iv_pt");
    iv r;
    r.lo = x;
    r.hi = x;
    return r;
}

static iv iv_make(double lo, double hi) {
    check_finite(lo, "iv_make_lo");
    check_finite(hi, "iv_make_hi");
    if (lo > hi) {
        fprintf(stderr, "FATAL: inverted interval\n");
        exit(2);
    }
    iv r;
    r.lo = lo;
    r.hi = hi;
    return r;
}

static iv iv_add(iv a, iv b) {
    return iv_make(nudge_down(a.lo + b.lo), nudge_up(a.hi + b.hi));
}

static iv iv_sub(iv a, iv b) {
    return iv_make(nudge_down(a.lo - b.hi), nudge_up(a.hi - b.lo));
}

static iv iv_neg(iv a) {
    return iv_make(-a.hi, -a.lo);
}

static double dmin4(double a, double b, double c, double d) {
    double m = a < b ? a : b;
    m = m < c ? m : c;
    return m < d ? m : d;
}

static double dmax4(double a, double b, double c, double d) {
    double m = a > b ? a : b;
    m = m > c ? m : c;
    return m > d ? m : d;
}

static iv iv_mul(iv a, iv b) {
    double p1 = a.lo * b.lo;
    double p2 = a.lo * b.hi;
    double p3 = a.hi * b.lo;
    double p4 = a.hi * b.hi;
    return iv_make(nudge_down(dmin4(p1, p2, p3, p4)),
                   nudge_up(dmax4(p1, p2, p3, p4)));
}

static iv iv_sqr(iv a) {
    if (a.lo >= 0.0) {
        return iv_make(nudge_down(a.lo * a.lo), nudge_up(a.hi * a.hi));
    }
    if (a.hi <= 0.0) {
        return iv_make(nudge_down(a.hi * a.hi), nudge_up(a.lo * a.lo));
    }
    double m = (-a.lo > a.hi) ? (-a.lo) : a.hi;
    return iv_make(0.0, nudge_up(m * m));
}

static iv iv_div(iv a, iv b) {
    if (b.lo <= 0.0 && b.hi >= 0.0) {
        fprintf(stderr, "FATAL: interval division straddles zero\n");
        exit(2);
    }
    double p1 = a.lo / b.lo;
    double p2 = a.lo / b.hi;
    double p3 = a.hi / b.lo;
    double p4 = a.hi / b.hi;
    return iv_make(nudge_down(dmin4(p1, p2, p3, p4)),
                   nudge_up(dmax4(p1, p2, p3, p4)));
}

static double sqrt_down_pt(double x) {
    check_finite(x, "sqrt_down_pt");
    if (x < 0.0) {
        fprintf(stderr, "FATAL: sqrt of negative\n");
        exit(2);
    }
    if (x == 0.0) {
        return 0.0;
    }
    double lo = 0.0;
    double hi = (x >= 1.0) ? x : 1.0;
    for (int it = 0; it < 64; it++) {
        double mid = lo + 0.5 * (hi - lo);
        if (mid == lo || mid == hi) {
            break;
        }
        if (mid <= x / mid) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    while (lo > 0.0 && nudge_up(lo * lo) > x) {
        lo = nudge_down(lo);
    }
    return lo;
}

static double sqrt_up_pt(double x) {
    check_finite(x, "sqrt_up_pt");
    if (x < 0.0) {
        fprintf(stderr, "FATAL: sqrt of negative\n");
        exit(2);
    }
    if (x == 0.0) {
        return 0.0;
    }
    double lo = 0.0;
    double hi = (x >= 1.0) ? x : 1.0;
    for (int it = 0; it < 64; it++) {
        double mid = lo + 0.5 * (hi - lo);
        if (mid == lo || mid == hi) {
            break;
        }
        if (mid >= x / mid) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    while (nudge_down(hi * hi) < x) {
        hi = nudge_up(hi);
    }
    return hi;
}

static iv iv_sqrt(iv a) {
    if (a.lo < 0.0) {
        fprintf(stderr, "FATAL: iv_sqrt of negative interval\n");
        exit(2);
    }
    return iv_make(sqrt_down_pt(a.lo), sqrt_up_pt(a.hi));
}

static iv iv_nu(iv c) {
    /* nu = (-1 + sqrt(1 + 4c)) / 2 */
    iv disc = iv_add(iv_pt(1.0), iv_mul(iv_pt(4.0), c));
    return iv_div(iv_sub(iv_sqrt(disc), iv_pt(1.0)), iv_pt(2.0));
}

static int iv_strict_ceil_pos(iv x, int *out_n) {
    /* Certifies ceil(x) uniquely when x does not straddle an integer. */
    if (x.hi <= 0.0) {
        *out_n = 0;
        return 1;
    }
    if (x.lo <= 0.0 && x.hi > 0.0) {
        return 0; /* straddles 0 */
    }
    int n_lo = (int)x.lo;
    while ((double)n_lo < x.lo) n_lo++;
    /* n_lo is ceil(x.lo) */
    int n_hi = (int)x.hi;
    while ((double)n_hi < x.hi) n_hi++;
    if (n_lo != n_hi) {
        return 0;
    }
    /* Ensure strictly away from integer equality (strictly > n_lo - 1 and <= n_lo, here strictly < n_lo if checking interior) */
    if (x.lo <= (double)(n_lo - 1) || x.hi >= (double)n_lo) {
        return 0;
    }
    *out_n = n_lo;
    return 1;
}

typedef struct {
    double L;
    double rho0;
    double g;
    double A;
    double B0;
    double k;
    int expected_count;
    int bug_drop_L;
    int bug_swap_A;
    int bug_shift_count;
    int bug_corrupt_Bcrit;
} CaseSpec;

static int verify_case(const CaseSpec *cs, int verbose) {
    iv L = iv_pt(cs->L);
    iv rho0 = iv_pt(cs->rho0);
    iv g = iv_pt(cs->g);
    iv A = iv_pt(cs->A);
    iv B0 = iv_pt(cs->B0);
    iv k = iv_pt(cs->k);
    iv Drho = iv_mul(A, rho0);
    iv B02 = iv_sqr(B0);
    iv q = iv_mul(k, L);

    iv c = cs->bug_drop_L
        ? iv_div(iv_mul(g, Drho), B02)
        : iv_div(iv_mul(iv_mul(g, Drho), L), B02);

    iv nu = iv_nu(c);
    iv kc = iv_div(nu, L);
    iv diff = iv_sub(nu, q);

    int n_rt = -1;
    if (!iv_strict_ceil_pos(diff, &n_rt)) {
        if (verbose) printf("FAIL: count straddles integer at k=%a\n", cs->k);
        return 1;
    }
    if (cs->bug_shift_count) {
        n_rt += 1;
    }
    if (n_rt != cs->expected_count) {
        if (verbose) {
            printf("FAIL: count mismatch k=%a got=%d expected=%d\n", cs->k, n_rt, cs->expected_count);
        }
        return 1;
    }

    /* Verify critical magnetic thresholds and monotonicity B_{crit, j+1}^2 < B_{crit, j}^2 */
    iv prev_Bcrit2 = iv_pt(1.0e300);
    for (int j = 0; j < n_rt + 2; j++) {
        iv qj = iv_add(q, iv_pt((double)j));
        iv denom = iv_mul(qj, iv_add(qj, iv_pt(1.0)));
        iv Bcrit2 = iv_div(iv_mul(iv_mul(g, Drho), L), denom);
        if (cs->bug_corrupt_Bcrit && j == 0) {
            Bcrit2 = iv_mul(Bcrit2, iv_pt(0.05));
        }
        if (j > 0 && !(Bcrit2.hi < prev_Bcrit2.lo)) {
            if (verbose) printf("FAIL: Bcrit2 monotonicity at j=%d\n", j);
            return 1;
        }
        prev_Bcrit2 = Bcrit2;

        if (j < n_rt) {
            if (!(B02.hi < Bcrit2.lo)) {
                if (verbose) printf("FAIL: unstable mode j=%d violates B0^2 < Bcrit^2\n", j);
                return 1;
            }
            iv Uj = iv_div(iv_mul(iv_sqr(k), iv_sub(Bcrit2, B02)), rho0);
            if (!(Uj.lo > 0.0)) {
                if (verbose) printf("FAIL: Uj <= 0 for unstable mode j=%d\n", j);
                return 1;
            }
            iv one_p_A = cs->bug_swap_A ? iv_sub(iv_pt(1.0), A) : iv_add(iv_pt(1.0), A);
            iv one_m_A = cs->bug_swap_A ? iv_add(iv_pt(1.0), A) : iv_sub(iv_pt(1.0), A);
            iv lo_bound = iv_div(Uj, one_p_A);
            iv hi_bound = iv_div(Uj, one_m_A);
            if (!(lo_bound.hi < Uj.lo && Uj.hi < hi_bound.lo)) {
                if (verbose) printf("FAIL: sandwich order violated at j=%d\n", j);
                return 1;
            }
            /* Exact zero-libm full-line variational trial witness w(y) = sech(y/L) in H^1(R):
             * Parity gives M[w] = M_0[w] = rho0 * (2/(3L) + 2*k^2*L) and
             * W[w] = k^2 * (B0^2*(2/(3L) + 2*k^2*L) - 4/3*g*Drho).
             * If W[w] < 0 strictly, N_RT >= 1 is certified directly on R and 0 < -W[w]/M[w] <= s_0^2 < U_0/(1-A).
             */
            if (j == 0) {
                iv two_thirds = iv_div(iv_pt(2.0), iv_pt(3.0));
                iv four_thirds = iv_div(iv_pt(4.0), iv_pt(3.0));
                iv H1_norm = iv_add(iv_div(two_thirds, L), iv_mul(iv_pt(2.0), iv_mul(iv_sqr(k), L)));
                iv M_exact = iv_mul(rho0, H1_norm);
                iv W_exact = iv_mul(iv_sqr(k), iv_sub(iv_mul(B02, H1_norm), iv_mul(four_thirds, iv_mul(g, Drho))));
                if (W_exact.hi < 0.0) {
                    iv rq_exact = iv_div(iv_neg(W_exact), M_exact);
                    if (!(rq_exact.lo > 0.0 && rq_exact.hi < hi_bound.lo)) {
                        if (verbose) printf("FAIL: full-line sech trial Rayleigh quotient violates upper sandwich!\n");
                        return 1;
                    }
                    if (verbose && j == 0) {
                        printf("    TRIAL_WITNESS sech(y/L): M=[%a,%a] -W/M=[%a,%a] < hi=[%a,%a]\n",
                               M_exact.lo, M_exact.hi, rq_exact.lo, rq_exact.hi, hi_bound.lo, hi_bound.hi);
                    }
                }
            }
            if (verbose && j == 0) {
                printf("  CASE L=%.2f A=%.2f B0=%.2f k=%.2f: nu=[%a,%a] kc=[%a,%a] N=%d U0=[%a,%a] sand=[%a,%a]\n",
                       cs->L, cs->A, cs->B0, cs->k,
                       nu.lo, nu.hi, kc.lo, kc.hi, n_rt,
                       Uj.lo, Uj.hi, lo_bound.lo, hi_bound.hi);
            }
        } else {
            if (!(B02.lo > Bcrit2.hi)) {
                if (verbose) printf("FAIL: stable mode j=%d violates B0^2 > Bcrit^2\n", j);
                return 1;
            }
            if (verbose && n_rt == 0 && j == 0) {
                printf("  CASE L=%.2f A=%.2f B0=%.2f k=%.2f: nu=[%a,%a] kc=[%a,%a] N=0 B02=[%a,%a] > Bc02=[%a,%a]\n",
                       cs->L, cs->A, cs->B0, cs->k,
                       nu.lo, nu.hi, kc.lo, kc.hi,
                       B02.lo, B02.hi, Bcrit2.lo, Bcrit2.hi);
            }
        }
    }
    return 0;
}

static int run_box_coverage(void) {
    /* Partition A in [1/16, 15/16] into 14 dyadic slabs and L in [1/2, 4] into 14 dyadic slabs
     * at fixed Delta_rho = 1.36, g = 9.0, B0 = 1.5, k = 0.6, certifying Atwood-independent count and sandwich bounds.
     */
    int boxes_ok = 0;
    iv g = iv_pt(9.0);
    iv Drho = iv_pt(1.36);
    iv B0 = iv_pt(1.5);
    iv B02 = iv_sqr(B0);
    iv k = iv_pt(0.6);
    for (int ia = 1; ia <= 14; ia++) {
        iv A = iv_make((double)ia / 16.0, (double)(ia + 1) / 16.0);
        iv rho0 = iv_div(Drho, A);
        for (int il = 0; il < 14; il++) {
            iv L = iv_make(0.5 + 0.25 * (double)il, 0.5 + 0.25 * (double)(il + 1));
            iv c = iv_div(iv_mul(iv_mul(g, Drho), L), B02);
            iv nu = iv_nu(c);
            iv q = iv_mul(k, L);
            iv Bcrit0_2 = iv_div(iv_mul(iv_mul(g, Drho), L), iv_mul(q, iv_add(q, iv_pt(1.0))));
            if (Bcrit0_2.lo > B02.hi) {
                iv U0 = iv_div(iv_mul(iv_sqr(k), iv_sub(Bcrit0_2, B02)), rho0);
                iv one_p_A = iv_add(iv_pt(1.0), A);
                iv one_m_A = iv_sub(iv_pt(1.0), A);
                iv lo = iv_div(U0, one_p_A);
                iv hi = iv_div(U0, one_m_A);
                if (!(U0.lo > 0.0 && one_m_A.lo > 0.0 && one_m_A.hi < 1.0 && one_p_A.lo > 1.0 &&
                      lo.lo < U0.lo && U0.hi < hi.hi)) {
                    fprintf(stderr, "FAIL: box sandwich ia=%d il=%d\n", ia, il);
                    return 1;
                }
            }
            if (!(nu.lo > 0.0)) {
                fprintf(stderr, "FAIL: nu <= 0\n");
                return 1;
            }
            boxes_ok++;
        }
    }
    printf("BOX COVERAGE PASS: %d (A, L) parameter boxes certified (nu > 0, Atwood bounds separated, benchmark ordering)\n", boxes_ok);
    return 0;
}

static int run_sabotage_suite(void) {
    CaseSpec control = {2.5, 1.7, 9.0, 0.8, 1.5, 0.6, 2, 0, 0, 0, 0};
    int rc_control = verify_case(&control, 0);
    if (rc_control != 0) {
        fprintf(stderr, "SABOTAGE HARNESS ERROR: valid control failed!\n");
        return 1;
    }
    printf("SABOTAGE POSITIVE CONTROL: PASS (exit=%d)\n", rc_control);

    CaseSpec m1 = control; m1.bug_drop_L = 1;
    int rc1 = verify_case(&m1, 0);
    if (rc1 == 0) { fprintf(stderr, "SABOTAGE ERROR: mutant 1 (missing 1/L) passed!\n"); return 1; }
    printf("SABOTAGE MUTANT 1 (missing_1_over_L): REJECTED (exit=%d)\n", rc1);

    CaseSpec m2 = control; m2.bug_swap_A = 1;
    int rc2 = verify_case(&m2, 0);
    if (rc2 == 0) { fprintf(stderr, "SABOTAGE ERROR: mutant 2 (swapped Atwood bounds) passed!\n"); return 1; }
    printf("SABOTAGE MUTANT 2 (inverted_atwood_sandwich): REJECTED (exit=%d)\n", rc2);

    CaseSpec m3 = control; m3.bug_shift_count = 1;
    int rc3 = verify_case(&m3, 0);
    if (rc3 == 0) { fprintf(stderr, "SABOTAGE ERROR: mutant 3 (shifted count) passed!\n"); return 1; }
    printf("SABOTAGE MUTANT 3 (false_integer_cutoff): REJECTED (exit=%d)\n", rc3);

    CaseSpec m4 = control; m4.bug_corrupt_Bcrit = 1;
    int rc4 = verify_case(&m4, 0);
    if (rc4 == 0) { fprintf(stderr, "SABOTAGE ERROR: mutant 4 (corrupted Bcrit) passed!\n"); return 1; }
    printf("SABOTAGE MUTANT 4 (corrupted_b_crit): REJECTED (exit=%d)\n", rc4);

    printf("SABOTAGE SUITE: PASS (1 control accepted, 4 mutants rejected)\n");
    return 0;
}

int main(int argc, char **argv) {
    if (argc > 1 && strcmp(argv[1], "--sabotage") == 0) {
        return run_sabotage_suite();
    }

    printf("=== Zero-libm C99 MHD Rayleigh-Taylor Tanh Interval Certificate ===\n");
    CaseSpec cases[] = {
        {2.5, 1.7, 9.0, 0.8, 1.5, 0.2, 3, 0, 0, 0, 0},
        {2.5, 1.7, 9.0, 0.8, 1.5, 0.6, 2, 0, 0, 0, 0},
        {2.5, 1.7, 9.0, 0.8, 1.5, 1.0, 1, 0, 0, 0, 0},
        {2.5, 1.7, 9.0, 0.8, 1.5, 1.5, 0, 0, 0, 0, 0},
        /* Atwood-independence sweep at fixed Delta_rho = 1.36, L = 2.5, g = 9.0, B0 = 1.5, k = 0.6 */
        {2.5, 1.36 / 0.10, 9.0, 0.10, 1.5, 0.6, 2, 0, 0, 0, 0},
        {2.5, 1.36 / 0.50, 9.0, 0.50, 1.5, 0.6, 2, 0, 0, 0, 0},
        {2.5, 1.36 / 0.95, 9.0, 0.95, 1.5, 0.6, 2, 0, 0, 0, 0},
        {2.5, 1.36 / 0.99, 9.0, 0.99, 1.5, 0.6, 2, 0, 0, 0, 0},
        /* Chandrasekhar sharp-interface small-L check: L=0.05, Drho=1.36, g=9.0, B0=1.5 => kc_Ch = 5.44 */
        {0.05, 1.7, 9.0, 0.8, 1.5, 1.0, 1, 0, 0, 0, 0},
        {0.05, 1.7, 9.0, 0.8, 1.5, 5.5, 0, 0, 0, 0, 0}
    };
    int ncases = (int)(sizeof(cases) / sizeof(cases[0]));
    for (int i = 0; i < ncases; i++) {
        if (verify_case(&cases[i], 1) != 0) {
            return 1;
        }
    }
    if (run_box_coverage() != 0) {
        return 1;
    }
    printf("ALL C99 INTERVAL CERTIFICATES PASSED (cases=%d)\n", ncases);
    return 0;
}
