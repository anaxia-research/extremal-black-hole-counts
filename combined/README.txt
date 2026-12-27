Supplementary files for
"Black Hole Counts in Extremal Three-Dimensional Gravity"
Deep Bhattacharjee and Catherine Demetriades

The programs carry out the exact computations and evaluate the explicit constants used in the
proofs, and produce the tables and figures of the paper (Appendix B of the paper describes them).

Correspondence with the numbered items of Appendix B of the paper
------------------------------------------------------------------
 1 bosonic_finite.py        2 bosonic_constants.py      3 n1_constants.py
 4 ramond_cardy.py, ramond_table.py                     5 n2_constraints.py
 6 n2_circle.py             7 n2_linalg.py, n2_genera.py
 8 grav_numerics.py, make_tables.py                     9 jacobi_lib.py, n2_integrality.py
10 n2_sign.py, n2_sign_proof.py, n2_sign_check.py      11 twoadic_verify.py, twoadic_search.py
12 lc_envelopes.py, lc_proof.py, lc_finite.py

Contents
--------
bosonic_finite.py     Exact primary counts p_k(n), k <= 20, n <= 200, from the Hecke formula, with an
                      independent computation of Z_k by elimination with powers of J (k <= 12, n <= 60);
                      positivity, monotonicity in n and k, log-concavity; Table 1 (lightest counts).
bosonic_constants.py  Every numerical constant of Part I (ratio lemma, two-sided bounds of Theorem B(ii),
                      a priori bound, error envelope, monotonicity margins), mpmath at 40 digits.
n1_constants.py       Part II: replication formula against Faber polynomials (m <= 12, n <= 20), the
                      finite ranges (F1)-(F3), signs of the Ramond index beta_k for k <= 3000, and every
                      numerical constant of the N=1 proofs.
ramond_cardy.py       Part III: constants of the a priori bound and of the envelope E^+ of Theorem G,
                      and the monotonicity of E^+.
ramond_table.py       Part III: R_k(n) from the exact formula of Theorem F(i) for k <= 40, n <= 160; a
                      direct evaluation of H_k = (-1)^k f_k(g_R) (k <= 14, n <= 25) that agrees with it;
                      Table 10, the uniform Cardy constant, log-concavity, and the 2-adic pattern.
n2_constraints.py     Part IV: the three necessary conditions for all m <= 40000 in exact arithmetic,
                      the defects quoted in Section 32.4, and figures/two_constraint.pdf.
n2_circle.py          Part IV: every error term of the circle method at N = 20000 and on a logarithmic
                      grid of N up to 10^24 (mpmath, 50 digits).
n2_linalg.py          Part IV: the polar linear system for each index m, its rank modulo the prime
                      33554393, and its exact solution over Q at the nine admissible levels.
n2_genera.py          Part IV: coefficients c(n,l), n <= 6, of the nine extremal genera; integrality and
                      signs.
grav_numerics.py      Tables 8 and 9, the conjecture checks of Section 32, the comparison
                      N_k(1) < R_k(1) for k <= 3000, and the figures (written to ./figs).
make_tables.py        The exact-value tables of Appendix A (LaTeX on standard output).
logs/                 The output of each program as used for the paper (make_tables_output.tex is the
                      output of make_tables.py; n2_linalg.log is the run with argument 70).

Programs added in the revised version (Theorems I-L and the conjecture data of Section 32)
---------------------------------------------------------------------------------------
jacobi_lib.py         Exact two-variable expansions of weak Jacobi forms by Kronecker substitution
                      (phi_{-2,1}, phi_{0,1}, phi_{0,2}, phi_{0,3}, phi_{0,4}, E4, E6, the flowed vacuum W_m).
n2_integrality.py     Theorem I: the nine extremal genera in the basis phi01^a phi02^b phi03^c, a lattice
                      membership test (Hermite normal form), and the integral normal form (written to
                      n2_normal_form.json, which n2_sign.py reads).
n2_sign.py            Theorem J: the error terms of Proposition 33.2 in ball arithmetic (python-flint arb).
n2_sign_proof.py      Theorem J: polar parts of the integral polynomials P_m (Theorem I), exact sign checks
                      for D < N0, and the envelope on all D >= N0 (subintervals and monotone tail).
n2_sign_check.py      Comparison of the main terms with exact coefficients (normalisation check).
twoadic_verify.py     Theorem K: identities of Lemma 33.3 to order x^400 (exact), the bounds for n < 10^6,
                      and v2(h_n(k)) >= v2(h_n(1)) for all k and n < 10^6 (arithmetic modulo 2^63);
                      this inequality fails at k = 2, n = 171527782402.
twoadic_search.py     Largest v2(b1(n-1)) - v2(b2(n-2)) over odd n below the argument (4000000 in the log).
lc_envelopes.py       Error envelopes of Theorems B(i), D(ii), G and the exact main terms (ball arithmetic).
lc_proof.py           Theorem L, heavy regimes: direct range, monotone tail, corner argument for large k.
lc_finite.py          Theorem L, light ranges: exact p_k(n) (k <= 40), N_k(j) (k <= 40), R_k(n) and h_n
                      (k <= 60); also the data for the parts of Conjecture 32.6 not covered by Theorem L.

Requirements
------------
Python 3.10 or later with python-flint (0.6 or later), mpmath and matplotlib.
Tested with Python 3.13, python-flint 0.9.0, mpmath 1.3.0, matplotlib 3.11.2.

Running
-------
    python3 bosonic_finite.py        (about 10 seconds)
    python3 bosonic_constants.py     (about 20 seconds)
    python3 n1_constants.py          (about 1 minute)
    python3 ramond_cardy.py          (a few seconds)
    python3 ramond_table.py          (about 20 seconds)
    python3 n2_constraints.py        (a few seconds)
    python3 n2_circle.py             (a few seconds)
    python3 n2_linalg.py             (default m <= 41, which contains the candidate levels 12, 19, 31
                                      and 41: about 1 minute; "python3 n2_linalg.py 70" reproduces the
                                      log, about 20 minutes)
    python3 n2_genera.py             (about 1 second)
    python3 grav_numerics.py         (about 30 seconds)
    python3 make_tables.py > tables.tex
    python3 n2_integrality.py        (about 1 second; writes n2_normal_form.json)
    python3 n2_sign_proof.py         (about 30 seconds)
    python3 n2_sign_check.py         (a few seconds)
    python3 twoadic_verify.py 1000000 400   (about 30 seconds)
    python3 twoadic_search.py 4000000       (about 1 minute, 2 GB of memory)
    python3 lc_finite.py             (about 15 seconds)
    python3 lc_proof.py              (about 15 seconds)

Each program checks its assertions and prints its results; the output should agree with logs/
(apart from running times). All programs were run from a fresh copy of this archive before release.
