# Certifying coefficientwise positivity of truncated theta series

Supplementary programs and data for the paper *Certifying Coefficientwise Positivity of Truncated Theta Series by Polynomial Inequalities*
by Manjil P. Saikia.

The paper gives an algorithm that certifies positivity statements for a class of truncated theta series, the *block tails*
(Section 2), and applies it to Merca's conjecture on truncated quintuple product series. Theorem 1.2 proves the conjecture for all
moduli `R <= 30` through a stronger statement with finite products: for each coprime pair `1 <= S < R/2` with `R <= 30`, the tails of
the Jacobi triple product (`U`) and of the quintuple product (`V`, `V'`), divided by only **four** factors `1 - q^b` with
`b = ±S (mod R)`, have nonnegative coefficients; one further factor is needed for finitely many truncations. Theorem 5.1 shows that
four factors also suffice in Merca's conjectures related to the Rogers–Ramanujan functions. Section 6 shows that Merca's conjecture for
all moduli is equivalent to a two-variable positivity statement (Conjecture 6.2) and to its case `S = 1`, and proves the case `k = 0`.
The proofs are computer-assisted; this repository contains the programs, the certificates, an independent checker, tests of the checker,
and the scripts that produce the tables and the figure.

In every case the search of `certify.py` returns its first candidate: the parts `B` for a pair `(R, S)` are the four pairwise coprime
positive integers congruent to `±S (mod R)` with the smallest sum (ties broken lexicographically), and the additional part `b'`, where one
is needed, is the smallest such integer not in `B`. This is why the three families share their parts.

## Files

| File | Purpose | Paper |
|---|---|---|
| `certify.py` | Runs Algorithm 3.3 and the treatment of the finitely many remaining tails, and writes the certificates | Sections 3 and 5 |
| `check.py` | Independent checker for the certificates (no shared code, no FLINT); also checks the whole collection against the manifest and exits with status 1 on any failure | Section 4, Lemma 4.1 |
| `test_statements.py` | Direct numerical test of the statements of Theorems 1.2 and 5.1 for all `k <= 40` and `n <= 40000`, and of Conjecture 1.1 from the definitions | Section 5 |
| `two_variable.py` | Computations for Conjecture 6.2: its coefficients, Lemma 6.1, both directions of Proposition 6.3, and the identity used for Proposition 6.5 | Section 6 |
| `thresholds.py` | Checks the threshold criterion of Proposition 3.5 for every certificate, confirms that the stored thresholds are the least ones, and that the cutoff 80 of the search played no role; reports the largest degree (bound 7) | Section 3 |
| `ablation.py` | Reruns the search with the additional part of Lemma 3.7 forbidden, and compares Lemma 3.1 with a full-period computation of the error range | Section 5 |
| `remarks.py` | The three-factor search and the minimality of the parts in Theorem 5.1 (remarks in Section 5) | Section 5 |
| `mutation_test.py` | Tests `check.py` on 21 kinds of deliberate errors in certificates and in the manifest | Section 4 |
| `manifest.csv`, `manifest_rr.csv` | The data printed in Table 2 (and in the text for Theorem 5.1), against which `check.py` checks the collection | Table 2 |
| `benchmark.py` | Times `certify.py` and `check.py` on each case and records the sizes of the certificates | Section 5, Table 1 |
| `make_tables.py` | Writes Tables 1 and 2 and the data of Figure 1 from the benchmark and the certificates | Section 5 |
| `certificates/*.json` | 414 certificates for `U`, `V`, `V'` with `R <= 30`, and 8 for Theorem 5.1 | Table 2 |
| `results/*.txt` | Output of the programs | |
| `results/benchmark.csv` | Output of `benchmark.py` | Table 1 |
| `results/*.tex`, `results/growth.dat` | Output of `make_tables.py` (`parts1-3.tex` are the three columns of Table 2) | Tables 1 and 2, Figure 1 |

## Running the programs

Python 3.9 or later is required.

    pip install -r requirements.txt
    python3 certify.py              # a few seconds; rewrites certificates/
    python3 check.py                # about 25 seconds
    python3 mutation_test.py        # a few seconds
    python3 test_statements.py      # about 15 seconds
    python3 two_variable.py         # under a second; 'python3 two_variable.py 60 4' for k <= 4
    python3 remarks.py              # under a second
    python3 thresholds.py           # a second
    python3 ablation.py             # about ten minutes
    python3 benchmark.py            # about 30 seconds; the timings depend on the machine
    python3 make_tables.py          # tables and plot data of Section 5

All arithmetic is exact. `check.py` uses only Python's `fractions` and `numpy` (for integer cumulative sums in 64 bits; before each
such computation it checks a bound showing that no overflow can occur). All programs exit with status 1 if a check fails. The timings in
Table 1 were measured on one core of an Intel Xeon at 2.3 GHz with Python 3.13 and python-flint 0.9.0.

## Indexing

Inside the programs and certificates, `r` is the index of the first block of a tail, as in Definition 2.1 of the paper. In
Theorem 1.2 and Table 2 the tails are indexed by Merca's `k`: for `U` and `V'` we have `k = r`, and for `V` we have `k = r - 1`
(the tail `Σ_k - Σ` starts at block `k + 1`; Lemma 2.2).

## Certificate format

Each file `certificates/<family>_R<R>_S<S>.json` contains

* `B`: the four parts; `Q`: the polynomial part `Q_B` (constant term first); `eps`: the periodic parts `eps_b(0..b-1)`;
  `eps_min`, `eps_max`: their bounds (Lemma 3.1; verified through Lemma 4.1);
* `antiderivative`: the polynomial `W(m;n)` with `W(m+1;n) - W(m;n) = f(m;n)` (families `V`, `Vp`) or `G(m;n)` with
  `G(m;n) + G(m+1;n) = f(m;n)` (families `U`, `RR`), as a list of `[deg_m, 0, deg_n, coefficient]`;
* `events`: the event list, that is, the order of the exponents within a period (Lemma 2.3; families `V`, `Vp`);
* `r0`: Algorithm 3.3 certifies all `r >= r0` (Theorem 3.4);
* `small`: for each `r < r0`, the values `s0` and `N0` (the fixed-`r` certificate covers `n >= N0`, the coefficients below `N0` are
  computed directly) and the additional part, if one is needed (Lemma 3.7).

`check.py` re-derives the lower bounds of Proposition 3.2 from this data, recomputes their Bernstein coefficients, and checks every
condition used in the proofs.
