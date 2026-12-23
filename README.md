# Certified positivity of truncated theta series and Merca's quintuple product conjecture

Supplementary programs and data for the paper of the same title by Manjil P. Saikia.

The paper proves Merca's conjecture on truncated quintuple product series for all moduli `R <= 30` (Theorem 1.3). It does so through a
stronger statement with finite products (Theorem 1.4): for each coprime pair `1 <= S < R/2` with `R <= 30`, the tails of the Jacobi
triple product (`U`) and of the quintuple product (`V`, `V'`), divided by only **four** factors `1 - q^b` with `b = ±S (mod R)`, have
nonnegative coefficients; one further factor is needed for finitely many truncations. Theorem 1.5 shows that four factors also suffice in
Merca's conjectures related to the Rogers–Ramanujan functions. The proofs are computer-assisted; this repository contains the programs,
the certificates, and an independent checker.

## Files

| File | Purpose | Paper |
|---|---|---|
| `certify.py` | Runs Algorithm 3.2 (and its alternating version) and writes the certificates | Sections 3 and 4 |
| `check.py` | Independent checker for the certificates (no shared code, no FLINT) | Section 4, Lemma 4.2 |
| `test_statements.py` | Direct numerical test of the statements of Theorems 1.3–1.5 | Section 4 |
| `two_variable.py` | Computations for Conjecture 1.6 and the expansion (5.1) | Section 5 |
| `certificates/*.json` | 414 certificates for `U`, `V`, `V'` with `R <= 30`, and 8 for Theorem 1.5 | Table 2 |
| `results/*.txt` | Output of the programs | |
| `issac/benchmark.py` | Times `certify.py` and `check.py` on each case and records the sizes of the certificates; writes `issac/results/benchmark.csv` | ISSAC version, Section 5 |
| `issac/make_tables.py` | Writes Tables 1 and 2 and the data of Figure 1 of the ISSAC version from the benchmark and the certificates | ISSAC version, Section 5 |

## Running the programs

Python 3.9 or later is required.

    pip install -r requirements.txt
    python3 certify.py              # a few seconds; rewrites certificates/
    python3 check.py                # about 20 seconds
    python3 test_statements.py      # about 15 seconds
    python3 two_variable.py         # under a second; 'python3 two_variable.py 60 4' for k <= 4
    python3 issac/benchmark.py      # about 30 seconds; timings depend on the machine
    python3 issac/make_tables.py    # tables and plot data of the ISSAC version

All arithmetic is exact. `check.py` uses only Python's `fractions` and `numpy` (for integer cumulative sums).

## Indexing

Inside the programs and certificates, `r` is the index of the first block of a tail, as in Section 3 of the paper. In the paper's
Theorem 1.4 and Table 2 the tails are indexed by Merca's `k`: for `U` and `V'` we have `k = r`, and for `V` we have `k = r - 1`
(the generating function of `D_{R,S,k}` is the tail starting at block `k + 1`).

## Certificate format

Each file `certificates/<family>_R<R>_S<S>.json` contains

* `B`: the four parts; `Q`: the polynomial part `Q_B` (constant term first); `eps`: the periodic parts `eps_b(0..b-1)`;
  `eps_min`, `eps_max`: their bounds (Lemma 3.1 of the earlier paper; verified through Lemma 4.2);
* `antiderivative`: the polynomial `W(m;n)` with `W(m+1;n) - W(m;n) = f(m;n)` (families `V`, `Vp`) or `G(m;n)` with
  `G(m;n) + G(m+1;n) = f(m;n)` (families `U`, `RR`), as a list of `[deg_m, 0, deg_n, coefficient]`;
* `events`: the order of the exponents within a period (Lemma 2.3; families `V`, `Vp`);
* `r0`: Algorithm 3.2 certifies all `r >= r0`;
* `small`: for each `r < r0`, the values `s0` and `N0` (the fixed-`r` certificate covers `n >= N0`, the coefficients below `N0` are
  computed directly) and the additional part, if one is needed (Lemma 3.4).

`check.py` re-derives the lower bounds of Proposition 3.1 and Appendix A from this data, recomputes their Bernstein coefficients, and
checks every condition used in the proofs.
