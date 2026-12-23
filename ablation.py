#!/usr/bin/env python3
"""
Two ablations of the procedure of certify.py (Section 5 of the paper).  Neither is used in a proof.

1. No additional part.  For every family and pair (R, S) with R <= RMAX for which the certificate uses the additional part b',
   rerun the search of certify.py with Lemma 3.6 switched off (every r < r0 must then be handled with B alone),
   through all candidate sets of four and then five pairwise coprime parts among the first fifteen admissible
   integers.  Reports how many cases then succeed with another set of four or five parts, and how many fail.
2. Full period.  For each chosen set B with prod(B) <= PMAX, compute the range of p_B(n) - Q_B(n) by evaluating it
   on a full period 0 <= n < prod(B), and compare value and time with Lemma 3.1, which needs sum(B) numbers.

Usage:  python3 ablation.py [RMAX PMAX]      (default 20 10**6; two processes)
"""
import csv, os, sys, time
from multiprocessing import Pool
from fractions import Fraction as Fr
from math import lcm, prod
import numpy as np
import certify as C

HERE = os.path.dirname(os.path.abspath(__file__))
RMAX, PMAX = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (20, 10 ** 6)


def small_without_extra(c, r):
    step = 2 if c.alt else 1
    s0 = next((s for s in range(2, 200, step) if c.fixed(r, s)), None)
    if s0 is None:
        return False
    N0 = c.first_exponent(r + s0)
    return N0 <= 100000 and min(c.coefficients(r, c.B, N0)) >= 0


def search_without_extra(fam, R, S):
    res = C.residues_of(R, S)
    for i, B in enumerate(C.candidate_sets(res)):
        c = C.Cert(fam, R, S, B)
        if not c.uniform(80):
            continue
        r0 = next(r for r in range(1, 81) if c.uniform(r))
        if all(small_without_extra(c, r) for r in range(1, r0)):
            return B, i
    return None, None


def full_period_range(B, Q):
    P = prod(B)
    p = np.zeros(P, dtype=np.int64)
    p[0] = 1
    for b in B:
        for j in range(b):
            p[j::b] = np.cumsum(p[j::b])
    D = lcm(*(Fr(str(x)).denominator for x in Q))
    coeffs = [int(Fr(str(x)) * D) for x in Q]
    n = np.arange(P, dtype=object)
    val = np.zeros(P, dtype=object)
    for a in reversed(coeffs):
        val = val * n + a
    diff = p.astype(object) * D - val
    return Fr(int(diff.min()), D), Fr(int(diff.max()), D)


if __name__ == "__main__":
    rows = list(csv.DictReader(open(os.path.join(HERE, "manifest.csv"))))
    # 1
    t0 = time.time()
    cases = [(fam, int(r["R"]), int(r["S"])) for r in rows for fam, col in (("U", "E_U"), ("V", "E_V"), ("Vp", "E_Vp"))
             if r[col].strip() and int(r["R"]) <= RMAX]
    four = five = fail = 0
    with Pool(2) as pool:
        results = pool.starmap(search_without_extra, cases)
    for B, _ in results:
        if B is None:
            fail += 1
        elif len(B) == 4:
            four += 1
        else:
            five += 1
    print(f"without the additional part (R <= {RMAX}): {len(cases)} cases (family, pair) that use b'; another set of four parts "
          f"works for {four}, five parts for {five}, none of the candidate sets for {fail}; {time.time() - t0:.0f} s")
    # 2
    t_lemma = t_full = 0.0
    m = 0
    for r in rows:
        B = [int(t) for t in r["B"].split()]
        if prod(B) > PMAX:
            continue
        t = time.time()
        per = C.periodic_parts(B)
        lo = sum((min(x) for x in per.values()), C.fmpq(0))
        hi = sum((max(x) for x in per.values()), C.fmpq(0))
        t_lemma += time.time() - t
        t = time.time()
        flo, fhi = full_period_range(B, C.polynomial_part(B))
        t_full += time.time() - t
        assert (flo, fhi) == (Fr(str(lo)), Fr(str(hi))), B
        m += 1
    print(f"error range for the {m} chosen sets with prod(B) <= {PMAX}: Lemma 3.1 {t_lemma:.2f} s, full period "
          f"{t_full:.2f} s, same values")
