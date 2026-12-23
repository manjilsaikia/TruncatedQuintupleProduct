#!/usr/bin/env python3
"""
Numerical facts quoted in the remarks of Section 5 of the paper (none of them is used in a proof).

1. Three factors.  For each coprime pair 1 <= S < R/2 with R <= 20 and each family U, V, V', search the sets of
   three pairwise coprime integers among the first eight positive integers congruent to +-S mod R, and report
   the pairs for which some such set gives nonnegative coefficients for the first six truncations
   (r = 1..6, that is k = 1..6 for U and V', k = 0..5 for V) and all n <= 2500.
2. Minimality of the parts in Theorem 5.1.  For (alpha, beta) = (5, 3) and k = 1, omitting any one part of
   {1, 4, 9, 11} or of {2, 3, 7, 13} produces a negative coefficient; the first one is reported.  Since dividing
   by further factors 1/(1-q^b) preserves nonnegativity, no proper subset of either set works.

Usage:  python3 remarks.py
"""
import itertools
from math import gcd
import numpy as np

N = 2500


def exponents(fam, R, S, m):
    if fam == "U":
        x = R * m * (m + 1) // 2 - m * S
        return [(x, 1), (x + (2 * m + 1) * S, -1)]
    a = lambda m: R * m * (3 * m - 1) // 2 - (3 * m - 1) * S
    b = lambda m: R * m * (3 * m - 1) // 2 + 3 * m * S
    c = lambda m: R * m * (3 * m + 1) // 2 - 3 * m * S
    d = lambda m: R * m * (3 * m + 1) // 2 + (3 * m + 1) * S
    if fam == "V":
        return [(a(m), 1), (b(m), -1), (c(m), -1), (d(m), 1)]
    return [(c(m), 1), (d(m), -1), (a(m + 1), -1), (b(m + 1), 1)]


def numerator(fam, R, S, r):
    A = np.zeros(N + 1, dtype=np.int64)
    m = r
    while min(e for e, _ in exponents(fam, R, S, m)) <= N:
        sg = (-1) ** (m - r) if fam == "U" else 1
        for e, s in exponents(fam, R, S, m):
            if e <= N:
                A[e] += sg * s
        m += 1
    return A


def divide(A, parts):
    A = A.copy()
    for b in parts:
        for j in range(b):
            A[j::b] = np.cumsum(A[j::b])
    return A


def three_factors():
    found = {"U": [], "V": [], "Vp": []}
    pairs = [(R, S) for R in range(3, 21) for S in range(1, R) if 2 * S < R and gcd(R, S) == 1]
    for R, S in pairs:
        cand = [v for v in range(1, 4 * R) if v % R in (S, R - S)][:8]
        sets = [B for B in itertools.combinations(cand, 3)
                if all(gcd(x, y) == 1 for x, y in itertools.combinations(B, 2))]
        for fam in found:
            nums = [numerator(fam, R, S, r) for r in range(1, 7)]
            if any(all(divide(A, B).min() >= 0 for A in nums) for B in sets):
                found[fam].append((R, S))
    return len(pairs), found


def rr_minimality():
    A = np.zeros(N + 1, dtype=np.int64)
    k, al, be = 1, 5, 3
    for j in range(-40, 40):
        if -k <= j <= k - 1:
            continue
        e = (al * j * j + be * j) // 2
        if e <= N:
            A[e] += (-1) ** ((j + k) % 2)
    out = []
    for B in ([1, 4, 9, 11], [2, 3, 7, 13]):
        assert divide(A, B).min() >= 0
        for b in B:
            c = divide(A, [x for x in B if x != b])
            n = int(np.argmax(c < 0))
            assert c[n] < 0
            out.append((B, b, n, int(c[n])))
    return out


if __name__ == "__main__":
    npairs, found = three_factors()
    for fam, name in (("U", "U"), ("V", "V"), ("Vp", "V'")):
        print(f"three factors, {name}: {len(found[fam])} of {npairs} pairs with R <= 20: {found[fam] if len(found[fam]) < 6 else '...'}")
    for B, b, n, x in rr_minimality():
        print(f"Theorem 5.1, (alpha, beta) = (5, 3), k = 1: omitting {b} from {B} gives coefficient {x} at q^{n}")
