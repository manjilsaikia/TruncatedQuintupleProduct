#!/usr/bin/env python3
"""
Direct numerical test of the statements of Theorems 1.2 and 5.1, independent of the certificates'
proof machinery: for each certificate, the coefficients of X_r(q) / prod_{b in B}(1-q^b), with the extra
part where the certificate lists one, are computed for n <= NMAX and for all truncations k <= KMAX in Merca's
indexing (k >= 0 for V, where r = k + 1; k >= 1 for U, V' and RR, where r = k).  Also, the series
D_{R,S,k} and D'_{R,S,k} of Conjecture 1.1 are computed from their definitions for R <= RDEF.

Usage:  python3 test_statements.py [KMAX NMAX]      (default 40 40000)
"""
import glob, json, os, sys, time
from math import gcd, factorial, prod
import numpy as np

KMAX, NMAX = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (40, 40000)
RDEF, KDEF, NDEF = 16, 4, 1000


def tail_exponents(cert, m):
    f = cert["family"]
    if f in ("U", "RR"):
        if f == "U":
            R, S = cert["R"], cert["S"]
            x = R * m * (m + 1) // 2 - m * S
            y = R * m * (m + 1) // 2 + (m + 1) * S
        else:
            al, be = cert["alpha"], cert["beta"]
            x = (al * m * m + be * m) // 2
            y = (al * (m + 1) ** 2 - be * (m + 1)) // 2
        return [(x, 1), (y, -1)]
    R, S = cert["R"], cert["S"]
    a = lambda m: R * m * (3 * m - 1) // 2 - (3 * m - 1) * S
    b = lambda m: R * m * (3 * m - 1) // 2 + 3 * m * S
    c = lambda m: R * m * (3 * m + 1) // 2 - 3 * m * S
    d = lambda m: R * m * (3 * m + 1) // 2 + (3 * m + 1) * S
    if f == "V":
        return [(a(m), 1), (b(m), -1), (c(m), -1), (d(m), 1)]
    return [(c(m), 1), (d(m), -1), (a(m + 1), -1), (b(m + 1), 1)]


def test(cert):
    alt = cert["family"] in ("U", "RR")
    extra = {z["r"]: z["extra"] for z in cert["small"]}
    rs = range(1, KMAX + 2) if cert["family"] == "V" else range(1, KMAX + 1)
    bad = 0
    for r in rs:
        A = np.zeros(NMAX + 1, dtype=np.int64)
        m = r
        while True:
            ex = tail_exponents(cert, m)
            if min(e for e, _ in ex) > NMAX:
                break
            s = (-1) ** (m - r) if alt else 1
            for e, sg in ex:
                if e <= NMAX:
                    A[e] += s * sg
            m += 1
        parts = cert["B"] + extra.get(r, [])
        assert all(2 * (NMAX + sum(parts[:h])) ** h < (2 ** 63 - 1) * factorial(h) * prod(parts[:h])
                   for h in range(1, len(parts) + 1)), "64-bit range"
        for b in parts:
            for j in range(b):
                A[j::b] = np.cumsum(A[j::b])
        bad += int(A.min() < 0)
    return bad, len(rs)


def definitions():
    """Conjecture 1.1 from the definitions, with the infinite products expanded."""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from two_variable import merca_series
    bad = 0
    for R in range(3, RDEF + 1):
        for S in range(1, (R + 1) // 2):
            if 2 * S >= R:
                continue
            for k in range(0, KDEF + 1):
                bad += min(merca_series(R, S, k, NDEF, False)) < 0
                if k:
                    bad += max(merca_series(R, S, k, NDEF, True)) > 0
    return bad


if __name__ == "__main__":
    here = os.path.join(os.path.dirname(os.path.abspath(__file__)), "certificates")
    t0, fails, n = time.time(), 0, 0
    for fn in sorted(glob.glob(os.path.join(here, "*.json"))):
        b, c = test(json.load(open(fn)))
        fails, n = fails + b, n + c
    print(f"statements: {n} series tested (k <= {KMAX}, n <= {NMAX}), failures: {fails}, {time.time()-t0:.0f} s")
    bad = definitions()
    print(f"Conjecture 1.1 from the definitions (R <= {RDEF}, k <= {KDEF}, N <= {NDEF}), failures: {bad}")
    sys.exit(1 if fails or bad else 0)
