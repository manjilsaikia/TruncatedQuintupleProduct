#!/usr/bin/env python3
"""
Computations for Conjecture 1.6 (Section 5 of the paper).

1. Checks the expansion (5.1) of 1/(z, q/z; q)_inf by multiplying back with (z, q/z; q)_inf.
2. Computes all coefficients [q^n z^s] of Phi_k(z,q) and Phi'_k(z,q) for n <= NMAX and reports negative ones.
3. Checks that the substitution z -> q^S, q -> q^R gives the quintuple product series of Conjecture 1.2,
   computed directly from the definition (with the infinite products expanded).

Usage:  python3 two_variable.py [NMAX KMAX]      (default 100 3)
"""
import sys
from math import gcd

NMAX, KMAX = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (100, 3)


def mul(a, b, N):
    r = [0] * (N + 1)
    for i, x in enumerate(a[:N + 1]):
        if x:
            for j in range(N + 1 - i):
                r[i + j] += x * b[j]
    return r


def inv_qq_squared(N):
    p = [1] + [0] * N
    for m in range(1, N + 1):
        for _ in range(2):
            for i in range(m, N + 1):
                p[i] += p[i - m]
    return p


class Crank:
    """C(t) = [z^t] 1/(z,q/z;q)_inf as a list of q-coefficients up to q^N, by (5.1)."""

    def __init__(self, N):
        self.N, self.p2, self.cache = N, inv_qq_squared(N), {}

    def __call__(self, t):
        N = self.N
        if t not in self.cache:
            u = abs(t)
            s = [0] * (N + 1)
            n = 0
            while n * (n + 1) // 2 + n * u + max(0, -t) <= N:
                s[n * (n + 1) // 2 + n * u + max(0, -t)] += (-1) ** n
                n += 1
            self.cache[t] = mul(self.p2, s, N)
        return self.cache[t]


def check_expansion(N=30, T=60):
    C = Crank(N)
    P = {0: [1] + [0] * N}                       # (z;q)_inf (q/z;q)_inf truncated in q, as dict z-power -> q-list
    def times(P, zexp, qexp):
        R = {t: v[:] for t, v in P.items()}
        for t, v in P.items():
            r = R.setdefault(t + zexp, [0] * (N + 1))
            for i in range(N + 1 - qexp):
                r[i + qexp] -= v[i]
        return R
    for i in range(0, N + 1):
        P = times(P, 1, i)
    for i in range(1, N + 1):
        P = times(P, -1, i)
    for s in range(-(T - N - 2), T - N - 2):
        acc = [0] * (N + 1)
        for t, v in P.items():
            if any(v):
                w = C(s - t)
                for i, x in enumerate(v):
                    if x:
                        for j in range(N + 1 - i):
                            acc[i + j] += x * w[j]
        assert acc == [1 if (s == 0 and n == 0) else 0 for n in range(N + 1)], s
    return True


def numerator(kind, k):
    """monomials (q-exponent, z-exponent, sign) of the numerators of Phi_k (kind 'V') and Phi'_k (kind 'Vp')."""
    out = []
    a = lambda m: (m * (3 * m - 1) // 2, -(3 * m - 1))
    b = lambda m: (m * (3 * m - 1) // 2, 3 * m)
    c = lambda m: (m * (3 * m + 1) // 2, -3 * m)
    d = lambda m: (m * (3 * m + 1) // 2, 3 * m + 1)
    for m in range(k, 60):
        if kind == "V" and m >= k + 1:
            out += [(*a(m), 1), (*b(m), -1), (*c(m), -1), (*d(m), 1)]
        if kind == "Vp":
            out += [(*c(m), 1), (*d(m), -1), (*a(m + 1), -1), (*b(m + 1), 1)]
    return out


def series(kind, k, C, N, smax):
    """dict (n, s) -> coefficient of q^n z^s, for n <= N and |s| <= smax."""
    terms = [(e, w, sg) for e, w, sg in numerator(kind, k) if e <= N]
    out = {}
    for s in range(-smax, smax + 1):
        r = [0] * (N + 1)
        for e, w, sg in terms:
            col = C(s - w)
            for i in range(N + 1 - e):
                r[i + e] += sg * col[i]
        for n, x in enumerate(r):
            if x:
                out[(n, s)] = x
    return out


def merca_series(R, S, k, N, prime):
    """D_{R,S,k} (prime=False) or D'_{R,S,k} (prime=True) from the definition, up to q^N."""
    a = [0] * (N + 1)
    for n in range(-k, k + (0 if prime else 1)):
        base = n * (3 * n + 1) * R // 2
        for e, s in ((base - 3 * n * S, 1), (base + (3 * n + 1) * S, -1)):
            if 0 <= e <= N:
                a[e] += s
    prod = [1] + [0] * N
    def factor(arr, e, inverse):
        if inverse:
            for i in range(e, N + 1):
                arr[i] += arr[i - e]
        else:
            for i in range(N, e - 1, -1):
                arr[i] -= arr[i - e]
    for e in range(1, N + 1):
        if e % R in (S, R - S, 0):
            factor(prod, e, False)
        if e % (2 * R) in (R - 2 * S, R + 2 * S):
            factor(prod, e, False)
    a = [x - y for x, y in zip(a, prod)]
    for e in range(1, N + 1):
        if e % R in (S, R - S):
            factor(a, e, True)
    return a


if __name__ == "__main__":
    print("expansion (5.1) verified:", check_expansion())
    C = Crank(NMAX)
    smax = NMAX + 60          # beyond this range the coefficients are 0, see the paper
    for kind, ks in (("V", range(0, KMAX + 1)), ("Vp", range(1, KMAX + 1))):
        for k in ks:
            F = series(kind, k, C, NMAX, smax)
            neg = [key for key, x in F.items() if x < 0]
            name = "Phi" if kind == "V" else "Phi'"
            print(f"{name}_{k}: {len(F)} nonzero coefficients with n <= {NMAX}, negative: {len(neg)}")
    # specialization check
    N = 50
    C = Crank(N)
    for R, S in ((5, 1), (7, 2), (8, 3), (11, 4)):
        for kind, k in (("V", 0), ("V", 2), ("Vp", 1), ("Vp", 2)):
            F = series(kind, k, C, N, N + 60)
            L = [0] * (N + 1)
            for (n, s), x in F.items():
                e = R * n + S * s
                if 0 <= e <= N:
                    L[e] += x
            X = merca_series(R, S, k, N, kind == "Vp")
            assert L == (X if kind == "V" else [-v for v in X]), (R, S, kind, k)
    print("substitution z -> q^S, q -> q^R reproduces Conjecture 1.2 for the tested pairs: True")
