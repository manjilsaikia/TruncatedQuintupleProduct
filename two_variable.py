#!/usr/bin/env python3
"""
Computations for Conjecture 6.2 (Section 6 of the paper).

1. Checks the expansion of 1/(z, q/z; q)_inf that follows from the Lerch sum for the crank,
       (q;q)_inf^2 / (z, q/z; q)_inf = sum_t z^t q^max(0,-t) sum_{n>=0} (-1)^n q^(n(n+1)/2 + n|t|),
   by multiplying back with (z, q/z; q)_inf.
2. Computes all coefficients [q^n z^s] of Phi_k(z,q) and Phi'_k(z,q) for n <= NMAX and reports negative ones.
   It also checks that [q^n] Phi is a Laurent polynomial supported in |s| <= n + 1 and symmetric in s -> -s
   (Lemma 6.1).
3. Checks that the substitution z -> q^S, q -> q^R gives the quintuple product series of Conjecture 1.1,
   computed directly from the definition (with the infinite products expanded).
4. Checks the converse direction of Proposition 6.3: for S = 1 and R > 2n + 3 the coefficient of q^(Rn+s)
   in the series of Conjecture 1.1 equals [q^n z^s] Phi_k (or Phi'_k) for |s| <= n + 1.  This is done for R = 30
   and n <= 13, the range of Corollary 6.4.
5. Checks the identity Phi_0 = D - (q;q^2)_inf sum_i (-1)^i z^(2i) q^(i^2), D = 1/(zq, q/z; q)_inf, used in Proposition 6.5.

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
    """C(t) = [z^t] 1/(z,q/z;q)_inf as a list of q-coefficients up to q^N, by the expansion above."""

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
    print("expansion of 1/(z,q/z;q)_inf verified:", check_expansion())
    C = Crank(NMAX)
    smax = NMAX + 3           # the coefficients vanish for |s| > n + 1 (checked below)
    for kind, ks in (("V", range(0, KMAX + 1)), ("Vp", range(1, KMAX + 1))):
        for k in ks:
            F = series(kind, k, C, NMAX, smax)
            assert all(abs(s) <= n + 1 for (n, s) in F), "support"
            assert all(F.get((n, -s)) == x for (n, s), x in F.items()), "symmetry"
            neg = [key for key, x in F.items() if x < 0]
            assert not neg, f"negative coefficients of {kind}_{k}: {neg[:5]}"
            name = "Phi" if kind == "V" else "Phi'"
            print(f"{name}_{k}: {len(F)} nonzero coefficients with n <= {NMAX}, negative: {len(neg)}, "
                  f"support |s| <= n+1 and symmetric: True")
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
    print("substitution z -> q^S, q -> q^R reproduces Conjecture 1.1 for the tested pairs: True")
    # converse: S = 1, R > 2 n0 + 3
    n0 = 13
    R = 30                    # R > 2 n0 + 3
    N = R * n0 + n0 + 1
    C = Crank(n0)
    for kind, ks in (("V", range(0, 4)), ("Vp", range(1, 4))):
        for k in ks:
            F = series(kind, k, C, n0, n0 + 1)
            X = merca_series(R, 1, k, N, kind == "Vp")
            X = X if kind == "V" else [-v for v in X]
            assert all(X[R * n + s] == F.get((n, s), 0) for n in range(n0 + 1) for s in range(-n - 1, n + 2)
                       if R * n + s >= 0), (kind, k)
    print(f"converse: [q^(Rn+s)] of the series of Conjecture 1.1 with S = 1, R = {R} equals [q^n z^s] Phi "
          f"for n <= {n0}, |s| <= n+1, k <= 3: True")
    # k = 0: Phi_0 = D - (q;q^2)_inf * sum_i (-1)^i z^(2i) q^(i^2), with [z^s] D = C(s) - C(s - 1)
    N = 40
    C = Crank(N)
    F = series("V", 0, C, N, N + 1)
    odd = [1] + [0] * N                          # (q;q^2)_inf
    for j in range(1, N + 1, 2):
        for i in range(N, j - 1, -1):
            odd[i] -= odd[i - j]
    for s in range(-N - 1, N + 2):
        Dcol = [x - y for x, y in zip(C(s), C(s - 1))]
        T = [0] * (N + 1)
        if s % 2 == 0:
            i = s // 2
            for n in range(N + 1 - i * i):
                T[n + i * i] += (-1) ** (i % 2) * odd[n]
        assert all(F.get((n, s), 0) == Dcol[n] - T[n] for n in range(N + 1)), s
    print(f"identity for Phi_0 (k = 0) verified for n <= {N}: True")
