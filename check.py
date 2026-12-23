#!/usr/bin/env python3
"""
Independent check of the certificates in certificates/*.json.

This program does not import certify.py or python-flint.  It uses its own small polynomial
class with Python's exact Fraction arithmetic, re-derives every lower bound from the formulas
in the paper, and checks every step of the proof:

  1. Q_B and the periodic parts eps_b: the identity p_B(n) = Q_B(n) + sum_b eps_b(n mod b) is checked
     for 0 <= n < sum(B).  Both sides have generating functions N(q)/prod(1-q^b) with deg N < sum(B),
     so this implies the identity for all n >= 0 (Lemma 4.1).  Then eps_min = sum of minima and eps_max = sum of
     maxima are valid bounds (no Chinese remainder argument is needed for validity).
  2. The order of the exponents (Lemma 2.3), checked as polynomial inequalities in m >= 1.
  3. The discrete antiderivative stored in the certificate: W(m+1)-W(m) = f(m) or G(m)+G(m+1) = f(m).
  4. The lower bounds of Proposition 3.2 (four-term blocks with sigma = 1, and alternating
     tails with sigma = -1 as in [Sai26, Proposition 3.4]), their Bernstein coefficients, and the nonnegativity of all coefficients
     after the substitutions r = r0 + rho, s = s_min + tau (Algorithm 3.3, Theorem 3.4).
  5. For each r < r0: the fixed-r certificate for n >= N0, and the direct computation of the
     coefficients below N0, with one additional factor if listed (Lemma 3.6).  Where an additional
     part is listed, it also checks that it is needed: without it some coefficient below N0 is negative.
     The direct computations use 64-bit integers; a bound on their size is checked first (see below).

When run on the whole directory, it then checks the collection as a whole against manifest.csv and
manifest_rr.csv, which contain the data printed in Table 2 of the paper:
  6. there is exactly one certificate for each of the 3 * 138 triples (family, R, S) with gcd(R, S) = 1,
     1 <= S < R/2, R <= 30, and for each of the 8 cases of Theorem 5.1, and no other file;
  7. for each pair (R, S), the three families use the same four parts B, all congruent to +-S mod R and
     pairwise coprime, and the same additional part b', which is congruent to +-S mod R and not in B;
  8. B, b', the thresholds k0 and the exceptional values of k agree with the manifest (Table 2), and the
     data of the eight Rogers-Ramanujan certificates agree with manifest_rr.csv.
The program exits with status 1 if any check fails.

Usage:  python3 check.py [certificate files]      (default: all files in certificates/, then checks 6-8)
        python3 check.py --collection-only         (checks 6-8 only)
"""
import glob, json, os, sys, time
from fractions import Fraction as Fr
from math import comb, factorial, gcd, prod
import numpy as np


# ------------------------------------------------------------------ polynomials in (r, s, v)
class P:
    __slots__ = ("t",)

    def __init__(self, t=None):
        self.t = {k: v for k, v in (t or {}).items() if v != 0}

    @staticmethod
    def c(x):
        return P({(0, 0, 0): Fr(x)})

    def __add__(self, o):
        o = o if isinstance(o, P) else P.c(o)
        t = dict(self.t)
        for k, v in o.t.items():
            t[k] = t.get(k, 0) + v
        return P(t)

    __radd__ = __add__

    def __neg__(self):
        return P({k: -v for k, v in self.t.items()})

    def __sub__(self, o):
        return self + (-(o if isinstance(o, P) else P.c(o)))

    def __rsub__(self, o):
        return P.c(o) - self

    def __mul__(self, o):
        if not isinstance(o, P):
            o = Fr(o)
            return P({k: v * o for k, v in self.t.items()})
        t = {}
        for k1, v1 in self.t.items():
            for k2, v2 in o.t.items():
                k = (k1[0] + k2[0], k1[1] + k2[1], k1[2] + k2[2])
                t[k] = t.get(k, 0) + v1 * v2
        return P(t)

    __rmul__ = __mul__

    def __eq__(self, o):
        o = o if isinstance(o, P) else P.c(o)
        return (self - o).t == {}

    def pw(self, e):
        out = P.c(1)
        for _ in range(e):
            out = out * self
        return out

    def sub(self, r=None, s=None, v=None):
        """substitute polynomials for the variables (None = keep)."""
        X = [r or VR, s or VS, v or VV]
        cache = [{0: P.c(1)}, {0: P.c(1)}, {0: P.c(1)}]

        def power(i, e):
            if e not in cache[i]:
                cache[i][e] = power(i, e - 1) * X[i]
            return cache[i][e]

        out = P()
        for (a, b, c), val in self.t.items():
            out = out + power(0, a) * power(1, b) * power(2, c) * val
        return out

    def coeff_v(self):
        """dict: power of v -> polynomial in r, s."""
        out = {}
        for (a, b, c), val in self.t.items():
            out.setdefault(c, {})[(a, b, 0)] = val
        return {c: P(t) for c, t in out.items()}

    def nonneg(self):
        return all(v >= 0 for v in self.t.values())

    def is_const(self, x):
        return self == P.c(x)


VR, VS, VV = P({(1, 0, 0): Fr(1)}), P({(0, 1, 0): Fr(1)}), P({(0, 0, 1): Fr(1)})


def horner(coeffs, x):
    out = P()
    for c in reversed(coeffs):
        out = out * x + c
    return out


# ------------------------------------------------------------------ the tails, written out again
def exps(cert):
    fam = cert["family"]
    if fam == "U":
        R, S = cert["R"], cert["S"]
        x = lambda m: m * (m + 1) * Fr(R, 2) - m * S
        y = lambda m: m * (m + 1) * Fr(R, 2) + (m + 1) * S
        return [1, -1], [x, y]
    if fam == "RR":
        al, be = cert["alpha"], cert["beta"]
        x = lambda m: (m * m * al + m * be) * Fr(1, 2)
        y = lambda m: ((m + 1) * (m + 1) * al - (m + 1) * be) * Fr(1, 2)
        return [1, -1], [x, y]
    R, S = cert["R"], cert["S"]
    a = lambda m: m * (3 * m - 1) * Fr(R, 2) - (3 * m - 1) * S
    b = lambda m: m * (3 * m - 1) * Fr(R, 2) + 3 * m * S
    c = lambda m: m * (3 * m + 1) * Fr(R, 2) - 3 * m * S
    d = lambda m: m * (3 * m + 1) * Fr(R, 2) + (3 * m + 1) * S
    if fam == "V":
        return [1, -1, -1, 1], [a, b, c, d]
    if fam == "Vp":
        return [1, -1, -1, 1], [c, d, lambda m: a(m + 1), lambda m: b(m + 1)]
    raise ValueError(fam)


def as_int(x):
    x = Fr(x)
    assert x.denominator == 1
    return int(x)


class Fail(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise Fail(msg)


def check(cert):
    fam, B = cert["family"], cert["B"]
    d = len(B) - 1
    alt = fam in ("U", "RR")
    sg, g = exps(cert)
    Q = [Fr(x) for x in cert["Q"]]
    eps = {int(b): [Fr(x) for x in v] for b, v in cert["eps"].items()}

    # 1. quasi-polynomial
    need(len(set(B)) == len(B) and all(b >= 1 for b in B), "parts")
    need(len(Q) == len(B), "degree of Q_B")
    need(sorted(eps) == sorted(b for b in B if b > 1) and all(len(eps[b]) == b for b in eps), "periodic parts")
    T = sum(B)
    p = [1] + [0] * T
    for b in B:
        for i in range(b, T + 1):
            p[i] += p[i - b]
    for n in range(T):
        val = sum(Q[j] * n ** j for j in range(len(Q))) + sum(eps[b][n % b] for b in eps)
        need(val == p[n], f"quasi-polynomial identity at n={n}")
    lo = sum(min(v) for v in eps.values())
    hi = sum(max(v) for v in eps.values())
    need(lo == Fr(cert["eps_min"]) and hi == Fr(cert["eps_max"]), "eps bounds")
    E = hi - lo
    Qn = lambda n: horner(Q, n)
    th = lambda e: lo if e > 0 else -hi
    mu = VR + 1                                    # m = 1 + mu, mu >= 0

    # 2. order of exponents
    if alt:
        x, y = g
        need((y(mu) - x(mu) - 1).nonneg() and (x(mu + 1) - y(mu) - 1).nonneg(), "x_m < y_m < x_{m+1}")
    else:
        ev = [tuple(e) for e in cert["events"]]
        need(ev[0] == (1, 0) and sorted(i for i, _ in ev) == [1, 2, 3, 4] and all(dl in (0, -1) for _, dl in ev), "event list")
        sig = lambda t, m: g[ev[t][0] - 1](m + ev[t][1]) if t < 4 else g[0](m + 1)
        for t in range(4):
            need((sig(t + 1, mu) - sig(t, mu)).nonneg(), f"order of events {t}")
        need((g[1](mu) - g[0](mu) - 1).nonneg(), "g_1 < g_2")

    # 3. antiderivative, as a polynomial in m (slot r) and n (slot v)
    F = P({(a, 0, c): Fr(val) for a, _, c, val in cert["antiderivative"]["terms"]})
    f = sum((e * Qn(VV - gi(VR)) for e, gi in zip(sg, g)), P())
    if alt:
        need(F + F.sub(r=VR + 1) == f, "G(m)+G(m+1) = f(m)")
    else:
        need(F.sub(r=VR + 1) - F == f, "W(m+1)-W(m) = f(m)")
    Fat = lambda m, n: F.sub(r=m, v=n)

    # 4. lower bounds and their Bernstein coefficients
    rows = []        # (bound polynomial in r,s,v ; L ; s_min or None for s=0 only rows ; also check s=0 ?)
    if alt:
        x, y = g
        lam = lambda M0, n, sgn: Fat(VR, n) - Fat(M0, n) * sgn - (M0 - VR) * E
        Me, Mo = VR + VS, VR + VS + 1
        rows.append(("I", lam(Me, x(Me) + VV, 1) + Qn(VV) + lo, y(Me) - x(Me) - 1, 2, False))
        rows.append(("II", lam(Mo, x(Mo) + VV, -1) - Qn(VV) - hi, y(Mo) - x(Mo) - 1, 2, True))
        rows.append(("III", lam(Me + 1, y(Me) + VV, -1), x(Me + 1) - y(Me) - 1, 2, 1 not in B))
        rows.append(("IV", lam(Mo + 1, y(Mo) + VV, 1), x(Mo + 1) - y(Mo) - 1, 2, True))
    else:
        M = VR + VS
        term = lambda i, m, n: Qn(n - g[i - 1](m)) * sg[i - 1] + th(sg[i - 1])
        for t in range(4):
            L = sig(t + 1, M) - sig(t, M) - 1
            if L.is_const(-1):
                continue
            late = {ev[u][0] for u in range(t + 1, 4) if ev[u][1] == -1}
            O = [i for i in (1, 2, 3, 4) if i not in late]
            N = [ev[u][0] for u in range(t + 1) if ev[u][1] == 0]
            n = sig(t, M) + VV
            bound = (Fat(M - 1, n) - Fat(VR, n) - (M - 1 - VR) * (2 * E)
                     + sum((term(i, M - 1, n) for i in O), P()) + sum((term(i, M, n) for i in N), P()))
            rows.append((f"a{t+1}", bound, L, 1, False))
            if not (N == [1] or (sorted(N) == [1, 2] and 1 in B)):
                n0 = sig(t, VR) + VV
                rows.append((f"b{t+1}", sum((term(i, VR, n0) for i in N), P()), sig(t + 1, VR) - sig(t, VR) - 1, None, False))

    def betas(bound, L):
        cv = bound.coeff_v()
        need(max(cv) <= d, "degree in v")
        Lp = [P.c(1)]
        for _ in range(d):
            Lp.append(Lp[-1] * L)
        return [sum((cv.get(j, P()) * Lp[j] * Fr(comb(i, j), comb(d, j)) for j in range(i + 1)), P()) for i in range(d + 1)]

    rows = [(nm, betas(b, L), L, smin, zero) for nm, b, L, smin, zero in rows]
    r0 = cert["r0"]
    count = 0
    for nm, bs, L, smin, zero in rows:
        if smin is None:            # case (2) of Proposition 3.2: s = 0
            need((L.sub(r=VR + r0) + 1).nonneg(), f"L >= -1 in {nm}")
            for bb in bs:
                need(bb.sub(r=VR + r0, s=P.c(0)).nonneg(), f"Bernstein coefficient, row {nm}, s=0")
                count += 1
            continue
        need((L.sub(r=VR + r0, s=VS + smin) + 1).nonneg(), f"L >= -1 in {nm}")
        for bb in bs:
            need(bb.sub(r=VR + r0, s=VS + smin).nonneg(), f"Bernstein coefficient, row {nm}")
            count += 1
            if zero:
                need(bb.sub(r=VR + r0, s=P.c(0)).nonneg(), f"Bernstein coefficient, row {nm}, s=0")
                count += 1

    direct = lambda r, top, parts: direct_coefficients(cert, r, top, parts)

    # 5. finitely many r < r0
    small = {z["r"]: z for z in cert["small"]}
    need(sorted(small) == list(range(1, r0)), "every r < r0 is treated")
    for r, z in small.items():
        s0, N0, extra = z["s0"], z["N0"], z["extra"]
        need(s0 >= 1 and (not alt or s0 % 2 == 0), "s0")
        need(N0 == as_int(g[0](r + s0)), "N0")
        for nm, bs, L, smin, zero in rows:
            if smin is None:
                continue
            need((L.sub(r=P.c(r), s=VS + s0) + 1).nonneg(), "L, fixed r")
            for bb in bs:
                need(bb.sub(r=P.c(r), s=VS + s0).nonneg(), f"fixed-r Bernstein coefficient, r={r}")
        need(len(extra) <= 1, "at most one extra part")
        top = N0 + (extra[0] if extra else 0)
        need(int(direct(r, top, B + extra).min()) >= 0, f"direct coefficients, r={r}")
        if extra:
            need(int(direct(r, N0 - 1, B).min()) < 0, f"additional part not needed, r={r}")
    return count


def int64_safe(top, parts):
    """The numerator has coefficients of absolute value at most 2 (coincident exponents have equal signs).
    After dividing by the first h factors 1-q^b, every coefficient up to q^top is at most
    2 * #{(j_1..j_h) >= 0 : sum j_i b_i <= top} <= 2 (top + sum b)^h / (h! prod b) in absolute value."""
    for h in range(1, len(parts) + 1):
        pre = parts[:h]
        if 2 * (top + sum(pre)) ** h >= (2 ** 63 - 1) * factorial(h) * prod(pre):
            return False
    return True


def direct_coefficients(cert, r, top, parts):
    alt = cert["family"] in ("U", "RR")
    sg, g = exps(cert)
    need(int64_safe(top, parts), "64-bit range")
    A = np.zeros(top + 1, dtype=np.int64)
    m = r
    while as_int(g[0](m)) <= top:
        s = (-1) ** (m - r) if alt else 1
        for e, gi in zip(sg, g):
            k = as_int(gi(m))
            if k <= top:
                A[k] += s * e
        m += 1
    need(int(np.abs(A).max()) <= 2, "numerator coefficients")
    for b in parts:                          # divide by 1-q^b: cumulative sums along residue classes
        for j in range(b):
            A[j::b] = np.cumsum(A[j::b])
    return A


def admissible(b, R, S):
    return b % R in (S % R, (R - S) % R)


def check_collection(certs, root):
    """Checks 6-8 of the docstring.  certs: list of (file name, certificate)."""
    import csv
    want = {}
    for row in csv.DictReader(open(os.path.join(root, "manifest.csv"))):
        R, S = int(row["R"]), int(row["S"])
        ints = lambda x: [int(t) for t in x.split()]
        want[(R, S)] = dict(B=ints(row["B"]), bp=ints(row["bprime"]),
                            k0={"U": int(row["k0_U"]), "V": int(row["k0_V"]), "Vp": int(row["k0_Vp"])},
                            E={"U": ints(row["E_U"]), "V": ints(row["E_V"]), "Vp": ints(row["E_Vp"])})
    pairs = {(R, S) for R in range(3, 31) for S in range(1, R) if 2 * S < R and gcd(R, S) == 1}
    need(set(want) == pairs and len(pairs) == 138, "manifest: the 138 coprime pairs")
    want_rr = {}
    for row in csv.DictReader(open(os.path.join(root, "manifest_rr.csv"))):
        key = (int(row["alpha"]), int(row["beta"]), tuple(int(t) for t in row["B"].split()))
        want_rr[key] = (int(row["r0"]), int(row["N0_max"]) if row["N0_max"] else None)
    need(len(want_rr) == 8, "manifest: eight Rogers-Ramanujan cases")
    seen = {}
    for fn, c in certs:
        f = c["family"]
        key = (f, c["alpha"], c["beta"], tuple(c["B"])) if f == "RR" else (f, c["R"], c["S"])
        need(key not in seen, f"duplicate certificate {key}")
        seen[key] = c
        name = (f"RR_a{c['alpha']}_b{c['beta']}_B{'-'.join(map(str, c['B']))}.json" if f == "RR"
                else f"{f}_R{c['R']}_S{c['S']}.json")
        need(os.path.basename(fn) == name, f"file name {os.path.basename(fn)}")
    expected = {(f, R, S) for (R, S) in pairs for f in ("U", "V", "Vp")} | {("RR",) + k for k in want_rr}
    need(set(seen) == expected, f"certificates missing: {sorted(expected - set(seen))[:5]}, "
                                f"unexpected: {sorted(set(seen) - expected)[:5]}")
    for (R, S), w in want.items():
        B, bps = w["B"], set()
        need(len(B) == 4 and all(admissible(b, R, S) for b in B), f"parts of ({R},{S})")
        need(all(gcd(x, y) == 1 for i, x in enumerate(B) for y in B[i + 1:]), f"pairwise coprime ({R},{S})")
        for f in ("U", "V", "Vp"):
            c = seen[(f, R, S)]
            shift = -1 if f == "V" else 0          # Merca's k: k = r - 1 for V, k = r otherwise
            need(c["B"] == B, f"{f} ({R},{S}): B differs from the manifest")
            need(c["r0"] + shift == w["k0"][f], f"{f} ({R},{S}): k0 differs from the manifest")
            exc = sorted(z["r"] + shift for z in c["small"] if z["extra"])
            need(exc == w["E"][f], f"{f} ({R},{S}): exceptional k differ from the manifest")
            bps |= {z["extra"][0] for z in c["small"] if z["extra"]}
        need(sorted(bps) == w["bp"], f"({R},{S}): additional part differs from the manifest")
        for b in bps:
            need(admissible(b, R, S) and b not in B, f"({R},{S}): additional part {b} not admissible")
    for (al, be, B), (r0, N0) in want_rr.items():
        c = seen[("RR", al, be, B)]
        need(c["r0"] == r0 and max([z["N0"] for z in c["small"]], default=None) == N0
             and not any(z["extra"] for z in c["small"]), f"RR ({al},{be}) {B}: differs from the manifest")


if __name__ == "__main__":
    here = os.path.join(os.path.dirname(os.path.abspath(__file__)), "certificates")
    only = "--collection-only" in sys.argv            # skip the per-certificate checks (used by mutation_test.py)
    args = [a for a in sys.argv[1:] if a != "--collection-only"]
    whole = not args
    files = args or sorted(glob.glob(os.path.join(here, "*.json")))
    t0, ok, total, certs = time.time(), 0, 0, []
    for fn in files:
        cert = json.load(open(fn))
        certs.append((fn, cert))
        if only:
            ok += 1
            continue
        try:
            total += check(cert)
            ok += 1
        except Fail as e:
            print(f"FAILED {os.path.basename(fn)}: {e}")
    print(f"{ok} of {len(files)} certificates verified ({total} Bernstein polynomials), {time.time()-t0:.0f} s")
    good = ok == len(files)
    if whole:
        try:
            check_collection(certs, os.path.dirname(here))
            print("collection: 422 certificates as in manifest.csv and manifest_rr.csv (Table 2); "
                  "common parts and additional parts admissible")
        except Fail as e:
            print(f"FAILED collection check: {e}")
            good = False
    sys.exit(0 if good else 1)
