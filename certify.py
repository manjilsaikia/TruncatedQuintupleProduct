#!/usr/bin/env python3
"""
Certificates for the finite-product refinements of truncated Jacobi triple product
and quintuple product series (Theorems 1.2 and 5.1 of the paper).

Families (r = index of the first block of the tail, as in Section 2 of the paper):
  U   : sum_{m>=r} (-1)^(m-r) (q^{x_m} - q^{y_m})                    Jacobi triple product
  V   : sum_{m>=r} (q^{a_m} - q^{b_m} - q^{c_m} + q^{d_m})             quintuple product, D_{R,S,k} with k = r-1
  Vp  : sum_{m>=r} (q^{c_m} - q^{d_m} - q^{a_{m+1}} + q^{b_{m+1}})     quintuple product, -D'_{R,S,k} with k = r
  RR  : sum_{m>=r} (-1)^(m-r) (q^{x_m} - q^{y_m}), x_m=(al m^2+be m)/2, y_m=(al (m+1)^2-be (m+1))/2

For each family and each pair (R,S) the program searches a set B of four parts congruent to +-S mod R,
runs the algorithm of Section 3 for r >= r0, treats r < r0 as described in Section 3 (paragraph "Finitely many r"),
and writes a JSON certificate.  All arithmetic is exact (python-flint).  The certificates are
checked by the independent program check.py.

Usage:  python3 certify.py [--rmax 30]
"""
import argparse, itertools, json, os, time
from math import comb, gcd
from flint import fmpq, fmpq_poly, fmpq_mpoly_ctx, Ordering

ctx = fmpq_mpoly_ctx.get(("r", "s", "v"), Ordering.lex)
R_, S_, V_ = ctx.gens()
ONE, ZERO = ctx.constant(1), ctx.constant(0)
Z = ctx.constant


# ------------------------------------------------------------ Lemma 3.1 (quasi-polynomials)
def polynomial_part(B):
    d, fact = len(B), [1]
    for i in range(1, d + 3):
        fact.append(fact[-1] * i)
    c = [fmpq(1)] + [fmpq(0)] * (d - 1)
    for b in B:
        a = [fmpq((-1) ** i * b ** (i + 1), fact[i + 1]) for i in range(d)]
        inv = [1 / a[0]]
        for i in range(1, d):
            inv.append(-sum((a[j] * inv[i - j] for j in range(1, i + 1)), fmpq(0)) / a[0])
        c = [sum((c[j] * inv[i - j] for j in range(i + 1)), fmpq(0)) for i in range(d)]
    return [c[d - 1 - j] / fact[j] for j in range(d)]


def periodic_parts(B):
    assert all(gcd(a, b) == 1 for a, b in itertools.combinations(B, 2))
    out = {}
    for b in B:
        if b == 1:
            continue
        phi, prod = fmpq_poly([1] * b), fmpq_poly([1])
        for a in B:
            if a != b:
                prod = prod * (fmpq_poly([1]) - fmpq_poly([0] * (a % b) + [1])) % phi
        g, inv, _ = prod.xgcd(phi)
        inv = inv % phi
        c = [inv[i] for i in range(b)]
        mean = sum(c, fmpq(0)) / b
        out[b] = [x - mean for x in c]
    return out


def horner(coeffs, x):
    val = ZERO
    for c in reversed(coeffs):
        val = val * x + c
    return val


def half(p):
    return p / 2 if not isinstance(p, int) else p // 2


# ------------------------------------------------------------ discrete antiderivatives
def alt_antidiff(f):
    """G with G(r)+G(r+1)=f(r), r the first variable."""
    G, D, c = ZERO, f, fmpq(1, 2)
    while D != 0:
        G, D, c = G + D * c, D.compose(R_ + 1, S_, V_) - D, -c / 2
    assert G + G.compose(R_ + 1, S_, V_) == f
    return G


def plain_antidiff(f):
    """W with W(r+1)-W(r)=f(r) (Newton series)."""
    cs, D = [], f
    while D != 0:
        cs.append(D.compose(ZERO, S_, V_))
        D = D.compose(R_ + 1, S_, V_) - D
    W, b = ZERO, ONE
    for i, c in enumerate(cs):
        b = b * (R_ - i) / (i + 1)
        W = W + c * b
    assert W.compose(R_ + 1, S_, V_) - W == f
    return W


def bernstein(p, L, d):
    c = [dict() for _ in range(d + 1)]
    for (a, b, e), val in p.to_dict().items():
        assert e <= d
        c[e][(a, b, 0)] = val
    c = [ctx.from_dict(x) for x in c]
    pw = [ONE]
    for _ in range(d):
        pw.append(pw[-1] * L)
    return [sum((fmpq(comb(i, j), comb(d, j)) * c[j] * pw[j] for j in range(i + 1)), ZERO) for i in range(d + 1)]


def nonneg(p):
    return all(c >= 0 for c in p.coeffs())


# ------------------------------------------------------------ the tails
def exponents(fam, R, S, al=None, be=None):
    """(signs, exponent functions, alternating?) ; exponent functions accept ints or polynomials."""
    if fam in ("U", "RR"):
        if fam == "U":
            x = lambda m: half(R * m * (m + 1)) - S * m
            y = lambda m: half(R * m * (m + 1)) + S * (m + 1)
        else:
            x = lambda m: half(al * m * m + be * m)
            y = lambda m: half(al * (m + 1) * (m + 1) - be * (m + 1))
        return (1, -1), (x, y), True
    a = lambda m: half(R * m * (3 * m - 1)) - (3 * m - 1) * S
    b = lambda m: half(R * m * (3 * m - 1)) + 3 * m * S
    c = lambda m: half(R * m * (3 * m + 1)) - 3 * m * S
    d = lambda m: half(R * m * (3 * m + 1)) + (3 * m + 1) * S
    if fam == "V":
        return (1, -1, -1, 1), (a, b, c, d), False
    return (1, -1, -1, 1), (c, d, lambda m: a(m + 1), lambda m: b(m + 1)), False


def events(fam, R, S):
    """Lemma 2.3: list of (term index 1..4, delta)."""
    if R >= 6 * S:
        return [(1, 0), (2, 0), (3, 0), (4, 0)]
    if fam == "V":
        return [(1, 0), (3, 0), (2, 0), (4, 0)] if R >= 3 * S else [(1, 0), (4, -1), (3, 0), (2, 0)]
    return [(1, 0), (4, -1), (2, 0), (3, 0)] if R >= 3 * S else [(1, 0), (4, -1), (3, 0), (2, 0)]


class Cert:
    def __init__(self, fam, R, S, B, al=None, be=None):
        self.fam, self.R, self.S, self.B, self.d = fam, R, S, list(B), len(B) - 1
        self.sg, self.g, self.alt = exponents(fam, R, S, al, be)
        self.Q = polynomial_part(self.B)
        per = periodic_parts(self.B)
        self.per = per
        self.lo = sum((min(x) for x in per.values()), fmpq(0))
        self.hi = sum((max(x) for x in per.values()), fmpq(0))
        self.E = self.hi - self.lo
        Qn = lambda n: horner(self.Q, n)
        self.Qn = Qn
        f = sum((e * Qn(V_ - gi(R_)) for e, gi in zip(self.sg, self.g)), ZERO)   # f(r;n), n = variable v
        self.F = alt_antidiff(f) if self.alt else plain_antidiff(f)
        self.rows = self.alt_rows() if self.alt else self.block_rows()

    # ---- alternating tails: Proposition 3.2 with sigma = -1, w = 1 ([Sai26, Proposition 3.4])
    def alt_rows(self):
        x, y = self.g
        G, E, Qn = self.F, self.E, self.Qn
        lam = lambda M0, n, sign: G.compose(R_, S_, n) - sign * G.compose(M0, S_, n) - E * (M0 - R_)
        Me, Mo = R_ + S_, R_ + 1 + S_
        rows = {"I": (lam(Me, x(Me) + V_, 1) + Qn(V_) + self.lo, y(Me) - x(Me) - 1),
                "II": (lam(Mo, x(Mo) + V_, -1) - Qn(V_) - self.hi, y(Mo) - x(Mo) - 1),
                "III": (lam(Me + 1, y(Me) + V_, -1), x(Me + 1) - y(Me) - 1),
                "IV": (lam(Mo + 1, y(Mo) + V_, 1), x(Mo + 1) - y(Mo) - 1)}
        out = []
        for nm, (p, L) in rows.items():
            zero_row = nm in ("II", "IV") or (nm == "III" and 1 not in self.B)
            out.append(dict(name=nm, betas=bernstein(p, L, self.d), L=L, zero_row=zero_row, smin=2))
        return out

    # ---- tails with four terms per block: Proposition 3.2 with sigma = 1
    def block_rows(self):
        ev = events(self.fam, self.R, self.S)
        self.ev = ev
        W, E, Qn, sg, g = self.F, self.E, self.Qn, self.sg, self.g
        th = lambda e: self.lo if e > 0 else -self.hi
        term = lambda i, m, n: sg[i - 1] * Qn(n - g[i - 1](m)) + th(sg[i - 1])
        M = R_ + S_
        sig = lambda t, m: g[ev[t][0] - 1](m + ev[t][1]) if t < 4 else g[0](m + 1)
        out = []
        for t in range(4):
            L = sig(t + 1, M) - sig(t, M) - 1
            if L == ctx.constant(-1):
                continue
            late_after = {ev[u][0] for u in range(t + 1, 4) if ev[u][1] == -1}
            O = [i for i in (1, 2, 3, 4) if i not in late_after]
            N = [ev[u][0] for u in range(t + 1) if ev[u][1] == 0]
            n = sig(t, M) + V_
            a_bound = (W.compose(M - 1, S_, n) - W.compose(R_, S_, n) - 2 * E * (M - 1 - R_)
                       + sum((term(i, M - 1, n) for i in O), ZERO) + sum((term(i, M, n) for i in N), ZERO))
            out.append(dict(name=f"a{t+1}", betas=bernstein(a_bound, L, self.d), L=L, zero_row=False, smin=1))
            trivial = N == [1] or (sorted(N) == [1, 2] and 1 in self.B)
            if not trivial:
                n0 = sig(t, R_) + V_
                L0 = sig(t + 1, R_) - sig(t, R_) - 1
                b_bound = sum((term(i, R_, n0) for i in N), ZERO)
                out.append(dict(name=f"b{t+1}", betas=[b.compose(R_, ZERO, V_) for b in bernstein(b_bound, L0, self.d)],
                                L=L0, zero_row=None, smin=0))
        return out

    # ---- checks
    def uniform(self, r0):
        for row in self.rows:
            for b in row["betas"]:
                if row["zero_row"] is None:          # case (b): depends on r only
                    if not nonneg(b.compose(R_ + r0, S_, V_)):
                        return False
                    continue
                if not nonneg(b.compose(R_ + r0, S_ + row["smin"], V_)):
                    return False
                if row["zero_row"] and not nonneg(b.compose(R_ + r0, ZERO, V_)):
                    return False
        return True

    def fixed(self, r, s0):
        return all(nonneg(b.compose(Z(r), S_ + s0, V_)) for row in self.rows if row["zero_row"] is not None for b in row["betas"])

    def first_exponent(self, m):
        return self.g[0](m)

    def coefficients(self, r, B, N):
        A = [0] * (N + 1)
        m = r
        while self.first_exponent(m) <= N:
            s = (-1) ** (m - r) if self.alt else 1
            for e, gi in zip(self.sg, self.g):
                if gi(m) <= N:
                    A[gi(m)] += s * e
            m += 1
        for b in B:
            for i in range(b, N + 1):
                A[i] += A[i - b]
        return A


def small_r(c, r, residues):
    """Section 3, "Finitely many r": fixed-r certificate for n >= N0, direct check below, Lemma 3.7 if needed."""
    step = 2 if c.alt else 1
    s0 = next((s for s in range(2, 200, step) if c.fixed(r, s)), None)
    if s0 is None:
        return None
    N0 = c.first_exponent(r + s0)
    if N0 > 100000:
        return None
    rest = [p for p in residues if p not in c.B]
    for extra in [[]] + [[p] for p in rest[:6]]:
        L = N0 + (extra[0] if extra else 0)
        A = c.coefficients(r, c.B + extra, L)
        if min(A) >= 0:
            return dict(r=r, s0=s0, N0=N0, extra=extra)
    return None


def search(fam, R, S, residues, sets, rcap=80, al=None, be=None, tlimit=120):
    t = time.time()
    for B in sets:
        c = Cert(fam, R, S, B, al, be)
        if not c.uniform(rcap):
            if time.time() - t > tlimit:
                break
            continue
        r0 = next(r for r in range(1, rcap + 1) if c.uniform(r))
        small = []
        for r in range(1, r0):
            z = small_r(c, r, residues)
            if z is None:
                break
            small.append(z)
        else:
            return c, r0, small
    return None


def residues_of(R, S, count=15):
    out, v = [], 1
    while len(out) < count:
        if v % R in (S % R, (R - S) % R):
            out.append(v)
        v += 1
    return out


def candidate_sets(res, sizes=(4, 5)):
    for k in sizes:
        for C in sorted(itertools.combinations(res, k), key=lambda C: (sum(C), C)):
            if all(gcd(a, b) == 1 for a, b in itertools.combinations(C, 2)):
                yield list(C)


def poly_json(p, names):
    """mpoly in (r,s,v) -> list of [exponents..., 'coefficient'] using the variables given by names."""
    out = []
    for (a, b, e), val in p.to_dict().items():
        out.append([int(a), int(b), int(e), str(val)])
    return {"vars": names, "terms": out}


def to_json(c, r0, small, extra_info):
    out = dict(family=c.fam, B=c.B, Q=[str(x) for x in c.Q],
               eps={str(b): [str(x) for x in v] for b, v in c.per.items()},
               eps_min=str(c.lo), eps_max=str(c.hi), r0=r0, small=small,
               antiderivative=poly_json(c.F, ["m", "-", "n"]))
    if not c.alt:
        out["events"] = [list(e) for e in c.ev]
    out.update(extra_info)
    return out


def run_pair(args):
    fam, R, S = args
    res = residues_of(R, S)
    z = search(fam, R, S, res, candidate_sets(res))
    if z is None:
        return dict(family=fam, R=R, S=S, B=None)
    c, r0, small = z
    return to_json(c, r0, small, dict(R=R, S=S))


def run_rr(args):
    al, be, B = args
    res = [1, 4, 6, 9, 11, 14, 16, 19, 21] if 1 in B else [2, 3, 7, 8, 12, 13, 17, 18, 22]
    z = search("RR", 0, 0, res, [list(B)], al=al, be=be)
    assert z is not None
    c, r0, small = z
    return to_json(c, r0, small, dict(alpha=al, beta=be))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--rmax", type=int, default=30)
    ap.add_argument("--procs", type=int, default=2)
    a = ap.parse_args()
    from multiprocessing import Pool
    here = os.path.join(os.path.dirname(os.path.abspath(__file__)), "certificates")
    os.makedirs(here, exist_ok=True)
    jobs = [(f, R, S) for R in range(3, a.rmax + 1) for S in range(1, (R + 1) // 2)
            if gcd(R, S) == 1 and 2 * S < R for f in ("U", "V", "Vp")]
    t0 = time.time()
    with Pool(a.procs) as p:
        res = list(p.imap(run_pair, jobs))
        rr = list(p.imap(run_rr, [(al, be, B) for al, be in ((5, 3), (5, 1), (7, 5), (7, 3))
                                  for B in ((1, 4, 9, 11), (2, 3, 7, 13))]))
    bad = [r for r in res if r["B"] is None]
    for z in res:
        if z["B"] is not None:
            json.dump(z, open(os.path.join(here, f"{z['family']}_R{z['R']}_S{z['S']}.json"), "w"))
    for z in rr:
        json.dump(z, open(os.path.join(here, f"RR_a{z['alpha']}_b{z['beta']}_B{'-'.join(map(str, z['B']))}.json"), "w"))
    print(f"{len(res)} pair certificates, {len(rr)} Rogers-Ramanujan certificates, unresolved: {bad}, {time.time()-t0:.0f} s")
