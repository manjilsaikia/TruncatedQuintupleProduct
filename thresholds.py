#!/usr/bin/env python3
"""
The threshold criterion of Proposition 3.5 of the paper, applied to the search of certify.py.

For fixed parts B, write every polynomial that step (3) of Algorithm 3.3 requires to have nonnegative coefficients
after the shift in s as  beta(r, s_min + tau) = sum_j p_j(r) tau^j  (the boundary polynomials, which depend on r only,
are included).  A common threshold r0 >= 1 exists if and only if every nonzero p_j has a positive leading coefficient,
and then every larger r0 works.  This program

1. checks the criterion for every certificate, finds the least threshold by doubling and binary search, and compares it
   with the threshold r0 stored in the certificate (which certify.py finds by trying r0 = 1, 2, ..., 80);
2. for every family and pair, runs through the candidate sets that precede the chosen set in the search order of
   certify.py and reports those for which a threshold exists but exceeds the cutoff 80 of certify.py (if there were
   any, the cutoff would have influenced which set was chosen);
3. reports the largest total degree in (r, s) of the polynomials checked, and compares it with the bound
   deg w + d * max(deg g_i) + 1 of the paper (here 0 + 3 * 2 + 1 = 7).

Usage:  python3 thresholds.py
"""
import glob, json, os, sys, time
from math import gcd
import certify as C

HERE = os.path.dirname(os.path.abspath(__file__))


def required(c):
    """The polynomials of step (3) before the shift r = r0 + rho, as elements of Q[r, tau] (variables R_, S_)."""
    out = []
    for row in c.rows:
        for b in row["betas"]:
            if row["zero_row"] is None:                       # boundary polynomial beta^0(r)
                out.append(b.compose(C.R_, C.ZERO, C.V_))
                continue
            out.append(b.compose(C.R_, C.S_ + row["smin"], C.V_))
            if row["zero_row"]:
                out.append(b.compose(C.R_, C.ZERO, C.V_))
    return out


def criterion(polys):
    """True iff every nonzero coefficient p_j(r) of tau^j has a positive leading coefficient."""
    for p in polys:
        by_j = {}
        for (a, j, e), val in p.to_dict().items():
            assert e == 0
            if a >= by_j.get(j, (-1, None))[0]:
                by_j[j] = (a, val)
        if any(val <= 0 for a, val in by_j.values()):
            return False
    return True


def degree(polys):
    return max((a + j for p in polys for (a, j, e) in p.to_dict()), default=0)


def least_threshold(c):
    ok = c.uniform
    hi = 1
    while not ok(hi):
        hi *= 2
    lo = hi // 2                                          # ok(lo) is false or lo = 0
    while hi - lo > 1:
        mid = (lo + hi) // 2
        lo, hi = (lo, mid) if ok(mid) else (mid, hi)
    return hi


if __name__ == "__main__":
    t0 = time.time()
    certs = [json.load(open(fn)) for fn in sorted(glob.glob(os.path.join(HERE, "certificates", "*.json")))]
    agree, maxdeg, bad = 0, 0, []
    for z in certs:
        c = C.Cert(z["family"], z.get("R", 0), z.get("S", 0), z["B"], z.get("alpha"), z.get("beta"))
        P = required(c)
        maxdeg = max(maxdeg, degree(P))
        if not criterion(P):
            bad.append(z)
            continue
        agree += least_threshold(c) == z["r0"]
    print(f"criterion holds for {len(certs) - len(bad)} of {len(certs)} certificates; "
          f"least threshold = stored r0 for {agree}")
    print(f"largest total degree in (r, s) of the checked polynomials: {maxdeg} (bound 7)")
    beyond, tried = [], 0
    for z in certs:
        if z["family"] == "RR":
            continue
        fam, R, S = z["family"], z["R"], z["S"]
        res = C.residues_of(R, S)
        for B in C.candidate_sets(res):
            if B == z["B"]:
                break
            tried += 1
            c = C.Cert(fam, R, S, B)
            if c.uniform(80):
                continue                                  # failed at small r instead
            if criterion(required(c)):
                beyond.append((fam, R, S, B, least_threshold(c)))
    print(f"candidate sets preceding the chosen set, over all families and pairs: {tried} (0 means that the first candidate "
          f"was chosen every time); of these, with a threshold beyond the cutoff 80: {len(beyond)} {beyond[:5]}")
    print(f"{time.time() - t0:.0f} s")
    sys.exit(1 if bad or agree != len(certs) else 0)
