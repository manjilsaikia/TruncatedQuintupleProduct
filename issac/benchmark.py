#!/usr/bin/env python3
"""
Timings and size statistics for the ISSAC version of the paper.

For every certificate (family, R, S) this program measures, on one core,
  * the time to search the parts and build the certificate (certify.py),
  * the time to verify it (check.py),
and records the size of the certificate: the number of Bernstein polynomials, their numbers of
monomials after the substitutions of Algorithm 3.2, and the thresholds r0 and N0.

Output: issac/results/benchmark.csv and a short summary on stdout.
Usage:  python3 issac/benchmark.py [--rmax 30]
"""
import argparse, csv, os, platform, sys, time
from math import gcd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import certify, check  # noqa: E402


def stats(z):
    """number of Bernstein polynomials and monomials of the polynomials checked in step (3)."""
    c = certify.Cert(z["family"], z.get("R", 0), z.get("S", 0), z["B"], z.get("alpha"), z.get("beta"))
    nb = nm = 0
    deg = 0
    for row in c.rows:
        for b in row["betas"]:
            p = b.compose(certify.R_ + z["r0"], certify.S_ + (row["smin"] or 0), certify.V_)
            nb += 1
            nm += len(p.coeffs())
            deg = max(deg, max((sum(e) for e in p.monoms()), default=0))
    return nb, nm, deg


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--rmax", type=int, default=30)
    a = ap.parse_args()
    out = os.path.join(HERE, "results")
    os.makedirs(out, exist_ok=True)
    rows = []
    jobs = [(f, R, S) for R in range(3, a.rmax + 1) for S in range(1, (R + 1) // 2)
            if gcd(R, S) == 1 and 2 * S < R for f in ("U", "V", "Vp")]
    for job in jobs:
        t = time.perf_counter()
        z = certify.run_pair(job)
        tc = time.perf_counter() - t
        t = time.perf_counter()
        check.check(z)
        tk = time.perf_counter() - t
        nb, nm, deg = stats(z)
        k0 = z["r0"] - 1 if z["family"] == "V" else z["r0"]
        rows.append(dict(family=z["family"], R=z["R"], S=z["S"], B=" ".join(map(str, z["B"])), r0=z["r0"], k0=k0,
                         n_small=len(z["small"]), n_extra=sum(1 for s in z["small"] if s["extra"]),
                         N0_max=max([s["N0"] for s in z["small"]] + [0]), bernstein=nb, monomials=nm,
                         max_degree=deg, t_certify=f"{tc:.4f}", t_check=f"{tk:.4f}"))
    with open(os.path.join(out, "benchmark.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    tc = sum(float(r["t_certify"]) for r in rows)
    tk = sum(float(r["t_check"]) for r in rows)
    print(f"{len(rows)} certificates; certify {tc:.1f} s, check {tk:.1f} s (one core)")
    print(f"machine: {platform.processor() or platform.machine()}, Python {platform.python_version()}")
