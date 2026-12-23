#!/usr/bin/env python3
"""
Writes the LaTeX tables and the plot data of the ISSAC version of the paper from issac/results/benchmark.csv
and the certificates:
  results/summary.tex      Table 1  (sizes and timings by ranges of R)
  results/parts.tex        Table 2  (the sets B_{R,S}, the extra part b' and the thresholds k0)
  results/growth.dat       data for Figure 1 (largest k0 and N0 for each R)

Usage:  python3 issac/make_tables.py
"""
import csv, glob, json, os
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results")
rows = list(csv.DictReader(open(os.path.join(OUT, "benchmark.csv"))))
for r in rows:
    for k in ("R", "S", "r0", "k0", "n_small", "n_extra", "N0_max", "bernstein", "monomials", "max_degree"):
        r[k] = int(r[k])
    r["t_certify"], r["t_check"] = float(r["t_certify"]), float(r["t_check"])

# ---- Table 1: by family and range of R
ranges = [(3, 10), (11, 20), (21, 30)]
name = {"U": "$U$", "V": "$V$", "Vp": "$V'$"}
lines = []
for fam in ("U", "V", "Vp"):
    for lo, hi in ranges:
        rs = [r for r in rows if r["family"] == fam and lo <= r["R"] <= hi]
        if not rs:
            continue
        lines.append(" & ".join([name[fam] if (lo, hi) == ranges[0] else "", f"{lo}--{hi}", str(len(rs)),
                                 str(max(r["k0"] for r in rs)), f"{max(r['N0_max'] for r in rs):,}".replace(",", "\\,"),
                                 str(sum(r["n_extra"] for r in rs)), str(sum(r["bernstein"] for r in rs)),
                                 str(max(r["max_degree"] for r in rs)),
                                 f"{sum(r['t_certify'] for r in rs):.1f}", f"{sum(r['t_check'] for r in rs):.1f}"]) + r"\\")
    lines.append(r"\midrule" if fam != "Vp" else "")
open(os.path.join(OUT, "summary.tex"), "w").write("\n".join(l for l in lines if l) + "\n")

# ---- Table 2: parts and thresholds
by = defaultdict(dict)
for r in rows:
    by[(r["R"], r["S"])][r["family"]] = r
extra = defaultdict(set)
for fn in glob.glob(os.path.join(os.path.dirname(HERE), "certificates", "[UV]*.json")):
    z = json.load(open(fn))
    for s in z["small"]:
        if s["extra"]:
            extra[(z["R"], z["S"])].add(s["extra"][0])
out = []
for (R, S), v in sorted(by.items()):
    B = v["U"]["B"].replace(" ", ",")
    bp = ",".join(map(str, sorted(extra[(R, S)]))) or "--"
    out.append(f"{R} & {S} & {B} & {bp} & {v['U']['k0']} & {v['V']['k0']} & {v['Vp']['k0']}\\\\")
open(os.path.join(OUT, "parts.tex"), "w").write("\n".join(out) + "\n")
third = -(-len(out) // 3)          # the paper prints the table in three columns
for i in range(3):
    open(os.path.join(OUT, f"parts{i+1}.tex"), "w").write("\n".join(out[i*third:(i+1)*third]) + "\n")

# ---- Figure 1 data
with open(os.path.join(OUT, "growth.dat"), "w") as fh:
    fh.write("R k0U k0V k0Vp N0\n")
    for R in sorted({r["R"] for r in rows}):
        rs = [r for r in rows if r["R"] == R]
        g = lambda f: max(r["k0"] for r in rs if r["family"] == f)
        fh.write(f"{R} {g('U')} {g('V')} {g('Vp')} {max(r['N0_max'] for r in rs)}\n")
print("wrote summary.tex, parts.tex, parts1-3.tex, growth.dat")
