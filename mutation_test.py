#!/usr/bin/env python3
"""
Tests check.py itself: each test copies the repository to a temporary directory, introduces one deliberate error
into a certificate or into the manifest of Table 2, runs check.py there, and expects it to exit with status 1.
The unchanged copy must pass.  Certificate errors are checked on the affected file alone; errors in the
collection are checked with  check.py --collection-only.

Usage:  python3 mutation_test.py
"""
import json, os, shutil, subprocess, sys, tempfile
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))


def jmut(name, f):
    def apply(root):
        p = os.path.join(root, "certificates", name)
        c = json.load(open(p))
        f(c)
        json.dump(c, open(p, "w"))
        return [p]
    return apply


def bump(lst, i, d=Fr(1, 1000)):
    lst[i] = str(Fr(lst[i]) + d)


def swap_events(c):
    c["events"][1], c["events"][2] = c["events"][2], c["events"][1]


def first_extra(c):
    return next(z for z in c["small"] if z["extra"])


CERT = [   # (description, mutation)
    ("threshold r0 lowered", jmut("V_R11_S2.json", lambda c: c.update(r0=c["r0"] - 1))),
    ("additional part removed", jmut("V_R7_S1.json", lambda c: first_extra(c).update(extra=[]))),
    ("unnecessary additional part", jmut("V_R8_S1.json", lambda c: c["small"][0].update(extra=[15]))),
    ("polynomial part Q_B perturbed", jmut("U_R13_S4.json", lambda c: bump(c["Q"], 0))),
    ("periodic part perturbed", jmut("Vp_R17_S3.json", lambda c: bump(c["eps"][sorted(c["eps"])[0]], 1))),
    ("error bound eps_max lowered", jmut("V_R19_S5.json", lambda c: c.update(eps_max=str(Fr(c["eps_max"]) - Fr(1, 100))))),
    ("antidifference perturbed", jmut("V_R23_S6.json", lambda c: bump(c["antiderivative"]["terms"][0], 3))),
    ("event list wrong", jmut("Vp_R29_S12.json", swap_events)),
    ("a part dropped", jmut("U_R10_S3.json", lambda c: c.update(B=c["B"][:3]))),
    ("a part replaced", jmut("V_R10_S3.json", lambda c: c.update(B=c["B"][:3] + [c["B"][3] + 10]))),
    ("a small r missing", jmut("U_R25_S7.json", lambda c: c.update(small=c["small"][1:]))),
    ("bound N0 lowered", jmut("V_R30_S7.json", lambda c: c["small"][0].update(N0=c["small"][0]["N0"] - 1))),
    ("s0 changed", jmut("Vp_R21_S8.json", lambda c: c["small"][0].update(s0=c["small"][0]["s0"] + 1))),
    ("Rogers-Ramanujan r0 lowered", jmut("RR_a5_b3_B2-3-7-13.json", lambda c: c.update(r0=c["r0"] - 1))),
]


def remove(name):
    def apply(root):
        os.remove(os.path.join(root, "certificates", name))
        return ["--collection-only"]
    return apply


def duplicate(name):
    def apply(root):
        shutil.copy(os.path.join(root, "certificates", name), os.path.join(root, "certificates", "copy_" + name))
        return ["--collection-only"]
    return apply


def manifest(fname, old, new):
    def apply(root):
        p = os.path.join(root, fname)
        s = open(p).read()
        assert s.count(old) == 1, old
        open(p, "w").write(s.replace(old, new))
        return ["--collection-only"]
    return apply


COLLECTION = [
    ("certificate missing", remove("Vp_R26_S5.json")),
    ("certificate duplicated", duplicate("U_R7_S1.json")),
    ("table: threshold k0 differs", manifest("manifest.csv", "7,1,1 8 13 15,6,3,2,2", "7,1,1 8 13 15,6,3,3,2")),
    ("table: B differs", manifest("manifest.csv", "7,1,1 8 13 15,", "7,1,1 6 13 15,")),
    ("table: b' differs", manifest("manifest.csv", "7,1,1 8 13 15,6,", "7,1,1 8 13 15,20,")),
    ("table: exceptional k differ", manifest("manifest.csv", "7,1,1 8 13 15,6,3,2,2,1,0,", "7,1,1 8 13 15,6,3,2,2,1 2,0,")),
    ("table: Rogers-Ramanujan entry differs", manifest("manifest_rr.csv", "5,3,2 3 7 13,3,133", "5,3,2 3 7 13,3,132")),
]


def run(apply):
    with tempfile.TemporaryDirectory() as tmp:
        root = os.path.join(tmp, "repo")
        shutil.copytree(HERE, root, ignore=shutil.ignore_patterns(".git", "__pycache__"))
        args = apply(root) if apply else ["--collection-only"]
        r = subprocess.run([sys.executable, os.path.join(root, "check.py")] + args, capture_output=True, text=True)
        reason = next((l for l in r.stdout.splitlines() if "FAILED" in l), "")
        return r.returncode, reason


if __name__ == "__main__":
    code, _ = run(None)
    print(f"unchanged collection: exit status {code}")
    bad = code != 0
    for desc, apply in CERT + COLLECTION:
        code, reason = run(apply)
        print(f"{desc:40s} exit status {code}   {reason[:90]}")
        bad |= code != 1
    print(f"{len(CERT) + len(COLLECTION)} kinds of errors, all rejected: {not bad}")
    sys.exit(1 if bad else 0)
