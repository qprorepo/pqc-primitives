#!/usr/bin/env python3
"""Compare the regenerated circuit verification report with the one shipped in circuits/.

Usage:  python tools/check_circuits.py [--new build/circuits/verification_report.json]
                                       [--ref circuits/verification_report.json] [--tol 1e-9]
Exit status 1 if any entry differs (numbers within --tol, everything else exactly).
"""
import argparse, json, sys


def diff(a, b, tol, path=""):
    out = []
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                out.append(f"{path}/{k}: key only in one report")
            else:
                out += diff(a[k], b[k], tol, f"{path}/{k}")
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            out.append(f"{path}: list length {len(a)} vs {len(b)}")
        else:
            for i, (x, y) in enumerate(zip(a, b)):
                out += diff(x, y, tol, f"{path}[{i}]")
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool):
        if abs(a - b) > tol * max(1.0, abs(a), abs(b)):
            out.append(f"{path}: {a} vs {b}")
    elif a != b:
        out.append(f"{path}: {a!r} vs {b!r}")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--new", default="build/circuits/verification_report.json")
    ap.add_argument("--ref", default="circuits/verification_report.json")
    ap.add_argument("--tol", type=float, default=1e-9)
    a = ap.parse_args()
    d = diff(json.load(open(a.new)), json.load(open(a.ref)), a.tol)
    print("verification report: identical" if not d else "\n".join(["verification report: DIFFERENCES"] + d))
    sys.exit(1 if d else 0)


if __name__ == "__main__":
    main()
