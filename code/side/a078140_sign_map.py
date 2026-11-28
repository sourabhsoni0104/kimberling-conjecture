#!/usr/bin/env python3
"""
Side exploration (NOT the main result).

C. Kimberling (OEIS A078140, MathOverflow 258155/259821) asked about the
coefficients c_k(r) of 1 / sum_{k>=0} floor((k+1) r) (-x)^k.  For r in [3/2, 5/3)
he conjectured c_k > 0, c_k increasing, and a ratio limit.  When this project
looked at it (2026-11-28), positivity/monotonicity for the whole interval and the
ratio limit for r = golden ratio had just been claimed elsewhere (Lean-checked pull
requests of an AI-agent project, 27 Nov 2026), so it was set aside.

This script maps, for all r in [lo, hi), whether c_k(r) > 0 for every k < K.
The vector (floor(r), ..., floor(K r)) is constant on intervals between
consecutive fractions p/q with q <= K, so finitely many exact computations
cover the whole r-interval.  Usage:  python3 a078140_sign_map.py K lo hi
e.g.  python3 a078140_sign_map.py 40 1 3
"""
from fractions import Fraction as Fr
import sys


def breakpoints(lo, hi, K):
    S = {lo}
    for q in range(1, K + 1):
        for p in range(int(lo * q), int(hi * q) + 2):
            f = Fr(p, q)
            if lo < f < hi:
                S.add(f)
    return sorted(S)


def first_bad_k(r, K):
    fl = [(j * r.numerator) // r.denominator for j in range(K + 2)]
    W = [fl[k + 1] * (-1) ** k for k in range(K)]
    c = [Fr(1, W[0])] + [Fr(0)] * (K - 1)
    for k in range(1, K):
        c[k] = -sum(W[j] * c[k - j] for j in range(1, k + 1)) / W[0]
    for k in range(K):
        if c[k] <= 0:
            return k
    return None


K = int(sys.argv[1]) if len(sys.argv) > 1 else 40
lo = Fr(sys.argv[2]) if len(sys.argv) > 2 else Fr(1)
hi = Fr(sys.argv[3]) if len(sys.argv) > 3 else Fr(2)
B = breakpoints(lo, hi, K) + [hi]
runs = []
for i in range(len(B) - 1):
    g = first_bad_k(B[i], K)
    ok = g is None
    if runs and runs[-1][2] == ok:
        runs[-1][1] = B[i + 1]
    else:
        runs.append([B[i], B[i + 1], ok, g])
for a, b, ok, g in runs:
    tag = f"c_k > 0 for all k < {K}" if ok else f"fails (first k with c_k <= 0: {g})"
    print(f"[{str(a):>7} = {float(a):.5f}, {str(b):>7} = {float(b):.5f})  {tag}")
