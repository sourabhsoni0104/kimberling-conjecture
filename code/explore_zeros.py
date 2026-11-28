#!/usr/bin/env python3
"""
Non-rigorous companion to certify_a225132.py (numerics only, uses numpy).

  * lists the zeros of G(x) = sum_{n>=0} t(n+1) x^n inside the unit disk,
    keeping only zeros that are stable under changing the truncation length
    (512 vs 1024 terms), so that truncation artefacts near |x| = 1 are discarded;
  * draws them, together with the comparison circle |x| = 9/10 used in the
    proof, into ../figures/zeros.svg;
  * prints the first terms of A225132 and the ratios a(n+1)/a(n).

Run:  python3 explore_zeros.py
"""
import os
import numpy as np


def tm(n):
    return bin(n).count("1") & 1


def zeros_of_truncation(N):
    coeffs = [tm(n + 1) for n in range(N)]          # ascending powers
    return np.roots(coeffs[::-1])


z512 = zeros_of_truncation(512)
z1024 = zeros_of_truncation(1024)
stable = [z for z in z512
          if abs(z) < 0.97 and np.min(np.abs(z1024 - z)) < 1e-5]
stable.sort(key=abs)

print("Zeros of G in |x| < 0.97 (stable between N=512 and N=1024 truncations):")
print(f"{'real part':>18} {'imag part':>18} {'modulus':>16}")
for z in stable:
    print(f"{z.real:18.12f} {z.imag:18.12f} {abs(z):16.12f}")
x0 = stable[0]
print(f"\nsmallest zero x0 = {x0.real:.15f}  ->  1/x0 = {1/x0.real:.15f}")
print(f"next modulus      = {abs(stable[1]):.12f}   (> 9/10, as certified)")

# terms of A225132 and ratios
t = [tm(n) for n in range(80)]
a = [0, 1]
for n in range(2, 60):
    a.append(-sum(a[n - k + 1] for k in range(2, n + 1) if t[k]))
print("\nA225132(1..30):", a[1:31])
for n in (5, 10, 20, 30, 40, 50, 58):
    print(f"a({n+1})/a({n}) = {a[n+1]/a[n]: .15f}")

# ---------------------------------------------------------------- figure ---
here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, "..", "figures", "zeros.svg")
os.makedirs(os.path.dirname(out), exist_ok=True)
S, PAD = 460, 30          # drawing size and padding
scale = (S - 2 * PAD) / 2  # pixels per unit


def px(z):
    return PAD + (z.real + 1) * scale, PAD + (1 - z.imag) * scale


parts = [
    f'<svg xmlns="http://www.w3.org/2000/svg" width="{S}" height="{S+40}" '
    f'viewBox="0 0 {S} {S+40}" font-family="Helvetica, Arial, sans-serif">',
    f'<rect width="{S}" height="{S+40}" fill="white"/>',
    # axes
    f'<line x1="{PAD-10}" y1="{S/2}" x2="{S-PAD+10}" y2="{S/2}" stroke="#bbb"/>',
    f'<line x1="{S/2}" y1="{PAD-10}" x2="{S/2}" y2="{S-PAD+10}" stroke="#bbb"/>',
    # unit circle and comparison circle
    f'<circle cx="{S/2}" cy="{S/2}" r="{scale}" fill="none" stroke="#444" '
    f'stroke-dasharray="4 4"/>',
    f'<circle cx="{S/2}" cy="{S/2}" r="{0.9*scale}" fill="none" stroke="#1f77b4" '
    f'stroke-width="1.5"/>',
    f'<text x="{S/2 + 0.40*scale}" y="{S/2 - 0.52*scale}" fill="#1f77b4" '
    f'font-size="12">|x| = 9/10</text>',
    f'<text x="{S/2 + 0.72*scale}" y="{S/2 + 0.80*scale}" fill="#444" '
    f'font-size="12">|x| = 1</text>',
]
for z in stable[1:]:
    cx, cy = px(z)
    parts.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3" fill="#555"/>')
cx, cy = px(x0)
parts += [
    f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="5" fill="#d62728"/>',
    f'<text x="{cx-30:.1f}" y="{cy-10:.1f}" fill="#d62728" font-size="12">'
    f'x0 = {x0.real:.6f}</text>',
    f'<text x="{PAD}" y="{S+22}" font-size="13" fill="#222">Zeros of '
    f'G(x) = 1 + x + x^3 + x^6 + x^7 + ... in |x| &lt; 0.97 '
    f'(only x0 lies inside |x| = 9/10)</text>',
    "</svg>",
]
with open(out, "w") as fh:
    fh.write("\n".join(parts))
print(f"\nfigure written to {os.path.normpath(out)}")
