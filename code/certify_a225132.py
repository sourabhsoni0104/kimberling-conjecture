#!/usr/bin/env python3
"""
Rigorous certificate for the theorem on OEIS A225132
("Convolutory inverse of the Thue-Morse sequence", C. Kimberling, 2013).

Every inequality that the proof relies on is checked here with EXACT
integer / rational arithmetic (Python ints and fractions.Fraction).
No floating-point number is used in any decision; floats appear only in
printed approximations meant for human readers.

Notation (see PROOF.md):
    t(n)    Thue-Morse sequence A010060, t(n) = (number of 1-bits of n) mod 2
    G(x)    sum_{n>=0} t(n+1) x^n = 1 + x + x^3 + x^6 + x^7 + ...
    a(n)    A225132(n), defined by  sum_{n>=0} a(n+1) x^n = 1/G(x)
    G_N     the polynomial  sum_{n<N} t(n+1) x^n
    R       radius of the comparison circle (R = 9/10)

The script certifies:
  (C1) |G_N(x)| >= mu - L*delta/2 > R^N/(1-R) >= |G(x) - G_N(x)| on |x| = R
       (so G and G_N have the same number of zeros in |x| < R, by Rouché);
  (C2) the winding number of G_N around 0 along |x| = R is exactly 1,
       computed by exact quadrant counting;
  (C3) a bracket [x_lo, x_hi] of width < 1e-36 containing the unique zero x0;
  (C4) an enclosure of G'(x0) and of C = -1/(x0 G'(x0));
  (C5) explicit thresholds n1, n2 beyond which the asymptotic formula
       forces sign alternation and strict growth of |a(n)|, and an exact
       check of these properties for all smaller n.
Run:  python3 certify_a225132.py      (a few seconds on a laptop)
"""
from fractions import Fraction as Fr
import time

T0 = time.time()


def tm(n: int) -> int:
    return bin(n).count("1") & 1


def approx(q, digits=40):
    """Decimal string approximation of a Fraction (for printing only)."""
    q = Fr(q)
    sign = "-" if q < 0 else ""
    q = abs(q)
    ip = q.numerator // q.denominator
    rem = q - ip
    s = str(ip) + "."
    for _ in range(digits):
        rem *= 10
        d = rem.numerator // rem.denominator
        s += str(d)
        rem -= d
    return sign + s


def section(title):
    print("\n" + "=" * 78 + "\n" + title + "\n" + "=" * 78)


# ---------------------------------------------------------------------------
# Parameters
# ---------------------------------------------------------------------------
N = 256                       # truncation: G_N(x) = sum_{n<N} t(n+1) x^n
c = [tm(n + 1) for n in range(N)]
R = Fr(9, 10)                 # comparison circle
M = 1500                      # grid parameter (2 charts x (2M+1) points)
MU = Fr(1, 5)                 # claimed lower bound for |G_N| at grid points

section("Parameters")
print(f"N = {N},  R = {R},  M = {M},  mu = {MU}")
print("first coefficients of G:", c[:24])

# tail bound  |G(x) - G_N(x)| <= sum_{n>=N} R^n = R^N/(1-R)   on |x| <= R
TAIL = R ** N / (1 - R)
# Lipschitz bound for G_N on |x| = R:  |G_N'(x)| <= sum_{n>=1} n c_n R^{n-1}
L = sum(n * c[n] * R ** (n - 1) for n in range(1, N))
# consecutive grid points are joined by circular arcs of length <= 2R/M
DELTA = 2 * R / M
print(f"tail bound R^N/(1-R)       = {float(TAIL):.3e}")
print(f"Lipschitz bound L          = {float(L):.6f}")
print(f"arc length bound delta     = {float(DELTA):.6e}")
print(f"L*delta                    = {float(L * DELTA):.6f}")

# ---------------------------------------------------------------------------
# (C1)+(C2): exact evaluation of G_N on a rational grid of the circle |x| = R
# ---------------------------------------------------------------------------
section("(C1)+(C2)  Rouché comparison and winding number on |x| = 9/10")

p, q = R.numerator, R.denominator


def eval_scaled(U, V, W):
    """Return integers (A, B) with  A + iB = W^(N-1) * G_N((U + iV)/W)."""
    A, B = c[N - 1], 0
    Wp = 1
    for n in range(N - 2, -1, -1):
        Wp *= W
        A, B = A * U - B * V, A * V + B * U
        if c[n]:
            A += Wp
    return A, B


def quadrant(A, B):
    if A > 0 and B >= 0:
        return 0
    if A <= 0 and B > 0:
        return 1
    if A < 0 and B <= 0:
        return 2
    return 3  # A >= 0 and B < 0   ((0,0) is excluded by the |.|>=mu check)


# Two rational charts covering the circle counterclockwise:
#   chart +1 : x = +R((M^2-j^2) + 2iMj)/(M^2+j^2), j=-M..M   (theta in [-pi/2, pi/2])
#   chart -1 : x = -R((M^2-j^2) + 2iMj)/(M^2+j^2), j=-M..M   (theta in [ pi/2,3pi/2])
# theta = 2*arctan(j/M) (+pi), so |d theta| <= 2/M between neighbours: arc <= 2R/M.
points = []
for s in (+1, -1):
    for j in range(-M, M + 1):
        if s == -1 and j == -M:
            continue  # same point as the last point of chart +1 (x = iR)
        U = s * p * (M * M - j * j)
        V = s * p * 2 * M * j
        W = q * (M * M + j * j)
        points.append((U, V, W))
# the last point of chart -1 (x = -iR) equals the first point of chart +1: closed loop
assert points[-1][0] * points[0][2] == points[0][0] * points[-1][2]
assert points[-1][1] * points[0][2] == points[0][1] * points[-1][2]
points.pop()  # drop the duplicate, the loop is closed cyclically below

MU2 = MU * MU
min_ratio_float = 10.0
quads = []
for (U, V, W) in points:
    A, B = eval_scaled(U, V, W)
    norm2 = A * A + B * B
    scale2 = W ** (2 * (N - 1))
    # exact check  |G_N(x)|^2 >= mu^2   <=>   norm2 * den(mu^2) >= num(mu^2) * scale2
    if norm2 * MU2.denominator < MU2.numerator * scale2:
        raise SystemExit("FAILED: |G_N| < mu at a grid point")
    r = norm2 * 10**12 // scale2  # float-ish value for reporting only
    min_ratio_float = min(min_ratio_float, (r / 10**12) ** 0.5)
    quads.append(quadrant(A, B))

npts = len(points)
print(f"grid points evaluated exactly: {npts}")
print(f"all grid values satisfy |G_N(x_j)| >= mu = {MU}   (smallest ~ {min_ratio_float:.6f})")

# validity of the winding computation: along each arc |G_N - G_N(x_j)| <= L*delta < mu <= |G_N(x_j)|
assert L * DELTA < MU, "grid too coarse"
print(f"check  L*delta = {float(L*DELTA):.6f} < mu = {float(MU)}   : OK")

# lower bound on the whole circle and Rouché inequality
LOWER = MU - L * DELTA / 2
assert LOWER > TAIL
print(f"min over |x|=R of |G_N| >= mu - L*delta/2 = {float(LOWER):.6f} > tail = {float(TAIL):.2e} : OK")
M_R = LOWER - TAIL           # lower bound for min_{|x|=R} |G(x)|
print(f"=> min over |x|=R of |G| >= m_R := {float(M_R):.6f}")

# winding number by exact quadrant counting
total = 0
for k in range(npts):
    d = (quads[(k + 1) % npts] - quads[k]) % 4
    if d == 0:
        step = 0
    elif d == 1:
        step = 1
    elif d == 3:
        step = -1
    else:
        raise SystemExit("FAILED: quadrant jump of 2 (impossible if L*delta < mu)")
    total += step
assert total % 4 == 0
WINDING = total // 4
print(f"winding number of G_N around 0 along |x| = R : {WINDING}")
assert WINDING == 1
print("=> G_N, and hence (Rouché) G, has EXACTLY ONE zero in |x| < 9/10.")

# ---------------------------------------------------------------------------
# (C3): locate the zero on the negative real axis by exact bisection
# ---------------------------------------------------------------------------
section("(C3)  The zero x0 (exact bisection, dyadic rationals)")


def sign_G(x: Fr):
    """Certified sign of G(x) for real x with |x| < 1, or 0 if undecided.

    With x = u/v (v > 0), S := v^(N-1) G_N(x) is an integer, and
    |G(x) - G_N(x)| <= |x|^N/(1-|x|) = |u|^N / (v^(N-1) (v-|u|)).
    Hence G(x) > 0 is certified by S (v-|u|) > |u|^N, and G(x) < 0 by
    S (v-|u|) < -|u|^N.  Pure integer arithmetic.
    """
    u, v = x.numerator, x.denominator
    S, vp = c[N - 1], 1
    for n in range(N - 2, -1, -1):
        vp *= v
        S = S * u + c[n] * vp
    lhs = S * (v - abs(u))
    rhs = abs(u) ** N
    if lhs > rhs:
        return 1
    if lhs < -rhs:
        return -1
    return 0


lo, hi = Fr(-72, 100), Fr(-70, 100)
assert sign_G(lo) == -1 and sign_G(hi) == 1
print(f"G(-0.72) < 0 < G(-0.70) certified -> a real zero lies in (-0.72, -0.70)")
print("since G has only one zero in |x| < 9/10, this zero is x0 and it is simple.")
it = 0
while hi - lo > Fr(1, 10**36):
    mid = (lo + hi) / 2
    s = sign_G(mid)
    if s == 0:
        break
    if s < 0:
        lo = mid
    else:
        hi = mid
    it += 1
print(f"bisection steps: {it}; bracket width < 1e-36: {hi - lo < Fr(1, 10**36)}")
print(f"x0 in [{approx(lo, 40)},")
print(f"       {approx(hi, 40)}]")
X_LO, X_HI = lo, hi
INV_LO, INV_HI = 1 / X_HI, 1 / X_LO     # 1/x is decreasing on x<0, so 1/x0 in [1/hi,1/lo]
print(f"1/x0 in [{approx(INV_HI, 38)},")
print(f"         {approx(INV_LO, 38)}]")
print("Kimberling's conjectured value: -1.405177106052...")
assert Fr(-1405177106053, 10**12) < INV_HI and INV_LO < Fr(-1405177106052, 10**12)
print("=> the certified interval for 1/x0 lies inside (-1.405177106053, -1.405177106052): OK")

# ---------------------------------------------------------------------------
# (C4): enclosure of G'(x0) and of C = -1/(x0 G'(x0))
# ---------------------------------------------------------------------------
section("(C4)  Enclosures of G'(x0) and C = -1/(x0*G'(x0))")
x = X_LO
dG = Fr(0)
for n in range(N - 1, 0, -1):
    dG = dG * x + n * c[n]
rho = abs(X_LO)                     # |x| <= rho on [X_LO, X_HI]
# |G_N'(x0) - G_N'(X_LO)| <= (X_HI-X_LO) * sum n(n-1) rho^(n-2) <= (X_HI-X_LO)*2/(1-rho)^3
err1 = (X_HI - X_LO) * 2 / (1 - rho) ** 3
# |G'(x0) - G_N'(x0)| <= sum_{n>=N} n rho^(n-1) = rho^(N-1)(N - (N-1)rho)/(1-rho)^2
err2 = rho ** (N - 1) * (N - (N - 1) * rho) / (1 - rho) ** 2
GP_LO, GP_HI = dG - err1 - err2, dG + err1 + err2
assert GP_LO > 0
print(f"G'(x0) in [{approx(GP_LO, 30)}, {approx(GP_HI, 30)}]  (positive)")
# x0 * G'(x0) lies in [X_LO*GP_HI, X_HI*GP_LO] (all negative); C = -1/(x0 G'(x0))
P_LO, P_HI = X_LO * GP_HI, X_HI * GP_LO
C_LO, C_HI = -1 / P_LO, -1 / P_HI
assert 0 < C_LO <= C_HI
print(f"C in [{approx(C_LO, 30)}, {approx(C_HI, 30)}]")

# ---------------------------------------------------------------------------
# (C5): consequences for every n
# ---------------------------------------------------------------------------
section("(C5)  Sign alternation and growth for every n")
# Cauchy:  a(n+1) = C x0^(-n) + eps_n,  |eps_n| <= R^(-n) / m_R  for all n >= 0.
ABS_X0_MAX = abs(X_LO)              # |x0| <= |X_LO|
ratio = R / ABS_X0_MAX              # (R/|x0|) >= ratio > 1
assert ratio > 1
print(f"R/|x0| >= {float(ratio):.6f} > 1")

# n1: for n >= n1, C|x0|^-n > R^-n/m_R, hence sign(a(n+1)) = (-1)^n.
need1 = 1 / (C_LO * M_R)
n1 = 0
while ratio ** n1 <= need1:
    n1 += 1
# n2: for n >= n2, |a(n+2)| - |a(n+1)| >= C|x0|^-n (1/|x0| - 1) - (R^-(n+1) + R^-n)/m_R > 0
gap = 1 / ABS_X0_MAX - 1
need2 = (1 + 1 / R) / (C_LO * M_R * gap)
n2 = 0
while ratio ** n2 <= need2:
    n2 += 1
print(f"asymptotics force sign alternation for n >= n1 = {n1}")
print(f"asymptotics force |a(n+2)| > |a(n+1)| for n >= n2 = {n2}")

# exact check of the finitely many remaining cases (and far beyond)
NCHECK = max(n1, n2) + 400
t = [tm(n) for n in range(NCHECK + 3)]
a = [0, 1]                           # a[1] = 1 (OEIS offset 1)
for n in range(2, NCHECK + 3):       # a(n) = -sum_{k=2}^{n} t(k) a(n-k+1)
    a.append(-sum(a[n - k + 1] for k in range(2, n + 1) if t[k]))
for n in range(1, NCHECK + 2):
    assert (a[n] > 0) == (n % 2 == 1) and a[n] != 0, f"sign fails at n={n}"
for n in range(3, NCHECK + 1):
    assert abs(a[n + 1]) > abs(a[n]), f"growth fails at n={n}"
print(f"exact check: (-1)^(n-1) a(n) > 0 for 1 <= n <= {NCHECK+1}  : OK")
print(f"exact check: |a(n+1)| > |a(n)|  for 3 <= n <= {NCHECK}    : OK")
print("first terms:", a[1:21])

# sanity check of the asymptotic formula against exact terms
x0_mid = (X_LO + X_HI) / 2
C_mid = (C_LO + C_HI) / 2
for n in (10, 50, 100, 200):
    approx_val = C_mid * (1 / x0_mid) ** n
    err = abs(a[n + 1] - approx_val)
    bound = (1 / R) ** n / M_R
    assert err <= bound + Fr(1, 10**20)
    print(f"n={n:4d}: |a(n+1) - C x0^-n| ~ {float(err):.3e}  <=  R^-n/m_R ~ {float(bound):.3e}")
r = Fr(a[NCHECK + 1], a[NCHECK])
print(f"a({NCHECK+1})/a({NCHECK}) = {approx(r, 30)}")

section("ALL CHECKS PASSED")
print(f"elapsed: {time.time() - T0:.1f} s")
