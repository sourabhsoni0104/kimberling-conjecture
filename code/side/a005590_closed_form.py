#!/usr/bin/env python3
"""
Side exploration (NOT the main result).

OEIS A005590: a(0)=0, a(1)=1, a(2n)=a(n), a(2n+1)=a(n+1)-a(n).
R. Stephan conjectured (2003): a(3n) = 0  iff  n has no two adjacent 1-bits.
That conjecture turned out to be already settled (Stephan's status page lists it
as conjecture 103, "Proved by Matthew Akeran, 2004-Dec-12"), so it was dropped.

During the search we derived a closed form, checked here by brute force:
write the binary expansion of m, delete every maximal block of 1s of EVEN
length, let j be the number of (odd-length) blocks of 1s that remain, and
w_1, ..., w_{j-1} the numbers of 0s between consecutive remaining blocks.  Then
        a(m) = 0                                   if j = 0,
        a(m) = (-1)^(j-1) K(w_1, ..., w_{j-1})     if j >= 1,
where K is the continuant (K() = 1, K(w1) = w1, K(..,w_k) = w_k K(..,w_{k-1}) + K(..,w_{k-2})).
In particular a(m) = 0 iff all 1-blocks of m have even length, i.e. m = 3n with
n fibbinary (Stephan's statement), and sign(a(m)) is given by the parity of the
binary weight (Reznick 1984, announced without proof).
Proof idea: v(n) = (a(n), a(n+1)) satisfies v(2n) = A v(n), v(2n+1) = B v(n) with
A = [[1,0],[-1,1]], B = [[-1,1],[0,1]], and B^2 = I.
"""
import re


def a_seq(limit):
    a = [0, 1] + [0] * (limit - 1)
    for n in range(2, limit + 1):
        a[n] = a[n // 2] if n % 2 == 0 else a[n // 2 + 1] - a[n // 2]
    return a


def continuant(ws):
    k_prev, k = 1, (ws[0] if ws else 1)
    if not ws:
        return 1
    for w in ws[1:]:
        k_prev, k = k, w * k + k_prev
    return k


def closed_form(m):
    if m == 0:
        return 0
    s = bin(m)[2:]
    blocks = [(mt.start(), mt.end()) for mt in re.finditer("1+", s)]
    odd = [(b, e) for (b, e) in blocks if (e - b) % 2 == 1]
    j = len(odd)
    if j == 0:
        return 0
    # zeros strictly between consecutive odd blocks (even blocks contribute no zeros)
    ws = [s[odd[i][1]:odd[i + 1][0]].count("0") for i in range(j - 1)]
    return (-1) ** (j - 1) * continuant(ws)


LIMIT = 1 << 18
a = a_seq(LIMIT)
for m in range(LIMIT + 1):
    assert a[m] == closed_form(m), m
fib = lambda n: "11" not in bin(n)[2:]
for n in range(LIMIT // 3):
    assert (a[3 * n] == 0) == fib(n)
print(f"closed form and Stephan's zero characterization verified for all m <= {LIMIT}")
