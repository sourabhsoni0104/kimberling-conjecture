# The Thue–Morse analogue of Backhouse's constant

### A proof of Kimberling's conjecture on OEIS A225132 (the convolutory inverse of the Thue–Morse sequence)

---

## 0. The conjecture

Let $t(n)$ be the Thue–Morse sequence ([A010060](https://oeis.org/A010060)):
$t(n)$ is the number of 1-bits of $n$, taken mod 2, so

$$t(0),t(1),t(2),\dots = 0,1,1,0,1,0,0,1,1,0,0,1,0,1,1,0,\dots$$

[OEIS A225132](https://oeis.org/A225132) (C. Kimberling, 29 Apr 2013) is the
*convolutory inverse* of $(t(1),t(2),t(3),\dots) = (1,1,0,1,0,0,1,1,\dots)$.
That is, $a(1),a(2),\dots$ are defined by

$$\sum_{n\ge 1} a(n)\,x^{n-1} \;=\; \frac{1}{G(x)},\qquad
G(x) := \sum_{n\ge 0} t(n+1)\,x^{n} = 1+x+x^3+x^6+x^7+x^{10}+x^{12}+x^{13}+x^{15}+\cdots$$

which gives

$$a(n) = 1,\,-1,\,1,\,-2,\,3,\,-4,\,5,\,-8,\,12,\,-16,\,22,\,-32,\,45,\,-62,\,87,\,-124,\,175,\,-244,\,343,\,-484,\dots$$

The OEIS entry states:

> **Conjecture:** $a(n+1)/a(n) \to -1.405177106052\ldots$

This entry is the Thue–Morse analogue of **Backhouse's constant**. N. Backhouse
(1995) asked the same question for $1/(1+\sum_n p_n x^n)$, with $p_n$ the primes.
P. Flajolet proved that limit exists in an unpublished 1995 manuscript; see
[MathWorld](https://mathworld.wolfram.com/BackhousesConstant.html),
[Wikipedia](https://en.wikipedia.org/wiki/Backhouse%27s_constant) and
[OEIS A072508](https://oeis.org/A072508). The Thue–Morse version had stayed
open since 2013; see [`WORKLOG.md`](WORKLOG.md) for the prior-work search.

## 1. Result

> **Theorem.** Let $a(n)$ = A225132$(n)$ and let $G$ be as above.
>
> **(a) The dominant zero.** In the disk $|x|<9/10$ the function $G$ has exactly one zero $x_0$. This zero is real and simple, and
> $$x_0 = -0.71165406530823624398991182400465465\ldots$$
> Equivalently, $x_0$ is the unique root in $|x|<9/10$ of
> $$(1-x)^2(1-x^2)(1-x^4)(1-x^8)(1-x^{16})\cdots = 1 .$$
>
> **(b) Asymptotics with an explicit error term.** Let $C := -1/(x_0\,G'(x_0)) = 0.75326976245174701675925874734\ldots$. For every $n\ge 1$,
> $$\Bigl|\,a(n) - C\,x_0^{\,1-n}\Bigr| \;\le\; \frac{(10/9)^{\,n-1}}{0.17}.$$
>
> **(c) Kimberling's conjecture is true.**
> $$\lim_{n\to\infty}\frac{a(n+1)}{a(n)} = \frac{1}{x_0} = -1.4051771060520443829543836650849823\ldots$$
> The convergence is geometric: the error is $O\bigl((|x_0|/0.9)^n\bigr)=O(0.791^n)$.
>
> **(d) Signs and growth for every $n$.** $(-1)^{n-1}a(n) > 0$ for every $n\ge1$, so the signs strictly alternate. Also $|a(n+1)|>|a(n)|$ for every $n\ge 3$.

Part (c) is the OEIS conjecture. Parts (a), (b) and (d) are stronger statements,
proved along the way. All digits shown are certified (see §2.6).

The proof is computer-assisted in a precise sense. Every analytic step is a
standard theorem (Rouché, Cauchy's integral formula), and the finitely many
numerical inequalities it needs are checked in **exact integer/rational
arithmetic** by [`code/certify_a225132.py`](code/certify_a225132.py). That script
uses only the Python standard library and runs in about 3 seconds. No
floating-point number takes part in any decision.

---

## 2. Proof

### 2.1 The generating function

Since every $n\ge0$ has a unique binary expansion,

$$P(x) := \prod_{k\ge 0}\bigl(1-x^{2^k}\bigr) = \sum_{n\ge 0}(-1)^{t(n)}x^n .$$

Using $(-1)^{t(n)} = 1-2t(n)$ and $t(0)=0$,

$$x\,G(x) = \sum_{n\ge0} t(n)x^n = \tfrac12\Bigl(\tfrac{1}{1-x} - P(x)\Bigr),
\qquad\text{so}\qquad
G(x) = \frac{1-(1-x)P(x)}{2x(1-x)} .$$

$G$ has coefficients in $\{0,1\}$ and is therefore analytic in $|x|<1$. Its zeros there
(apart from the removable point $x=0$) are exactly the solutions of
$(1-x)P(x)=1$, that is $(1-x)^2\prod_{k\ge1}(1-x^{2^k}) = 1$. This gives the second
description of $x_0$ in (a).

*Remark (natural boundary).* The coefficients of $G$ are integers, its radius of
convergence is $1$, and it is not rational: a rational $G$ would force the bounded
integer sequence $t(n+1)$ to be eventually periodic, which Thue–Morse is not. By
the Pólya–Carlson theorem, the unit circle is therefore a natural boundary of $G$.
So $1/G$ cannot be analysed by a partial-fraction formula, and the zero structure
inside the disk has to be certified directly. That is what the next sections do.

### 2.2 Truncation and the comparison circle

Fix $N = 256$, $R = 9/10$, and put

$$G_N(x) := \sum_{n=0}^{N-1} t(n+1)\,x^n \quad(\text{a polynomial with }0/1\text{ coefficients}).$$

**Lemma 1 (tail).** For $|x|\le R$,
$$|G(x)-G_N(x)| \le \sum_{n\ge N} R^n = \frac{R^N}{1-R} =: \tau \approx 1.93\cdot10^{-11}.$$

**Lemma 2 (Lipschitz bound).** For $|x| = R$,
$$|G_N'(x)| \le L := \sum_{n=1}^{N-1} n\,t(n+1)\,R^{n-1} \approx 49.4496 .$$
($L$ is an explicit rational number, computed exactly.)

**Lemma 3 (rational grid on the circle).** Let $M = 1500$. For $s\in\{+1,-1\}$ and $j=-M,\dots,M$ put
$$x_{s,j} := s\,R\,\frac{(M^2-j^2) + 2iMj}{M^2+j^2}.$$
These are exact Gaussian rationals on $|x|=R$. Write $x_{s,j} = sRe^{i\theta}$ with $\theta = 2\arctan(j/M)$.
Then $|d\theta/d(j/M)| = 2/(1+(j/M)^2)\le 2$, so consecutive points (traversed
counterclockwise: chart $s=+1$ covers $\theta\in[-\pi/2,\pi/2]$, chart $s=-1$ covers
$[\pi/2,3\pi/2]$) are joined by arcs of length at most
$$\delta := 2R/M = 0.0012 .$$
After removing the two duplicated points $\pm iR$, there are $6000$ points.

**Lemma 4 (winding number by quadrant counting).** Let $\gamma$ be a closed curve in
$\mathbb C\setminus\{0\}$, sampled at points $w_0,w_1,\dots,w_K=w_0$. Suppose the piece of
$\gamma$ from $w_j$ to $w_{j+1}$ lies in the disk $D(w_j,\rho_j)$ with $\rho_j<|w_j|$. Let $q(w)\in\{0,1,2,3\}$ be
the index of the half-open quadrant $\{\arg w\in[q\pi/2,(q+1)\pi/2)\}$ containing $w$. Then each
difference $q(w_{j+1})-q(w_j)$ is $\equiv -1, 0$ or $1 \pmod 4$. Reading these as $\pm1,0$ and summing gives
$4\cdot\operatorname{wind}(\gamma,0)$.

*Proof.* Seen from $0$, the disk $D(w_j,\rho_j)$ occupies an angular sector of half-width
$\arcsin(\rho_j/|w_j|)<\pi/2$ around $\arg w_j$. So along the piece, a continuous branch $\varphi$
of the argument changes by less than $\pi/2$ in absolute value. Then
$\lfloor\varphi/(\pi/2)\rfloor$ changes by $-1$, $0$ or $1$, and this change is congruent to
$q(w_{j+1})-q(w_j) \bmod 4$. Summing around the curve, $\lfloor\varphi/(\pi/2)\rfloor$
changes in total by $4\cdot\operatorname{wind}(\gamma,0)$. $\square$

### 2.3 The certified computation

Put $\mu := 1/5$. For each of the 6000 grid points, the script computes the Gaussian integer
$A+iB = W^{N-1}G_N\bigl((U+iV)/W\bigr)$, where $x = (U+iV)/W$ with integers $U,V,W$, exactly by
homogeneous Horner. It then checks:

1. $|G_N(x_{s,j})|\ge \mu$ for every grid point, i.e. $(A^2+B^2)\cdot 25 \ge W^{2(N-1)}$.
   The smallest grid value is $\approx 0.2126$.
2. $L\delta < \mu$ (indeed $L\delta \approx 0.0593$).
3. $\mu - L\delta/2 > \tau$ (indeed $0.17033 > 1.93\cdot 10^{-11}$).
4. The quadrant count of Lemma 4, applied to the values $G_N(x_{s,j})$, gives total $+4$.

**Consequences.**

* By Lemma 2, along each arc between neighbouring grid points we have
  $|G_N(x) - G_N(x_{s,j})|\le L\delta < \mu \le |G_N(x_{s,j})|$. So Lemma 4 applies, and the
  winding number of $G_N(\{|x|=R\})$ around $0$ is $1$. By the argument principle, the
  polynomial $G_N$ has **exactly one zero in $|x|<R$**.
* Every point of the circle lies within arc length $\delta/2$ of a grid point. Hence
  $$\min_{|x|=R}|G_N(x)| \;\ge\; \mu - L\delta/2 = 0.17033\ldots \;>\; \tau .$$
* By Lemma 1, $|G-G_N|\le\tau<|G_N|$ on $|x|=R$. **Rouché's theorem** therefore shows that
  $G$ has exactly as many zeros in $|x|<R$ as $G_N$, namely **one**, counted with
  multiplicity. In particular, that zero is simple. Moreover
  $$m_R := \min_{|x|=R}|G(x)| \;\ge\; \mu - L\delta/2 - \tau \;>\; 0.17 .$$

### 2.4 Locating the zero

For real $x=u/v$ with $|x|<1$, the integer $S = v^{N-1}G_N(x)$ satisfies
$|G(x)-G_N(x)|\le |u|^N/(v^{N-1}(v-|u|))$. So $G(x)>0$ is certified by
$S(v-|u|)>|u|^N$, and $G(x)<0$ by $S(v-|u|)<-|u|^N$. The script certifies
$G(-0.72)<0<G(-0.70)$, so $G$ has a real zero in $(-0.72,-0.70)$. It is the unique zero in
$|x|<9/10$, so it is $x_0$. Exact bisection over dyadic rationals (114 steps) then gives

$$x_0 \in [-0.7116540653082362439899118240046546543543,\;-0.7116540653082362439899118240046546533913],$$
$$\frac1{x_0}\in[-1.40517710605204438295438366508498231124,\;-1.40517710605204438295438366508498230934].$$

The certified interval for $1/x_0$ lies inside $(-1.405177106053,-1.405177106052)$, which
matches every digit Kimberling published.

$G$ is positive on $(x_0,0]$ (since $G(0)=1$ and there is no other zero) and negative just to the
left of $x_0$. A rigorous enclosure, using Taylor bounds on $G_N''$ and the tail of $G'$, gives

$$G'(x_0) = 1.86543676129845617124977947232\ldots>0, \qquad
C = \frac{-1}{x_0G'(x_0)} = 0.75326976245174701675925874734\ldots>0 .$$

### 2.5 Coefficient asymptotics (Cauchy's formula)

$F := 1/G$ is meromorphic in $|x|<1$. In the closed disk $|x|\le R$ its only pole is the simple pole
at $x_0$, with residue $1/G'(x_0)$. For $n\ge0$, Cauchy's formula on a small circle,
deformed to $|x|=R$, gives

$$\frac{1}{2\pi i}\oint_{|x|=R}\frac{F(x)}{x^{n+1}}\,dx
= [x^n]F + \operatorname{Res}_{x=x_0}\frac{F(x)}{x^{n+1}}
= a(n+1) + \frac{1}{G'(x_0)\,x_0^{\,n+1}} .$$

So $a(n+1) = C\,x_0^{-n} + \varepsilon_n$, where

$$|\varepsilon_n| \le \frac{1}{2\pi}\cdot 2\pi R\cdot \frac{1}{m_R}\cdot R^{-n-1}
= \frac{R^{-n}}{m_R} \le \frac{(10/9)^n}{0.17} .$$

This is part **(b)**, with $n$ shifted by one.

### 2.6 Consequences

**Part (c).** Since $R/|x_0| \ge 1.2646 > 1$, we have $\varepsilon_n = o(|x_0|^{-n})$. Hence

$$\frac{a(n+2)}{a(n+1)} - \frac1{x_0}
= \frac{\varepsilon_{n+1}-\varepsilon_n/x_0}{C x_0^{-n} + \varepsilon_n}
= O\!\left(\Bigl(\frac{|x_0|}{R}\Bigr)^{n}\right)\longrightarrow 0 .$$

Kimberling's conjecture follows, with the value of $1/x_0$ certified in §2.4. (Numerically,
the next zeros of $G$ are a conjugate pair of modulus $0.93252\ldots$; see
[`output/explore_zeros_output.txt`](output/explore_zeros_output.txt). So the true rate is about
$0.763^n$; for example $a(417)/a(416)$ already agrees with $1/x_0$ to 30 digits.)

**Part (d).**

* *Signs.* If $(R/|x_0|)^n > 1/(C m_R)$, then $|\varepsilon_n| < C|x_0|^{-n}$, so
  $\operatorname{sign} a(n+1) = \operatorname{sign}(x_0^{-n}) = (-1)^n$. Using the certified
  bounds, this holds for all $n\ge n_1 = 9$.
* *Growth.* We have
  $|a(n+2)|-|a(n+1)| \ge C|x_0|^{-n}\bigl(\tfrac1{|x_0|}-1\bigr) - (R^{-n-1}+R^{-n})/m_R$.
  This is positive once $(R/|x_0|)^n > (1+1/R)/\bigl(C m_R(1/|x_0|-1)\bigr)$, which holds for all
  $n\ge n_2 = 16$.
* *The remaining finitely many cases* are checked exactly. The script computes $a(1),\dots,a(418)$
  as exact integers. It verifies $(-1)^{n-1}a(n)>0$ for $1\le n\le 417$ and $|a(n+1)|>|a(n)|$ for
  $3\le n\le 416$. (Note $|a(1)|=|a(2)|=|a(3)|=1$, so "$n\ge3$" is sharp.)

This completes the proof. $\blacksquare$

---

## 3. Verification

```text
cd code
python3 certify_a225132.py        # rigorous certificate; standard library only, about 3 s
python3 explore_zeros.py          # optional numerics (numpy): zeros of G, figure
```

The full output of both scripts is in [`output/`](output/). The certificate ends with
`ALL CHECKS PASSED`. Each check in §2.3–§2.6 corresponds to an `assert` or an explicit
exact comparison in the script. The parameters ($N=256$, $R=9/10$, $M=1500$, $\mu=1/5$) are
not delicate: the margins are large ($0.17$ against $2\cdot10^{-11}$, and $0.059$ against $0.2$).

![zeros of G](figures/zeros.svg)

*Zeros of $G$ in $|x|<0.97$ (numerical; the stable roots of the 512- and 1024-term
truncations). Only $x_0$ lies inside the certified circle $|x| = 9/10$.*

## 4. Remarks

1. **Why the limit exists at all.** The coefficients of $1/G$ are governed by the zeros of $G$
   closest to the origin. Kimberling's conjecture is the claim that a *single, real* zero
   dominates. Because the unit circle is a natural boundary (§2.1), one cannot simply "solve for
   all poles". The essential step is the certified zero-free annulus
   $|x_0|<|x|\le 9/10$ (more precisely, the exact zero count in $|x|<9/10$). This is the
   Thue–Morse counterpart of Flajolet's argument for Backhouse's constant.
2. **Stronger statements than conjectured.** Part (d) (exact sign alternation and monotone
   growth of $|a(n)|$ for *all* $n$) and the explicit error bound in (b) go beyond the OEIS
   conjecture.
3. **Possible extensions.** Kimberling posted sibling conjectures of the same shape for other
   sequences on the same day (e.g. [A225127](https://oeis.org/A225127), the convolutory
   inverse of the nonprimes). The same method, a certified Rouché comparison with a truncation
   plus Cauchy estimates, should apply whenever the coefficients are explicitly bounded. Those
   cases are **not** claimed here.

## References

* OEIS Foundation, [A225132](https://oeis.org/A225132), [A010060](https://oeis.org/A010060),
  [A030018](https://oeis.org/A030018), [A072508](https://oeis.org/A072508).
* N. Backhouse, *Formal reciprocal of a prime power series*, unpublished note, 1995.
* P. Flajolet, *On the existence and the computation of Backhouse's constant*, unpublished
  manuscript, 1995 (reproduced in H.-K. Hwang's collection of Flajolet's work).
* E. W. Weisstein, *Backhouse's Constant*, MathWorld.
* J.-P. Allouche and J. Shallit, *Automatic Sequences*, Cambridge University Press, 2003
  (Thue–Morse sequence and its generating function).
* F. Carlson, *Über Potenzreihen mit ganzzahligen Koeffizienten*, Math. Z. 9 (1921) 1–13
  (the Pólya–Carlson theorem).
* P. Henrici, *Applied and Computational Complex Analysis*, Vol. 1, Wiley, 1974
  (Rouché's theorem, argument principle).
