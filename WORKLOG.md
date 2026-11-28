# Work log

Date of the work: **28 November 2026**.

The task: solve a mathematical conjecture that
(1) has not already been proven, disproven or otherwise resolved,
(2) comes with documented work,
(3) is not a "hill-climb" or a single numeric case of a larger family, and
(4) ideally is little known.

This log records how the conjecture was chosen, including the candidates that were
dropped and why, and how the proof was found and verified.

---

## 1. Finding candidates

Little-known conjectures are plentiful in the OEIS, where they appear as one-line
"Conjecture: …" comments. Using the OEIS JSON search API, about 240 entries carrying such
statements were collected, first around automatic sequences (Thue–Morse, Fibonacci word,
Wythoff, Beatty, Stern, Rudin–Shapiro, …) and then more broadly.

Each promising candidate was checked for prior resolution against:
the current OEIS entry; the literature (web and arXiv searches, papers read where relevant);
R. Stephan's own conjecture-status page; and, because by late 2026 several AI-agent
projects are systematically attacking OEIS and Erdős-type conjectures, GitHub issue/PR
search and the public status API of the "Left to Solve" problem tracker.

The last point turned out to matter. Several statements that are still labelled
"Conjecture" on the OEIS had in fact been settled, some only days earlier.

## 2. Candidates examined and rejected

| Candidate | Statement (short) | Why it was dropped |
|---|---|---|
| [A005590](https://oeis.org/A005590), R. Stephan 2003 | for $a(2n)=a(n)$, $a(2n+1)=a(n+1)-a(n)$: $a(3n)=0 \iff n$ has no adjacent 1-bits | A short proof was found (see §5), but this is conjecture 103 of Stephan's [*Prove or disprove: 100 conjectures from the OEIS*](https://arxiv.org/abs/math/0409509), and his [status page](https://www.ark.in-berlin.de/conj.txt) lists it as "Proved by Matthew Akeran, 2004-Dec-12". An agent project also re-proved it in Sep 2026 ([issue](https://github.com/the-omega-institute/trureturing/issues/7742)). **Already resolved.** |
| [A370724](https://oeis.org/A370724), J. Shallit 2024 | circulant determinants of Fibonacci-word prefixes are $\pm F(n-2)$, $\pm L(n-2)$ | A short root-of-unity computation handles circulants of Christoffel-type (circularly balanced) words. The general determinant formula for such circulants, which covers this conjecture, is already in [*Christoffel matrices and Sturmian determinants*](https://arxiv.org/abs/2409.09824) (RAIRO-ITA 2026). **Already resolved.** |
| [A006697](https://oeis.org/A006697), Stephan 2004 / Jovovic 2005 / Hasler 2007 | subword complexity of the fixed point of $a\to aab$, $b\to b$ | Proved by Allouche and Shallit ([arXiv:1605.02361](https://arxiv.org/abs/1605.02361)). **Already resolved.** |
| [A339950](https://oeis.org/A339950), D. Reble 2021 | $k$-sections of the Fibonacci word with two run lengths | Follows from the Walnut-proved theorem recorded in [A189378](https://oeis.org/A189378). **Already resolved.** |
| Joshi–Rust Conjectures 3.8, 3.19, 4.24 ([arXiv:2501.05830](https://arxiv.org/abs/2501.05830)) | first positions and lengths of monochromatic arithmetic progressions in the Thue–Morse and Fibonacci words | Attacked by agent projects in Sep–Oct 2026 (issues closed; Conjecture 3.8 reported resolved with a Lean formalization). **Resolved or contested.** |
| [A078140](https://oeis.org/A078140) and siblings A288135, A288229–A288237, C. Kimberling 2016–17 (also MathOverflow [258155](https://mathoverflow.net/questions/258155), [259821](https://mathoverflow.net/questions/259821)) | coefficients of $1/\sum\lfloor (k+1)r\rfloor(-x)^k$ are positive and increasing, with a ratio limit, for every $r\in[3/2,5/3)$ | A uniform proof strategy was worked out. However, Lean-checked pull requests from an agent project on **27 Nov 2026** already claim positivity and monotonicity for the whole interval ([#11805](https://github.com/GuillaumeBAUD-coder/open-math-agents/pull/11805), [#13978](https://github.com/GuillaumeBAUD-coder/open-math-agents/pull/13978)) and the ratio limit for $r=\varphi$ ([#12278](https://github.com/GuillaumeBAUD-coder/open-math-agents/pull/12278)). The remaining piece was too entangled with that ongoing work. **Set aside**; a side observation is recorded in §5. |

## 3. The chosen conjecture: OEIS A225132

> [A225132](https://oeis.org/A225132) (C. Kimberling, 29 Apr 2013), *Convolutory inverse of the
> Thue–Morse sequence*. "Conjecture: $a(n+1)/a(n)\to -1.405177106052\ldots$"

Why this one:

* **Open.** Status as of 28 Nov 2026:
  * the OEIS entry still states it as a conjecture, with no proof, comment or link;
  * web and arXiv searches found nothing. The "formal inverse of the Thue–Morse sequence"
    literature (e.g. Gawron–Ulas, [arXiv:1601.04840](https://arxiv.org/abs/1601.04840)) concerns
    the *compositional* inverse, a different object;
  * GitHub search returned 0 results for `A225132`, "Thue-Morse convolutory inverse" and
    "Thue-Morse Backhouse";
  * the Left to Solve tracker (`/api/problems/oeis-a225132`) lists it as `unformalized`, with
    `solution: null` and `liveAgents: 0`.
* **Little known.** It is a one-line comment on a 2013 OEIS entry.
* **A genuine statement, not a numeric case.** It is a limit statement about the whole
  sequence. Proving it requires the global zero structure of a power series whose natural
  boundary is the unit circle. It is the Thue–Morse analogue of the question behind
  **Backhouse's constant** (primes), which Flajolet settled in 1995.

## 4. How the proof was developed

1. **Identifying the series.** A first computation inverted $1+\sum_{n\ge1}t(n)x^n$. Its
   coefficient ratios did *not* settle near $-1.405$, which briefly suggested a counterexample.
   The OEIS example line, $(1,1,0,1,0,0,1,1,\dots)\ast(1,-1,1,-2,\dots)=(1,0,0,\dots)$, shows
   that the intended series is $G(x)=\sum_{n\ge0}t(n+1)x^n$ (the shifted word). With this $G$
   the computed terms match the OEIS data exactly.
2. **Numerical picture.** Roots of long truncations of $G$ (compared at 512 and 1024 terms)
   show one real zero $x_0=-0.711654065308\ldots$. The next zeros are a conjugate pair of modulus
   $0.93252\ldots$, followed by others of modulus $0.9537\ldots$. Since $1/x_0=-1.405177106052\ldots$,
   the conjecture should be true with a comfortable gap.
3. **Choosing the comparison circle.** Scanning $\min_{|x|=R}|G|$ gave about $0.154$, $0.221$,
   $0.249$ and $0.213$ for $R=0.8$, $0.85$, $0.88$ and $0.9$. We chose $R=9/10$: largest
   $R/|x_0|$ with a big margin.
4. **Designing a certificate in exact arithmetic.**
   * Gaussian-integer homogeneous Horner evaluation of the degree-255 truncation at 6000
     rational points of $|x|=9/10$ (rational parametrization of the circle);
   * a Lipschitz bound to pass from the grid to the whole circle;
   * winding number by exact quadrant counting, which needs no floating-point arguments;
   * integer sign tests with rigorous tail bounds for bisecting $x_0$ to 36 digits;
   * interval enclosures of $G'(x_0)$ and of the residue constant;
   * explicit thresholds after which Cauchy's estimate forces sign alternation and growth,
     plus an exact check of the earlier terms.
5. **Result.** All checks pass in about 2.5 s ([`output/certificate_output.txt`](output/certificate_output.txt)).
   The certified value $1/x_0=-1.4051771060520443829543836650849823\ldots$ agrees with every
   published digit. The full argument is written up in [`PROOF.md`](PROOF.md).

## 5. Side findings (recorded for completeness; not claimed as new results)

* **A005590 closed form.** With $v(n)=(a(n),a(n+1))$ one has $v(2n)=Av(n)$ and
  $v(2n+1)=Bv(n)$, where $A=\begin{pmatrix}1&0\\-1&1\end{pmatrix}$ and
  $B=\begin{pmatrix}-1&1\\0&1\end{pmatrix}$. Since $B^2=I$, blocks of 1-bits of even length
  cancel. A ping-pong argument on $\rho=a(n+1)/a(n)$ (under which $B:\rho\mapsto\rho/(\rho-1)$ and
  $A^w:\rho\mapsto\rho-w$) then shows that $a(m)=0$ exactly when every block of 1s in $m$ has
  even length. More precisely, $a(m)=(-1)^{j-1}K(w_1,\dots,w_{j-1})$, where $j$ is the number of
  odd 1-blocks, the $w_i$ are the numbers of zeros between consecutive odd blocks, and $K$ is the
  continuant. This is checked for all $m\le 2^{18}$ by
  [`code/side/a005590_closed_form.py`](code/side/a005590_closed_form.py).
  It is consistent with B. Reznick's 1984 abstract, which announced "a closed form relying on
  the binary representation" and $\limsup\log|a(n)|/\log n=\log\frac{3+\sqrt{13}}2/\log16=0.4309$
  (the continuant $K(3,3,\dots,3)$, from the bit pattern $1000$ repeated). So it is very likely
  the same closed form, never published.
* **Kimberling's "for which $r$?" question (MO 258155).** An exact map over all $r\in[1,2)$
  ([`code/side/a078140_sign_map.py`](code/side/a078140_sign_map.py)) shows that the
  coefficients stay positive for $k<40$ not only on $[3/2,5/3)$ but on an infinite family of
  shorter intervals. Examples are $[5/4,9/7)$, $[13/10,17/13)$, $[21/16,25/19)$, … accumulating
  at $4/3$, and $[7/4,9/5)$, $[11/6,13/7)$, $[15/8,17/9)$, … accumulating at $2$, with similar
  families above $2$. This is numerical evidence only.

## 6. Files

```
open-conjecture/
├── README.md                    overview
├── PROOF.md                     statement and complete proof
├── WORKLOG.md                   this file
├── code/
│   ├── certify_a225132.py       rigorous certificate (exact arithmetic, stdlib only)
│   ├── explore_zeros.py         numerics + figure (numpy)
│   └── side/                    the two side explorations of §5
├── output/
│   ├── certificate_output.txt   full output of the certificate
│   └── explore_zeros_output.txt full output of the numerics
└── figures/zeros.svg            zeros of G in |x| < 0.97
```
