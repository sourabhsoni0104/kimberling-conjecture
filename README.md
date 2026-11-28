# Proof of Kimberling's conjecture on OEIS A225132

**The convolutory inverse of the Thue–Morse sequence: the ratio limit exists and equals −1.405177106052…**

## The conjecture

Let $t(n)$ be the Thue–Morse sequence (0, 1, 1, 0, 1, 0, 0, 1, …). Define $a(n)$ by

$$\sum_{n\ge1} a(n)\,x^{n-1} \;=\; \frac{1}{1 + x + x^3 + x^6 + x^7 + x^{10} + \cdots} \;=\; \frac{1}{\sum_{n\ge0} t(n+1)\,x^n},$$

so that $a(n) = 1, -1, 1, -2, 3, -4, 5, -8, 12, -16, 22, -32, \dots$
([OEIS A225132](https://oeis.org/A225132)). In 2013 Clark Kimberling conjectured:

> $a(n+1)/a(n) \to -1.405177106052\ldots$

This is the Thue–Morse version of the question behind **Backhouse's constant**, where the
primes play the role of $t(n)$; Flajolet settled that one in 1995. Until now the conjecture was
unresolved; see [WORKLOG.md](WORKLOG.md) §3 for the evidence.

## The result (proved here)

Let $G(x)=\sum_{n\ge0}t(n+1)x^n$.

* **(a)** $G$ has exactly one zero in $|x|<9/10$. It is the simple real zero
  $x_0=-0.71165406530823624398991182400465465\ldots$, equivalently the unique root there of
  $(1-x)^2(1-x^2)(1-x^4)(1-x^8)\cdots=1$.
* **(b)** For every $n\ge1$: $\;|a(n)-C\,x_0^{1-n}|\le (10/9)^{n-1}/0.17$, where $C=0.753269762451747016759\ldots$
* **(c)** **The conjecture is true:**
  $a(n+1)/a(n)\to 1/x_0=-1.4051771060520443829543836650849823\ldots$, geometrically fast.
* **(d)** Stronger than conjectured: the signs of $a(n)$ alternate for **every** $n\ge1$, and
  $|a(n+1)|>|a(n)|$ for every $n\ge3$.

The proof combines classical complex analysis (Rouché's theorem and Cauchy's coefficient
formula) with a short certificate. The certificate checks every needed inequality in **exact
integer/rational arithmetic**. Full details are in **[PROOF.md](PROOF.md)**, and as a paper in **[paper/A225132_proof.pdf](paper/A225132_proof.pdf)** (LaTeX source alongside; build with `tectonic A225132_proof.tex`).

## Verify it yourself

```bash
cd code
python3 certify_a225132.py     # Python 3.8+, no third-party packages, about 3 seconds
```

It should end with `ALL CHECKS PASSED`. The expected output is in
[output/certificate_output.txt](output/certificate_output.txt). The optional numerics
(`explore_zeros.py`, needs numpy) reproduce the zero picture:

![zeros](figures/zeros.svg)

## How the task's rules are met

| Rule | How it is met |
|---|---|
| Not already resolved | As of 28 Nov 2026: still "Conjecture" on the OEIS; no proof in the literature or on GitHub; listed as unformalized and unsolved, with no agents working on it, on the public tracker of AI-agent attempts. Six other candidates were rejected because they turned out to be settled or under active work ([WORKLOG.md](WORKLOG.md) §2). |
| Work documented | [PROOF.md](PROOF.md) (proof), [WORKLOG.md](WORKLOG.md) (process, sources, dead ends), `code/`, `output/` |
| Not a hill-climb or numeric case | A limit theorem about the whole infinite sequence (plus exact asymptotics); no parameter was pushed and no special case was picked |
| Little known | A one-line comment on a 2013 OEIS entry |

## Files

* `paper/A225132_proof.pdf` (+ `.tex`): the result written up as a paper, with the certificate listed in an appendix
* `PROOF.md`: theorem and complete proof
* `WORKLOG.md`: how the problem was chosen, prior-work checks, development notes, side findings
* `code/certify_a225132.py`: rigorous certificate
* `code/explore_zeros.py`: numerics and figure
* `code/side/`: side explorations (A005590 closed form, A078140 sign map)
* `output/`: recorded outputs
* `figures/zeros.svg`: zeros of the generating function
