# A proof of Conjecture 3.30 of Cheng and Lin on Chow polynomials of matroids

**Paper.** Ronnie Cheng and Wangyang Lin, *Inequalities for Chow Polynomials and Chern Numbers of
Matroids*, [arXiv:2603.21680v3](https://arxiv.org/abs/2603.21680v3) (29 April 2026). In v1 the
conjecture is numbered 3.28.

## The conjecture

Let $\mathrm M$ be a matroid of rank $d+1$. For $`J=\{j_1<\cdots<j_m\}\subseteq[d]`$, let $N_J$ be
the number of flags of flats $G_1\subsetneq\cdots\subsetneq G_m$ with $`\mathrm{rk}(G_i)=j_i`$, let
$n_1=j_1,\ n_i=j_i-j_{i-1},\ n_{m+1}=d+2-j_m$ be the block sizes, and let
$`U_J=n_{m+1}(d+1)!/\prod_i n_i!`$ be the value of $N_J$ for the Boolean matroid.

The paper proves (Corollary 3.28)

```math
\sum_{J\subset\{1, \ldots, d\}}\prod_{i=1}^{m+1} (n_i-1)\left(\sum_{i=1}^{m+1}\frac{n_i(n_i-3)}{2}\right) N_J \;\leq\; 0
```

and the elementary monotonicity bounds (Lemma 3.29)

```math
\frac{N_J}{U_J}\;\leq\; \frac{N_{J'}}{U_{J'}}\qquad (J\subseteq J').
```

> **Conjecture 3.30.** We conjecture that the inequality in Corollary 3.28 […] is a nonnegative linear
> combination of the monotonicity inequalities established in Lemma 3.29.

The authors verified it by computer for $d\le 19$ (Remark 3.31).

## Result

**Conjecture 3.30 is true for every $d\ge1$.** The combination is explicit. In the coordinates
$x_c=N_J/U_J$, indexed by compositions $c$ of $N=d+2$ with all parts at least 2, the left side of
Corollary 3.28 is $(d+1)!\,L_N$, where

```math
L_N=\sum_c \mu_N(c)\,G(c)\,e_c,\qquad
\mu_N(c)=\prod_{i<k}\frac{c_i-1}{c_i!}\cdot\frac{c_k(c_k-1)}{c_k!},\qquad
G(c)=\sum_i\frac{c_i(c_i-3)}{2}.
```

These forms satisfy $L_3=0$ and, for $N\ge4$, the recursion

```math
L_N=\sum_{a=2}^{N-3} w(a)\,\big(a\oplus L_{N-a}\big)
+\sum_{r} w(2)\,\mu_{N-2}(r)\,\big(e_{r^+}-e_{2\oplus r}\big)
+w(N-2)\,\big(e_{(N)}-e_{(N-2,2)}\big),
```

with $w(n)=(n-1)/n!$. Here $r$ runs over the compositions of $N-2$ with all parts at least 2, $a\oplus{}$ prefixes a
block $a$, and $r^+$ adds 2 to the first block of $r$.
Every term on the right is a positive multiple of $e_c-e_{c'}$ with $c'$ refining $c$, so by
induction $L_N$ is a nonnegative combination of the inequalities of Lemma 3.29. The recursion follows
from two one-line identities, $w(a)\,g(a)=w(2)\,w(a-2)$ and
$a\,w(a)\,g(a)=w(2)\,(a-2)\,w(a-2)+w(a-2)$, where $g(a)=a(a-3)/2$.

The full proof, with the statements quoted verbatim from the paper, is in [`proof.md`](proof.md).
It is short and needs no computer.

## Check it yourself

Plain Python 3, standard library only, exact rational arithmetic:

```
python check_330.py 24
```

For every $d\le 24$ this script

1. checks the recursion coefficient by coefficient;
2. unrolls it into an explicit list of pairs $(J,J')$ with weights $\lambda_{J,J'}>0$, checks
   $J\subseteq J'$ for every pair, and checks that the combination equals the left side of Corollary
   3.28, using the paper's own formulas for the coefficients and for $U_J$ (all $2^d$ index sets for
   $d\le16$).

It takes about 30 seconds. The output is in [`check_330_out.txt`](check_330_out.txt).

## Secondary result: Conjecture 3.14 for small rank (still open)

Conjecture 3.14 of the same paper says that every central moment of the normalised Chow polynomial
is at most the corresponding moment for the Boolean matroid:
$`\mathbb E[(\mathcal X_{\mathrm M}-d/2)^k]\le\mathbb E[(\mathcal X_d-d/2)^k]`$.
The same method, with the coefficients computed exactly and the combination found by an exact
maximum flow, **verifies it for all matroids of rank at most 21 and all even $k\le12$** (odd $k$ is
trivial). This is a finite verification, not a proof. It relies on Proposition 3.24 and Lemma 3.29 of
the paper. Details, certificates (2.3 MB) and an independent checker are in
[`conjecture-3.14/`](conjecture-3.14/).

## Prior work

As of 28 November 2026, v3 is the latest version of arXiv:2603.21680, and it lists both conjectures
as open. Searches of arXiv (the authors' later papers, and the keywords "Chow polynomial" with
"moments" and "flags of flats") and of the web found no other proof of Conjecture 3.30 and no further
work on Conjecture 3.14. A search cannot rule out unpublished work.

## Files

| Path | What |
|---|---|
| `proof.md` | The proof, with verbatim statements |
| `check_330.py` | Exact check of the proof for $d\le 24$ |
| `check_330_out.txt` | Its output |
| `conjecture-3.14/` | Certificates and checker for Conjecture 3.14, $d\le20$, $k\le12$ |

## Credits

**Proof found by @BoazCohenJ**, in a joint effort with @yotam1001 @idangnlv @ohaventura @mrtea7300-netizen
(Yotam Moshe, Idan Gan Levi, Ohav Betito, Boaz Cohen and Shay Gez Akiva), November 2026.

**Contributors:** @yotam1001 @idangnlv @ohaventura @BoazCohenJ @mrtea7300-netizen

The proof, the code and this write-up were produced with Claude (Anthropic) as an AI assistant. The
proof has been checked by AI reviewers and by the exact computation above; it has not yet been
refereed by a human mathematician. Corrections are welcome as issues.

The conjectures are due to Ronnie Cheng and Wangyang Lin. Statements are quoted from arXiv:2603.21680v3.

Code: MIT License.
