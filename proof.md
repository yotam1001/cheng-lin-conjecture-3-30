# Proof of Conjecture 3.30 of Cheng–Lin

Reference: Ronnie Cheng and Wangyang Lin, *Inequalities for Chow Polynomials and Chern Numbers of
Matroids*, [arXiv:2603.21680v3](https://arxiv.org/abs/2603.21680v3) (29 April 2026), Section 3.4.
Numbering below is that of v3. (In v1 the conjecture is numbered 3.28.)

## 1. The statements (verbatim from the v3 TeX source)

*Notation convention 3.25 (Block decomposition associated to an index set).* Let
$`J=\{j_1<j_2<\cdots<j_m\}\subseteq [d]`$ be a strictly increasing set of indices. We associate to $J$
a sequence of *block sizes* $(n_1,\dots,n_{m+1})$ defined by

```math
n_1 = j_1,\quad n_2 = j_2-j_1,\quad \dots,\quad n_m = j_m-j_{m-1},\quad n_{m+1}=d+2-j_m,
```

and for $`J=\varnothing`$ we set $m=0$ and $n_1=d+2$. Thus, in all cases, we have
$`\sum_{i=1}^{m+1} n_i = d+2`$.

Here $\mathrm{M}$ is a matroid of rank $d+1$ and $N_J$ is the number of flags of flats
$G_1\subsetneq\cdots\subsetneq G_m$ with $`\mathrm{rk}(G_i)=j_i`$.

> **Corollary 3.28.** Let $\mathrm M$ be a matroid of rank $d+1$. Then
> ```math
> \sum_{J\subset\{1, \ldots, d\}}\prod_{i=1}^{m+1} (n_i-1)\left(\sum_{i=1}^{m+1}\frac{n_i(n_i-3)}{2}\right) N_J \;\leq\; 0,
> ```
> with equality precisely when $d=1$ or when the simplification of $\mathrm{M}$ is $`\mathrm{U}_{d+1}`$ with $d>0$.

> Fix a $d > 0$. For a set $`J = \{j_1,\dots,j_m\} \subseteq \{1, \ldots, d\}`$ define the number
> $`U_J = N_J(\mathrm{U}_{d+1})`$, which is equal to
> ```math
> U_J \;:=\; \frac{n_{m+1}(d+1)!}{\prod_{i=1}^{m+1} n_i!}.
> ```

> **Lemma 3.29.** Let $\mathrm{M}$ be a matroid of rank $d+1$. For nested index sets $J\subseteq J'$, we
> have the monotonicity bound:
> ```math
> \frac{N_J}{U_J}\;\leq\; \frac{N_{J'}}{U_{J'}}.
> ```

> **Conjecture 3.30.** We conjecture that the inequality in Corollary 3.28
> ```math
> \sum_{J\subset\{1, \ldots, d\}}\prod_{i=1}^{m+1} (n_i-1)\left(\sum_{i=1}^{m+1}\frac{n_i(n_i-3)}{2}\right) N_J \;\leq\; 0
> ```
> is a nonnegative linear combination of the monotonicity inequalities established in Lemma 3.29.

> **Remark 3.31.** We verified Conjecture 3.30 by computer for all ranks $d+1$ with $d\le 19$.

## 2. Result

**Theorem.** Conjecture 3.30 holds for every $d\ge 1$: there are explicit numbers
$`\lambda_{J,J'}\ge 0`$, indexed by pairs $J\subseteq J'$, such that

```math
\sum_{J\subseteq[d]}\prod_{i=1}^{m+1}(n_i-1)\Big(\sum_{i=1}^{m+1}\frac{n_i(n_i-3)}{2}\Big)N_J
\;=\;\sum_{J\subseteq J'}\lambda_{J,J'}\Big(\frac{N_J}{U_J}-\frac{N_{J'}}{U_{J'}}\Big)
```

as an identity of linear forms in the variables $N_J$.

The $\lambda_{J,J'}$ are produced by the recursion (1) below. Only two kinds of pairs occur:
$J' = J\cup\{j\}$ with $j-2\in J\cup\{0\}$ (split a block of size 2 off the left of a block of
size at least 4), and $J'=J\cup\{d\}$ with $\max J\le d-2$ (split a block of size 2 off the right of the
last block).

## 3. Reformulation in terms of compositions

Put $N=d+2$. The map $J\mapsto c=(n_1,\dots,n_{m+1})$ is a bijection from subsets of $[d]$ to
compositions of $N$ whose last part is at least 2, and $J\subseteq J'$ holds exactly when the
composition of $J'$ refines that of $J$. The coefficient of $N_J$ contains the factor
$\prod(n_i-1)$, so it vanishes unless every part is at least 2. Let $C_N$ be the set of
compositions of $N$ with all parts $\ge 2$; we work only with these.

Define, for $n\ge 2$ and a composition $c=(c_1,\dots,c_k)\in C_N$,

```math
w(n)=\frac{n-1}{n!},\qquad \tilde w(n)=n\,w(n),\qquad g(n)=\frac{n(n-3)}{2},
```

```math
\mu_N(c)=w(c_1)\cdots w(c_{k-1})\,\tilde w(c_k),\qquad G(c)=g(c_1)+\cdots+g(c_k).
```

From the formula for $U_J$,

```math
\Big(\prod_i (n_i-1)\Big)\,G(c)\cdot U_J \;=\; (d+1)!\;\mu_N(c)\,G(c).
```

So with $x_c := N_J/U_J$ the left side of Corollary 3.28 is $(d+1)!\,L_N(x)$, where

```math
L_N \;:=\; \sum_{c\in C_N}\mu_N(c)\,G(c)\,e_c ,
```

and $e_c$ denotes the coordinate form $x\mapsto x_c$. The inequalities of Lemma 3.29 are
$e_c-e_{c'}\le 0$ for $c'$ refining $c$. It therefore suffices to write $L_N$ as a nonnegative
combination of forms $e_c-e_{c'}$ with $c'$ a refinement of $c$, and multiply by $(d+1)!$.

(For $J=\varnothing$, i.e. $c=(N)$, one has $N_\varnothing=U_\varnothing=1$; the argument is an
identity of linear forms and does not use this.)

Notation: $a\oplus r$ is concatenation of compositions, and for $r=(r_1,r_2,\dots)$ we put
$r^+=(r_1+2,r_2,\dots)$. For a linear form $\Lambda=\sum_c \lambda_c e_c$ on $\mathbb R^{C_{n}}$
write $a\oplus\Lambda := \sum_c\lambda_c e_{a\oplus c}$.

## 4. The recursion

**Proposition.** $L_3=0$, and for every $N\ge 4$

```math
L_N \;=\; \sum_{a=2}^{N-3} w(a)\,\big(a\oplus L_{N-a}\big)
\;+\;\sum_{r\in C_{N-2}} w(2)\,\mu_{N-2}(r)\,\big(e_{r^+}-e_{2\oplus r}\big)
\;+\; w(N-2)\,\big(e_{(N)}-e_{(N-2,2)}\big). \tag{1}
```

Here $L_n$ is defined by its formula for every $n\ge 3$; (1) is a direct identity and its proof
does not use induction.

**Two scalar identities.**

```math
\text{(i)}\quad w(a)\,g(a)=w(2)\,w(a-2)\qquad (a\ge 4),
```

```math
\text{(ii)}\quad \tilde w(N)\,g(N)=w(2)\,\tilde w(N-2)+w(N-2)\qquad (N\ge 4).
```

*Proof.* (i): $w(a)g(a)=\dfrac{(a-1)\,a(a-3)}{2\,a!}=\dfrac{a-3}{2\,(a-2)!}$ and
$w(2)w(a-2)=\dfrac12\cdot\dfrac{a-3}{(a-2)!}$.
(ii): $\tilde w(N)g(N)=\dfrac{N(N-3)}{2\,(N-2)!}$ and $w(2)\tilde w(N-2)=\dfrac{(N-2)(N-3)}{2\,(N-2)!}$;
the difference is $\dfrac{N-3}{(N-2)!}=w(N-2)$. $\square$

We also use $g(2)=-1$, $g(3)=0$, $w(2)=\tfrac12$, $\tilde w(2)=1$, and, for $k\ge 2$,
$\mu_N(c)=w(c_1)\,\mu_{N-c_1}(c')$ where $c'=(c_2,\dots,c_k)$.

*Proof of (1).* $C_3=\{(3)\}$ and $g(3)=0$, so $L_3=0$. Let $N\ge 4$ and compare the coefficient of
$e_c$ on both sides, $c=(c_1,\dots,c_k)\in C_N$.

* $k=1$, $c=(N)$. Left: $\tilde w(N)g(N)$. Right: only the second sum with $r=(N-2)$, giving
  $w(2)\tilde w(N-2)$, and the last term, giving $w(N-2)$. Equal by (ii).
* $k\ge 2$ and $N-c_1\ge 3$. Left: $w(c_1)\mu(c')\big(g(c_1)+G(c')\big)$.
  Right: the first sum (with $a=c_1$) gives $w(c_1)\mu(c')G(c')$. The second sum gives
  $-w(2)\mu(c')$ if $c_1=2$ (from $2\oplus r$ with $r=c'$), gives $+w(2)w(c_1-2)\mu(c')$ if $c_1\ge4$
  (from $r^+$ with $r=(c_1-2)\oplus c'$), and gives nothing if $c_1=3$. The last term does not involve
  $c$. The difference of the two sides is $\mu(c')$ times $w(2)g(2)+w(2)=0$, or $w(3)g(3)=0$, or
  $w(c_1)g(c_1)-w(2)w(c_1-2)=0$ by (i).
* $k\ge 2$ and $N-c_1=2$, so $c=(N-2,2)$. Left: $w(N-2)\big(g(N-2)-1\big)$. Right: the first sum
  does not reach $a=N-2$; the second sum gives $-w(2)$ if $N=4$, nothing if $N=5$, and
  $+w(2)w(N-4)$ if $N\ge 6$; the last term gives $-w(N-2)$. For $N=4$: $-1=-\tfrac12-\tfrac12$.
  For $N=5$: $w(3)(0-1)=-w(3)$. For $N\ge6$: equal by (i) with $a=N-2$.

When $k\ge2$, $c_1\le N-2$, so these cases are exhaustive. $\blacksquare$

## 5. Proof of the theorem

By induction on $N\ge 3$, $L_N$ is a nonnegative combination of forms $e_c-e_{c'}$ with $c'$ a
proper refinement of $c$, both in $C_N$. For $N=3$ it is the empty combination. For $N\ge 4$ use (1):

* $w(a)>0$, and by the induction hypothesis $L_{N-a}$ ($3\le N-a<N$) is such a combination;
  prefixing the block $a$ to both members of a pair keeps $c'$ a refinement of $c$.
* $w(2)\mu_{N-2}(r)>0$, and $2\oplus r$ refines $r^+$: split the first block $r_1+2\ge4$ into $(2,r_1)$.
* $w(N-2)>0$, and $(N-2,2)$ refines $(N)$.

All compositions that occur have parts $\ge 2$. Multiplying by $(d+1)!$ and translating back
($e_c\mapsto N_J/U_J$) gives the identity of Section 2 with $\lambda_{J,J'}\ge0$, which proves
Conjecture 3.30. For $d=1$ both sides are $0$, consistent with the equality case $d=1$ of
Corollary 3.28. $\blacksquare$

## 6. Remarks

1. The proof derives the inequality of Corollary 3.28 from Lemma 3.29 alone. It does not recover the
   equality statement of the corollary.
2. In the paper's proof of Corollary 3.28 the displayed coefficient is off by a positive factor:
   $\prod(n_i-1)\big(\sum n_i(n_i-2)/12-(d+2)/12\big)=\tfrac16\prod(n_i-1)\sum n_i(n_i-3)/2$, because
   $\sum n_i=d+2$. The sign is unaffected, so the corollary and the conjecture are unaffected.
3. `check_330.py` checks all of the above in exact rational arithmetic for $d\le 24$ (Section 2 in the
   paper's own variables $N_J$, $U_J$). The proof does not depend on this computation.
