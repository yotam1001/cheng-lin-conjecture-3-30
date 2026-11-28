# Conjecture 3.14 for rank ≤ 21 and k ≤ 12 (secondary result; the conjecture remains open)

**Status: verified for $d\le 20$ and even $k\le 12$ by exact certificates. Open in general.**

## Statement (verbatim, arXiv:2603.21680v3)

For a matroid $\mathrm M$ of rank $d+1$ the paper defines a random variable $`\mathcal X_{\mathrm M}`$ by
$`\Pr(\mathcal X_{\mathrm M}=p)=\dim_{\mathbb Q}A^p(\mathrm M)/\mathrm{CH}_{\mathrm M}(1)`$, where $`A^*(\mathrm M)`$
is the Chow ring and $`\mathrm{CH}_{\mathrm M}`$ the Chow polynomial; $`\mathcal X_d`$ is the variable of the
Boolean matroid $`\mathrm U_{d+1}`$.

> **Conjecture 3.14.** Let $\mathrm{M}$ be a matroid of rank $d+1$, and let $k\ge0$ be an integer. Then the
> central moments of $`\mathcal{X}_{\mathrm{M}}`$ are bounded by the corresponding Boolean matroids:
> ```math
> \mathbb{E}\Big[\big(\mathcal{X}_{\mathrm{M}}-\tfrac{d}{2}\big)^k\Big]\;\le\; \mathbb{E}\Big[\big(\mathcal{X}_{d}-\tfrac{d}{2}\big)^k\Big].
> ```

The paper proves $k=2$ (Corollary 3.6) and a fourth-moment bound with a correction term, and
writes that "Conjecture 3.14 remains unsolved".

## Claim

For every matroid of rank $d+1$ with $d\le 20$ and every even $k\le 12$, the inequality of
Conjecture 3.14 holds. (Odd $k$: both sides are $0$ because Chow polynomials are palindromic.
$d\le1$: every Chow polynomial equals that of the Boolean matroid.)

## Method

Proposition 3.26 of the paper (a form of Proposition 3.24, due to Feichtner–Yuzvinsky) writes the Chow
polynomial as $`\mathrm{CH}_{\mathrm M}(x)=\sum_{J\subseteq[d]}N_J P_J(x)`$ with
$`P_J(x)=x^{-1}\prod_i (x+x^2+\cdots+x^{n_i-1})`$. With $x_J=N_J/U_J$ this gives

```math
\mathrm{CH}_{\mathrm M}(1)\Big(\mathbb E\big[(\mathcal X_{\mathrm M}-\tfrac d2)^k\big]-E_k\Big)=\sum_J a_J\,x_J,
\qquad a_J=U_J\big(P_J\text{-moment}_k-E_k\,P_J(1)\big),
```

where $E_k$ is the right side of the conjecture and the $P_J$-moment is
$`\sum_i [x^i]P_J\,(i-d/2)^k`$. It suffices to write $\sum_J a_J x_J$ as a nonnegative combination of
the forms $x_J-x_{J'}$ with $J\subseteq J'$, which are $\le0$ by Lemma 3.29. Such a combination exists
if and only if a transportation flow exists along refinement arcs; `certify.py` finds one with an
exact integer maximum flow (single block splits suffice) and writes it to
`certificates/d<d>_k<k>.txt.gz`. Each line `c t p f` means $(f/\text{scale})\,(x_c-x_{c'})$, where
$c'$ is $c$ with block $t$ (0-based) split into $(p,\,c_t-p)$.

`check_314.py` shares no code with `certify.py`. It expands the polynomials $P_J$, checks that
$\sum_J U_J P_J$ is the Eulerian polynomial (the Chow polynomial of the Boolean matroid), recomputes the
$a_J$, and checks each certificate as an exact identity of linear forms with $f>0$.

```
python check_314.py 20      # about 15 s; output in check_314_out.txt
python certify.py 2 20      # regenerates the certificates (about 45 s, output in certify_out.txt)
```

## What this rests on

* Proposition 3.24/3.26 of the paper (Feichtner–Yuzvinsky's formula). The computation confirms it only
  for the Boolean matroid.
* Lemma 3.29 of the paper. Its proof in the paper is brief. One way to see it: a geometric lattice
  interval of rank $n$ contains a basis $b_1,\dots,b_n$; closures of initial unions of the parts of an
  ordered set partition of the basis with part sizes $m_1,\dots,m_\ell$ are distinct flags, giving at
  least $n!/\prod m_i!$ refinements of each interval (for the top interval, of rank $n_{m+1}-1$, the
  same count gives exactly the last-block factor of $U_{J'}/U_J$); distinct $J$-flags give distinct refinements. We have not written this out in full.
* Our code.

## What does not work

Replacing $t^k$ by the convex functions $(t-c)_+$ gives coefficient vectors that are **not** nonnegative
combinations of the Lemma 3.29 forms from $d=4$ on (checked for $d\le 10$ by `convex_probe.py`, output in `convex_probe_out.txt`). So Lemma 3.29 alone cannot prove that
$`\mathcal X_{\mathrm M}`$ is dominated by $`\mathcal X_d`$ in convex order. This says nothing about whether
that domination is true.
