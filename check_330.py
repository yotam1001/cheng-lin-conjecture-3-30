"""Exact check of the proof of Cheng-Lin Conjecture 3.30 (arXiv:2603.21680v3).

Plain Python 3, standard library only (fractions.Fraction, exact arithmetic).

For each d = 1..D (N = d + 2) it
  1. builds the linear form L_N of proof.md from its definition and checks identity (1)
     coefficient by coefficient;
  2. unrolls recursion (1) completely into a list of pairs (c, c') with weights lam > 0,
     checks that c' refines c in every pair, and that
         sum lam * (x_c - x_c')  ==  L_N(x)
     as linear forms;
  3. translates the result back into the paper's own notation, written from scratch:
     for every index set J of [d] it computes U_J = n_{m+1}(d+1)!/prod n_i! and the paper's
     coefficient  prod (n_i - 1) * sum n_i(n_i - 3)/2  of N_J, and checks that
         sum lam (d+1)! (N_J/U_J - N_J'/U_J')
     has exactly these coefficients, where J ⊆ J'.  (J ranges over all subsets of [d] for
     d <= 16, and over those whose blocks all have size >= 2 above that; the others have
     coefficient 0 in the paper and are checked never to occur in a pair.)

Usage:  python check_330.py [D]      (default D = 24)
"""
import sys
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import factorial


def w(n):
    return F(n - 1, factorial(n))


def wt(n):
    return n * w(n)


def g(n):
    return F(n * (n - 3), 2)


@lru_cache(None)
def comps(N):
    """Compositions of N with all parts >= 2, as tuples."""
    if N == 0:
        return ((),)
    out = []
    for a in range(2, N + 1):
        if N - a == 1:
            continue
        for r in comps(N - a):
            out.append((a,) + r)
    return tuple(out)


def mu(c):
    p = wt(c[-1])
    for a in c[:-1]:
        p *= w(a)
    return p


def L(N):
    """L_N as a dict composition -> coefficient (zero coefficients dropped)."""
    out = {}
    for c in comps(N):
        v = mu(c) * sum(g(a) for a in c)
        if v:
            out[c] = v
    return out


def add(d, k, v):
    if v:
        s = d.get(k, 0) + v
        if s:
            d[k] = s
        else:
            d.pop(k, None)


def rhs_of_1(N):
    """Right side of (1) as a dict composition -> coefficient, using L_{N-a} from its definition."""
    out = {}
    for a in range(2, N - 2):
        for c, v in L(N - a).items():
            add(out, (a,) + c, w(a) * v)
    for r in comps(N - 2):
        rp = (r[0] + 2,) + r[1:]
        add(out, rp, w(2) * mu(r))
        add(out, (2,) + r, -w(2) * mu(r))
    add(out, (N,), w(N - 2))
    add(out, (N - 2, 2), -w(N - 2))
    return out


@lru_cache(None)
def pairs(N):
    """Unroll (1): dict (c, c') -> lam, meaning lam * (e_c - e_c')."""
    out = {}
    if N == 3:
        return out
    for a in range(2, N - 2):
        for (c, c2), lam in pairs(N - a).items():
            add(out, ((a,) + c, (a,) + c2), w(a) * lam)
    for r in comps(N - 2):
        add(out, ((r[0] + 2,) + r[1:], (2,) + r), w(2) * mu(r))
    add(out, ((N,), (N - 2, 2)), w(N - 2))
    return out


def cuts(c):
    """Composition -> set of partial sums (the index set J)."""
    s, out = 0, set()
    for a in c[:-1]:
        s += a
        out.add(s)
    return frozenset(out)


def refines(c2, c):
    return sum(c2) == sum(c) and cuts(c) <= cuts(c2)


def blocks(J, d):
    js = sorted(J)
    if not js:
        return [d + 2]
    b = [js[0]] + [js[i] - js[i - 1] for i in range(1, len(js))] + [d + 2 - js[-1]]
    return b


def U(J, d):
    b = blocks(J, d)
    den = 1
    for n in b:
        den *= factorial(n)
    return F(b[-1] * factorial(d + 1), den)


def paper_coef(J, d):
    b = blocks(J, d)
    p = 1
    for n in b:
        p *= n - 1
    return p * sum(F(n * (n - 3), 2) for n in b)


def check(d):
    N = d + 2
    LN = L(N)
    assert rhs_of_1(N) == LN if N >= 4 else LN == {}, f"identity (1) fails at N={N}"
    P = pairs(N)
    combo = {}
    for (c, c2), lam in P.items():
        assert lam > 0, (c, c2, lam)
        assert all(a >= 2 for a in c + c2)
        assert refines(c2, c) and c2 != c, (c, c2)
        add(combo, c, lam)
        add(combo, c2, -lam)
    assert combo == LN, f"unrolled combination != L_N at N={N}"
    # back to the paper's notation: coefficient of N_J is sum over pairs of
    # lam (d+1)! (1/U_J if J is the coarse member, -1/U_J' if fine member)
    fact = factorial(d + 1)
    coefN = {}
    for (c, c2), lam in P.items():
        J, J2 = cuts(c), cuts(c2)
        assert J <= J2 and max(J2, default=0) <= d
        add(coefN, J, lam * fact / U(J, d))
        add(coefN, J2, -lam * fact / U(J2, d))
    if d <= 16:
        allJ = (frozenset(s) for m in range(d + 1) for s in combinations(range(1, d + 1), m))
    else:
        allJ = (cuts(c) for c in comps(N))
    nJ = 0
    for J in allJ:
        nJ += 1
        assert coefN.get(J, 0) == paper_coef(J, d), f"coefficient of N_J wrong, d={d}, J={sorted(J)}"
    assert set(coefN) <= set(cuts(c) for c in comps(N))
    return len(comps(N)), len(LN), len(P), nJ


if __name__ == "__main__":
    import time
    D = int(sys.argv[1]) if len(sys.argv) > 1 else 24
    t0 = time.time()
    print(" d   N  |C_N|  nonzero  pairs  index-sets-checked")
    for d in range(1, D + 1):
        nc, nl, npairs, nJ = check(d)
        print(f"{d:2d} {d+2:3d} {nc:6d} {nl:7d} {npairs:6d} {nJ:8d}   ok")
    print(f"all checks passed for d = 1..{D}  ({time.time() - t0:.0f} s)")
