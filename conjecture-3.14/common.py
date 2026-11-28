"""Shared definitions for the Conjecture 3.14 computation (exact arithmetic, standard library)."""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial


@lru_cache(None)
def comps(N):
    """Compositions of N with all parts >= 2 (= index sets J of [N-2] whose blocks all have size >= 2)."""
    if N == 0:
        return ((),)
    out = []
    for a in range(2, N + 1):
        if N - a != 1:
            out.extend((a,) + r for r in comps(N - a))
    return tuple(out)


def U(c):
    """U_J = N_J(U_{d+1}) = n_{m+1} (d+1)! / prod n_i!   (d + 2 = sum of the blocks)."""
    d = sum(c) - 2
    den = 1
    for n in c:
        den *= factorial(n)
    return F(c[-1] * factorial(d + 1), den)


def P1(c):
    """P_J(1) = prod (n_i - 1)."""
    p = 1
    for n in c:
        p *= n - 1
    return p


def central_moment(c, k):
    """E[(F_J - d/2)^k], F_J = (sum of independent uniforms on {1..n_i-1}) - 1, pgf P_J(x)/P_J(1)."""
    d = sum(c) - 2
    dist = {-1: F(1)}                      # the factor 1/x
    for n in c:
        new = {}
        for s, p in dist.items():
            for u in range(1, n):
                new[s + u] = new.get(s + u, 0) + p / (n - 1)
        dist = new
    h = F(d, 2)
    return sum(p * (s - h) ** k for s, p in dist.items())


def coefficients(d, k):
    """a_J = U_J P_J(1) (m_k(J) - E_k), so that  sum_J a_J (N_J/U_J) = Chow_M(1) (E[(X_M-d/2)^k] - E_k)."""
    cs = comps(d + 2)
    mass = [U(c) * P1(c) for c in cs]
    mom = [central_moment(c, k) for c in cs]
    Ek = sum(m * v for m, v in zip(mass, mom)) / sum(mass)   # Boolean matroid: x_J = 1 for all J
    return cs, [m * (v - Ek) for m, v in zip(mass, mom)], Ek


def split(c, t, p):
    """Refine c by splitting block t into (p, c[t] - p)."""
    return c[:t] + (p, c[t] - p) + c[t + 1:]
