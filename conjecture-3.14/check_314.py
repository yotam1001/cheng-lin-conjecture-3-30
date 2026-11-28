"""Independent exact check of the Conjecture 3.14 certificates in certificates/.

Does not import certify.py or common.py.  For each (d, k) it recomputes the coefficients a_J from
the paper's Proposition 3.24 (P_J(x) = x^{-1} prod (x + ... + x^{n_i - 1})) by expanding the
polynomials, checks that  sum_J U_J P_J(x)  is the Eulerian polynomial (the Chow polynomial of the
Boolean matroid), and checks that the certificate gives

    sum_J a_J x_J  =  sum  (f/scale) (x_c - x_c'),   f > 0,  c' a refinement of c,

as an identity of linear forms in exact rational arithmetic.

Usage:  python check_314.py [D]     (checks 2 <= d <= D, default 20, k = 2, 4, ..., 12)
"""
import gzip, sys, time
from fractions import Fraction as F
from math import factorial


def compositions(N):
    if N == 0:
        yield ()
        return
    for a in range(2, N + 1):
        if N - a != 1:
            for r in compositions(N - a):
                yield (a,) + r


def polymul(p, q):
    out = [0] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        if x:
            for j, y in enumerate(q):
                out[i + j] += x * y
    return out


def PJ(c):
    """Coefficient list of P_J(x) = x^{-1} prod_i (x + ... + x^{n_i-1}), index = degree."""
    p = [1]
    for n in c:
        p = polymul(p, [0] + [1] * (n - 1))
    return p[1:]


def eulerian(n):
    """Eulerian numbers A(n, i), i = 0..n-1 (permutations of n with i descents)."""
    row = [1]
    for m in range(2, n + 1):
        new = [0] * m
        for i in range(m):
            new[i] = (i + 1) * (row[i] if i < len(row) else 0) + (m - i) * (row[i - 1] if 0 < i <= len(row) else 0)
        row = new
    return row


def moment(poly, h, k):
    """sum_i poly[i] (i - h)^k   (unnormalised)."""
    return sum(cf * (i - h) ** k for i, cf in enumerate(poly) if cf)


def check(d, k):
    N = d + 2
    h = F(d, 2)
    cs = list(compositions(N))
    UJ, polys = {}, {}
    boolean = [0] * (d + 1)
    for c in cs:
        den = 1
        for n in c:
            den *= factorial(n)
        UJ[c] = F(c[-1] * factorial(d + 1), den)
        polys[c] = PJ(c)
        for i, cf in enumerate(polys[c]):
            boolean[i] += UJ[c] * cf
    assert boolean == eulerian(d + 1), f"Boolean Chow polynomial is not Eulerian at d={d}"
    Ek = F(moment(boolean, h, k)) / sum(boolean)
    # sum_J N_J P_J(1) (m_k(J) - E_k) = sum_J a_J x_J  with x_J = N_J / U_J
    a = {c: UJ[c] * (moment(polys[c], h, k) - Ek * sum(polys[c])) for c in cs}
    a = {c: v for c, v in a.items() if v}
    with gzip.open(f"certificates/d{d}_k{k}.txt.gz", "rt") as fh:
        head = fh.readline().split()
        assert head[1:3] == [f"d={d}", f"k={k}"]
        scale = int(head[3].split("=")[1])
        combo = {}
        nl = 0
        for line in fh:
            if line.startswith("#"):
                continue
            cstr, t, p, f = line.split()
            c = tuple(map(int, cstr.split("-")))
            t, p, f = int(t), int(p), int(f)
            assert sum(c) == N and all(n >= 2 for n in c) and f > 0
            assert 2 <= p <= c[t] - 2
            c2 = c[:t] + (p, c[t] - p) + c[t + 1:]
            for key, sgn in ((c, 1), (c2, -1)):
                s = combo.get(key, 0) + sgn * F(f, scale)
                if s:
                    combo[key] = s
                else:
                    combo.pop(key)
            nl += 1
    assert combo == a, f"certificate does not match at d={d}, k={k}"
    return nl, Ek


if __name__ == "__main__":
    D = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    t0 = time.time()
    for d in range(2, D + 1):
        out = []
        for k in (2, 4, 6, 8, 10, 12):
            nl, Ek = check(d, k)
            out.append(f"k={k}:ok({nl})")
        print(f"d={d:2d} (rank {d+1:2d}): " + "  ".join(out), flush=True)
    print(f"all certificates verified for 2 <= d <= {D}, even k <= 12  ({time.time() - t0:.0f} s)")
