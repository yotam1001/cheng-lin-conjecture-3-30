import sys
sys.path.insert(0, '.')
from fractions import Fraction as F
from common import comps, U, P1
from certify import maxflow_certificate
def dist(c):
    d = {-1: F(1)}
    for n in c:
        nd = {}
        for s, p in d.items():
            for u in range(1, n): nd[s+u] = nd.get(s+u, 0) + p/(n-1)
        d = nd
    return d
for d in range(2, 11):
    cs = comps(d+2); mass = [U(c)*P1(c) for c in cs]; ds = [dist(c) for c in cs]
    fails = []
    for c2 in range(-d-2, d+3):
        th = F(c2, 2)
        val = [sum(p*max(s - F(d,2) - th, 0) for s, p in D.items()) for D in ds]
        E = sum(m*v for m, v in zip(mass, val))/sum(mass)
        a = [m*(v-E) for m, v in zip(mass, val)]
        if all(x == 0 for x in a): continue
        cert, L = maxflow_certificate(cs, a)
        if cert is None: fails.append(str(th))
    print(d, 'no certificate for thresholds c =', fails if fails else 'none')
