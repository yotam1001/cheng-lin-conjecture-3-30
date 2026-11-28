"""Find, by an exact integer maximum flow, a certificate that  sum_J a_J x_J  is a nonnegative
combination of the forms x_J - x_J' (J ⊆ J'), and write it to certificates/d<d>_k<k>.txt.gz.

Usage:  python certify.py D0 D1   (writes certificates for D0 <= d <= D1 and k = 2, 4, ..., 12)
"""
import gzip, io, os, sys, time
from collections import deque
from math import lcm
from common import coefficients, split

KS = (2, 4, 6, 8, 10, 12)


def maxflow_certificate(cs, a):
    L = 1
    for v in a:
        L = lcm(L, v.denominator)
    A = [int(v * L) for v in a]
    assert sum(A) == 0
    n = len(cs)
    idx = {c: i for i, c in enumerate(cs)}
    S, T = n, n + 1
    INF = sum(abs(v) for v in A) + 1
    head = [[] for _ in range(n + 2)]
    to, cap, label = [], [], []

    def arc(u, v, c, lab=None):
        head[u].append(len(to)); to.append(v); cap.append(c); label.append(lab)
        head[v].append(len(to)); to.append(u); cap.append(0); label.append(None)

    total = 0
    for i, v in enumerate(A):
        if v > 0:
            arc(S, i, v); total += v
        elif v < 0:
            arc(i, T, -v)
    for c in cs:
        for t, m in enumerate(c):
            for p in range(2, m - 1):
                arc(idx[c], idx[split(c, t, p)], INF, (idx[c], t, p))
    flow = 0
    while True:                                   # Dinic, iterative DFS
        level = [-1] * (n + 2); level[S] = 0
        dq = deque([S])
        while dq:
            u = dq.popleft()
            for e in head[u]:
                if cap[e] > 0 and level[to[e]] < 0:
                    level[to[e]] = level[u] + 1; dq.append(to[e])
        if level[T] < 0:
            break
        it = [0] * (n + 2)
        while True:
            stack, path = [S], []
            while stack:
                u = stack[-1]
                if u == T:
                    break
                advanced = False
                while it[u] < len(head[u]):
                    e = head[u][it[u]]; v = to[e]
                    if cap[e] > 0 and level[v] == level[u] + 1:
                        stack.append(v); path.append(e); advanced = True
                        break
                    it[u] += 1
                if not advanced:
                    stack.pop()
                    if path:
                        path.pop()
                    if stack:
                        it[stack[-1]] += 1
            if not stack:
                break
            f = min(cap[e] for e in path)
            for e in path:
                cap[e] -= f; cap[e ^ 1] += f
            flow += f
    if flow != total:
        return None, L
    cert = []
    for e in range(0, len(to), 2):
        if label[e] is not None and cap[e ^ 1] > 0:
            i, t, p = label[e]
            cert.append((cs[i], t, p, cap[e ^ 1]))
    return cert, L


if __name__ == "__main__":
    d0, d1 = int(sys.argv[1]), int(sys.argv[2])
    os.makedirs("certificates", exist_ok=True)
    for d in range(d0, d1 + 1):
        t0 = time.time(); res = []
        for k in KS:
            cs, a, Ek = coefficients(d, k)
            cert, L = maxflow_certificate(cs, a)
            if cert is None:
                res.append(f"k={k}:NO-CERTIFICATE"); continue
            with open(f"certificates/d{d}_k{k}.txt.gz", "wb") as raw, \
                    gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as gz, \
                    io.TextIOWrapper(gz, encoding="ascii", newline="\n") as fh:
                fh.write(f"# d={d} k={k} scale={L}\n")
                fh.write("# each line: composition t p f  means  f/scale * (x_c - x_c'), c' = c with block t split into (p, c_t - p)\n")
                for c, t, p, f in cert:
                    fh.write(f"{'-'.join(map(str, c))} {t} {p} {f}\n")
            res.append(f"k={k}:{len(cert)}")
        print(f"d={d}: " + "  ".join(res) + f"  ({time.time() - t0:.1f}s)", flush=True)
