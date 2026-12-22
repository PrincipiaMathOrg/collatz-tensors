"""Exact finite lemmas for the one-sided five-column descent in Paper 06.

Run with Python 3.10+ and assertions enabled. No project imports. This checks
finite symbolic identities and finite graph statements only.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import product


def prune(edge, both=False):
    """Remove dead ends. With both=True also remove vertices with no incoming edge."""
    graph = {u: set(vs) for u, vs in edge.items()}
    sizes = [len(graph)]
    while True:
        keep = {u for u, vs in graph.items() if vs}
        if both:
            keep &= set().union(*graph.values())
        if len(keep) == len(graph):
            return graph, sizes
        graph = {u: graph[u] & keep for u in keep}
        sizes.append(len(graph))


def five(word):
    a, b, c, d, e, f, g = map(int, word)
    hist = Counter((0, 1-c, d-1))
    hist.subtract((2-a-b-c, d+e+f-2))
    out = c+d+e-a-g
    if min(hist.values()) < 0 or out not in (0, 1):
        return None
    assert hist == Counter([a+b-e-f])
    return out


def graph13():
    raw = {''.join(u): set() for u in product("01", repeat=6)}
    for u in raw:
        for c in "01":
            if five(u+c) is not None:
                raw[u].add(u[1:]+c)
    graph, _ = prune(raw, both=True)
    assert len(graph) == 13
    assert sum(map(len, graph.values())) == 16
    return graph


def bit(v):
    return int(v[3])


def output(u, v):
    return five(u+v[-1])


def step(b, x):
    return (3**b*x+b)/Q(2)


def signed(u, x):
    """Evaluate the five columns at a formal vertex of the physical graph."""
    X, J = {0: x}, {0: 0}
    for i in range(3):
        b = int(u[i+3])
        X[i+1], J[i+1] = step(b, X[i]), J[i]+b
    for i in (-1, -2, -3):
        b = int(u[i+3])
        X[i], J[i] = (2*X[i+1]-b)/Q(3**b), J[i+1]-b
    delta = int(u[0])+int(u[1])-int(u[4])-int(u[5])
    mask = [(1, 0, 0), (1, 1, 1), (1, -1, -1), (-1, 3, 2), (-1, -3, -2)]
    return sum(c*Q(3)**(delta-J[h]+p)*X[h] for c, h, p in mask)


def maps(graph):
    den = 216
    table = {}
    for u in sorted(graph):
        a, b = signed(u, 1)-signed(u, 0), signed(u, 0)
        assert a > 0 and den*a % 1 == den*b % 1 == 0
        assert 7*a+b > 2
        table[u] = int(den*a), int(den*b)
        for v in graph[u]:
            for x in (0, 1):
                assert signed(v, step(bit(u), x)) == step(output(u, v), signed(u, x))
        print(u, table[u], *(v+" / "+str(output(u, v)) for v in sorted(graph[u])))
    return table


def walks(graph, n, start):
    if n == 0:
        yield (start,)
        return
    for v in graph[start]:
        for suffix in walks(graph, n-1, v):
            yield (start,)+suffix


def entrances(graph):
    assert {u for u in graph if u.endswith("110")} == {"010110", "110110", "101110"}
    assert graph["010110"] == graph["110110"] == {"101101"}
    assert {u for u in graph if u.endswith("111")} == {"110111"}
    cases = set()
    for root in ("010110", "110111", "101110"):
        for w in walks(graph, 8, root):
            e = "".join(str(bit(u)) for u in w[:-1])
            d = "".join(str(output(u, v)) for u, v in zip(w, w[1:]))
            assert e.startswith(("11010", "11011", "1110"))
            for m in (0, 1):
                X, Y = [Q(m)], [signed(root, m)]
                for i, (b, c) in enumerate(zip(e, d), 1):
                    X.append(step(int(b), X[-1]))
                    Y.append(step(int(c), Y[-1]))
                    assert Y[-1] == signed(w[i], X[-1])
                if root == "101110":
                    assert Y[2] == Q(83*m+63, 32)
                    assert d[:6] in ("110111", "111011", "111001")
                    t = {"110111": 3, "111011": 4, "111001": 5}[d[:6]]
                    if t == 3:
                        assert Y[t] == Q(83*m+63, 64)
                    if t == 4:
                        assert Y[t] == Q(249*m+221, 128)
                    if t == 5:
                        assert Y[t] == Q(249*m+221, 256)
                    assert d[t:t+2] == "11"
                    cases.add((root, d[:6], t))
                elif e.startswith("11010"):
                    assert X[5] == Q(27*m+23, 32)
                    cases.add(("11010", "T^5", 5))
                elif e.startswith("11011"):
                    assert Y[3] == Q(83*m+63, 64)
                    assert d[:6] == "101111"
                    cases.add(("11011", d[:6], 3))
                else:
                    assert Y[2] == Q(83*m+59, 32)
                    assert d[:3] == "111"
                    if d[3] == "0":
                        assert d[4:6] == "11"
                        assert Y[4] == (3*Y[2]+1)/4
                    cases.add(("1110", d[:6], 2 if d[3] == "1" else 4))
    print("Entrances", sorted(cases))
    assert {k for _, _, k in cases} == {2, 3, 4, 5}


def pair(graph):
    pg = {(u, a): {(v, b) for v, b in product(graph[u], graph[a])
                   if output(u, v) == bit(a)} for u, a in product(graph, graph)}
    live, sizes = prune(pg)
    assert sizes == [169, 110, 73, 47, 35, 26, 20, 16, 13]
    print("Paired vertices", sizes)
    assert all(len(vs) == 1 for vs in live.values())
    for s in sorted(live):
        x, period = s, ""
        for _ in range(4):
            period += str(bit(x[0]))
            x, = live[x]
        assert period in ("0101", "1010", "0111", "1011", "1101", "1110")
        assert bit(s[0]) == bit(x[0])
        print(s, next(iter(live[s])), period)
        k = period.count("1")
        y = Q(0)
        for b in period:
            y = step(int(b), y)
        C = 16*y
        assert 0 < C <= 38 and C % 1 == 0
        if k == 2:
            assert C/(16-3**k) in (1, 2)
        else:
            assert k == 3 and 16-3**k < 0


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    graph = graph13()
    maps(graph)
    entrances(graph)
    pair(graph)
    assert 11*32+38 < 2**9
    for m in range(1, 65):
        x = m
        for _ in range(200):
            if x == 1:
                break
            x = (3*x+1)//2 if x % 2 else x//2
        assert x == 1
    print("Verified finite graph, formal affine identities and small starts.")


if __name__ == "__main__":
    main()
