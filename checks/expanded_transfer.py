"""Exact finite lemmas for the enlarged 34-vertex Collatz transfer graph.

Standalone Python 3.10+, standard library only. Coefficients of (a*x+b)/216
are the states. All affine comparisons are symbolic on the ray x >= 65.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product


TABLE = """
010101 249 -33 101010/1 101011/0
010110 249 21 101101/1
011010 249 6 110101/1
011011 83 -34 110111/1
011101 249 87 111011/1
101010 249 -66 010101/0
101011 83 -58 010110/1
101101 249 15 011010/1 011011/0
101110 249 69 011101/1
110101 747 117 101010/0
110110 747 279 101101/0
110111 249 57 101110/1
111011 249 114 110110/1 110111/0
"""
ROWS = [line.split() for line in TABLE.strip().splitlines()]
OLD = {word: (int(a), int(b)) for word, a, b, *rest in ROWS}
RATE = Q(127, 64)


def closure(graph, seeds):
    keep = set(seeds)
    while True:
        nxt = keep | {v for u in keep for v in graph[u]}
        if nxt == keep:
            return keep
        keep = nxt


def expanded():
    pool = set(OLD.values()) | set(product((83, 249, 747), range(-96, 97)))
    forward, backward, edges = ({u: set() for u in pool} for _ in range(3))
    for u in pool:
        a, b = u
        assert a > 0 and a*65+b > 432
        e = b % 2
        for f in (0, 1):
            A, rem = divmod(a*3**f, 3**e)
            if rem:
                continue
            B, rem = divmod(b*3**f + 216*f - A*e, 2)
            v = A, B
            if rem or v not in pool:
                continue
            assert A*3**e == 3**f*a and A*e+2*B == 3**f*b+216*f
            edges[u].add((v, f))
            forward[u].add(v)
            backward[v].add(u)
    keep = closure(forward, OLD.values()) & closure(backward, OLD.values())
    graph = {u: {(v, f) for v, f in edges[u] if v in keep} for u in keep}
    assert (len(graph), sum(map(len, graph.values()))) == (34, 43)
    for word, _, _, *outs in ROWS:
        u = OLD[word]
        assert u[1] % 2 == int(word[3])
        for edge in outs:
            dest, f = edge.split("/")
            assert (OLD[dest], int(f)) in graph[u]
    return graph


def test_entrances(graph):
    """For each nine-edge walk beginning 11, exhibit one symbolic option."""
    rows = Counter()

    def visit(u, bits, A, B, options):
        a, b = u
        t = len(bits)
        if t > 0 and A <= 1 and A*65+B < 65:
            options = options + [("X", t)]
        C, D = a*A/216, (a*B+b)/216
        if t > 0 and (C.denominator*D.denominator) % 3 != 0:
            assert all(n & (n-1) == 0 for n in (C.denominator, D.denominator))
            if C <= RATE and C*65+D < RATE*65:
                options = options + [("Y", t)]
        if t == 9:
            assert bits[:2] == "11" and options, (u, bits)
            rows[options[0]] += 1
            return
        e = b % 2
        if t < 2 and e != 1:
            return
        for v, f in graph[u]:
            visit(v, bits+str(e), 3**e*A/2, (3**e*B+e)/2, options)

    for u in graph:
        visit(u, "", Q(1), Q(0), [])
    print("Nine-edge walks starting 11", sum(rows.values()), sorted(rows.items()))
    assert rows == {("X", 4): 3, ("Y", 3): 32, ("Y", 4): 16, ("Y", 6): 1,
                    ("Y", 8): 2, ("Y", 9): 2}


def test_pair(graph):
    p = {(u, a): {(v, b) for v, f in graph[u] if f == a[1] % 2 for b, _ in graph[a]}
         for u, a in product(graph, graph)}
    counts = [len(p)]
    while True:
        keep = {u for u in p if p[u]}
        if len(keep) == len(p):
            break
        p = {u: p[u] & keep for u in keep}
        counts.append(len(p))
    assert counts == [1156, 743, 488, 313, 234, 177, 142, 115, 99, 90, 81, 75, 70, 69]
    assert all(len(v) == 1 for v in p.values())
    periods = {s[i:] + s[:i] for s in ("01", "1110", "100000", "110000")
               for i in range(len(s))}
    found = set()
    for origin in p:
        u = origin
        ones = 0
        for _ in range(13):
            ones += u[0][1] % 2
            u, = p[u]
        assert ones <= 10
        start = u
        word, b = "", Q(0)
        for _ in range(6):
            e = u[0][1] % 2
            word += str(e)
            b = (b*3**e+e)/2
            u, = p[u]
            if u == start:
                break
        assert u == start and word in periods
        found.add(word)
        F = 2**len(word) - 3**word.count("1")
        C = 2**len(word)*b
        assert C.denominator == 1 and F != 0 and C/F <= 2
        assert abs(F) < 64 and abs(65*F-C) < 64*65
    assert found == periods
    print("Pair deletion", counts, "distinct cycle words", len(found))
    assert Q(3*65+1,4*65) == Q(49,65) and RATE*Q(49,65)**3 < 1
    assert (216*RATE + Q(96, 65))/83 < 6
    assert 3**10 < 8*2**13 and Q(3, 2)**13 < 195
    assert 8*6*65+195 < 64*65

    # At the first unskipped output, the second input must start 11.
    cases = Counter()
    for origin in p:
        successor, = p[origin]
        if origin[1][1] % 2 != 1 or successor[1][1] % 2 != 1:
            continue
        word = ""
        u = origin
        first = {}
        while u not in first:
            first[u] = len(word)
            word += str(u[0][1] % 2)
            u, = p[u]
        transient, period = word[:first[u]], word[first[u]:]
        assert len(word) <= 10 and period in periods
        A, B = Q(1), Q(0)
        for c in transient:
            A, B = 3**int(c)*A/2, (3**int(c)*B+int(c))/2
        assert A <= 2 and B <= 2
        cases[transient, period] += 1
    assert sum(cases.values()) == 9
    print("Stable pairs with second input 11", sorted(cases.items()))
    assert 64*13 < 2**10 and 52-3-15-13-10+1 == 12


def parity_residue(word):
    x, y, k = 0, 0, 0
    for j, char in enumerate(word):
        e = int(char)
        if y % 2 != e:
            x += 2**j
            y += 3**k
        assert y % 2 == e
        y = (3**e*y+e)//2
        k += e
    y = x
    for char in word:
        assert y % 2 == int(char)
        y = (3**int(char)*y+int(char))//2
    return x


def continuation(graph):
    bridge = [(249, 75), (83, -4), (249, 102), (249, 51),
              (83, -16), (83, -8), (249, 96)]
    assert bridge[0] in graph and bridge[-1] in graph
    positions = set(graph)
    for (a, b), (A, B), e, f in zip(bridge, bridge[1:], map(int, "100100"),
                                    map(int, "010001")):
        assert a > 0 and 65*a+b > 432
        assert A*3**e == a*3**f and A*e+2*B == b*3**f+216*f
        positions = {v for u in positions if u[1] % 2 == e for v, _ in graph[u]}
    assert not positions


def crt_control(graph):
    loop = [OLD[v] for v in ("110111", "101110", "011101", "111011")]
    entry = [OLD[v] for v in ("110110", "101101")]
    extra = [(249, 6), (249, 3), (83, -40), (249, 48), (249, 24), (249, 12)]
    for coeff, r0, path in [
        (28, 1, entry+[OLD["011011"]]+loop*16),
        (76, 2, entry+extra*11),
    ]:
        vertices = loop*2 + path
        assert all(any(v == z for z, _ in graph[u]) for u, v in zip(vertices, vertices[1:]))
        word = "".join(str(u[1] % 2) for u in vertices)
        assert word[:8] == "11101110"
        tail = word[8:68]
        assert len(tail) == 60
        assert ("00" in tail) == (coeff == 76)
        residue = parity_residue(tail)
        assert (11*residue+19-coeff) % 32 == 0
        assert coeff % 8 == 4 and coeff % 3 == 1
        assert (coeff*16**r0-19) % 11 == 0 and pow(16, 5, 11) == 1
        print("CRT coefficient, 60-bit residue", coeff, residue)


def reverse_control():
    """The small arithmetic facts for the repeated 1110 obstruction."""
    cycle = (19, 23, 29, 38)

    def signed_step(x):
        return (3*x-11)//2 if x % 2 else x//2

    assert tuple(map(signed_step, cycle)) == cycle[1:]+cycle[:1]
    incoming = []
    for n in range(1, 39):
        if n in cycle:
            continue
        x, seen = n, set()
        while x > 0 and x not in cycle and x not in seen:
            seen.add(x)
            x = signed_step(x)
        if x in cycle:
            incoming.append((n, x))
    assert incoming == [(27, 23), (35, 23)]
    for t, b in enumerate(cycle):
        assert b**3 <= 19**3 * 2**t
    assert 2*27**3 < 35**3
    assert 3**3 > 2**4 and 3**2 > 2**3


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    g = expanded()
    test_entrances(g)
    test_pair(g)
    continuation(g)
    crt_control(g)
    reverse_control()
