"""Finite checks of the real-window and oriented annular identities.

No floating point evaluations or period cutoff. Run with Python 3.11+.
"""

from fractions import Fraction as F
from itertools import combinations
from math import comb


def v2(x):
    assert x != 0
    return (x & -x).bit_length() - 1


def advance(x, a, d):
    word = []
    for _ in range(d):
        z = 3 * x + a
        e = v2(z)
        word.append(e)
        x = z >> e
    return x, tuple(word)


def positive_gaps(d, b):
    for cuts in combinations(range(1, b), d - 1):
        edges = (0, *cuts, b)
        yield tuple(r - l for l, r in zip(edges, edges[1:]))


def cylindrical(word):
    """Return r (the input class), modulus, and V (the offset)."""
    v, b = F(0), 0
    for e in word:
        v = (3 * v + 1) / (1 << e)
        b += e
    M = 2 << b
    r = (int((1 - v) * (1 << b)) * pow(3, -len(word), M)) % M
    return r, M, v


def ball_checks(limit=12):
    tests = 0
    for d in range(1, 6):
        for b in range(d, limit + 1):
            # Exhaust just the clock shell D_d=b.
            records = set()
            for word in positive_gaps(d, b):
                r, M, v = cylindrical(word)
                assert r & 1 and advance(r, 1, d)[1] == word
                records.add(r)
                assert advance(-r, -1, d)[1] == word
                # A congruent input has the same gap word after twisting.
                for a in (-5, 1, 5):
                    s = a * r % M
                    for x in (s - M, s, s + M):
                        y, gaps = advance(x, a, d)
                        assert gaps == word
                        assert F(y, a) == v + F(x * 3**d, a * (1 << b))
                        if abs(x) < (1 << d):
                            assert (s < M // 2) == (x > 0)
                        tests += 1
                # At this word a rational tail density 1/(1+t)^2 suffices.
                # Integrate at each positive endpoint over [y,y+h].
                y = advance(r, 1, d)[0]
                for h in (F(1), F(3**d, 1 << (8 * d // 5))):
                    q = F(1 << b, 3**d)
                    lo, hi = (y - v) * q, (y + h - v) * q
                    weighted = F(3**d, 1 << b) * (
                        1 / (1 + lo) - 1 / (1 + hi)
                    ) / h
                    assert lo == r and hi == r + h * q
                    assert weighted == 1 / ((1 + r) * (1 + r + h * q))
            assert len(records) == comb(b - 1, d - 1)
            # Every twisted odds clock table is equimeasurable.
            for x in (1, 5, 17):
                M = 2 << b
                good = {x * pow(r, -1, M) % M for r in records}
                assert len(good) == comb(b - 1, d - 1)
                if b <= 8:
                    brute = {a for a in range(1, M, 2)
                             if sum(advance(x, a, d)[1]) == b}
                    assert good == brute
    return tests


def prefix_ones(x, a0, m):
    """First m shortcut parity bits for x/a0, including the start."""
    p = 0
    for _ in range(m):
        if x & 1:
            p += 1
            x = 3 * x + a0
        x //= 2
    return p


def tail(n, k):
    return F(sum(comb(n, i) for i in range(k + 1)), 1 << n)


def arc_checks():
    """Check multiplicities before inserting the real cosecant weights."""
    shells = points = 0
    for d in range(1, 4):
        labels = {}
        boundary = []
        for b in range(d, 4 * d + 1):
            labels[b] = []
            for word in positive_gaps(d, b):
                r, _, _ = cylindrical(word)
                labels[b].append(r)
                assert (r << (2 * d)) >= 1 << b
                if (r << (2 * d)) == 1 << b:
                    boundary.append(word)
        assert boundary == [(2,) * d]
        for t in range((3 * d + 1) // 2, 2 * d + 1):
            for m in range(1, d + 1):
                for a0 in (-5, -1, 1, 5):
                    for x in range(1, 1 << (4 * d - t), 2):
                        j = x.bit_length() - 1
                        k = d - prefix_ones(x, a0, m)
                        total = F(0)
                        for b in range(t + j + 1, 4 * d + 1):
                            count = sum((r * a0 - x) % (1 << m) == 0
                                        for r in labels[b])
                            assert count == comb(b - m, k)
                            total += F(count, 1 << (b + 1 - m))
                            shells += 1
                        assert total == (tail(t + j + 1 - m, k)
                                         - tail(4 * d + 1 - m, k))
                        points += 1
    return shells, points


def fourier_checks():
    """Check the labels and the squared Fourier weights symbolically."""
    rows = 0
    for d in range(1, 9):
        B = 8 * d // 5
        M = 1 << B
        # Exact floor of log2(3**d * (d+1)**2).
        J = min(B, (3**d * (d + 1)**2).bit_length() - 1)
        for L in sorted({B, J, d, (d + B) // 2}):
            chosen = set()
            labels = set()
            for r in range(1, 2 * M, 2):
                p = prefix_ones(r, 1, L + 1)
                j = sum(advance(r, 1, d)[1])
                assert (j <= L) == (p > d)
                assert prefix_ones(r - 2 * M, 1, L + 1) == p
                t, label = r, 0
                for _ in range(B + 1):
                    label = 2 * label + (t & 1)
                    t = (3 * t + 1 if t & 1 else t) // 2
                labels.add(label)
                if j <= L:
                    chosen.add(r)
                rows += 1
            assert len(labels) == M and min(labels) == M
            assert len(chosen) == (1 << (B - L)) * sum(
                comb(L, h) for h in range(d, L + 1))
            reflected = {-r % (2 * M) for r in chosen}
            assert len(chosen ^ reflected) == 2 * len(chosen - reflected)
            if M <= 128:
                for s in range(1, 2 * M, 2):
                    assert sum(s * pow(a, -1, 2 * M) % (2 * M) in chosen
                               for a in range(1, 2 * M, 2)) == len(chosen)
        # In Z[z]/(z**M+1) the product of 1-z and the M-term sum is 2.
        polynomial = [0] * M
        for j in range(M):
            polynomial[j] += 1
            polynomial[(j + 1) % M] += 1 if j + 1 == M else -1
        assert polynomial == [2] + [0] * (M - 1)
    return rows


def scaling_checks():
    """Test the two margins before logarithms. u denotes exp(2 lambda)."""
    for u in (F(3, 2), F(4), F(31, 7)):
        a = [F(1, 5), F(1, 2), F(3, 10)]
        support = [(0, 1, 0, 1, 1), (1, 0, 0, 0, 1), (1, 0, 1, 0, 0)]
        c = (1, 3, 2, 5, 4)
        # Plant a positive scaling solution and recover its row equations.
        z = [sum(x * u**p for x, p in zip(c, row)) for row in support]
        rho = [[a[j] * c[i] * u**p / z[j] for i, p in enumerate(row)]
               for j, row in enumerate(support)]
        b = list(map(sum, zip(*rho)))
        assert sum(b) == 1 and list(map(sum, rho)) == a
        factors = [x / y for x, y in zip(b, c)]
        for j, row in enumerate(support):
            s = [b[i] * u**p / factors[i] for i, p in enumerate(row)]
            assert [a[j] * x / sum(s) for x in s] == rho[j]
        # Equal row weights on a projection and its conjugate.
        for b in [(F(1, 5), F(1, 7), F(23, 70), F(23, 70)),
                  (0, 0, F(1, 2), F(1, 2)), (0, 1, 0, 0)]:
            assert sum(b) == 1
            weights = (1, u, (1 + u) / 2, (1 + u) / 2)
            table = [[F(b[i]) * u**p / (2 * weights[i])
                      for i, p in enumerate(row)]
                     for row in [(0, 1, 1, 0), (0, 1, 0, 1)]]
            assert list(map(sum, table)) == [F(1, 2)] * 2
            assert tuple(map(sum, zip(*table))) == b
    return "common comparison and conjugate scalings passed"


def increment_checks():
    tests = 0
    for d in range(1, 9):
        B = 8 * d // 5
        starts = [1, -1, 5, 17, -17, 187, 347]
        Q = 2 << B
        for x in starts:
            assert prefix_ones(3 * x, 3, B + 1) == prefix_ones(x, 1, B + 1)
            assert prefix_ones(-1, 3, B + 1) == 1
            if x != -1:
                gap = v2(x + 1)
                y = (x + 1) >> gap
                assert prefix_ones(x, 3, B + 1) == (
                    1 + prefix_ones(y, 1, max(B + 1 - gap, 0)))
            for a0 in (1, 5):
                previous = None
                for m in range(1, B + 2):
                    N = B + 1 - m
                    pm = prefix_ones(x, a0, m)
                    prob = 1 - tail(N, d - pm)
                    if B <= 8:
                        count = sum(prefix_ones(x, a, B + 1) > d
                                    for a in range(a0 % (1 << m), Q, 1 << m))
                        assert F(count, 1 << N) == prob
                    if previous is not None:
                        old = prefix_ones(x, a0, m - 1)
                        atom = F(comb(N, d - old), 1 << N) if old <= d else F(0)
                        assert prob - previous == (2 * (pm - old) - 1) * atom / 2
                        tests += 1
                    previous = prob
    return tests


def control_checks():
    # D_d may not be defined if the twisted start hits zero.
    assert 3 * (-1) + 3 == 0
    assert 100**5 < 2**8 * 33**5
    for m in range(1, 33, 2):
        assert advance(m, 1, 100)[0] == 1
    for root, a, k, s in [(1, 1, 1, 2), (-1, 1, 1, 1),
                          (187, 5, 17, 27), (347, 5, 17, 27)]:
        y = root
        seen = set()
        for _ in range(k):
            assert y not in seen
            seen.add(y)
            z, word = advance(y, a, k)
            assert z == y and sum(word) == s
            v, M, offset = cylindrical(word)
            assert v * a % M == y % M
            assert offset == F(y, a) * (1 - F(3**k, 1 << s))
            y = advance(y, a, 1)[0]
        if a == 5:
            assert 3**k < (1 << s) and 5 * s < 8 * k
    return "ordinary, negative and both period-17 controls passed"


if __name__ == "__main__":
    print("signed evaluations", ball_checks())
    print("arc shell and point counts", arc_checks())
    print("Fourier row tests", fourier_checks())
    print(scaling_checks())
    print("one-bit increments", increment_checks())
    print(control_checks())
