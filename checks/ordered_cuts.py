"""Small exact checks for the ordered cuts and alternation tests in Paper 07.

These controls are not a search for a cycle or a certificate of the uniform
bounds.  In particular the separating examples have rational states.
"""

from itertools import combinations, product
from math import comb


def ceil_log(a, b=1):
    """The least nonnegative m with b * 2**m >= a, for a >= b > 0."""
    assert a >= b > 0
    return ((a - 1) // b).bit_length()


def gap_sets(bits):
    out = []
    for bit in (0, 1):
        ids = [i for i, t in enumerate(bits * 2) if t == bit]
        out.append(sorted(set(v - u - 1 for u, v in zip(ids, ids[1:]))))
    return out


def formal_states(bits):
    """Return the denominator and state numerators in a rational lap."""
    s, k = len(bits), sum(bits)
    d = (1 << s) - 3**k
    assert d > 0
    c = 0
    for t, e in enumerate(bits):
        if e:
            c = 3*c + (1 << t)
    out = []
    for e in bits:
        out.append(c)
        total = 3**e * c + e*d
        assert total % 2 == 0
        c = total // 2
    assert c == out[0]
    return d, out


def semigroup(j):
    k = 2**j
    s = (3**k).bit_length() + 1
    s += int(s % 2 == 0)
    assert 2 * 3**k < 2**s < 8 * 3**k
    length = s - k
    w = (2*length - k) // 4
    a = k - length + 2*w
    q = 2*((5*s + 2*(j+1)**2 - 1) // (2*(j+1)**2))
    assert 0 < q < 2*w < a < length < k

    def member(z):
        return z == 0 or z >= (a if z % 2 else q)

    h, bits = [], []
    x = 0
    for _ in range(s):
        assert member(x) and not member(x - s)
        h.append(x)
        bit = int(member(x - length))
        bits.append(bit)
        x += k - s*bit
    assert x == 0 and sum(bits) == k and max(h) < s+a
    assert min(h[1:]) == q
    r = (q * pow(k, -1, s)) % s
    assert max(h[(i+r) % s] - h[i] for i in range(s)) == q
    assert all(len(g) >= 3 for g in gap_sets(bits))

    d, nums = formal_states(bits)
    n = (s+q-1) // q
    m = ceil_log(q << s, d)
    # Every shift has excess >= q, so this passes the triangular bound
    # for the largest number of cuts and the smallest reading length.
    assert n <= 1 + comb(m+1, 2)
    cut = h.index(max(h))
    phases = [(cut - b*r) % s for b in range(n)]
    assert all(h[t] == max(h) - b*q for b, t in enumerate(phases))
    counts = [0] * n
    area = 0
    for i in range(m):
        counts = [u + bits[(t+i) % s] for u, t in zip(counts, phases)]
        assert counts == sorted(counts, reverse=True)
        area += counts[0] - counts[-1]
    assert area <= 2*m < n-1
    assert 189 * min(nums) > k*d and min(nums) % d
    return k, s, r, w, a, q, gap_sets(bits), n, m, area, min(nums)//d


def check_shifts():
    checked = 0
    for s in range(3, 12):
        for b in product((0, 1), repeat=s):
            k = sum(b)
            if not 3**k < 2**s < 4**k:
                continue
            if any(b >= b[i:] + b[:i] for i in range(1, s)):
                continue
            d, nums = formal_states(b)
            cumulative = [0]
            for bit in b*4:
                cumulative.append(cumulative[-1] + bit)

            def p(i, n):
                return cumulative[s + i + n] - cumulative[s + i]

            h = [k*i - s*cumulative[i] for i in range(s)]
            for i in range(s):
                assert d + 2*nums[i] == sum(
                    (1 << j) * 3**(k-p(i, j+1)) for j in range(s))
            for r in range(1, s):
                lower = min(p(i, r) for i in range(s))
                excess = k*r - s*lower
                defect = [p(i, r) - lower for i in range(s)]
                assert excess == sum(defect) > 0
                n = (s+excess-1)//excess
                for t in range(s):
                    if h[t] != max(h):
                        continue
                    phases = [(t-i*r) % s for i in range(n)]
                    for j, i in enumerate(phases):
                        assert h[i] == h[t] - j*excess
                        assert nums[i] < k << s
                        if not j:
                            continue
                        z = phases[j-1]
                        assert z == (i+r) % s and defect[i] == 0
                        assert all(p(z, a) - p(i, a) == defect[(i+a) % s]
                                   for a in range(-s, s+1))
                        assert 0 < nums[i] - nums[z] < min(k, excess) << s
                        for a in range(1, k+1):
                            assert next(m for m in range(1, s+1)
                                        if -p(i, -m) == a) <= next(
                                            m for m in range(1, s+1)
                                            if -p(z, -m) == a)
                    checked += 1
    return checked


def row(bits):
    counts = []
    cells = []
    p = 0
    for n, bit in enumerate(bits, 1):
        p += bit
        counts.append(p)
        cells.extend((a, n+1-a) for a in range(1, p+1))
    return tuple(counts), frozenset(cells)


def changes(a, b):
    signs = [x > y for x, y in zip(a, b) if x != y]
    return sum(x != y for x, y in zip(signs, signs[1:]))


def check_thresholds():
    # Test the threshold dictionary and the combinatorial counting step.
    for m in range(1, 9):
        rows = [row(b) for b in product((0, 1), repeat=m)]
        assert len({x[1] for x in rows}) == 2**m
        for j in range(1, (m+1)//2 + 1):
            for seq in combinations(range(1, m+2), 2*j):
                query = [(seq[t], m+2-seq[-1-t]) for t in range(j)]
                assert len({tuple(x in bits for x in query)
                            for _, bits in rows}) == 2**j
        assert sum(comb(m+1, 2*j) for j in range(m+2)) == 2**m
    for q, m in ((0, 4), (1, 3), (2, 2), (3, 1)):
        # Every subfamily of the sixteen possible bilateral observations.
        rows = []
        for b in product((0, 1), repeat=q+m):
            past, future = row(b[:q])[0], row(b[q:])[0]
            rows.append(tuple(-x for x in past[::-1]) + future)
        edge = [[changes(a, b) for b in rows] for a in rows]
        caps = [sum(comb(q+1, 2*j) * comb(m+1, 2*k)
                    for j in range(d+2) for k in range(d+2-j))
                for d in range(q+m+1)]
        for r in range(1, len(rows)+1):
            for sub in combinations(range(len(rows)), r):
                d = max((edge[i][j] for i, j in combinations(sub, 2)),
                        default=0)
                assert r <= caps[d]


def run(x, n):
    path, bits = [x], []
    for _ in range(n):
        bit = x % 2
        bits.append(bit)
        x = (3*x+1)//2 if bit else x//2
        path.append(x)
    return path, bits


def check_paths():
    for m in range(1, 9):
        starts = []
        for x in range(2**(m-1), 2**m):
            states, bits = run(x, m)
            starts.append((states, row(bits)[0]))
        for (a, p), (b, q) in combinations(starts, 2):
            for i, (u, v) in enumerate(zip(p, q), 1):
                if u > v:
                    assert 8*a[i] > 9*b[i]
                elif v > u:
                    assert 8*b[i] > 9*a[i]
    tested = 0
    for x in range(1, 4097):
        a = x.bit_length()
        n = 4*a + 4
        states, bits = run(x, 9*a + 10)
        if len(set(states[:-1])) < len(bits):
            continue
        tested += 1
        for k in range(1, n+2):
            lists = [[], []]
            for i in range(len(bits)-k+1):
                lists[bits[i]].append(sum(bits[i:i+k]))
            if all(lists) and max(lists[0]) > min(lists[1]):
                break
        else:
            raise AssertionError(x)
    assert tested > 0
    return tested


if __name__ == "__main__":
    assert semigroup(11) == (2048, 3249, 1596, 88, 1023, 114,
                             [[0, 1, 2], [0, 1, 2]], 29, 8, 6, 205)
    for j in (12, 13):
        semigroup(j)
    print("Three separating words verified.")
    print("Rational lap shift tests:", check_shifts())
    check_thresholds()
    print("All four-bit threshold subfamilies passed.")
    print("Long simple segments tested:", check_paths())
