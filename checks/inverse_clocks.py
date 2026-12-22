"""Exact finite checks for the inverse clocks in Paper 12. Standard library only.

The universal estimates and the Collatz conjecture are not decided by these tests.
"""

from fractions import Fraction
from itertools import permutations, product


def period(r):
    return 2*3**(r-1)


def units(r):
    return [i for i in range(3**r) if i % 3]


def odd_step(u, b):
    v = 3*u+b
    p = v & -v
    return v//p, p.bit_length()-1


def control(y, b, k, label):
    """At y/b with odd numerator, inspect the full allowed interval of starts."""
    h = 1
    while 2*3**h < k:
        h += 1
    starts = [u for u in range(1, y+b*k, 2)
              if abs(u-y) < b*k and (u-label) % 3**h == 0]
    hits = []
    for x in starts:
        v, gaps = x, []
        for r in range(1, 3*k-1):
            v, d = odd_step(v, b)
            gaps.append(d)
            if v == y and 3*y*2**sum(gaps) <= (3*y+b*r)*3**r:
                if all(2**sum(gaps[-i:]) > 3**i for i in range(1, r+1)):
                    hits.append((x, r, sum(gaps)))
    return starts, hits


def controls():
    assert control(23, 1, 35, 31) == ([31], [(31, 35, 56)])
    assert control(347, 5, 17, 347) == (
        list(range(275, 420, 18)), [(347, 17, 27), (347, 34, 54)])
    x = 23
    for _ in range(30):
        x, _ = odd_step(x, 1)
    assert x == 1


def amplified():
    """Use a nonintegral positive lap, including out-of-range queries."""
    y, b, k, n = 347, 5, 17, 3
    u, gaps, visited = y, [], []
    for _ in range(k):
        visited.append(u)
        u, d = odd_step(u, b)
        gaps.append(d)
    assert len(set(visited)) == k and min(visited) == y == u
    assert sum(gaps) == 27
    m, r = sum(gaps)-k, k*n
    f, e = [0], 0
    for d in gaps[::-1]*n:
        e += d-1
        f.append(f[-1]+e)
    assert e == n*m

    def level(s):
        if s < 0:
            return 0
        if s > r:
            return f[-1]+(s-r)*(n*m+1)
        return f[s]

    outside = False
    for letters in [(0, 1, 2), (0, 1, k-1)]:
        for a, b0, c in product(permutations(letters), repeat=3):
            delta = k*m*n*(n*n-1)//6-(n-1)*level(r)
            cost = 0
            for j in range(1, n):
                shift = sum(a[:j])+sum(b0[:j])-2*sum(c[:j])
                s = j*k+shift
                outside |= not 0 <= s <= r
                cost += abs(shift)
                delta += 2*level(s)-(2*j*m+1)*shift
            assert delta >= cost
            assert (delta == 0) == (a == b0 == c)
    assert outside


def eliminate(rows, modulus):
    """Pivot on 3-adic units and return residual rows with those columns zero."""
    a = [[x % modulus for x in row] for row in rows]
    p = 0
    for j in range(len(a[0])):
        q = next((i for i in range(p, len(a)) if a[i][j] % 3), None)
        if q is None:
            continue
        a[p], a[q] = a[q], a[p]
        u = pow(a[p][j], -1, modulus)
        a[p] = [x*u % modulus for x in a[p]]
        for i in range(p+1, len(a)):
            if a[i][j]:
                a[i] = [(x-y*a[i][j]) % modulus for x, y in zip(a[i], a[p])]
        p += 1
    return p, a[p:]


def smith01(rows):
    units3, rem = eliminate(rows, 9)
    assert all(x % 3 == 0 for row in rem for x in row)
    ones = eliminate([[x//3 for x in row] for row in rem], 3)[0] if rem else 0
    return units3, ones


def one_block(r, h, f, last_clock):
    """Apply r legal gaps to f mod 3^h, as vectors indexed by all output clocks."""
    values = [f]+[[0]*3**(h+i) for i in range(1, r+1)]
    cols = []
    for _ in range(last_clock):
        for i in range(r, 0, -1):
            row, parent = values[i], values[i-1]
            values[i] = [
                row[2*y % len(row)] +
                (parent[((2*y-1)//3) % len(parent)] if y % 3 == 2 else 0)
                for y in range(len(row))]
        values[0] = [0]*len(f)
        cols.append(values[-1])
    return cols


def clock_matrices():
    for r in range(1, 5):
        length = period(r)
        size = 3**r
        cols = one_block(r, 0, [1], r+2*length)
        rows = [[col[y] for col in cols[r-1:r-1+length]] for y in units(r)]
        assert smith01(rows) == (length, 0)
        if r == 1:
            continue
        step, b = length//3, length//6
        prev = one_block(r-1, 0, [1], len(cols))
        cumulative = [0]*(size//3)
        signed = []
        for col, lower in zip(cols, prev):
            signed.append([3*col[y]-cumulative[y % (size//3)] for y in range(size)])
            cumulative = [x+y for x, y in zip(cumulative, lower)]
        assert signed[length:] == signed[:-length]
        assert all(not any(c) for c in signed[:r-1])
        rows = [[col[y] for col in signed[r-1:r-1+length]] for y in units(r)]
        assert smith01(rows) == (step, step)
        assert eliminate([row[:step] for row in rows], 3)[0] == step
        diff = [[row[j]-row[j-step] for j in range(length)] for row in rows]
        by_y = dict(zip(units(r), diff))
        assert all(by_y[y][j] == by_y[(y*2**j) % size][0]
                   for y in by_y for j in range(length))
        assert smith01(diff) == (r-1, 4*b-r+1)

    for u, v in [(1, 1), (1, 2), (2, 1), (2, 2)]:
        cols = []
        for f in one_block(v, 0, [1], v+period(v)-1)[v-1:]:
            cols.extend(one_block(u, v, f, u+period(u+1)-1)[u-1:])
        rows = [[col[y] for col in cols] for y in units(u+v)]
        assert eliminate(rows, 3)[0] == period(u+v)


def weighted(k, f):
    """One exact geometric summation for 9 R_{1/4} from k to k+1 trits."""
    m, length = 3**k, period(k+1)
    out = [Fraction(0)]*(3*m)
    for y in units(k+1):
        a, value = y, Fraction(0)
        for _ in range(length):
            a = (2*a) % (3*m)
            value *= 4
            if a % 3 == 1:
                value += f[(a-1)//3]
        out[y] = 9*value/(4**length-1)
    return out


def at_least(x, r):
    if not x:
        return True
    return (x * Fraction(3)**(-r)).denominator % 3 != 0


def probes():
    eta = [[Fraction(1)]]
    for r in range(1, 5):
        eta.append(weighted(r-1, eta[-1]))
        assert all(at_least(eta[r][y]-6, 2) for y in units(r))
        assert all(at_least(eta[r][y]-eta[r-1][y % 3**(r-1)], 2*r-2)
                   for y in units(r))
    for h in range(1, 4):
        for t in range(3**h):
            f = [Fraction(j == t) for j in range(3**h)]
            for r in range(1, 5-h):
                f = weighted(h+r-1, f)
                for y in units(h+r):
                    assert at_least(3**h*f[y]-eta[r][y % 3**r], 2*r)
                    assert at_least(f[y], 1-h) and not at_least(f[y], 2-h)


if __name__ == "__main__":
    controls()
    amplified()
    clock_matrices()
    probes()
    print("Inverse clock controls, diagonal, local ranks and weighted probes passed.")
