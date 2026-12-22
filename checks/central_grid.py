"""Small exact checks of the central word tests in Paper 09.

All counts are integers. Nothing in this file is an asymptotic estimate.
Run from the repository root with python -B checks/central_grid.py.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb


def v2(x):
    assert x > 0
    return (x & -x).bit_length()-1


def bits(n, a):
    """First n shortcut departures, lowest bit first."""
    result = 0
    for i in range(n):
        if a & 1:
            result += 1 << i
            a = 3*a + 1
        a //= 2
    return result


def initial(n, w):
    """The inverse word formula, avoiding forward recursion."""
    a, inv, modulus = 0, 1, 1 << n
    for i in range(n):
        if (w >> i) & 1:
            inv = (inv * pow(3, -1, modulus)) % modulus
            a -= inv << i
    return a % modulus


def from_grid(n, q, u):
    """The exact first n gaps and the odd terminal numerator."""
    s = 0
    v = u
    for m in range(n-1, -1, -1):
        a = v + q*3**m
        d = v2(a)
        assert d > 0
        v = a >> d
        s += d
    return v, s


def from_clock(n, q, v, s):
    """Count exact gap words ending at v/q of clock s, from the real seed."""
    out = 0
    for cuts in combinations(range(1, s), n-1):
        b = sum(3**(n-1-j) * 2**i for j, i in enumerate((0,)+cuts))
        u = (1 << s)*v - q*b
        if 0 < u <= q*3**n:
            assert u % 2 and from_grid(n, q, u) == (v, s)
            out += 1
    return out


def post(q, v, r):
    """Odd count and last bit after the prescribed denominator is cleared."""
    total = 0
    while r >= 0:
        if r == 0:
            return total, v & 1
        if v & 1:
            v = 3*v + q
            total += 1
        v //= 2
        r -= 1
    raise ValueError("negative time")


def arithmetic(n, q=1):
    D, M = q*3**n, 4**n
    words = Counter()
    joint = Counter()
    terminal_bit = before = after = 0
    for u in range(1, D+1, 2):
        z = u*pow(D, -1, 2*M) % (2*M)
        w = bits(2*n+1, z)
        x, s = from_grid(n, q, u)
        joint[x, s] += 1
        k, bit = (w % M).bit_count(), w // M
        words[k] += 1
        terminal_bit += bit
        assert initial(2*n+1, w)*D % (2*M) == u % (2*M)
        if s > 2*n:
            assert k <= n
            before += bit
        else:
            extra, check = post(q, x, 2*n-s)
            assert k == n + extra and check == bit
            after += check
        if n <= 7 and q == 1:
            assert bits(2*n+1, z ^ M) == w ^ M
    assert terminal_bit == before + after
    assert sum(joint.values()) == sum(words.values()) == (D+1)//2
    if 1 <= n <= 5 and q == 1:
        for (v, s), a in joint.items():
            assert from_clock(n, q, v, s) == a
    return words, joint, (before, after)


def select(n):
    M = 4**n
    D = 3**n
    sel = Counter()
    all_odd = Counter()
    for w in range(1, M, 2):
        a = initial(2*n, w)
        assert bits(2*n, a) == w
        k = w.bit_count()
        all_odd[k] += 1
        if a*D % M <= D:
            sel[k] += 1
            if 2*D < M:
                partner = w ^ (M//2)
                assert initial(2*n, partner)*D % M > D
    assert all(all_odd[k] == comb(2*n-1, k-1) for k in range(1, 2*n+1))
    return sel


def kernel(j, s):
    if j == 0:
        return Fraction(s == 0)
    return Fraction(comb(s-1, j-1), 1 << s) if s >= j else Fraction(0)


def replay(grid, q):
    """Reconstruct P_n by convolving each difference with independent clocks."""
    limit = 18
    diffs = []
    for n, joint in enumerate(grid):
        mass = Fraction(2, q*3**n)
        table = {key: mass*x for key, x in joint.items()}
        assert sum(table.values()) == 1+mass/2
        change = Counter(table)
        if n:
            for (v, t), x in prev.items():
                for i in range(1, limit-t+1):
                    change[v, t+i] -= x*kernel(1, i)
        diffs.append(change)
        rebuilt = Counter()
        for j, source in enumerate(diffs):
            for (v, t), x in source.items():
                for s in range(t, limit+1):
                    rebuilt[v, s] += kernel(n-j, s-t)*x
        assert {k: a for k, a in rebuilt.items() if a} == {
            k: a for k, a in table.items() if k[1] <= limit}
        prev = table


def control():
    cycle = [17, 41, 77, 131, 53, 95, 79, 67, 29, 59, 13, 35]
    def step(v):
        a = 3*v + 31
        return a >> v2(a)
    assert list(map(step, cycle)) == cycle[1:] + cycle[:1]
    assert sum(v2(3*x+31) for x in cycle) == 23
    for x in range(1, 41, 2):
        if x == 31:
            assert step(x) == x
            continue
        v = x
        for _ in range(20):
            if v in cycle:
                break
            v = step(v)
        assert v in cycle
    assert 154**12 < 2**23 * 41**12
    assert Fraction(1, 31) + Fraction(30, 31)*Fraction(23, 24) == Fraction(119, 124)


def main():
    control()
    for q, depth in [(1, 9), (31, 4)]:
        grid = []
        for n in range(depth+1):
            words, joint, split = arithmetic(n, q)
            grid.append(joint)
            if n == 0 or q != 1:
                continue
            assert words == select(n)
            if n == 2:
                assert words == {2: 2, 3: 2, 4: 1}
            if n == 9:
                assert [words[i] for i in (11, 12, 13)] == [1755, 464, 625]
            k = n + n.bit_length() - 1
            ratio = Fraction(words[k]*4**n, (3**n+1)*comb(2*n-1, k-1))
            print("n", n, "k", k, "ratio", ratio, "last ones before/after", split)
        replay(grid[:6], q)
    print("Central word counts, rational clocks, signed sources and 31 control passed.")


if __name__ == "__main__":
    main()
