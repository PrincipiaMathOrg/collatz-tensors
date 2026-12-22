"""Replay the integral crossing and the controlled map in Paper 09.

Uses the exterior field identity in the crossing appendix of
OpenAI, Euclidean geometry in the asymptotic spectrum of tensors.
All energies in the code are doubled. No floating point or rank estimates.
"""

from collections import defaultdict
from functools import cache
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, gcd

from critical_bridges import direct


def energy(state):
    return 2 * sum(state) + len(state)


@cache
def states(bound, first=0):
    if bound < 0:
        return ()
    result = [()]
    for i in range(first, (bound + 1) // 2):
        for tail in states(bound - 2 * i - 1, i + 1):
            result.append((i,) + tail)
    return tuple(result)


@cache
def layer(e):
    return tuple(s for s in states(e) if energy(s) == e)


def parity(seq):
    return (-1)**sum(x > y for j, y in enumerate(seq) for x in seq[:j])


def det(matrix):
    ans = 0
    for perm in permutations(range(len(matrix))):
        z = parity(perm)
        for i, j in enumerate(perm):
            z *= matrix[i][j]
        ans += z
    return ans


@cache
def amplitude(index, out, inp):
    """Matrix coefficient of a normally ordered divided-derivative field."""
    # A creation can only contribute a final mode. A deletion must remove
    # an input mode. Use nonnegative indices for creators and -i-1 for
    # deletions so the two types of the same mode can occur together.
    modes = out + tuple(-i - 1 for i in inp)
    total = 0
    for term in permutations(modes, len(index)):
        coeff = 1
        for mode, order in zip(term, index):
            if mode >= 0:
                coeff *= comb(mode, order)
            else:
                coeff *= (-1)**order * comb(-mode - 1 + order, order)
        if not coeff:
            continue
        # Sort only the types, preserving the order within each type.
        coeff *= parity(tuple(d < 0 for d in term))
        current = set(inp)
        for op in reversed(sorted(term, key=lambda d: d < 0)):
            i = op if op >= 0 else -op - 1
            if (i in current) != (op < 0):
                break
            coeff *= (-1)**sum(w < i for w in current)
            current.symmetric_difference_update((i,))
        else:
            if current == set(out):
                power = sum(term) - sum(index)
                assert energy(out) - energy(inp) == 2 * power + energy(index)
                total += coeff
    return total


def gram(i, j):
    if len(i) != len(j):
        return 0
    return (-1)**(comb(len(i), 2) + sum(i)) * det(
        [[comb(u + v, u) for v in j] for u in i])


def pascal_back(i, j):
    if len(i) != len(j):
        return 0
    return (-1)**(sum(i) + sum(j)) * det(
        [[comb(u, v) for v in j] for u in i])


def inverse(xs):
    pi = {(i, j): pascal_back(i, j) for i in xs for j in xs}
    c = {(i, j): gram(i, j) for i in xs for j in xs}
    inv = {(i, j): (-1)**(comb(len(j), 2) + sum(j)) *
           sum(pi[k, i] * pi[k, j] for k in xs) for i in xs for j in xs}
    for i, j in product(xs, repeat=2):
        assert sum(inv[i, k] * c[k, j] for k in xs) == int(i == j)
    return inv


def blocks(i, j, out, inp, shift):
    """Extract z^(-shift-1) w^shift in the two orders."""
    if len(i) != len(j) or energy(out) != energy(inp):
        return 0, 0
    degree = (energy(i) + energy(j)) // 2 - 1
    first = second = 0
    for a in range(degree + 1):
        coeff = (-1)**a * comb(degree, a)
        jump = energy(j) + 2 * (shift - a)
        for mid in layer(energy(inp) + jump):
            first += coeff * amplitude(i, out, mid) * amplitude(j, mid, inp)
        for mid in layer(energy(inp) - jump):
            second -= ((-1)**len(i) * coeff * amplitude(j, out, mid)
                       * amplitude(i, mid, inp))
    return first, second


def rank(rows, binary=False):
    """Eliminate sparse rows over F2 or, using integer arithmetic, over Q."""
    pivots = {}
    for data in rows.values():
        row = {k: 1 for k, v in data.items() if v % 2} if binary else data
        while row:
            j = min(row)
            if j not in pivots:
                pivots[j] = row
                break
            old = pivots[j]
            if binary:
                row = dict.fromkeys(old.keys() ^ row.keys(), 1)
            else:
                temp = {k: old[j] * row.get(k, 0) - row[j] * old.get(k, 0)
                        for k in old.keys() | row.keys()}
                d = gcd(*temp.values())
                row = {k: v // d for k, v in temp.items() if v}
    return len(pivots)


def ranks(tensor, binary=False):
    result = []
    for swap in (False, True):
        rows = defaultdict(dict)
        for (a, b, c, d), v in tensor.items():
            if swap:
                c, d = d, c
            if v:
                rows[a, c][b, d] = v
        result.append(rank(rows, binary))
    return tuple(result)


def block_cost(parts, target, total_rank, binary):
    match = {a: b for a, b, c, d in target}
    assert len(set(match.values())) == len(match)
    n = defaultdict(int)
    for a, b, c, d in target:
        assert match[a] == b
        n[b] += 1
    blocks = defaultdict(lambda: defaultdict(dict))
    for (a, b, c, d), v in parts[0].items():
        if v and match[a] != b:
            blocks[match[a], b][c][d] = v
    m = {pair: rank(rows, binary) for pair, rows in blocks.items()}
    cost = sum(m.values())
    size = sum(n.values())
    assert size**2 <= total_rank * (size + 2 * cost)
    # The row bound for two trial vectors. This uses only rational arithmetic.
    for v in (dict.fromkeys(n, 1), dict(zip(n, range(1, len(n) + 1)))):
        denominator = {i: v[i] * n[i] for i in n}
        for (i, j), r in m.items():
            denominator[i] += 2 * r * v[j]
        assert sum(Fraction(n[i]**2 * v[i], denominator[i])
                   for i in n) <= total_rank
    return cost


def check(parts, target, sharp=False):
    total = {k: sum(t.get(k, 0) for t in parts)
             for k in parts[0].keys() | parts[1].keys()}
    assert {k: v for k, v in total.items() if v} == target
    count = len(target)
    squares = sum(v * v for t in parts for v in t.values())
    assert squares == count - 2 * sum(v * parts[1].get(k, 0)
                                     for k, v in parts[0].items())
    data = []
    for binary in (False, True):
        assert ranks(target, binary) == (count, count)
        r = [ranks(t, binary) for t in parts]
        total_rank = r[0][0] + r[1][1]
        cost = block_cost(parts, target, total_rank, binary)
        if not binary:
            assert total_rank * squares >= count**2
        if sharp:
            assert total_rank * (count + 2 * cost) == count**2
            assert squares == count + 2 * cost
        data.append((total_rank, cost))
    return count, data, squares


def ordinary_modes(m):
    k = m // 2
    subsets = tuple(combinations(range(m), k))
    parts = [dict(), dict()]
    target = {}
    for i, j, state in product(range(m), range(m), subsets):
        if i == j:
            target[i, i, state, state] = 1
        for t, operations in enumerate(((j, -i-1), (-i-1, j))):
            vec = set(state)
            sign = 1
            for op in operations:
                u = op if op >= 0 else -op - 1
                if (u in vec) != (op < 0):
                    break
                sign *= (-1)**sum(x < u for x in vec)
                vec.symmetric_difference_update((u,))
            else:
                parts[t][i, j, tuple(sorted(vec)), state] = sign
    size, data, squares = check(parts, target, True)
    assert data == [(2 * comb(m, k + 1), k * k * comb(m, k))] * 2
    print("sharp example, m, size, (R,M) over Q and F2, squared cost:",
          m, size, data, squares)


def crossing(h, e, shift):
    xs = states(h)[1:]
    ys = tuple(sorted(states(e), key=lambda s: (-len(layer(energy(s))), s)))
    inv = inverse(xs)
    parts = [defaultdict(int), defaultdict(int)]
    for b, c, d in product(range(len(xs)), range(len(ys)), range(len(ys))):
        if energy(ys[c]) != energy(ys[d]):
            continue
        for i in xs:
            if len(xs[b]) != len(i):
                continue
            pair = blocks(i, xs[b], ys[c], ys[d], shift)
            assert sum(pair) == gram(i, xs[b]) * (c == d)
            for a, x in enumerate(xs):
                factor = inv[x, i]
                if factor:
                    for part, v in zip(parts, pair):
                        if v:
                            part[a, b, c, d] += factor * v
    target = {(i, i, j, j): 1 for i in range(len(xs)) for j in range(len(ys))}
    result = check(parts, target)
    print("shift, size, (R,M) over Q and F2, squared cost:", shift, *result)
    return parts, len(xs), len(ys)


def controlled(n, q, p, t, data):
    parts, dx, dy = data
    all_rows, words = direct(n, q, p)
    groups = defaultdict(dict)
    target = {}
    for u, word in words.items():
        x, z = word[:t], word[t:]
        a, c = u % 2**t, u // 2**t
        groups[sum(x), all_rows[u][1]][x, z] = (a, c)
        target[a, x, c, z] = 1
    result = [defaultdict(int), defaultdict(int)]
    for placed in groups.values():
        xs = sorted({x for x, z in placed})
        ys = sorted({z for x, z in placed})
        assert len(xs) <= dx and len(ys) <= dy
        for out, block in zip(result, parts):
            for (a, b, c, d), v in block.items():
                if max(a, b) >= len(xs) or max(c, d) >= len(ys):
                    continue
                key = xs[a], ys[c]
                if key in placed:
                    lo, hi = placed[key]
                    out[lo, xs[b], hi, ys[d]] += v
    assert len(target) == len(words) > 0
    print("physical n,q,p,t, size, (R,M) over Q and F2, squared cost:",
          n, q, p, t, *check(result, target))


if __name__ == "__main__":
    for m in (2, 4, 6, 8):
        ordinary_modes(m)
    for shift in (-2, 0, 2):
        data = crossing(9, 9, shift)
        controlled(5, 5, 8, 4, data)
        controlled(8, 1, 19, 7, data)
    print("Shifted crossing and physical labels checked over the integers.")
