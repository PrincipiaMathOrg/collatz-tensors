"""Exact checks for crossings.md. Python 3.10+."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod


def shortcut(x):
    return (3*x + 1)//2 if x % 2 else x//2


def pivots(rows, binary=False):
    """Independent columns by elimination over F2 or Q."""
    basis = {}
    for raw in rows:
        row = [x % 2 for x in raw] if binary else list(map(Fraction, raw))
        for j in range(len(row)):
            val = row[j]
            if not val:
                continue
            if j not in basis:
                basis[j] = row if binary else [x/val for x in row]
                break
            if binary:
                row = [x ^ y for x, y in zip(row, basis[j])]
            else:
                row = [x-val*y for x, y in zip(row, basis[j])]
    return sorted(basis)


def crossings(x, bases, h, k, limit=200):
    """Test both aggregate readouts on every digit choice for a finite rise."""
    assert x % 3 and min(bases) >= 2
    path = [x]
    dates = [0]
    for d in bases[:-1]:
        target = d*path[-1]
        while path[-1] < target:
            if len(path) > limit:
                raise ValueError("crossing not seen within limit")
            path.append(shortcut(path[-1]))
        dates.append(len(path)-1)
    xs = [path[i] for i in dates]
    for _ in range(h):
        path.append(shortcut(path[-1]))
    # A common backward extension using unit odd ancestors.
    prev = []
    y = x
    for _ in range(k):
        a = next(a for a in range(1, 5) if (2**a*y-1) % 9 in (3, 6))
        prev.extend(2**j*y for j in range(1, a))
        y = (2**a*y-1)//3
        prev.append(y)
    path = prev[::-1] + path
    assert all(shortcut(a) == b for a, b in zip(path, path[1:]))
    columns = []
    for origin in dates:
        origin += len(prev)
        forward = [t for t in range(h) if path[origin+t] % 2]
        past = [p for p in range(1, origin+1) if path[origin-p] % 2][:k]
        assert len(past) == k
        col = {('+', j, t) for j, t in enumerate(forward, 1)}
        col.update(('-', j, p) for j, p in enumerate(past, 1))
        columns.append(col)
    rows = sorted(set.union(*columns))
    A = [[int(r in c) for c in columns] for r in rows]
    rank = len(pivots(A))
    P = sum((d-1)*x for d, x in zip(bases, xs))
    M = 2**h*3**k
    counts = Counter()
    for digits in product(*(range(d) for d in bases)):
        W = sum(z*x for z, x in zip(digits, xs))
        Y = [sum(z*b for z, b in zip(digits, row)) for row in A]
        U = V = 0
        for (side, j, t), value in zip(rows, Y):
            if side == '+':
                U -= value * 2**t * pow(3, -j, 2**h)
            else:
                V += value * 3**(j-1) * pow(2, -t, 3**k)
        pair = U % 2**h, V % 3**k
        assert pair == (W % 2**h, W % 3**k)
        counts[pair] += 1
    assert max(counts.values()) <= 1+P//M
    if M > P:
        assert len(counts) == prod(bases)
        assert (1+sum(d-1 for d in bases))**rank >= prod(bases)
    return xs, P, M, rank, len(counts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without optimization")
    for h, k in [(13, 0), (0, 8), (7, 4), (2, 1)]:
        xs, P, M, rank, size = crossings(41, [2]*6, h, k)
        print("Crossing heights, P, M, rank, pairs", xs, P, M, rank, size)
        assert (size == 64) == (M > P)
    assert crossings(41, [3, 2, 3, 2], 7, 5)[-1] == 36
