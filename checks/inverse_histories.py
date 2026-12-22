"""Exact finite illustrations of the inverse-history tensor in Paper 09.

No finite run tests the universal upper bounds at arbitrary scales.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb


def step(x):
    return (3*x+1)//2 if x % 2 else x//2


def walk(x, n):
    arr = [x]
    for _ in range(n):
        arr.append(step(arr[-1]))
    return arr


def grade(path):
    return sum(x & 1 for x in path[:-1])


def slope(path):
    return F(3**grade(path), 2**(len(path)-1))


def reverse_rows(y, n):
    """Ancestral paths, listed from the initial to the final state."""
    paths = [[y]]
    for _ in range(n):
        paths = [[x]+p for p in paths
                 for x in ([2*p[0], (2*p[0]-1)//3] if p[0] % 3 == 2
                           else [2*p[0]])]
    return paths


def complete_means():
    # Count the two projections independently, constructing the actual trees.
    for n in range(1, 8):
        p = F(sum(comb(n, k) for k in range(n+1) if 5*k >= 3*n), 2**n)
        starts = [walk(x, n) for x in range(1, 2**n+1)]
        assert F(sum(5*grade(w) >= 3*n for w in starts), 2**n) == p
        total = F(0)
        for y in range(1, 3**n+1):
            rows = reverse_rows(y, n)
            assert len(rows) == len({p[0] for p in rows})
            for path in rows:
                assert walk(path[0], n) == path
                weight = slope(path)
                if 5*grade(path) >= 3*n:
                    total += weight
                assert sum(slope(path[n-i:]) for i in range(n)) == (
                    4*y+2-2*weight*(2*path[0]+1))
        assert total/3**n == p
        print(f"Depth {n}: both full means = {p}")


def localized_score(Y, T):
    """Exact L for a finite scale. Small diagnostic scales are permitted."""
    assert Y >= 1 and T >= 2*Y
    min_last = F(3*Y, 3*Y+1)**T
    terms = defaultdict(list)
    for x in range(Y, 4*T):
        path = walk(x, 2*T-1)
        l = x.bit_length()-1
        if 128 * 3**grade(path[:l+1]) < 2**l:
            continue
        for r in range(T):
            y, z = path[T+r], path[r]
            if not Y <= y <= z < 2*Y or min(path[:T+r+1]) < y:
                continue
            V, U = slope(path[:r+1]), slope(path[r:T+r+1])
            if U < min_last or V < F(Y, 2*T):
                continue
            if Y >= 32:
                assert 5*grade(path[:T+r+1]) >= 3*(T+r)
            assert V*x <= z and U*z <= y
            terms[x].append((r, V, z, y))
    full = sum((v for a in terms.values() for r, v, z, y in a), F(0))/Y
    single = sum((max(v for r, v, z, y in a) for a in terms.values()), F(0))/Y
    discount = reduced = tails = F(0)
    H = sum((F(1, i+1) for i in range(Y)), F(0))
    for x, cells in terms.items():
        top_y = max(c[3] for c in cells)
        groups = defaultdict(list)
        for r, v, z, y in cells:
            assert z >= top_y >= y
            w = v/(1+z-y)
            discount += w
            groups[z].append((r, w))
        assert sum(len(g) > 1 for g in groups.values()) <= 1
        for z, g in groups.items():
            reduced += max(w for r, w in g)
            if len(g) > 1:
                r0, w0 = g[0]
                lap = g[1][0] - r0
                path = walk(z, lap)
                Q = slope(path)
                assert path[-1] == z and len(set(path[:-1])) == lap and Q < 1
                assert g == [(r0+j*lap, w0*Q**j) for j in range(len(g))]
                tails += w0*Q*(1-Q**(len(g)-1))/(1-Q)
    assert discount == reduced + tails and discount <= full*Y
    assert reduced <= Y*H*single
    return full, single


def cyclic_weights():
    # The known shortcut loop is a control for the identities at its minimum.
    Q = F(3, 4)
    h = int(1/(1-Q))
    T = 2*h
    assert T == 8
    # A history ending at 1 starts at 1 for even length and at 2 otherwise.
    W = [slope(walk(1+n%2, n)) for n in range(2*T)]
    assert W[0] == 1 and all(W[j+2] == Q*W[j] for j in range(2*T-2))
    assert (W[0]+W[1])/(1-Q) == 6
    assert sum(W[:T]) == (1-Q**h)*6
    # The loop falls outside the Y>=32 theorem. Use it to show the
    # difference between one contribution per start and all time indices.
    full, single = localized_score(1, T)
    assert full > single > 0
    print("At Y=1, T=8, all charges and one per source:", full, single)


def small_scale():
    assert all(1 in walk(x, 200) for x in range(1, 33))
    times = {}
    for z in range(32, 64):
        times[z] = next(i for i, x in enumerate(walk(z, 64)) if x < 32)
    assert max(times.values()) == times[55] == 60
    # The scale is empty for every T>=64 by the previous assertion.
    assert localized_score(32, 64) == (0, 0)


def constants():
    assert F(100, 33)**5 < 2**8
    assert F(27, 32) < F(30, 31)**5
    assert (F(5, 4)*F(97, 96))**5*F(2, 3)**3 < 1
    assert F(30, 31)*F(97, 96) == F(485, 496)
    assert 4*485**64 < 496**64 and 65*485 < 64*496
    assert F(15, 16)*F(4, 3) - F(1, 64) - F(1, 2) == F(47, 64)
    # Telescoping holds for arbitrary finite words, even before imposing
    # the lower barrier. Spot-check the intercept estimate separately.
    for n in range(1, 11):
        for w in product((0, 1), repeat=n):
            B = 0
            for j, bit in enumerate(w):
                B = 3**bit*B + (bit << j)
            assert B < 2**n * 3**sum(w)


if __name__ == "__main__":
    constants()
    cyclic_weights()
    small_scale()
    complete_means()
