"""Finite controls for the two cuts and the integer carry transducer.

No conjectural rank comparison is assumed. Run with python -B followed
by this file. Everything in the checks is integer arithmetic.
"""
from collections import Counter, defaultdict
from itertools import product
from math import gcd, prod


def signal(q):
    p = len(q)
    assert p and all(x >= 2 and gcd(x, 3) == 1 for x in q)
    w = [3 ** (p - 1)]
    for x in q[:-1]:
        w.append(w[-1] * x // 3)
    return w, 3**p, prod(q), sum(w)


def box(weights, bases):
    return {sum(i * a for i, a in zip(d, weights))
            for d in product(*(range(x) for x in bases))}


def carry(q, start=0):
    out = {start: 1}
    for x in q:
        nxt = defaultdict(int)
        for c, count in out.items():
            t, r = divmod(3*c + 1, x)
            nxt[t] += count * (x-r)
            if r:
                nxt[t+1] += count * r
        out = nxt
    return out


def segment(m, q):
    xs = [m]
    for x in q:
        t, r = divmod(3*xs[-1]+1, x)
        assert not r and t > 0 and t % 2
        xs.append(t)
    w, M, L, B = signal(q)
    assert xs[-1]*L-xs[0]*M == B
    return xs


def check_segment(m, q):
    xs = segment(m, q)
    w, M, L, B = signal(q)
    # Batch by all trits, and compare with the endpoint interval.
    bins = defaultdict(set)
    for t in box(w, [3]*len(q)):
        y, r = divmod(t, L)
        bins[r].add(y)
    n = 1
    for x in q:
        n = (3*n + x-1)//x
    assert bins[B % L] == {B//L}
    assert bins[0] == set(range(n))
    assert max(map(len, bins.values())) == n
    # The homogeneous tilted distance matrix has the same multiplicities.
    measure = {m: 1}
    for i, x in enumerate(q):
        tilted = defaultdict(int)
        for y, count in measure.items():
            for z in range(xs[i+1]+1):
                a = max(0, x-abs(3*y-x*z))
                if a:
                    tilted[z] += count*a
        assert sum(tilted.values()) == x*sum(measure.values())
        assert sum(z*r for z, r in tilted.items()) == 3*sum(y*r for y, r in measure.items())
        measure = tilted
    assert {xs[-1]-y: r for y, r in measure.items()} == carry(q)
    # Reverse every state/digit tuple and count the first missing corner.
    missing = [0]*len(q)
    image = set()
    for end in range(xs[-1]):
        for ds in product(*(range(x) for x in q)):
            k = end
            trits = [0]*len(q)
            for i in reversed(range(len(q))):
                k, trits[i] = divmod(q[i]*k+ds[i], 3)
                if k == xs[i]:
                    missing[i] += 1
                    break
            else:
                assert k*M+sum(a*b for a, b in zip(w, trits)) == (
                    end*L+sum(a*b for a, b in zip(w, ds)))
                image.add((k, tuple(trits)))
    assert missing == w and len(image) == m*M


def check_word(q):
    w, M, L, B = signal(q)
    D = L-M
    T = box(w, [3]*len(q))
    Q = box(w, q)
    F = 2*B-M
    assert len({n % M for n in T}) == len(T) == M
    assert len({n % L for n in Q}) == len(Q) == L
    assert max(T) == F+M and max(Q) == F+L
    bound = max(F+L, F+M, L, M)
    members = {0}
    for n in range(1, bound+1):
        if any(n-a in members for a in w):
            members.add(n)
    for A, U in ((T, M), (Q, L)):
        assert {a for a in members if a-U not in members} == A
    assert all((n in members) != (F-n in members) for n in range(bound+1))
    if D > 0:
        diff = Counter()
        for n in range(bound+1):
            diff[n % D] += int(n in Q)-int(n in T)
            assert diff[n % D] == int(n-M in members)
        assert len(diff) == D and set(diff.values()) == {1}
    r, s = (sum(u+B in A for u in A) for A in (T, Q))
    assert r == sum(B-u in members for u in members) == 2**len(q)
    assert s == sum(B+D-u in members for u in members) == carry(q).get(0, 0)
    if set(q) <= {2, 4}:
        assert s == prod(x-1 for x in q)
    return r, s


def main():
    words = [q for p in range(1, 5) for q in product((2, 4, 8), repeat=p)]
    for q in words:
        check_word(q)
    for m in range(1, 50, 2):
        q, x = [], m
        while len(q) < 4:
            a = 3*x+1
            f = a & -a
            if f*prod(q) > 4096:
                break
            q.append(f)
            x = a//f
        if q:
            check_segment(m, q)
    assert check_word([4]*4) == (16, 81)
    assert check_word([2]*5) == (32, 1)
    assert segment(63, [2]*5)[-1] == 485
    w, M, L, B = signal([2, 4, 2, 4, 4])
    assert B % (L-M) == 7 and check_word([2, 4, 2, 4, 4]) == (32, 27)
    S = {3*i+4*j for i in range(7) for j in range(7)}
    assert [sum(n-u in S for u in S) for n in (7, 8)] == [4, 3]
    q = [2, 2, 2, 2, 4, 4, 2, 4, 10]
    assert segment(31, q) == [31, 47, 71, 107, 161, 121, 91, 137, 103, 31]
    assert prod(i-1 for i in q) == 243 and 243*3**9 < 512*prod(q)
    assert [carry(q[i:]+q[:i])[0] for i in range(9)] == [
        2043, 2043, 1731, 1203, 723, 603, 513, 297, 243]
    assert all(carry(q*k)[0] == 2043**k for k in range(1, 6))
    assert 46**8 < 2**13*15**8 and 3**5 < 2**8
    assert 3**13 < 4**8*2**5
    print("OK", len(words), "boxes, short odd segments and exact controls")


if __name__ == "__main__":
    main()
