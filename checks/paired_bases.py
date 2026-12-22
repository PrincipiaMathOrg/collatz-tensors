"""Finite checks for Paper 10. No asymptotic estimate is tested or assumed."""
from fractions import Fraction as F
from itertools import product
from math import prod


def vp(x, p):
    def integer(z):
        assert z != 0
        a = 0
        while z % p == 0:
            z //= p
            a += 1
        return a
    return integer(x.numerator) - integer(x.denominator)


def absolute(x, p):
    return F(p)**(-vp(x, p))


def path(x, n):
    states = [F(x)]
    bits = []
    for _ in range(n):
        x = states[-1]
        assert x.denominator % 2
        e = x.numerator % 2
        bits.append(e)
        states.append((3**e*x+e)/2)
    return states, bits


def correction(w):
    K = sum(w)
    dates = [i for i, e in enumerate(w) if not e]
    return sum(2**t * 3**(K-t+i) for i, t in enumerate(dates))


def observations(x, n):
    states, w = path(x, n)
    D, E = x+1, states[-1]+1
    assert 3**sum(w)*D+correction(w) == 2**n*E
    W = [F(D)]
    j = 0
    for t, e in enumerate(w):
        assert W[-1] == (states[t]+1)*F(2**t, 3**j)
        if not e:
            assert vp(W[-1], 2) == t
            W.append(W[-1]+F(2**t, 3**j))
        j += e
    assert W[-1] == E*F(2**n, 3**sum(w))
    delta = [W[0]] + [b-a for a, b in zip(W, W[1:])]
    # Evaluate all three slices separately.
    P = (prod(absolute(u, 2) for u in W)
         * prod(absolute(u, 3) for u in delta)
         * prod(abs(u) for u in delta))
    assert P == abs(D)*absolute(D, 3)*absolute(E, 2)/2**n
    return W, P


def all_words():
    for n in range(1, 10):
        residues = set()
        for w in product((0, 1), repeat=n):
            R, a = correction(w), 3**sum(w)
            D = (-R * pow(a, -1, 2**n)) % 2**n
            if D < 2:
                D += 2**n
            assert D not in residues
            residues.add(D)
            _, bits = path(D-1, n)
            assert tuple(bits) == w
            observations(D-1, n)
            # First mismatch after each possible number of valid steps.
            for t in range(n):
                other = D + 2**t
                assert vp(a*other+R, 2) == t
                _, actual = path(other-1, t+1)
                assert tuple(actual[:t]) == w[:t] and actual[t] != w[t]
        assert len(residues) == 2**n


def controls():
    for h in (1, 2, 5):
        for x, S in ((1, 2), (-5, 3)):
            s, w = path(x, S*h)
            assert s[-1] == x and w.count(0) == h
            W, P = observations(x, S*h)
            assert P == F(1, 2**(S*h))
        for S, K in ((8, 5), (65, 41)):
            x = F(3**K-2**K, 2**S-3**K)
            q = x.denominator
            assert q % 2 and q % 3
            if S == 65:
                assert x == F(36472994178147530851, 420491770248316829) > 86
            else:
                assert x == F(211, 13)
            s, w = path(x, S*h)
            assert s[-1] == x == min(s)
            assert w == ([1]*K + [0]*(S-K))*h
            W, P = observations(x, S*h)
            d = S-K
            assert all(v == u*F(2**S, 3**K) for u, v in zip(W, W[d:]))
            A = [q*u for u in W]
            delta = [A[0]] + [b-a for a, b in zip(A, A[1:])]
            assert all(u.denominator == 3**vp(u.denominator, 3) for u in A)
            product_q = (prod(absolute(u, 2) for u in A)
                         * prod(absolute(u, 3)*abs(u) for u in delta))
            assert product_q == q**len(W)*P
            assert S*2 > 5*d
    print("Control returns and three product slices verified.")


def translates():
    for m in range(1, 9):
        n = 2**m
        table = [F(1, 2**path(s-1, m)[1].count(0)) for s in range(n)]
        weights = {D: F(3**vp(D, 3), D) for D in range(2, n+1)}
        sums = [sum(weights[D]*table[(D+u) % n] for D in weights)
                for u in range(n)]
        assert sum(sums)/n == F(3, 4)**m * sum(weights.values())
        if m % 3 == 0:
            assert weights[2]*table[-4] == F(1, 2**(m//3+1))
    assert 4*3**5 < 4**5
    print("Exact averages over all shifts through depth 8 checked.")


if __name__ == "__main__":
    assert F(100, 33)**5 < 2**8
    assert F(5, 3)**1000 * F(3, 2)**400 < 2**971
    assert all(1 in path(x, 100)[0] for x in range(1, 33))
    all_words()
    print("Matched all words up to length 9 and their first mismatches.")
    controls()
    translates()
