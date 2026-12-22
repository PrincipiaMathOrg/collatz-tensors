"""Finite identities for the basin readings, dual codes and inverse sums of Paper 11.

All tests use integers or rationals. They do not decide either Collatz question.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations, product
from math import prod


def step(x):
    return (3*x+1)//2 if x % 2 else x//2


def path(x, n):
    """Read shortcut parities and the additive numerator."""
    w, b, p = [], 0, 0
    for i in range(n):
        w.append(x % 2)
        if w[-1]:
            b = 3*b + 2**i
            p += 1
        x = step(x)
    return x, tuple(w), b, p


def height(x):
    """The ordinary basin, reference 1 and (S,K)=(2,1), only on the finite sample."""
    h = 0
    for _ in range(1000):
        if x == 1:
            return h
        h += 1-2*(x % 2)
        x = step(x)
    raise AssertionError("no visit to 1 within sample budget")


def readings():
    m, q = 16, F(3, 4)
    assert F(2)**height(m) == m
    for j in (1, 3, 6, 8):
        d = 2**j
        N = m*d
        nwords = defaultdict(int)
        mass = F(0)
        for t in range(1-d, d):
            x = N+t
            end, word, b, p = path(x, j)
            assert d*end == 3**p*x+b
            assert height(x) == height(end)+j-2*p
            nwords[word] += 1
            if t:
                assert p and end % 3 and height(x) < height(N)
                assert 2**(height(N)-height(x)) % 2 == 0
                ratio = F(2)**height(x)/x
                assert ratio <= prod(q*(1+F(1, 3*(m-1)*2**(j-i)))
                                     for i, odd in enumerate(word) if odd)
                mass += ratio**8
        assert len(nwords) == d and max(nwords.values()) <= 2
        assert mass <= 2*(prod(1+(q*(1+F(1, 3*(m-1)*2**v)))**8
                               for v in range(1, j+1))-1)
    # A collision with the same time and odd count. Equality of the
    # two clocks alone cannot imply equality of the two inputs.
    for x in (709, 712):
        end, _, _, p = path(x, 10)
        assert (end, p) == (19, 3)


def digits(w):
    # Places in the factors of Z/4 x Z/2 x Z/4, low digits first.
    a, b, c = w
    return a % 2, a//2, b, c % 2, c//2


def flags(words, order):
    out = set()
    for t, i in enumerate(order):
        fibres = defaultdict(set)
        for w in words:
            fibres[tuple(w[l] for l in order[:t])].add(w[i])
        sizes = {len(s) for s in fibres.values()}
        assert len(sizes) == 1
        if sizes == {2}:
            out.add(i)
        else:
            assert sizes == {1}
    assert 2**len(out) == len(words)
    return out


def paired_checks():
    ambient = list(product(range(4), range(2), range(4)))
    # Use several additive generators with carries, including a group
    # whose projection is the strict subgroup {0,2} of Z/4.
    examples = [((1, 1, 3),), ((2, 1, 1), (0, 1, 2)), ((0, 1, 2),),
                ((2, 0, 0), (0, 0, 2)), ((1, 0, 0), (0, 1, 0), (0, 0, 1))]
    for gens in examples:
        code = {tuple(sum(t*g[i] for t, g in zip(ts, gens)) % mod
                      for i, mod in enumerate((4, 2, 4)))
                for ts in product(range(4), repeat=len(gens))}
        dual = {v for v in ambient if all(
            (u[0]*v[0] + 2*u[1]*v[1] + u[2]*v[2]) % 4 == 0 for u in code)}
        assert len(code)*len(dual) == len(ambient)
        primal = {digits(c) for c in code}
        paired = {tuple(digits(c)[i] for i in (1, 0, 2, 4, 3)) for c in dual}
        for order in permutations(range(5)):
            if order.index(0) < order.index(1) and order.index(3) < order.index(4):
                free = flags(primal, order)
                comp = flags(paired, order[::-1])
                assert comp == set(order)-free


def trit_test():
    # Sum every positive gap by its exact geometric tail in the finite ring.
    for tau in (1, 2):
        prev = [F(1)]
        for r in range(1, 4):
            M = 3**r
            h = 2*3**(r-1)
            weights = [F(3**tau, 2**(e*tau))/(1-F(1, 2**(h*tau)))
                       for e in range(1, h+1)]
            by_parent = [sum((weights[e-1]*prev[((2**e*y-1)//3) % (M//3)]
                              for e in range(1, h+1) if (2**e*y-1) % 3 == 0), F(0))
                         for y in range(M)]
            by_word = [F(0)]*M
            for ds in product(range(1, h+1), repeat=r):
                t, res = 0, 0
                for i, e in enumerate(ds):
                    t += e
                    res += 3**i*pow(2, -t, M)
                by_word[res % M] += prod(weights[e-1] for e in ds)
            assert by_word == by_parent
            assert sum(by_word)/M == F(3**(tau-1), 2**tau-1)**r
            prev = by_parent
    assert 2**27*11**17 < 34**17
    u, gaps, d = 347, [], 0
    for _ in range(27):
        if u % 2:
            gaps.append(d)
        u = u//2 if u % 2 == 0 else (3*u+5)//2
        d += 1
    assert u == 347 and len(gaps) == 17
    # Total times from the cut, in reverse order.
    for laps in (1, 2):
        r, M = 17*laps, 3**(17*laps)
        dates = [27*laps-(27*i+t)
                 for i in reversed(range(laps)) for t in reversed(gaps)]
        v = sum(3**i*pow(2, -date, M) for i, date in enumerate(dates)) % M
        assert (5*v-347) % M == 0
        y = v + M if v % 2 == 0 else v
        if y == 1:
            y += 2*M
        assert 1 < y <= 2*M+1 and y % 2 and y % 3 and len(dates) == r
    assert F(34, 11)**3 < 30
    assert 2*12**2 < 17**2 and 81-36*F(17, 12) == 30


def odd_step(x):
    u = 3*x+1
    h = u & -u
    return u//h, h


def derivative_test():
    for x in range(1, 33, 2):
        height(x)
    assert F(66, 65)**5 * F(27, 49) * F(81, 49) < 1
    assert 8 < (3*F(9, 7)-1)**2
    starts = range(1, 257, 2)
    for R in (1, 3, 9, 24):
        for x in starts:
            k, w, bonus, total = x, F(1), F(1), F(0)
            for _ in range(R):
                if k == 1:
                    break
                total += 1/w
                bonus *= 1+F(1, 3*k)
                k, h = odd_step(k)
                w *= F(3, h)
                assert k == x*w*bonus
            assert total == 3*x*(bonus-1)
    # The ratio of the x and t terms in the derivative reindexing
    # has a square in Q. Test the factors with the cutoff x <= 255.
    pairs = set()
    for t in range(1, 385, 2):
        for d in range(1, 10):
            n = (1 << d)*t-1
            if n % 3 or n > 3*255:
                continue
            x = n//3
            assert odd_step(x) == (t, 2**d)
            assert F(2**d, 3)**2*F(t, x)**5 == (
                F(27, 2**(3*d))*F(n+1, n)**5)
            pairs.add((t, x))
    assert pairs == {(odd_step(x)[0], x) for x in starts}


if __name__ == "__main__":
    readings()
    paired_checks()
    trit_test()
    derivative_test()
    print("Basin, dual digits, inverse sums and derivative identities passed.")
