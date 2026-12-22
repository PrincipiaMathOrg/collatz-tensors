"""Finite arithmetic for the interval test in Paper 09, pages 20-25.

Checks use integers and fractions. Neither the bound on all rows nor
the existence of a sufficiently small linear term is assumed.
"""
from collections import defaultdict
from fractions import Fraction as F
from math import comb


def packing_limits():
    # x odd in [2**k,2**(k+1)). The odd departure count j has
    # comb(k-1,j-1) representatives there. Charge a fraction to the endpoint.
    # Round the whole bin's exact sum up on a 2^-64 grid.
    q = 2**64
    cut = 400
    bounds = []
    for k in range(1, cut):
        num = 0
        b = 1 << k
        p = 1
        for j in range(1, k+1):
            p *= 3
            num = 3*num + comb(k-1, j-1)*max(8*p-b, 0)
        den = 8*b*p
        bounds.append(F((num*q+den-1)//den, q))

    # For k>=400 bound 1_{8*3^j>2^k} by sqrt(8*3^j/2^k).
    # sqrt(8)<3 and (1+sqrt(3))/(2 sqrt(2))<97/100.
    assert 8<3**2 and (8*F(97,100)**2-4)**2 > 12
    tail = 100*F(97,100)**cut
    low = sum(bounds)+tail
    high = sum(bounds[70:])+tail
    assert low < F(46,5)
    assert high < F(11,25)
    # Every distinct prefix has weight < 16 including the short final shifts.
    assert F(3,2)*(F(46,5)+F(1,2)+F(1,3)) < 16
    # exp(-16/3) > 1/256 from ln(2)>2/3.
    # For a high loop all the clocks fit.
    assert F(3,2)*F(11,25)/3 < F(1,4)
    return low, high


def shortcut(y):
    return (3*y+1)//2 if y % 2 else y//2


def odd_step(y, b=1):
    """y is the numerator of a positive odd rational with fixed denominator b."""
    v = 3*y+b
    d = (v & -v).bit_length()-1
    return v >> d, d


def prefixes():
    # This includes a replay of the small base through 32.
    for x in range(1, 2049):
        states, seen = [x], {x}
        while states[-1] != 1:
            z = shortcut(states[-1])
            assert z not in seen and len(seen) < 1000
            states.append(z)
            seen.add(z)
        if not x % 2:
            continue
        charged = set()
        for i, v in enumerate(states[:-1]):
            if not v % 2:
                continue
            k = v.bit_length()-1
            if i+k >= len(states):
                continue
            z = states[i+k]
            assert z not in charged
            charged.add(z)
            j = sum(a % 2 for a in states[i:i+k])
            assert 3**j <= z < 2*3**j
            assert z*(3 << k) <= 3**j*(3*v+(1 << k))

        # Check the affine formula and the one more bit for the odd endpoint.
        p, B = 1, 0
        for s, (v, w) in enumerate(zip(states, states[1:]), start=1):
            if v % 2:
                p *= 3
                B = 3*B+(1 << (s-1))
            assert p*x+B == w << s
            assert ((p*x+B) % (2 << s) == 1 << s) == bool(w % 2)
            if w % 2:
                assert (256*p*x) > (1 << s)


def reading(x, b, k, trail=0):
    """Sum a row exactly. After trail steps we are on a k-periodic lap.

    Work in units of |I|. During a complete lap in which every right
    endpoint is below 3, all future row contributions also vanish.
    """
    y = x
    s = n = 0
    power = 1
    labels = set()
    pieces = defaultdict(F)
    H = F(1)
    last_s = 0
    lap_start = None
    for lap in range(1001):
        if lap == 1:
            lap_start = y
        live = False
        for _ in range(trail if lap == 0 else k):
            y, d = odd_step(y, b)
            s += d
            n += 1
            den = b << s
            lo = 1024*power*3*x
            hi = lo+1024*power*b
            power *= 3
            if hi > 3*den:
                live = True
            if lo >= 4*den:
                H += 1
                continue
            if hi > 3*den:
                pieces[y] += F(min(hi, 4*den)-max(lo, 3*den), den)
            if 3*den < lo:
                H += F(lo-3*den, den)
                assert s > 10 and s-2*n not in labels
                labels.add(s-2*n)
                last_s = s

        if lap:
            assert y == lap_start
            if not live:
                v = H.denominator
                assert (v & -v).bit_length()-1 == max(0, last_s-10)
                return sum(pieces.values()), H, labels, pieces
    raise AssertionError("The finite illustration exceeded its lap budget")


def ordinary():
    for x in range(1, 1025, 2):
        y, t = x, 0
        while y != 1:
            y = odd_step(y)[0]
            t += 1
            assert t < 1000
        a, _, j, pieces = reading(x, 1, 1, t)
        assert 0 < a <= F(4, 3*x+1)
        assert len(j) == 1 and set(pieces) == {1}
        if x == 1:
            assert a == 1


def control():
    # A genuine rational lap of denominator 5, outside the integer assertion.
    b, k, first = 5, 17, 347
    y, S = first, 0
    C = []
    for _ in range(k):
        C.append(y)
        y, d = odd_step(y, b)
        S += d
    assert y == first and S == 27 and len(set(C)) == k and 3**k < 2**S
    rows = {x: reading(x, b, k) for x in C}
    for x in C:
        a, h, _, _ = rows[x]
        assert a == 1+rows[odd_step(x, b)[0]][1]-h
        assert sum(rows[v][3][x] for v in C) == 1
    assert sum(r[0] for r in rows.values()) == k
    a, _, labels, _ = rows[first]
    assert F(21157, 10000) < a < F(21158, 10000)
    assert len(labels) == 127


if __name__ == "__main__":
    packing_limits()
    prefixes()
    ordinary()
    control()
    print("Interval costs, clocks, integer prefixes and the rational control passed.")
