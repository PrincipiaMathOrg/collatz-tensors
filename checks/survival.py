"""Exact finite checks for the additional tests in Papers 09 and 10.

These check constants, identities and controls. They prove none of the
open upper estimates J, H or U.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb


def move(x, add=1):
    return (3*x+add)//2 if x & 1 else x//2


def follow(x, n, add=1):
    k = 0
    for _ in range(n):
        k += x & 1
        x = move(x, add)
    return x, k


def trit_averages(p):
    # Sum over all waiting times for the next division by an exact
    # geometric series. Before a division the residue is 2^a(s-1)+1.
    previous = [F(1)]
    q = 1-p
    for j in range(1, 5):
        modulus = 3**j
        period = 2*(modulus//3)
        assert pow(2, period, modulus) == 1
        current = []
        for s in range(modulus):
            total = F(0)
            z = s
            weight = p
            for _ in range(period):
                if z % 3 == 0:
                    total += weight*previous[(2*z//3) % len(previous)]
                weight *= q
                z = (2*z-1) % modulus
            assert z == s
            current.append(total/(1-q**period))
        assert sum(current) == 1  # mean of 3^j times survival equals one
        if j == 1:
            assert current == [1/(2-p), 0, q/(2-p)]
        previous = current


def successful_lists():
    assert 15**5*2**3 > 7**8
    assert 100**5 < 2**8*33**5
    for p in (F(3, 4), F(5, 7)):
        trit_averages(p)
    for s in range(2, 35):
        seen = set()
        for n in range(1, 10):
            for prefix in product((0, 1), repeat=n-1):
                v = s
                word = prefix+(1,)
                for division in word:
                    if division:
                        if v % 3:
                            break
                        v = 2*v//3
                    else:
                        v = 2*v-1
                else:
                    j = sum(word)
                    assert v >= 2 and v % 2 == 0
                    assert (v, j) not in seen
                    seen.add((v, j))
                    assert follow(v-1, n) == (s-1, j)
                    slope = F(3**j, 2**n)
                    assert slope*v <= s
                    assert F(9, 4)**j*F(1, 4)**(n-j) == slope**2


def root_bounds():
    # Substitute opposite endpoints in numerators and denominators.
    lo, hi = F(9170, 10000), F(9171, 10000)
    assert lo**8 < F(1, 2) < hi**8
    tau = F(3473, 10000)
    assert F(2, 3)*(lo**3-F(1, 4)) > tau
    v, u = lo**5/2, hi**5/2
    R = u*u
    w = (0, u/(1+v), 1/(1+v))
    extra = (0, w[1]/131, w[2]/65)
    bounds = (F(386, 10000), F(305, 1000), F(6902, 10000))
    for c in range(3):
        tail = sum(R**i*w[(c+i) % 3] for i in (1, 2, 3))/(1-R**3)
        for s in (1, lo**-3):
            upper = (w[c]+extra[c]+s*tail)/(1+F(99, 100)*s*v*v/(1-v*v))
            assert upper < bounds[c]
    assert (bounds[2]-tau)*F(7, 60) < tau-bounds[1]
    assert (bounds[2]-tau)*F(54, 60) < tau-bounds[0]
    assert 3**8 < 2**13


def rational_control():
    # Every earlier numerator repeats before encountering the chosen lap.
    for start in range(1, 172):
        x = start
        seen = set()
        while x not in seen:
            assert len(seen) < 256
            seen.add(x)
            x = move(x, 5)
        assert (347 in seen) == (start == 171)
    lap = [347, 523, 787, 1183, 1777, 2668, 1334, 667, 1003,
           1507, 2263, 3397, 5098, 2549, 3826, 1913, 2872, 1436,
           718, 359, 541, 814, 407, 613, 922, 461, 694]
    assert len(set(lap)) == len(lap) == 27
    assert [move(x, 5) for x in lap] == lap[1:]+lap[:1]
    assert follow(347, 27, 5) == (347, 17)
    assert 2**8 < F(2549, 5) < 2**9
    assert follow(2549, 8, 5) == (814, 4)
    assert F(814, 5) > 2*3**4


def integer_columns():
    for a in (1, 2, 3, 8, 17):
        for h in range(1, 10):
            counts = Counter()
            for x in range(a*2**h+1, 2*a*2**h, 2):
                y, k = follow(x, h)
                assert 1 <= k <= h
                assert a*3**k <= y < 2*a*3**k
                assert 0 < F(y, 3**k)-F(x, 2**h) < F(1, 2**k)
                counts[k] += 1
            for k in range(1, h+1):
                assert counts[k] == a*comb(h-1, k-1)
            assert follow(2*a*2**h-1, h) == (2*a*3**h-1, h)


if __name__ == "__main__":
    successful_lists()
    root_bounds()
    rational_control()
    integer_columns()
    print("Survival, packet estimates, rational control and integer columns passed.")
