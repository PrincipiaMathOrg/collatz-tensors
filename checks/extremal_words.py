"""Exact calculations for extremal words in Paper 07.

Run with python -B checks/extremal_words.py. All nonintegral periodic
solutions below are algebraic controls. They are not Collatz cycles.
"""

from fractions import Fraction as F
from itertools import product
from math import gcd


def intercept(w):
    n = 0
    for i, bit in enumerate(w):
        if bit == "1":
            n = 3*n + 2**i
    return n


def centered(w):
    return intercept(w)+2**len(w)-3**w.count("1")


def slope(w):
    return F(3**w.count("1"), 2**len(w))


def zeta(w):
    return F(intercept(w), 3**w.count("1"))


def lap(w):
    return F(intercept(w), 2**len(w)-3**w.count("1"))


def run_ends(w, bit):
    """All gaps between consecutive instances of the indicated bit."""
    pos = [i for i, e in enumerate(w+w) if e == bit]
    return {b-a-1 for a, b in zip(pos, pos[1:])}


def zero_and_one_shifts():
    tests = 0
    for n in range(2, 8):
        for mid in product("01", repeat=n-2):
            w = "1"+"".join(mid)+"0"
            k = w.count("1")
            d = 2**n-3**k
            if d <= 0:
                continue
            # Every cut has the two different positive representations.
            pos = [i for i, e in enumerate(w) if e == "0"]
            neg = [i for i, e in enumerate(w) if e == "1"]
            a = [2**i*3**(k-i+j) for j, i in enumerate(pos)]
            b = [2**i*3**(k-1-j) for j, i in enumerate(neg)]
            assert sum(a) == centered(w) and sum(b) == intercept(w)
            for bit, dates, weights in (("0", pos, a), ("1", neg, b)):
                for eps in product((0, 1), repeat=len(dates)):
                    if not any(eps):
                        continue
                    delta = 1 if bit == "0" else -1
                    moved = [i+delta*e for i, e in zip(dates, eps)]
                    if min(moved) < 0 or max(moved) >= n:
                        continue
                    if moved != sorted(set(moved)):
                        continue
                    v = "".join(bit if i in moved else str(1-int(bit))
                                for i in range(n))
                    loss = sum(x*e for x, e in zip(weights, eps))
                    assert loss > 0
                    assert (3 if bit == "0" else 2)*(lap(w)-lap(v))*d == loss
                    tests += 1
    print("Short ordered shifts on positive rational laps", tests)


def params(u, v, b, c):
    return F(3, 2)**u, 2**v, 2**b, F(3, 2)**c


def algebra(u, v, b, c, s):
    """Compare formulas with exact rational laps, no nullity assumed."""
    P, V, U, Q = params(u, v, b, c)
    assert s[0] == "B"
    assert s[1] == "A" if P>V else s[-1] == "A"
    a, z = "1"*u, "0"*v
    f, g = "0"*b, "1"*c
    original = {"A": a+z, "B": f+g}
    word = g + "".join(original[k] for k in s[1:]) + f
    m = lap(word)
    assert m > 0
    w = 1/slope(g)
    starts, pivots = 0, 1
    for k in s[1:]:
        if k == "A":
            starts += w
        else:
            pivots += U*w
        w /= slope(original[k])
    r = w*U
    h, l = starts/(P*(r-1)), pivots/(Q*(r-1))
    assert m == (P-1)*h + (Q-1)*l
    assert 1 == U*(V-P)*h + (U-Q)*l
    d, e = P*h-l, l-(P-1)*h
    assert 1 == (U*V-P*Q)*h + (Q-U)*d
    assert 1 == (U*(V-1)-Q*(P-1))*h + (U-Q)*e
    alt = {"A": z+a, "B": g+f}
    j = 1 if P > V else len(s)-1
    y = lap(a + "".join(alt[k] for k in s[j+1:]+s[:j]) + z)
    assert y-m == ((Q-1)*(V-1)*d/V if P>V else (P-1)*(U-1)*d/P)
    for k in range(4):
        wr = g + (a+z)*k + f
        val = (m+zeta(wr))*slope(wr)
        hk = (Q*(P/V)**k*h+((P/V)**k-1)/(P-V))/U
        assert val == (P-1)*hk + (Q-1)*(1+U*(P-V)*hk)/(U-Q)
    if v >= 2:
        data = {"AA": "0"*(v-2)+a+"00", "AB": "0"*(v-1)+f,
                "BA": "1"*(c+u-1)+"01", "BB": "1"*(c-1)+"01"+"0"*(b-1)}
        new = "".join(data[x+y] for x,y in zip(s, s[1:]+s[:1]))
        assert lap(new) == m+e/2


def pivot_checks():
    algebra(2, 1, 1, 1, "BAAABBAA")
    algebra(1, 1, 1, 3, "BBBAAAAAAA")
    algebra(4, 2, 1, 1, "BAABBB")
    algebra(2, 2, 1, 3, "BBBAAAA")
    # The three earliest run lengths at one surviving parameter choice.
    def charges(w):
        return {zeta("".join(v))-zeta(w)
                for v in product("01", repeat=len(w))
                if v.count("1") == w.count("1")}
    s, t, r = [charges("1"+"110"*i+"0") for i in range(3)]
    assert s == {0, F(1, 3)}
    assert {x for x in t if x < F(1, 3)} == {0, F(4, 27)}
    assert {243*x for x in r if x < 0} == {-40, -24}
    for x, y in product(s, t):
        if x > y:
            assert (17*y-8*x)/9 not in r
    print("Two orientations, joint transition changes and three-run control")


def paired_words():
    for n, p, h in ((1, 7, 6), (2, 17, 16), (3, 43, 21)):
        w = "0"+"1"*n+"0"
        assert centered(w) == p
        assert abs(intercept("1"+w)-intercept(w+"1")) == p
        assert next(i for i in range(1,p) if (3**i-2**i) % p == 0) == h
    assert intercept("101") == 7
    # A positive rational word whose two ordinary return tests both stop.
    lengths = [0]+7*[3]+4*[2]
    w = "".join("010"+"1"*r for r in lengths)
    assert len(w) == 65 and w.count("1") == 41
    assert gcd(2**65-3**41, 7) == 1
    assert run_ends(w, "0") == {0, 1, 2, 3}
    assert run_ends(w, "1") == {0, 1, 2}
    m = min(lap(w[j:]+w[:j]) for j in range(65))
    assert F(397) < m < F(398)
    print("Even-step pairs and separate control of length 65")


def grouped_words():
    # Each entry records the two words, the multiplier and the output cut.
    examples = [
        ("010010110101111", "000111111111000", F(43,81), 3),
        ("01101101101101100110011011", "00001111111111110010101100",
         F(5,3), 4),
        ("01110"*3, "1"*8+"001"+"0"*4, F(768,2617), 0),
    ]
    for w, v, a, j in examples:
        assert len(w) == len(v) and w.count("1") == v.count("1")
        assert centered(v) == a*centered(w)
        # All original prefixes have nonnegative intercept.
        old = min(slope(w[:i]) for i in range(len(w)+1))
        new = slope(v[:j])*a
        offset = F(centered(v[:j]), 2**j)
        assert new < old and 34*new+offset < 34*old
        print("Centered comparison", a, "slopes", old, new, "offset", offset)


def opposite_charts():
    def f(w, x):
        for bit in w:
            x = (9*x+1)*F(1, 8) if bit=="A" else 3*x*F(1, 4)
        return x
    def y(i, h):
        return (F(3044,729)*(h+1)-5 if i=="A" else F(761,9)*h+1)
    def g(w, x):
        return slope(w)*(x+zeta(w))

    edges = [
        ("A","A","A","110"),
        ("A","A","BAAA","11110011001"),
        ("A","B","BB","111111"),
        ("B","B","B","10"),
        ("B","A","AAA","0000101"),
        ("B","A","ABAABAAA","00011110100101001011"),
    ]
    edges += [("B","A","AB"*k+"AAA","0001111000110"+"10110"*(k-2)+"0011")
              for k in [2,3,4,10,49]]
    for i,j,p,q in edges:
        r=p.replace("A","110").replace("B","01")
        delta=int(j=="B")-int(i=="B")
        assert len(q)-len(r)==2*delta and q.count("1")-r.count("1")==4*delta
        for h in (0,1):
            assert 7*f(p,h)+2 == g(r,7*h+2)
            assert y(j,f(p,h)) == g(q,y(i,h)),(p,q,h)
    for m in (0,1):
        h = 3*(m-1)*F(1,14)
        assert (2*y("A",f("AAA",h))-1)/3==F(761*m-495,896)
    print("The two compensating chart changes at A=110, B=01")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    zero_and_one_shifts()
    pivot_checks()
    opposite_charts()
    paired_words()
    grouped_words()
