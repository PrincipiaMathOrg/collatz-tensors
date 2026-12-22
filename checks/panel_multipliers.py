"""Finite identities for the second argument in Paper 08, pages 22-28.

These examples are far below its asymptotic scale.  We check the shared
equations, the exact remainder at two and the ordinary interpolation.
"""
from fractions import Fraction as F
from math import lcm

from growing_repetitions import affine, at_least, b2, model, v


def null_vector(rows, width):
    """One nonzero integral vector in the kernel, by rational elimination."""
    echelon = []
    used = set()
    for row in rows:
        row = list(map(F, row))
        for j, old in echelon:
            if row[j]:
                row = [a - row[j]*b for a, b in zip(row, old)]
        if any(row):
            j = next(i for i, a in enumerate(row) if a)
            used.add(j)
            echelon.append((j, [a/row[j] for a in row]))
    x = [F(int(i not in used)) for i in range(width)]
    assert any(x)
    for j, row in reversed(echelon):
        x[j] = -sum(a*b for a, b in zip(row, x))
    den = lcm(*(a.denominator for a in x))
    assert all(sum(a*b for a, b in zip(row, x)) == 0 for row in rows)
    return [int(a*den) for a in x]


def check_order_box(s, k):
    """Check the rectangular choice of multipliers for all suffix grades."""
    w = min(k, s-k)
    other = int(k > s-k)
    out = set()
    for a in range(s):
        for nu in range(-10*w, 10*w+1):
            b = nu - other*a
            for t in range(s):
                delta = int(a < t)
                for j in range(max(0, k+t-s), min(k, t)+1):
                    a1, b1 = a-t+delta*s, b+j-delta*k
                    assert 0 <= a1 < s
                    assert abs(b1+other*a1 - nu) <= w
                    out.add((a1, b1))
    assert 10*len(out) <= 11*s*(20*w+1)


def check(blocks, n=6):
    s, k, t, grade, C, q, scale, offset, terms = model(blocks)
    u = len(terms)
    assert u > 0 and 1 < C

    def norm(x):
        delta = -(v(x)//s)
        y = x*q**(-delta)
        assert 0 <= v(y) < s and x == y*q**delta
        return y, delta

    omega = {F(1)}
    for e in range(100*u):
        expanded = omega | {norm(z*h)[0] for z in omega for _, h, _ in terms}
        if 10*len(expanded) <= 11*len(omega):
            break
        omega = expanded
    else:
        raise AssertionError("no degree with slow expansion")
    assert len(omega) <= 512**u
    assert all(abs(v(z, 3)) <= 100*u*s for z in omega)

    R = (5*n+3)//4
    pairs = [(z, r) for z in sorted(omega) for r in range(R)]
    assert len({z*q**r for z, r in pairs}) == len(pairs)
    equations = {}
    for j, (z, r) in enumerate(pairs):
        for E, h, _ in terms:
            y, d = norm(z*h)
            assert d in (0, 1) and y in expanded
            for a in range(1, n+1):
                key = y, a-d
                row = equations.setdefault(key, [F(0)]*len(pairs))
                assert not row[j]
                row[j] = E*C**(-d)*h**(a-1+r)*q**(-b2(a)-a*r)
    assert len(equations) < len(pairs)
    coeff = null_vector(list(equations.values()), len(pairs))
    active = [(z, r, a) for (z, r), a in zip(pairs, coeff) if a]

    N = 3*n
    panels = ["".join(P*j + Q for P, Q in blocks) for j in range(N)]
    bits = "".join(panels)
    mod = 1 << len(bits)
    slope, add = affine(bits)
    x = mod + (-int(add*mod)*pow(int(slope*mod), -1, mod)) % mod
    states = [scale*(x+offset)]
    for panel in panels:
        for bit in map(int, panel):
            assert x % 2 == bit
            x = (3**bit*x + bit)//2
        states.append(scale*(x+offset))
    assert all(y.denominator == 1 for y in states)

    for j in range(N-n-R+2):
        value = sum(a*z**j*states[j+r] for z, r, a in active)
        rem = sum(a*z**j*C**(-n)*q**(-n*(j+r)-b2(n))*states[j+r+n]
                  for z, r, a in active)
        assert value == rem
        at_least(value, 2, n*t)
        assert (value*3**(100*u*s*j)).denominator == 1

    # Recover a top coefficient from consecutive sums of the main terms.
    top = max(r for z, r, a in active)
    targets = {z*q**r: a*C**(r-top)*q**b2(r)
               for z, r, a in active if r > top-2}
    pivot = next(z*q**r for z, r, a in active if r == top)
    poly = [F(1)]
    for y in targets:
        if y != pivot:
            poly = [(a-y*b)/(pivot-y)
                    for a, b in zip([0]+poly, poly+[0])]
    start = 2
    sums = [sum(a*y**j for y, a in targets.items())
            for j in range(start, start+len(poly))]
    assert sum(a*b for a, b in zip(sums, poly))/pivot**start == targets[pivot]
    return len(omega), len(equations), len(pairs), len(active)


if __name__ == "__main__":
    assert 11**100 > 512*10**100 and 3**5 < 2**8
    assert F(3, 10)*F(19, 100)**2 > F(1, 100)
    assert F(1, 6*10**6) > F(10, 10**9) + F(2, 10**8)
    for s in range(1, 10):
        for k in range(s+1):
            check_order_box(s, k)
    for pattern in [
        [("0", "11"), ("0", "11")],
        [("1", "1101"), ("1", "1110")],
        [("01", "11"), ("10", "111")],
        [("0", "1"), ("0", "11"), ("0", "111")],
    ]:
        print("Multipliers, equations, variables, nonzero coefficients", check(pattern))
    # Powers of q alone produce a collision of distinct pairs.
    q = F(9, 16)
    assert q**(-1)*q**2 == q**0*q**1
