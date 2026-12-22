"""Exact checks for growing repetitions (Paper 08).

Small integer orbits, rational negative indices, terms of the determinant
bounds and one large *symbolic* size obstruction. No floating-point arithmetic.
"""

from fractions import Fraction as F
from itertools import combinations
from math import factorial, lcm, prod


def b2(n):
    # This polynomial binomial coefficient is also used at negative n.
    return n * (n - 1) // 2


def affine(word):
    k = b = 0
    for i, e in enumerate(word):
        assert e in "01"
        if e == "1":
            b = 3*b + 2**i
            k += 1
    return F(3**k, 2**len(word)), F(b, 2**len(word))


def v(x, p=2):
    x = F(x)
    assert x

    def order(a):
        if p == 2:
            return (a & -a).bit_length() - 1
        n = 0
        while not a % p:
            a //= p
            n += 1
        return n

    return order(abs(x.numerator)) - order(x.denominator)


def at_least(x, p, power):
    assert not x or v(x, p) >= power


def determinant(rows):
    # Clear a single denominator then use fraction-free elimination.
    den = lcm(*(x.denominator for row in rows for x in row))
    a = [[int(den*x) for x in row] for row in rows]
    n, sign, prev = len(a), 1, 1
    for j in range(n-1):
        if not a[j][j]:
            z = next((i for i in range(j+1, n) if a[i][j]), None)
            if z is None:
                return F(0)
            a[j], a[z] = a[z], a[j]
            sign = -sign
        pivot = a[j][j]
        for i in range(j+1, n):
            for t in range(j+1, n):
                x = pivot*a[i][t] - a[i][j]*a[j][t]
                assert x % prev == 0
                a[i][t] = x//prev
        prev = pivot
    return F(sign*a[-1][-1], den**n)


def model(blocks):
    """Return S,K,T,J,C,q,L,h_1 and the active triples (E,H,R)."""
    s = sum(len(a) for a, b in blocks)
    k = sum(a.count("1") for a, b in blocks)
    t = sum(len(b) for a, b in blocks)
    j = sum(b.count("1") for a, b in blocks)
    c, q = F(3**j, 2**t), F(3**k, 2**s)
    fixed = []
    for a, b in blocks:
        assert a
        slope, add = affine(a)
        fixed.append(add/(slope-1))
    coeff = []
    cs, hs = F(1), F(1)
    r = s
    for i in reversed(range(len(blocks))):
        a, b = blocks[i]
        slope, add = affine(b)
        e = cs*(add + fixed[(i+1) % len(blocks)] - slope*fixed[i])
        if e:
            coeff.append((e, hs, r))
        hs *= affine(a)[0]
        cs *= slope
        r -= len(a)
    assert hs == q and cs == c
    scale = lcm(fixed[0].denominator, *(e.denominator for e, _, _ in coeff))
    coeff = [(e*scale, h, r) for e, h, r in reversed(coeff)]
    assert all(e.denominator == 1 for e, _, _ in coeff)
    return s, k, t, j, c, q, scale, fixed[0], coeff


def extra_divisor(s, k, u, n):
    if not k:
        return 1

    def group(size):
        return prod(abs(3**(k*i) - 2**(s*i))**(size-i)
                    for i in range(1, size))

    a, b = divmod(n, u+1)
    return group(a)**(u+1-b) * group(a+1)**b


def ff(p, m):
    return p*m - b2(p+1)


def budgets(data, N, n, size, shift, levels, zbound):
    s, k, t, j, c, q, _, _, coeff = data
    u = len(coeff)
    assert u > 0 and 1 <= n <= size <= u*(N+shift)
    assert shift >= 0 and 2*size-2-shift <= N
    assert 0 <= levels and 2*(n-u*levels) - shift >= levels
    # The first N+shift layers are used in the finite moment matrix.
    lam, w = [], []
    for p in range(N+shift):
        for e, _, r in coeff:
            lam.append(r+s*p)
            w.append(v(e) + (p+1)*t + p*r + s*b2(p) - shift*lam[-1])
    assert lam == sorted(set(lam))
    dates = range(-shift, 2*size-1-shift)
    err = min((N-m)*t + s*(b2(N)-b2(m)) for m in dates)
    assert not w[size:] or max(w[:n]) < min(w[size:])
    assert err > max(w[:n]) + 2*sum(lam[:size-1])
    V2 = sum(sorted(w)[:n]) + sum(2*(n-1-a)*lam[a] for a in range(n))
    V3 = 0
    for a in range(n):
        p, m = min(levels, a//u), 2*(n-1-a)-shift
        if p < levels:
            V3 += j*p + k*min(ff(p, m), ff(p+1, m))
        else:
            V3 += j*min(m, levels) + k*ff(levels, m)
    other = extra_divisor(s, k, u, n)

    def growth(m):
        return (max(1, q)**b2(m) * max(1, c)**max(0, m)
                * max(1, 1/c)**max(0, -m))

    radius = max(max(h, 1/h) for _, h, _ in coeff)
    b = max(map(abs, dates))
    base = radius**b * (zbound + b*sum(abs(e) for e, _, _ in coeff))
    upper = factorial(n) * base**n * prod(growth(2*i-shift)
                                          for i in range(size))
    return V2, V3, other, upper, err, growth, base


def check(blocks, N=18, n=6, extra=1, shift=1):
    data = model(blocks)
    s, k, t, j, c, q, scale, h0, coeff = data
    u = len(coeff)
    panels = ["".join(a*i+b for a, b in blocks) for i in range(N)]
    bits = "".join(panels)
    # Lift this entire word at a positive representative.
    mod = 1 << len(bits)
    slope, add = affine(bits)
    x = mod + (-int(add*mod)*pow(int(slope*mod), -1, mod)) % mod
    z = {0: scale*(x+h0)}
    assert z[0].denominator == 1
    for i, part in enumerate(panels):
        for bit in map(int, part):
            assert x % 2 == bit
            x = (3**bit*x + bit)//2
        z[i+1] = scale*(x+h0)
        assert z[i+1].denominator == 1
        assert z[i+1] == c*q**i*z[i] + sum(e*h**i for e, h, r in coeff)
    if u == 0:
        at_least(z[0], 2, N*t + s*b2(N))
        return 0, 0
    size, levels = n+extra, n//(u+1)
    for i in range(-1, -shift-1, -1):
        z[i] = (z[i+1] - sum(e*h**i for e, h, r in coeff))/(c*q**i)
    bounds = budgets(data, N, n, size, shift, levels, abs(z[0]))
    V2, V3, other, upper, err, growth, base = bounds

    atoms = []
    for p in range(N+shift):
        for e, h, r in coeff:
            node = h*q**(-p-1)
            mass = -e*c**(-p-1)*h**p*q**(-b2(p+1))
            assert v(node) == r + s*p
            assert v(mass) == v(e) + (p+1)*t + p*r + s*b2(p)
            atoms.append((node, mass))
    for m in range(-shift, 2*size-1-shift):
        assert abs(z[m]) <= base*growth(m)
        at_least(z[m]-sum(mass*node**m for node, mass in atoms), 2, err)

        def term(p, e, h):
            return e*c**p*h**(m-p-1)*q**ff(p, m)

        homogeneous = z[0]*c**m*q**b2(m)
        direct = sum(term(p, e, h) for p in range(min(0, m), max(0, m))
                     for e, h, r in coeff)
        assert z[m] == homogeneous + (direct if m >= 0 else -direct)
        residual = z[m]
        for p in range(levels):
            for e, h, r in coeff:
                y = term(p, e, h)
                at_least(y, 3, j*p + k*min(ff(p, m), ff(p+1, m)))
                residual -= y
        at_least(residual, 3, j*min(m, levels) + k*ff(levels, m))

    count = 0
    choices = list(combinations(range(size), n))
    for irow, row in enumerate(choices):
        for col in choices[irow:]:
            val = determinant([[z[i+l-shift] for l in col] for i in row])
            if not val:
                continue
            count += 1
            assert abs(val) <= upper
            assert v(val) >= V2 and v(val, 3) >= V3
            remaining = val / F(2)**V2 / F(3)**V3 / other
            assert remaining.denominator == 1
            if extra == shift == 0:
                assert v(val) == V2
    assert count > 0
    return u, count


def leading_terms():
    # The two limiting inequalities at the rational endpoint gamma <= 8/5.
    eta, t, gamma = F(1, 6), F(1, 3), F(8, 5)
    assert 3**5 < 2**8
    for u in (1, 2):
        binary = F(2*u+1, 6*u*u) - eta/(2*u)
        ternary = (t*(1-eta) - t*t*(u*(1-eta/2)+F(1, 2))
                   + u*(u+1)*t**3/3)
        correction = t-u*t*t/2 - (t+eta)**2/4
        real = F(2, 3)-eta+eta**2/2
        first = binary + gamma*ternary - (gamma-1)*real
        second = F(1, 2*u) + gamma*correction - (gamma-1)*(1-eta/2)**2
        assert min(first, second) > 0
        if u == 2:
            assert (first, second) == (F(7, 1080), F(1, 720))
        else:
            assert (first, second) == (F(1103, 3240), F(49, 144))


def check_lifts():
    assert 100**5 < 2**8 * 33**5
    for x in range(1, 33):
        y = x
        for _ in range(256):
            if y == 1:
                break
            y = (3*y+1)//2 if y % 2 else y//2
        assert y == 1
    for x in range(1, 257):
        states = [x]
        bits = ""
        for _ in range(8):
            y = states[-1]
            bits += str(y % 2)
            states.append((3*y+1)//2 if y % 2 else y//2)
        for i, y in enumerate(states):
            slope, add = affine(bits[:i])
            assert y == x*slope+add <= 256*slope+add
            at_least(y-add, 3, bits[:i].count("1"))
            for j in range(i+1, len(states)):
                f, g = affine(bits[i:j])
                mod = 2**(j-i)
                residue = (-int(g*mod)*pow(int(f*mod), -1, mod)) % mod
                assert y % mod == residue
                if i == 0 and j == 8:
                    assert (residue or mod) == x
    print("Starts through 32 and both readings on every eight-bit word passed.")


def size_test():
    # The word is a template. We construct no orbit for this size test.
    data = model([("1", "0"), ("1", "0")])
    assert data[6:8] == (4, 1)
    bound = 4*((1 << 51) + 1)
    b, t, other, upper, _, _, _ = budgets(data, 90, 30, 30, 0, 10, bound)
    assert (b, t, other.bit_length()) == (11620, 5740, 1535)
    assert other == prod((9**i-4**i)**(3*(10-i)) for i in range(1, 10))
    # The full product rules out X <= 2**51. No pair of the three
    # displayed factors suffices for this choice of parameters.
    factors = (2**b, 3**t, other)
    assert prod(factors) > upper
    assert all(x*y <= upper for x, y in combinations(factors, 2))
    # This strength does not come from rounding up the size bound.
    assert budgets(data, 90, 30, 30, 0, 10, 4*((1 << 52)+1))[3] > prod(factors)
    print("N=90, n=30: all three factors needed for the displayed size test.")


CASES = [
    [("1", "0")],
    [("11", "10")],
    [("01", "")],
    [("011", "1"), ("101", "")],
    [("101", "0"), ("110", "1")],
    [("10", "1"), ("1011", "1"), ("110", "")],
    [("1", ""), ("1", "01"), ("100", "")],
    [("1", ""), ("001", "1")],
    [("01111", "0"), ("11110", "01")],
    [("1", "0"), ("1", "0")],
    [("00", "1")],
    [("1", "0"), ("1", "01"), ("11", "00"), ("111", "0")],
]


if __name__ == "__main__":
    leading_terms()
    check_lifts()
    size_test()
    result = [check(b) for b in CASES]
    for b in CASES:
        check(b, extra=0, shift=0)
    assert set(u for u, _ in result) == set(range(5))
    print("Patterns:", len(result), "nonzero shifted minors:", sum(c for _, c in result))
