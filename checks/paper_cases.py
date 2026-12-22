"""Exact checks for the seven Collatz tensor papers.

Run with python -B checks/paper_cases.py. Only the standard library is used.
Finite controls do not establish the open estimates or the external inputs.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import prod

from atgd_return_incidence import log_interval, parameters


def step(x):
    return (3 * x + 1) // 2 if x % 2 else x // 2


def valuation(x, p):
    assert x > 0
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


def path(x, n):
    values = [x]
    for _ in range(n):
        values.append(step(values[-1]))
    return values


def affine_checks():
    assert 97**5 < 32**5 * 2**8 and 3**8 < 2**13
    rows = {x: path(x, 200) for x in range(1, 129)}
    assert all(1 in rows[x] for x in range(1, 65))
    assert rows[27][:12] == [27, 41, 62, 31, 47, 71, 107, 161, 242, 121, 182, 91]
    assert sum(x % 2 for x in rows[27][:11]) == 8
    for u in range(1, 100, 2):
        m, y = 30 + 2187*u, 27 + 2048*u
        assert y < m and path(y, 12)[-2:] == [3*m+1, step(m)]
    # All short mergers beginning inside the initial run of ones.
    for m in rows:
        for i in range(valuation(m+1, 2)+1):
            for y in range(1, m):
                k = 0
                for j, z in enumerate(rows[y][:15]):
                    if z == rows[m][i]:
                        assert j > i and k > i and m % 3**(k-i) not in {0, 1}
                    k += z % 2
    # The restricted shadow computation stops after the first 1.
    hits, maxima = [], []
    for a in range(3, 31, 3):
        top = 0
        for z in range(1, a+1):
            e = 0
            for r in range(1, rows[z].index(1)+1):
                e += rows[z][r-1] % 2
                v = rows[z][r]
                top = max(top, v)
                j = 1
                while 3**j*(a+1) - 2**j <= v:
                    if v <= 3**j*(a+1) - 2:
                        hits.append((a, z, r, e, j, v, v - 3**j*(a+1)))
                    j += 1
        maxima.append(top)
    assert maxima == [8, 8, 26, 26, 80, 80, 80, 80, 4616, 4616]
    assert hits == [(30, 27, 11, 8, 1, 91, -2)]
    for t in range(1, 6):
        for x in range(1, 10):
            p = sum(y % 2 for y in rows[x][:t])
            pairs = set()
            for u in range(3**t):
                z = x + (u << t)
                y = path(z, t)[-1]
                assert y == rows[x][t] + 3**p * u
                pairs.add((y % 3**t, z % 3**t))
            assert len(pairs) == 3**t and len({a for a, _ in pairs}) == 3**(t-p)
    print("01  Inverse restrictions and unique remainder-30 hit", hits[0])


def carry_rank(divisors):
    counts = Counter({0: 1})
    for q in divisors:
        new = Counter()
        for c, count in counts.items():
            for digit in range(q):
                new[(3*c+1+digit)//q] += count
        counts = new
    assert sum(counts.values()) == prod(divisors)
    return counts[0]


def semigroup_checks():
    assert [carry_rank(w) for w in [(2,4), (2,2,8), (2,8)]] == [3,13,11]
    w = (2,4)*3 + (2,2,8)*2
    assert all(prod(w[:i])**12 <= 2**(19*i) for i in range(1,13))
    assert 2**19 == prod(w) < 3**12
    assert carry_rank(w) >= 3**3 * 13**2 == 4563 > 2**12
    counts = Counter()
    for x in range(1, 128, 2):
        g = valuation(3*x+1, 2)
        y = (3*x+1) >> g
        h = valuation(3*y+1, 2)
        counts[min(g,4), min(h,4,max(1,7-g))] += 1
    assert [[counts[i,j] for j in range(1,5)] for i in range(1,5)] == [
        [16,8,4,4], [8,4,2,2], [4,2,1,1], [5,2,1,0]]
    scores = []
    sums = [F(0), F(0)]
    for a in range(1, 5):
        row = []
        for b in range(1, 5):
            q, d = 2**a, 2**b
            free = (q-1)*(d-1)
            rank = carry_rank([q,d])
            assert rank == free + max(0, d-4)
            for i, r in enumerate((rank, free)):
                z = 9 - 16*F(r, q*d) - 5*(a>=3)
                sums[i] += counts[a,b]*z
                if i == 0:
                    assert z >= 13 - 4*(a+b)
                    row.append(16*z)
        scores.append(row)
    assert scores == [[80,48,-32,-72], [48,0,-56,-84],
                      [-48,-104,-148,-170], [-56,-116,-154,-173]]
    assert sums == [-2, 51]
    floors = [533570,181609,63287,22231,7835,2766,977,345,122,43]
    for g, q in enumerate(floors, 1):
        term32 = F(2)**(16-48*g) / (1-F(1,2**g))**3
        assert F(q,10**6)**32 <= term32 < F(q+1,10**6)**32
    low = F(sum(floors),10**6)
    high = low + F(1,10**5) + F(1,2**14)
    assert low == F(162557,200000)
    assert F(16,7)**3 > F(1080,1000)**32
    assert F(16,11)**3 < F(1036,1000)**32
    assert (high**2 - F(44,32000))**5 < F(1,8) < low**10
    print("02  Terminal and no-carry sums", *sums)


def rise(N, a, b, length=40):
    """Construct a true rise with two prescribed residues."""
    assert N % 6 == 0 and b % 3
    k, c = valuation(N, 2), valuation(N, 3)
    O, D = N >> k, (N >> k) // 3**c
    d = next(i for i in range(1, 3**c + 1) if (2**i * b + 1) % 3**c == 0)
    x0 = a % N or N
    prefix = []
    y = x0
    for _ in range(k):
        prefix.append(y % 2)
        y = step(y)
    # The two affine permutations act transitively modulo D.
    paths = {y % D: ()}
    queue = [y % D]
    for v in queue:
        for bit in (0, 1):
            w = ((3**bit * v + bit) * pow(2, -1, D)) % D
            if w not in paths:
                paths[w] = paths[v] + (bit,)
                queue.append(w)
    assert len(paths) == D
    prefix.extend(paths[2**d * b % D])
    t, p, const = len(prefix), sum(prefix), 0
    for i, bit in enumerate(prefix):
        if bit:
            const = 3 * const + 2**i
    lo = -const * pow(3**p, -1, 2**t) % 2**t
    x0 = lo + 2**t * ((a - lo) * pow(2**t, -1, O) % O)
    x0 = x0 or 2**t * O
    z0 = (3**p * x0 + const) >> t
    r = max(length, c, z0.bit_length() + 1)
    while (2**r - 1) % D or (3**r - 1) % D:
        r += 1
    M, L = 3**p * O, 2**(k + d)
    u0 = (z0 + 1) * pow(2**r, -1, M) % M
    u1 = (2**d * b + 1) * pow(3**r, -1, L) % L
    u = u0 + M * ((u1 - u0) * pow(M, -1, L) % L)
    assert 0 < u < M * L and u % 2
    x = x0 + 2**t * ((2**r * u - 1 - z0) // 3**p)
    y = (3**r * u - 1) >> d
    assert x > 0 and (x - a) % N == (y - b) % N == 0
    w, score = x, 0
    for bit in prefix + [1] * r + [0] * d:
        assert w % 2 == bit
        score += (0, 0, 0, 4, 0, -9, 0, 4)[w % 8]
        w = step(w)
    assert w == y and score >= 4 * r - 13 - 9 * t
    return t, r, d, score


def digit_checks():
    assert F(3,4)**5 * F(3,2)**3 == F(6561,8192)
    example = (31,47,71,107,161,121,91,137,103,31)
    ds = (2,2,2,2,4,4,2,4,10)
    assert all(3*x+1 == q*y for x,y,q in zip(example,example[1:],ds))
    assert prod(ds) == 20480 and prod(q-1 for q in ds) == 243
    score = (0,0,0,4,0,-9,0,4)
    assert sum(score) == -1
    for x in range(1,1024,2):
        g = valuation(3*x+1,2)
        value = 16*(F(3,4) - (1-F(1,2**min(g,3)))) - 7*(g>=3)
        assert value == score[x%8] and 2*value >= 21-13*g
    for N in (6,12,30,42,72,120,900,1512,1800):
        for a,b in ((0,1),(N-1,N-1),(6,5),(27,26)):
            rise(N,a,b)
    print("03  Digit fractions, signed score and 36 prescribed endpoint pairs")


def walsh_checks():
    def sign(x):
        return 2*(x%2)-1

    nonempty = 0
    for ell in (2,3,4):
        size, X = 1 << ell, 1 << (2*ell)
        for v in range(X,2*X,size):
            data = [(sign(x), sign(x)*sign(step(x)), int(path(x,10*ell)[-1] > 2))
                    for x in range(v,v+size)]
            p = F(sum(y for u,q,y in data),size)
            c = F(sum(q*y for u,q,y in data),size)
            d = F(sum(u*y for u,q,y in data),size)
            pairs = [(u,w,q) for (u,q,y),(w,_,z) in product(data, repeat=2) if y!=z]
            nonempty += int(bool(pairs))
            assert F(len(pairs),size**2) == 2*p*(1-p)
            assert F(sum(q for u,w,q in pairs),size**2) == (1-2*p)*c
            assert -F(sum(u*w for u,w,q in pairs),size**2) == 2*d*d
    assert nonempty > 0
    for n in range(2,9):
        E, C = F(0), [F(0)] * n
        for x in range(1,n+1):
            bits = list(map(sign,path(x,2*n)))
            a = [(bits[2*j]+bits[2*j+1])//2 for j in range(n)]
            E += F(sum(a)**2, x*x*n*n)
            for h in range(n):
                C[h] += F(sum(y*a[(j+h)%n] for j,y in enumerate(a)), x*x*n)
        assert sum(C) == n*E
        for q in range(1,n+1):
            costs = [sum((C[(i-j)%n] for i in R for j in R if i!=j), F()) / q**2
                     for R in combinations(range(n),q)]
            avg = sum(costs)/len(costs)
            assert min(costs) >= E-C[0]/q
            assert avg == (1-F(1,q))*(n*E-C[0])/(n-1) <= E
    print("04  Paired signs and all shifts through size 8")


def crossing_checks():
    assert 5**40 < 2**55 * 3**24 and 46**8 < 2**13 * 15**8
    assert 23*51 < 2*12*49 and 3**15 > 2**22
    assert F(9*33+5,4*33)**5 < 2**6
    assert [(p,g) for p in range(1,9) for g in range(2,8)
            if 31*p+65 <= 49*g and 5*g < 3*p+8] == [(1,2)]
    for x in range(1,513):
        z = path(x,21)
        s = p = 0
        for i in range(20):
            u,v,w = z[i:i+3]
            up, down = v < 2*u <= w, u == 2*v and v == 2*w
            charge = 2*up - 3*down
            assert charge == (-3,0,0,2)[u%4]
            if up or down:
                heights = [u,w] if up else [w,v,u]
                assert len({sum(a*b for a,b in zip(row,heights))
                            for row in product(range(2), repeat=len(heights))}) == 2**abs(charge)
            p += u%2
            s += charge
            assert s >= 5*p-3*(i+1)-2
    # Two examples of the circle bound, even when the signs vary.
    arc = path(47,18)
    ys = [z for i,z in enumerate(arc) if z == min(arc[i:])]
    assert ys == [47,71,91,103,155,175,263,395,593,890]
    for L in (ys, [(-1)**i * (x+i) for i,x in enumerate(ys)]):
        for M in (96,243,576,1024):
            count = len({sum(x*y for x,y in zip(z,L)) % M
                         for z in product(range(2),repeat=len(L))})
            assert count*(ys[0]+sum(abs(x-y) for x,y in zip(L,ys))) >= min(M,2*ys[-1])
            assert count*F(6,5)*ys[0] >= min(M,2*ys[-1])
    fake = (1,2,2,1,1,1,5)
    prev = (71,107,161,121,91,137,103,155,233,175,263)
    for x,y in zip(prev,prev[1:]):
        assert 3*x+1 in (2*y,4*y)
    assert all(sum(map(jump_gain,fake[i:])) < 0 for i in range(1,len(fake)))
    assert sum(map(jump_gain,fake)) == 0
    gap = (71 << sum(fake)) - 3**len(fake)*263
    assert gap == 6451 and 0 < F(gap,2**sum(fake)) < F(7,8)
    assert jump_intercept(fake)*2**sum(fake) == 3943
    bellman_checks()
    print("05  Signed crossings, jump inequalities and false lap", gap, "!=", 3943)


def jump_gain(g, a=3):
    return a if g == 1 else -(a+1)*(g-2)


def jump_intercept(word):
    val = F(0)
    for g in word:
        val = (3*val+1) / (1 << g)
    return val


def bellman_checks():
    def potential(d):
        assert d >= 1
        q, r = divmod(d-1, 3)
        return (F(2), F(13, 6), F(5, 2))[r] * F(3, 2)**q

    lower = F(7, 8)
    def slack(d, g):
        bound = potential(d)-1 if d else lower
        return 2**g * bound + 2 - 3*potential(d + 4*(g-2))

    assert [[slack(d,g) for g in range(2 if d else 3,6)] for d in range(4)] == [
        [0, F(11,8), F(75,16)],
        [0, F(1,4), F(9,8), F(29,8)],
        [F(1,6), F(1,12), F(5,12), F(617,96)],
        [F(1,2), F(1,2), F(65,16), F(385,32)]]
    factor = F(3, 2)**4
    assert (8-factor)*8*lower - 2*(factor-1) == F(199,16)
    for k in range(30):
        w = (1,) + (2,)*k + (1,3)
        assert jump_intercept(w) == F(7,8) - F(9,32)*F(3,4)**k
    samples = Counter()
    for k in range(1,8):
        for w in product(range(1,6), repeat=k):
            for a in (2,3):
                total = 0
                for g in reversed(w[1:]):
                    total += jump_gain(g,a)
                    if total >= 0:
                        break
                else:
                    total += jump_gain(w[0],a)
                    if total < 0:
                        continue
                    s = sum(w)
                    assert total == (2*a+1)*k - (a+1)*s + k - w.count(1)
                    if w != (1,):
                        assert 3*s >= 5*k and 0 <= total < a
                    if a == 3:
                        assert 0 < jump_intercept(w) < F(7,8)
                    samples[a] += 1
    print("Admissible finite jump samples", dict(samples))


def return_checks():
    # Commute the two possible orders, comparing the determinant directly.
    words = [''.join(t) for n in range(1,5) for t in product("01", repeat=n)]

    def column(w):
        h, f, g = 0, F(), F()
        for i,x in enumerate(w):
            if x == "1":
                f += F(1 << i, 3**h)
                h += 1
            else:
                g += F(1 << i, 3**h)
        return f,g

    for A,B in product(words,repeat=2):
        a,b = column(A)
        c,d = column(B)
        u,v = A+B, B+A
        change = parameters(v)[0]-parameters(u)[0]
        assert a*d-b*c == F(3)**(1-u.count("1")) * change
        if u == v:
            continue
        while u[0] == v[0]:
            u,v = u[1:],v[1:]
        while u[-1] == v[-1]:
            u,v = u[:-1],v[:-1]
        z,k = u.count('0'), u.count('1')
        assert 0 < abs(parameters(u)[0]-parameters(v)[0]) <= (2**z-1)*(3**k-2**k)
    # The constants in the two-repeated-word length proof.
    p = F(3,5)
    assert 97**64 < 2*96**64
    assert p/(1+p) == F(3,8) and 1/(1-p) == F(5,2)
    assert 1+3*p/(2-p) == F(16,7) < F(5,2)
    assert 1-F(3,8)*F(5,2) == F(1,16)
    assert F(8,3)-1-F(3,2)-F(1,16) == F(5,48)
    assert F(8,3)/F(5,48) == F(128,5)
    assert F(13,2)*F(128,5) < 167
    # Continued-fraction neighbors and external-base corollary.
    u,v = log_interval(2)
    z,w = log_interval(3)
    assert u > F(2,3)
    for a,b,c,d,t in (
        (10439860591, 6586818670, 103768467013, 65470613321, 69),
        (325919355854421968365, 205632218873398596256,
         1832377042509405162924, 1156101195880454988133, 150),
    ):
        assert a*d-b*c == 1
        assert F(c,d) < z/v < w/u < F(a,b)-F(1, 2**t)
        if t == 69:
            Kmin = b+d
            assert Kmin == 72057431991
        else:
            assert b+d > 2**70
    for coeff, target in ((167,4000000),(40,18000000)):
        assert F(3*Kmin,2*coeff*149) > target
        assert F(1<<70,coeff*(70+2*10**9*71)) > target
    assert (1+p)/(1-p-p*p) == 40
    assert (1/p-1-p-F(3,10000)-F(1,6000))/F(16001,10000) > F(1,25)
    print("07  Commutators, dictionary inequalities and rational neighbors")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    affine_checks()
    semigroup_checks()
    digit_checks()
    walsh_checks()
    crossing_checks()
    # Paper 06 has its own graph certificates.
    return_checks()
