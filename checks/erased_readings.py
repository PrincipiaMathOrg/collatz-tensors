"""Companion to Paper 02. Exact finite controls for deleted readings.

Integer arithmetic only. The large-period analytic input is cited in the
paper. The exponent 13.3 is used as the rational 133/10.
"""
from itertools import combinations, product
from math import gcd, prod
from fractions import Fraction
from cyclic_algebra import correction


def has_arc(r, surplus, g):
    """Any r-vertex path of total gap r+surplus with numerator divisible by g?"""
    upper = 3**(r-1)+2**surplus*(2*3**(r-1)-2**r)
    for b in range(g, upper+1, 2*g):
        left = r+surplus
        for j in range(r-1,0,-1):
            b -= 3**j
            if b <= 0:
                break
            # The remaining numerator is odd after removing the gap.
            e = (b & -b).bit_length()-1
            assert e >= 1
            b >>= e
            left -= e
        else:
            if b == 1 and left >= 1:
                return True
    return False


def uniform_bound():
    # 2^(K/10) > 484 K^(133/10) from K = 2048 onward, by ratios.
    assert 2**2048 > 484**10 * 2048**133
    assert 2 * 2048**133 > 2049**133
    small = []
    ambiguous = []
    for k in range(2, 2048):
        M = 3**k
        s0 = M.bit_length()
        for s in (s0,s0+1):
            L = 2**s
            D = L-M
            # For fixed K, D^2/L increases strictly with S.
            if D**10 > 2**(5*s-k)*M**5:
                continue
            assert s == s0 and k <= 41
            small.append(k)
            n = 1
            while n**5 <= 2**(2*k):
                if D%n == 0 and D**2 < n*n*2**(s-k)*M:
                    # Residual group size n must meet both arc conditions.
                    g = D//n
                    ambiguous.append((k,n,g))
                    # Check the shorter arc first except when the larger
                    # one is ruled out by its size alone.
                    for r in range(1, k//2+1):
                        for a in range(s-k+1):
                            if 3**(k-r)*2**(s-k-a) <= g:
                                continue
                            if has_arc(r,a,g):
                                assert not has_arc(k-r,s-k-a,g)
                n += 1
    assert small == [2,3,4,5,6,8,9,10,11,13,15,17,20,22,27,29,34,41]
    assert ambiguous == [(3,1,5), (5,1,13), (6,5,59), (8,7,233),
                         (10,13,499), (17,71,71515), (41,17021,24704292946849)]
    print("Exceptional (K, group order, common divisor) before arc test", ambiguous)


def arc_gcd(q, erased, d):
    B, D = correction(q)
    if not erased:
        return gcd(D,d*B)
    edges = sorted(erased)
    w = q+q
    arcs = [w[i+1:j+1] for i,j in zip(edges, edges[1:]+[edges[0]+len(q)])]
    assert sum(map(len,arcs)) == len(q)
    return gcd(D, *(d*correction(a)[0] for a in arcs))


def valuation(t, p):
    assert t
    v = 0
    while t % p == 0:
        t //= p
        v += 1
    return v


def prime_divisors(t):
    p = 2
    while p*p <= t:
        if t%p == 0:
            yield p
            while t%p == 0:
                t //= p
        p += 1
    if t > 1:
        yield t


def determinant(rows):
    if not rows:
        return 1
    return sum((-1)**i*a*determinant([r[:i]+r[i+1:] for r in rows[1:]])
               for i,a in enumerate(rows[0]) if a)


def det_maximum(rows, k, p, v):
    coords = [[int(i==j) for j in range(k)] for i in range(k)]
    forms = [(r,v) for r in rows] + [(r,0) for r in coords]
    best = 0
    for base in combinations(forms, k):
        det = determinant([r for r,_ in base])
        if det:
            best = max(best,sum(w for _,w in base)-valuation(det,p))
    return best


def verify_readings(q):
    k = len(q)
    B,D = correction(q)
    assert D > 0
    edges = [[a*int(i==j)-3*int((i+1)%k==j) for j in range(k)]
             for i,a in enumerate(q)]
    assert abs(determinant(edges)) == D
    for mask in product((0,1),repeat=k):
        erased = [i for i,t in enumerate(mask) if t]
        keep = [r for r,t in zip(edges,mask) if not t]
        for d in (1,5):
            m = arc_gcd(q, erased, d)
            if len(erased) <= 1:
                assert m == gcd(D,d*B)
            if len(erased) >= 2 and d == 1:
                assert (D//m)**5 > 2**(2*k)
            for p in prime_divisors(D):
                v = valuation(D,p)
                before = det_maximum(keep,k,p,v)
                after = det_maximum(keep+[[d]*k],k,p,v)
                assert after-before == valuation(D//m,p)
            if D**k <= 40000:
                # Direct enumeration independent of the minor calculation.
                outputs = {d*sum(z)%D for z in product(range(D), repeat=k)
                           if all(sum(a*b for a,b in zip(row,z))%D == 0
                                  for row in keep)}
                assert outputs == set(range(0,D,m))
    # Compare the coefficients of the exterior maximum on a group of order D.
    if D <= 4000:
        for j in (1,2,3,5,D):
            f = [(h+j*B)%D for h in range(D)]
            # Number of components by direct permutation cycles.
            unvisited = set(range(D))
            cycles = 0
            while unvisited:
                h = next(iter(unvisited))
                cycles += 1
                while h in unvisited:
                    unvisited.remove(h)
                    h = f[h]
            assert D-cycles == D-gcd(D,j*B)
    print("All deletions and determinant readings", q, "D",D)


def rotation(q, i):
    return q[i:]+q[:i]


def check_prefix(q):
    k = len(q)
    q = min((rotation(q,i) for i in range(k)), key=correction)
    B,D = correction(q)
    t = 0
    while 3**t * D < 2*B+D:
        t += 1
    r = k-t
    if r <= 0:
        return
    b,delta = correction(q[:r])
    assert max(2*b,2*b+delta) < D
    for dims in ((3,)*r, q[:r]):
        if prod(dims) > 200000:
            continue
        tags = set()
        for digits in product(*(range(d) for d in dims)):
            s = 0
            p = 1
            for a,w in zip(digits,q):
                s,p = 3*s+a*p,p*w
            tags.add(s%D)
        assert len(tags) == prod(dims)
    print("Injective prefix", k, "retained",r, "D", D, "minimum", Fraction(B,D))


def five_loop(y):
    a = y
    q = []
    while True:
        a = 3*a+5
        d = a & -a
        q.append(d)
        a //= d
        if a == y:
            break
        assert len(q) < 17
    q = tuple(q)
    B,D = correction(q)
    assert len(q) == 17 and D == 5077565
    assert B*5 == y*D and D//gcd(D,B) == 5
    assert D-gcd(D,B) == 4062052 and D == gcd(D,5*B)
    for i,j in combinations(range(17),2):
        for d in (1,5):
            m = arc_gcd(q,[i,j],d)
            assert (d*D//m)**5 > 2**34
    jump = min(gcd(D,B)//arc_gcd(q,[i,j],1) for i,j in combinations(range(17),2))
    assert jump == {187:1015513,347:14303}[y] and jump**5 > 2**34
    assert min(correction(rotation(q,i))[0] for i in range(17)) == B
    assert min(q)>=2 and 5*27 < 8*17 and B > 32*D
    print("Denominator five",y, q, "B", B, "D",D)
    check_prefix(q)


if __name__ == "__main__":
    uniform_bound()
    for q in [(4,), (8,), (2,8), (4,4), (2,4,4), (2,2,8), (2,2,4,8),
              (2,2,4,4,4)]:
        verify_readings(q)
        check_prefix(q)
    for q in [(2,2,2,2,4,4,2,4,10), (2,4,4)*4, (4,)*10, (2,2,2,4,8,2,8,4)]:
        if prod(q)>3**len(q):
            check_prefix(q)
    for y in (187,347):
        five_loop(y)
