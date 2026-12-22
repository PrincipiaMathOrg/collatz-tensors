"""Cyclic digit algebra. Exact small controls, no period frontier."""
from fractions import Fraction
from itertools import product
from math import gcd, prod
from random import Random


def correction(q):
    b = 0
    p = 1
    for radix in q:
        b, p = 3*b+p, radix*p
    return b, p-3**len(q)


def reduce_q(q, a):
    a = list(a)
    while True:
        done = True
        for i, radix in enumerate(q):
            if a[i] >= radix:
                f, a[i] = divmod(a[i], radix)
                a[(i+1) % len(a)] += 3*f
                done = False
        if done:
            return tuple(a)


def top(q, a):
    return reduce_q(q, a) == tuple(d-1 for d in q)


def cartier(q, a, p):
    s = [j+1-d for d,j in zip(q,a)]
    if p == 2:
        u = [k % 2 for k in s]
    else:
        assert p == 3
        v = [d*k % 3 for d,k in zip(q,s)]
        u = v[-1:]+v[:-1]
    w = [k+3*m-d*n for d,k,m,n in zip(q,s,u,u[1:]+u[:1])]
    assert all(t%p == 0 for t in w)
    b = tuple(d-1+t//p for d,t in zip(q,w))
    assert min(b) >= 0
    return b


def check(q):
    k = len(q)
    L = prod(q)
    b,D = correction(q)
    assert D > 0 and gcd(D,6) == 1
    assert top(q, (3,)*k) == (b%D == 0)
    labels = list(product(*(range(d) for d in q)))
    index = {s:i for i,s in enumerate(labels)}
    f = [index[reduce_q(q,[x+1 for x in a])] for a in labels]
    f2 = [f[y] for y in f]
    f3 = [f[y] for y in f2]
    assert len(set(f2)) == D+1
    rec = set(f3)
    assert len(rec) == D
    # Independent rank by counting components of the restricted permutation.
    seen = set()
    periods = []
    for i in rec:
        if i in seen:
            continue
        j = i
        loop = 0
        while j not in seen:
            seen.add(j)
            j = f[j]
            loop += 1
        assert i == j
        periods.append(loop)
    assert len(periods) == gcd(D,b)
    assert set(periods) == {D//gcd(D,b)}
    assert all(f[i]==i for i in rec) == (b%D == 0)
    assert len(set(f)) >= D+2**k
    g = Random(11)
    for _ in range(100):
        a = g.choice(labels)
        c = g.choice(labels)
        for p in [2,3]:
            w = cartier(q,a,p)
            assert top(q,[x+p*y for x,y in zip(a,c)]) == top(q,[x+y for x,y in zip(w,c)])
        assert cartier(q,cartier(q,a,2),3) == cartier(q,cartier(q,a,3),2)
    print(q, 'x0', Fraction(b,D), 'L',L, 'origin rank',len(set(f))-D,
          'binary',2**k, 'difference rank',D-len(periods))


if __name__ == "__main__":
    for q in [(4,), (4,4), (2,4,4), (2,2,4,4,4), (2,4,4)*2,
              (2,2,2,4,8), (2,8,4,4), (2,2,2,2,4,4,2,4,10)]:
        check(q)
