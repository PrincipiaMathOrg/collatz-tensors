"""Exact replay of the finite claims in substitution-tensor.md."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd

MASK = [(1,0,0), (1,1,1), (1,-1,-1), (-1,3,2), (-1,-3,-2)]
SAMPLE = '1010101010110101011011101110110101010101010101010101010101010101010101101010101010'


def p5(w):
    a,b,c,d,e,f,g=w
    L=Counter([0,1-c,d-1])
    M=Counter([2-a-b-c,d+e+f-2])
    y=c+d+e-a-g
    if M-L or y not in (0,1):return
    return y

def bits(w):return ''.join(map(str,w))
def vertices(no00=True):
    E={}
    for w in product((0,1),repeat=7):
        if no00 and min(a+b for a,b in zip(w,w[1:]))==0:continue
        if p5(w) is None:continue
        E.setdefault(bits(w[:-1]),[]).append(bits(w[1:]))
    V=set(E)
    while True:
        W={y for x in V for y in E[x] if y in V}&{x for x in V if any(z in V for z in E[x])}
        if W==V:return {x:[y for y in E[x] if y in V] for x in sorted(V)}
        V=W
def paths(G,x,y,n,partial=''):
    if not n:
        if x==y: yield partial
    else:
        for v in G[x]:yield from paths(G,v,y,n-1,partial+x[3])
def rel(G):
    A=[{x:{x} for x in G}]
    while True:
        A.append({x:set.union(*(A[-1][z] for z in G[x])) for x in G})
        if min(map(len,A[-1].values()))==len(G):break
        assert len(A)<100
    return A
def haspat(A,d,e,bits):
    d,e=min(d,len(A)-1),min(e,len(A)-1)
    return any(x[3]==bits[0] and y[3]==bits[1] and z[3]==bits[2] for x in A[0] for y in A[d][x] for z in A[e][y])


def output(w):
    n = len(w)
    return bits([p5(tuple(int(w[t%n]) for t in range(i-3,i+4))) for i in range(n)])


def heights(w, initial=0):
    J = [initial]
    for b in w:
        J.append(J[-1]+int(b))
    return J


def expand(w, blocks, ht):
    v = ''.join(blocks[int(b)] for b in w)
    s,k = len(v),v.count('1')
    x,y = ht
    H = heights(v,y)
    # Absolute time x is the boundary of the first block.
    def vertex(i):
        q,t = divmod(i-x,s)
        return H[t]+q*k
    return s,k,vertex


def lap(s,k,H):
    word = [H(t+1)-H(t) for t in range(s)]
    a = 0
    for t,b in enumerate(word):
        a = a*3**b + b*2**t
    d = 2**s - 3**k
    X = [F(a,d)]
    for b in word:
        X.append((3**b*X[-1]+b)/2)
    assert X.pop()==X[0]
    return X


def test_tensor(w, blocks):
    n = len(w)
    m = w.count('1')
    s0,s1 = map(len,blocks)
    k0,k1 = [b.count('1') for b in blocks]
    delta = s0*k1-s1*k0
    def M(t,j):
        return (s0*t+(s1-s0)*j,k0*t+(k1-k0)*j)
    s,k,H = expand(w,blocks,(0,0))
    J = heights(w)
    first = sum(c*(J[h%n]+(h//n)*m-p) for c,h,p in MASK)
    s1p,k1p,G = expand(output(w),blocks,M(0,first))
    assert (s,k)==(s1p,k1p)==M(n,m)
    X = lap(s,k,H)
    Y = lap(s,k,G)
    R = [s*H(t)-k*t for t in range(s)]
    W = [s*G(t)-k*t for t in range(s)]
    terms = [(c,*M(h,p)) for c,h,p in MASK]
    for t in range(s):
        hist = Counter()
        z = F(0)
        for c,u,v in terms:
            hist[H(t+u)-v,H(t+u+1)-H(t+u)] += c
            z += c*F(3)**(G(t)-H(t+u)+v)*X[(t+u)%s]
        assert hist == Counter([(G(t),G(t+1)-G(t))])
        assert z==Y[t]
    poly = Counter()
    for c,u,v in terms:
        poly[k*u-s*v] += c
    support = [i for i,c in poly.items() if c]
    def width(v):
        return max(v)-min(v)
    def var(v):
        return F(sum(r*r for r in v),s)-F(sum(v),s)**2
    assert width(W)-width(R) == width(support)
    assert var(W)-var(R) == 2*delta**2*(2*m-n)*(3*n-4*m)
    return width(R),width(W)


def check_graph():
    g = vertices(False)
    assert len(g)==13 and g==vertices()
    A = rel(g)
    assert len(A)-1 == 23
    assert all(haspat(A,d,f,s) for d in range(1,24) for f in range(1,24)
               for s in ('011','101','110'))
    for x,w in [('010101','10'),('011101','1011'),('010101','1011010')]:
        assert w in paths(g,x,x,len(w))
    for w in ('10','1011','1011010',SAMPLE):
        for shift in range(len(w)):
            z = (w+w)[shift:shift+6] if len(w)>=6 else (w*5)[shift:shift+6]
            assert z in g
        assert set(output(w)) <= {'0','1'}


def check_direct():
    A,a = F(81,256),F(175,256)
    B,b = F(81,32),F(73,32)
    assert A*B<1<A*B**2
    assert (a+A*b)/(1-A*B)==F(11513,1631)
    for x in (0,1):
        left = (x-a)/A
        left2 = (left-b)/B
        left4 = ((left2-a)/A-b)/B
        right2 = B*(B*x+b)+b
        y = x+(left+left2-left4-right2)*A/B
        assert y==F(195841451807*x-353748584825,352638738432)


def check_sample(w):
    n,m = len(w),w.count('1')
    assert (n,m)==(82,45)
    s,k = 8*n-3*m,4*n
    assert (s,k)==(521,328) and gcd(s,k)==1 and 2**s>3**k
    assert all(any(w[j]=='0' and w[(j+r)%n]==w[(j+t)%n]=='1'
                   for j in range(n)) for r in range(1,n) for t in range(r,n))
    gaps = list(map(int,''.join('1121' if b=='1' else '2222' for b in w)))
    assert all(any(gaps[(i+h)%k]+gaps[(i+t)%k]<=a for i,a in enumerate(gaps))
               for h in range(1,k) for t in range(h,k))
    assert test_tensor(w,('10101010','11101')) == (3169,4057)
    # Vary both counts. Include a singular block matrix and opposite orientation.
    for pair in [('10','11011'),('101','110'),('1101','01'),('0','1')]:
        test_tensor(w,pair)


if __name__ == "__main__":
    check_graph()
    check_direct()
    check_sample(SAMPLE)
    print("OK. Graph, path identities on rational laps, minimum, width, variance and gap guards.")
