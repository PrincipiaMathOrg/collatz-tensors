"""Exact finite part of return-incidence.md and small algebraic controls.

python -B checks/atgd_return_incidence.py
No floating point, no external packages. Run with assertions enabled.
"""
from fractions import Fraction as Q
from itertools import product
from math import gcd


def log_interval(t, n=100):
    z = Q(t - 1, t + 1)
    lo = 2 * sum(z**j / j for j in range(1, 2*n, 2))
    return lo, lo + 2*z**(2*n+1) / ((2*n+1)*(1-z*z))


def cutoff():
    # 2**4.5 < 23, ln(3) < 2.  Real estimate in Theorem 9.4.
    assert Q(7, 5) * 30**5 * 23 * 2 < 2*10**9
    assert 5*10**9 * (1+50) * 10 < (1 << 50)
    a, b = 9115015689657667, 5750934602875680
    c, d = 766512153894657, 483615324366283
    assert a*d-b*c == 1 and b+d > (1 << 50)
    u, v = log_interval(2)
    z, w = log_interval(3)
    assert Q(c, d) < z/v < w/u < Q(a, b)-Q(1, 1 << 110)
    assert (3*50 + 2*112) * 10 < 4096
    assert 22**3 < 2**5 * 7**3

    candidates = []
    power = 1
    for k in range(1, 4097):
        power *= 3
        s = power.bit_length()
        gap = (1 << s) - power
        if gap**4 << (k//3) <= (2*k)**6 << (4*s):
            candidates.append((k, s, (k << s)//(3*gap)))
    largest = max(candidates, key=lambda t: t[2])
    assert len(candidates) == 179 and largest == (253, 401, 27155)
    assert candidates[-1] == largest
    print("K retained, largest (K,s,m bound)", len(candidates), largest)
    top = (0, 0)
    for start in range(1, largest[2]+1, 2):
        x = start
        for t in range(1001):
            if x == 1:
                top = max(top, (t, start))
                break
            x = (3*x+1)//2 if x % 2 else x//2
        else:
            raise AssertionError(start)
    print("odd starts reaching 1, maximum (time,start)", (largest[2]+1)//2, top)


def return_set(word, mark):
    pos = [i for i, e in enumerate(word) if e == mark]
    return {b-a-1 for a, b in zip(pos, pos[1:]+[pos[0]+len(word)])}


def parameters(word):
    p = 0
    for i, e in enumerate(word):
        if e == '1':
            p = 3*p+(1 << i)
    return p, (1 << len(word)) - 3**word.count('1')


def regression():
    # A primitive seed with admissible slope and both return choices blocked.
    seed = '11101100'
    assert return_set(seed, '0') == {0, 2, 3}
    assert return_set(seed, '1') == {0, 1, 2}
    assert parameters(seed) == (251, 13) and parameters('10') == (1, 1)
    # Consecutive weights on the actual finite prefix from 3 do not close.
    x, word = 3, ''
    for _ in range(4):
        word += str(x % 2)
        x = (3*x+1)//2 if x % 2 else x//2
    p, signed = parameters(word)
    assert (1 << len(word))*(x-3) == p-3*signed and x != 3

    examined = positive = proper = 0
    steps = list(product((0, 1), ((0, 1), (0, 2), (1, 3), (2, 5))))
    for chain in product(steps, repeat=3):
        pair = ('0', '1')
        stages = []
        charge = 1
        for flip, (a, b) in chain:
            A, B = pair[flip], pair[1-flip]
            C, F = A+B*a, A+B*b
            u, v, d = 1 << len(B), 3**B.count('1'), b-a
            G = sum(u**j*v**(d-1-j) for j in range(d))
            charge *= G
            stages.append((A, B, a, b, C, F, flip, G))
            pair = C, F
        for letter in (0, 1):
            word = pair[letter]+pair[1-letter]*3
            p, signed = parameters(word)
            D = abs(signed)
            if D == 1:
                continue
            examined += 1
            positive += signed > 0
            common = gcd(p, D)
            proper += 1 < common < D
            assert charge % common == 0

            def unit(U):
                return (1 << len(U))*pow(3, -U.count('1'), D) % D

            # Compute the two coordinates directly at the last stage.
            vec = [0, 0]
            w = 1
            for i in [letter]+[1-letter]*3:
                vec[i] = (vec[i]+w) % D
                w = w*unit(pair[i]) % D
            assert w == 1 and vec[letter] == 1
            for A, B, a, b, C, F, flip, G in reversed(stages):
                r, t = unit(A), unit(B)
                assert unit(C) == r*t**a % D and unit(F) == r*t**b % D
                ra = r*sum(t**i for i in range(a)) % D
                rb = r*sum(t**i for i in range(b)) % D
                assert (rb-ra-r*t**a*G*pow(3, -(b-a-1)*B.count('1'), D)) % D == 0
                l, h = vec
                vec = [(l+h) % D, (ra*l+rb*h) % D]
                if flip:
                    vec.reverse()
            direct = [0, 0]
            w = 1
            for e in word:
                direct[int(e)] = (direct[int(e)]+w) % D
                w = w*unit(e) % D
            assert vec == direct and w == 1
            assert gcd(D, *vec) == common
    assert positive and proper
    print("tests, positive, nontrivial partial cancellation", examined, positive, proper)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    cutoff()
    regression()
