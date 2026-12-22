"""The elementary collision calculation in the comparative review.

The two rational loops give 19 distinct words in one nonzero residue.
This is a control for the independence model, not a bound on the actual
number of collisions. The universal inequality (*) remains unproved.
"""
from collections import Counter


def return_numerator(word):
    result = 0
    for t, e in enumerate(word):
        result = 3**e * result + (e << t)
    return result


def entropy():
    for q in (21, 22, 23):
        # q H(5/8) < q-1, after clearing logarithms and denominators.
        ok = 8**(8*q) < 2**(8*(q-1))*(5**5*3**3)**q
        assert ok == (q >= 22)
    assert not [(S, K) for S in range(1, 22) for K in range(S+1)
                if 8*K > 5*S and 3**K < 2**S]


def controls():
    S, K = 27, 17
    D = 2**S-3**K
    assert D == 5077565
    counts = Counter()
    words = set()
    for x0, expected in ((187, 10), (347, 9)):
        states = []
        x = x0
        for _ in range(S):
            states.append(x)
            x = (3*x+5)//2 if x % 2 else x//2
        assert x == x0 == min(states) and len(set(states)) == S
        data = Counter()
        for j, y in enumerate(states):
            w = tuple(z % 2 for z in states[j:]+states[:j])
            assert w not in words and sum(w) == K
            words.add(w)
            B = return_numerator(w)
            assert 5*B == D*y
            assert 2*return_numerator(w[1:]+w[:1]) == 3**w[0]*B + w[0]*D
            data[B % D] += 1
        assert data[2*D//5] == expected
        counts.update(data)
    assert counts[2*D//5] == 19
    print("Two rational loops contribute 19 distinct words at residue", 2*D//5)


if __name__ == "__main__":
    entropy()
    controls()
