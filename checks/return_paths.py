"""Small exact certificate for the two-token repetition lemma in Paper 07.

python -B checks/return_paths.py
"""
from fractions import Fraction as Q
from itertools import product

# Normalize |U| + |Z| = 1.  Integer triples represent affine functions
# a*x + b*r + c of x=|U| and r=visible length of the first token.
U, Z, R, ONE, ZERO = (1, 0, 0), (-1, 0, 1), (0, 1, 0), (0, 0, 1), (0, 0, 0)


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def mul(n, a):
    return tuple(n*x for x in a)


def sub(a, b):
    return add(a, mul(-1, b))


def cut(poly, f):
    """Intersect a closed convex polygon with f <= 0. Keep points and segments."""
    def evaluate(v):
        return f[0]*v[0] + f[1]*v[1] + f[2]
    out = []
    for v, w in zip(poly, poly[1:]+poly[:1]):
        a, b = evaluate(v), evaluate(w)
        if a <= 0:
            out.append(v)
        if a*b < 0:
            out.append(tuple((a*j-b*i)/(a-b) for i, j in zip(v, w)))
    return out


def failure(length, date):
    # L - 3*j/5 <= 1/200.
    return sub(sub(mul(200, length), mul(120, date)), ONE)


def constraints(word):
    yield sub(R, word[0])
    starts = [sub(R, word[0]), R]
    for letter in word[1:]:
        starts.append(add(starts[-1], letter))
    for i, letter in enumerate(word):
        start = max_start = starts[i]
        if i == 0:
            max_start = ZERO
        if letter == Z:
            # A visible Z segment of length g, beginning at b, has period <= x.
            g = sub(starts[i+1], max_start)
            yield failure(sub(g, U), add(max_start, U))
        for j in range(i+1, len(word)):
            if word[i] != word[j]:
                continue
            h = 1
            while j+h < len(word) and word[i+h] == word[j+h]:
                h += 1
            length = sub(starts[i+h], max_start)
            date = add(starts[j], sub(max_start, start))
            yield failure(length, date)


def verify(word):
    poly = [(Q(1, 6), Q(0)), (Q(1), Q(0)), (Q(1), Q(1)), (Q(1, 6), Q(1))]
    for f in constraints(word):
        poly = cut(poly, f)
        if not poly:
            return True
    raise AssertionError((word, poly))


def main():
    assert 97**5 < 32**5 * 2**8  # 3+1/32 < 2**(8/5)
    assert Q(2, 5) * 31 < 13
    # In the x < 1/6 case, t <= 4.16 x + 2.6/200.
    # A full Z implies 1 <= 5.096 x + 2.56/200, impossible.
    assert Q(5096, 1000)/6 + Q(256, 100)/200 < 1
    checked = 0
    for w in product((U, Z), repeat=12):
        if any(a == b == Z for a, b in zip(w, w[1:])):
            continue
        verify(w)
        checked += 1
    assert checked == 377
    print("empty exact polygons", checked)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
