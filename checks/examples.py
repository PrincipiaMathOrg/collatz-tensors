"""Small exact examples. Each tuple in a support represents one entry equal to 1."""
from fractions import Fraction
from itertools import product
from math import lcm, prod

from atgd_reversal_semigroup import box, signal
from crossings import shortcut, crossings


def residues():
    # Flatten from u to its tuple of outputs. Each row is a unit vector.
    support = [(u, u % 4, (3*u + 1) % 8) for u in range(16)]
    before = len({a for u, a, b in support})
    after = len({(a, b) for u, a, b in support})
    assert (before, after) == (4, lcm(4, 8))
    print("1  Affine observation ranks", before, after, "(one extra bit)")


def two_cuts():
    # Actual odd segment 3 -> 5 -> 1. Only its first step has one halving.
    q = (2, 16)
    weights, M, L, B = signal(q)
    assert B == L - 3*M
    for bases in [(3, 3), q]:
        exponents = box(weights, bases)
        # Multiplication in the quotient. Terms outside this basis vanish.
        support = {(i, j, i+j) for i in exponents for j in exponents
                   if i+j in exponents}
        rank = sum(j == B for i, j, k in support)
        # Different inputs have different surviving outputs in this slice.
        assert rank == len({k for i, j, k in support if j == B})
        no_carry = [(bases, d, tuple(x+1 for x in d))
                    for d in product(*(range(r) for r in bases))
                    if all(x+1 < r for x, r in zip(d, bases))]
        assert len(no_carry) == prod(r-1 for r in bases) <= rank
        print("2,3  Bases", bases, "shift rank", rank, "zero-carry rank", len(no_carry))


def walsh():
    # Deadline test on four bins. Raw first parity contraction, before scaling.
    support = []
    for x in range(16, 32):
        y = x
        for _ in range(20):
            y = shortcut(y)
        support.append((x//4, x%4, int(y not in (1, 2))))
    scores = [sum((2*(i%2)-1)*e for v, i, e in support if v == b)
              for b in range(4, 8)]
    assert len(support) == 16 and all(abs(s) <= 2 for s in scores)
    print("4  Walsh signed sums", scores)


def crossing():
    for h, k in [(7, 4), (2, 1)]:
        xs, P, M, _, distinct = crossings(41, [2]*6, h, k)
        support = []
        for z in product((0, 1), repeat=6):
            w = sum(d*x for d, x in zip(z, xs))
            support.append((z, w % (2**h), w % (3**k)))
        assert len({(u, v) for z, u, v in support}) == distinct
        print("5  Joint residue rank", distinct, "of", len(support), "M, P", M, P)


def paths():
    blocks = ("10", "110")
    word = "".join(blocks[b] for b in (0, 1, 0))
    support = [(t, word[:t].count("1"), int(b)) for t, b in enumerate(word)]
    assert all(j + b == k for (_, j, b), (_, k, _) in zip(support, support[1:]))
    print("6  Substituted path (time, odd count, departure)", support)
    # Return blocks AB^a and AB^b. Occurrences are indexed by block,
    # position and letter. Weight each by the slope of its preceding prefix.
    a, b = 1, 3
    rA, rB = (Fraction(2**len(w), 3**w.count("1")) for w in blocks)
    columns = []
    for n in (a, b):
        weights = [0, 0]
        prefix = Fraction(1)
        for letter in [0] + [1]*n:
            weights[letter] += prefix
            prefix *= (rA, rB)[letter]
        columns.append(weights)
    (u, v), (w, x) = columns
    det = u*x - v*w
    assert det == rA * rB**a * sum(rB**i for i in range(b-a))
    print("7  Weighted return determinant", det)


def panels():
    # The integer 193528050 starts with the seven words 1**j followed by 0.
    from growing_repetitions import budgets, determinant, model, v
    x = 193528050
    z = [2*(x+1)]
    for j in range(7):
        for bit in "1"*j + "0":
            assert x % 2 == int(bit)
            x = shortcut(x)
        z.append(2*(x+1))
    hankel = [z[i:i+3] for i in range(3)]
    value = determinant(hankel)
    lower = budgets(model([("1", "0")]), 7, 3, 3, 0, 1, z[0])[0]
    assert v(value) == lower == 18
    print("8  Hankel determinant", value, "exact power of two", lower)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    residues()
    two_cuts()
    walsh()
    crossing()
    paths()
    panels()
