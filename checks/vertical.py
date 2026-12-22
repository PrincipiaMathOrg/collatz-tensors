"""Finite illustrations for the carry obstructions of Paper 03, pp. 14-23.

No monotonicity assumption is inferred from finite tests.
"""
from itertools import product


def update(r, s):
    nxt = tuple((x+u*(x % 2))//2-y % 2 for u, x, y in zip(r, s, s[1:]+s[:1]))
    assert all(-1 <= t <= a-1 for a, t in zip(r, nxt))
    return nxt


def lift(r, s):
    """Choose the least nonnegative integer start of a local solution."""
    scale, p, B = 1, 1, 0
    for a, b in zip(r, s):
        B = a*B+scale*b
        p *= a
        scale *= 2
    z = -B*pow(p, -1, scale) % scale
    yield z
    for a, b in zip(r, s):
        z, rem = divmod(a*z+b, 2)
        assert not rem
        yield z


def homogeneous(r, z):
    """Intersect the floor intervals after clearing all powers of three."""
    scale = 3**len(r)
    lo, hi = z[0]*scale, (z[0]+1)*scale
    for a, y in zip(r, z[1:]):
        assert 2*scale % a == 0
        scale = 2*scale//a
        lo = max(lo, y*scale)
        hi = min(hi, (y+1)*scale)
    return lo < hi


def windows():
    letters = ((1, -1), (1, 0), (3, -1), (3, 0), (3, 1), (3, 2))
    for m in range(1, 7):
        h = (2*(3**m-2**m)).bit_length()
        excluded = 0
        for w in product(letters, repeat=m):
            r, s = zip(*w)
            z = tuple(lift(r, s))
            excluded += not homogeneous(r, z)
            assert homogeneous(r, tuple(v >> h for v in z))
            # One shift discards the last site on a nonperiodic window.
            after = tuple(2*(y//2)-a*(x//2) for a, x, y in zip(r, z, z[1:]))
            assert after[:-1] == update(r, s)[:-1]
        if m == 6:
            assert excluded == 30272


def criterion():
    # The height criterion also tests repeated words.
    for S in range(1, 12):
        for e in product((0, 1), repeat=S):
            K = sum(e)
            D = 2**S-3**K
            if not K or D <= 0:
                continue
            bound = 2**(S-K)*(3**K-2**K)
            h = (bound//D).bit_length()
            assert (D << h) > bound
            r = tuple(1+2*v for v in e)
            x = 0
            for j, a in enumerate(e):
                x = r[j]*x+(a << j)
            start = x
            for a, b in zip(r, e):
                assert 0 < x <= bound
                x, rem = divmod(a*x+b*D, 2)
                assert not rem
            assert x == start
            s = e
            for _ in range(h):
                s = update(r, s)
            assert (not any(s)) == (start % D == 0)
            if 5*S < 8*K:
                assert any(s)  # Short words only.


def period(word):
    s = tuple(map(int, word))
    r = tuple(1+2*a for a in s)
    seen = {}
    while s not in seen:
        seen[s] = len(seen)
        s = update(r, s)
    return len(seen)-seen[s], s


if __name__ == "__main__":
    criterion()
    windows()
    assert period("10") == (1, (0, 0))
    assert period("11111000")[0] == 12
    assert period("1") == (1, (1,))
    s = (-1, 0, 0, -1, 0)
    assert update((1,)*len(s), s) == s[1:]+s[:1]
    print("Finite carry and window checks passed.")
