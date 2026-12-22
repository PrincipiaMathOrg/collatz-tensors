"""Finite checks for the critical bridges in Paper 09. Python 3.10+."""

from itertools import combinations, product


def height(n):
    return (3**n).bit_length() - 1


def gap(v, q):
    s = 3 * v + q
    d = (s & -s).bit_length() - 1
    return d, s >> d


def bits(v, q, size):
    """Shortcut parity of v/q with the denominator left fixed."""
    result = []
    for _ in range(size):
        e = v & 1
        result.append(e)
        v = (3 * v + q if e else v) // 2
    return tuple(result)


def good(positions):
    return all(s <= height(i) for i, s in enumerate(positions))


def entries(n, q):
    """Find all eligible rows and columns using the reverse gap equations."""
    k = height(n)
    total = 0
    found = {}
    for interior in combinations(range(1, k), n - 1):
        pos = (0,) + interior + (k,)
        if not good(pos):
            continue
        total += 1
        b = sum((3**(n - j - 1)) << t for j, t in enumerate(pos[:-1]))
        first = (q * b >> k) + 1
        stop = (q * (b + 3**n) >> k) + 1
        assert len(range(first | 1, stop, 2)) <= q
        for v in range(first | 1, stop, 2):
            u = (v << k) - q * b
            assert 0 < u <= q * 3**n and u & 1 and u not in found
            x = v
            for i in range(n - 1, -1, -1):
                x = (x << (pos[i + 1] - pos[i])) - q * 3**(n - 1 - i)
            assert x == u
            found[u] = pos, v
    return total, found


def parity_columns(n, p, q=1):
    """Independently enumerate complete eligible words and invert their bits."""
    k = height(n)
    size = k + p + 1
    modulus = 1 << size
    inv = [pow(3, -i - 1, modulus) for i in range(size)]
    match = {}
    prefixes = [w for w in product((0, 1), repeat=k) if sum(w) == n]
    suffixes = [w for w in product((0, 1), repeat=p) if sum(w) >= n]
    for prefix, suffix in product(prefixes, suffixes):
        word = prefix + (1,) + suffix
        if not word[k] or sum(word[:k]) != n or sum(word[k:]) <= n:
            continue
        pos = tuple(i for i, b in enumerate(word) if b)
        if not good(pos[:n + 1]):
            continue
        a = -sum(inv[i] << t for i, t in enumerate(pos))
        assert modulus > q * 3**n
        u = a * q * 3**n % modulus
        if 0 < u <= q * 3**n:
            assert u not in match
            match[u] = word
    return match


def direct(n, q, p):
    """Compute the two arrays by forward iteration over the entire input grid."""
    k = height(n)
    results, qualified = {}, {}
    for u in range(1, q * 3**n + 1, 2):
        word = bits(u, q * 3**n, k + p + 1)
        if not word[k] or sum(word[:k]) != n:
            continue
        pos = tuple(i for i in range(k + 1) if word[i])
        if not good(pos):
            continue
        v = u
        for i in range(n):
            s = v + q * 3**(n - i - 1)
            d = pos[i + 1] - pos[i]
            v = s >> d
            assert v << d == s and v & 1
        results[u] = pos, v
        if sum(word[k:]) >= n + 1:
            qualified[u] = word
    return results, qualified


def ranks(n, q=1):
    k = height(n)
    size, pairs = entries(n, q)
    ranks_here = []
    for p in (k, 8 * n // 5):
        match = set()
        for u, (_, v) in pairs.items():
            length = 0
            for _ in range(n):
                d, v = gap(v, q)
                length += d
            if length <= p:
                match.add(u)
        if n <= 9:
            full, selected = direct(n, q, p)
            assert full == pairs and set(selected) == match
            if (q == 1 and n <= 6) or (q == 5 and n == 5):
                assert selected == parity_columns(n, p, q)
        ranks_here.append(len(match))
    assert ranks_here[0] <= ranks_here[1] <= len(pairs) <= q * size
    return size, len(pairs), *ranks_here


def placement(n, q, v):
    """Use the proof prefix, then unit gaps and one final descent."""
    k = height(n)
    z = v << k
    b = p = 0
    scale = q * 3**n
    while True:
        a = q * 3**(n - p) << height(p)
        if 12 * (b + a) >= 12 * z - 11 * scale:
            break
        b += a // 3
        p += 1
    assert 3 * scale <= 12 * (z - b - a) <= 11 * scale
    pos = tuple(map(height, range(p))) + tuple(
        height(p) + i for i in range(n - p)) + (k,)
    assert len(pos) == n + 1 and good(pos)
    u = v
    for i in range(n - 1, -1, -1):
        u = (u << (pos[i + 1] - pos[i])) - q * 3**(n - 1 - i)
    assert u & 1 and 0 < u <= scale
    path = bits(u, scale, k + 1)
    assert tuple(i for i, b in enumerate(path) if b) == pos
    if n == 1020 and q == 5 and v == 347:
        j = 8 * n // 5
        tail = bits(u, scale, k + j + 1)[k:]
        assert sum(tail[:k + 1]) <= n < sum(tail)
        assert [i for i, b in enumerate(tail) if b][n] == 60 * 27


if __name__ == "__main__":
    assert 100**5 < 2**8 * 33**5
    for v, steps in zip(range(1, 32, 2),
                        (0, 2, 1, 5, 6, 4, 2, 5, 3, 6, 1, 4, 7, 41, 5, 39)):
        for _ in range(steps):
            assert v > 1
            _, v = gap(v, 1)
        assert v == 1
    v = 347
    ds = []
    for _ in range(17):
        d, v = gap(v, 5)
        ds.append(d)
    assert v == 347 and ds == [1, 1, 1, 1, 3, 1, 1, 1, 1, 2, 2, 4, 1, 2, 1, 2, 2]
    assert sum(ds) == 27 and 2**27 > 3**17 and 27 * 5 < 17 * 8
    for n in range(1, 15):
        print("n, bridges, placements, ranks at K and J:", n, *ranks(n))
        if n <= 7:
            ranks(n, 5)
    assert ranks(5, 5) == (7, 33, 9, 23)
    _, selected = direct(5, 1, 12)
    assert selected and selected == parity_columns(5, 12)
    for n in (901, 1020, 1024, 1259):
        for q, v in ((1, 3), (1, 5), (1, 27), (1, 71), (5, 347)):
            placement(n, q, v)
    print("Forward, reverse, word-inversion and placement checks passed.")
