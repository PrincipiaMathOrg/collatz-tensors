"""Finite identities for the joint weight and the extra languages in Paper 06.

Run with python -B checks/seven_transfer.py. There is no search for long
orbits here. Graph projections and integer or rational identities suffice.
"""

from fractions import Fraction as Q

from expanded_transfer import expanded


def step(word, x, centered=False):
    """The formal value at X or in the coordinate U=X+1."""
    for bit in word:
        e = int(bit)
        x = (3**e*x + (1-e if centered else e)) * Q(1, 2)
    return x


def verify_seven():
    # Input and output strings at each stage, with the affine maps at the cuts.
    charts = [(7, 0), (Q(7, 9), 0), (Q(7, 27), Q(28, 27))]
    stages = [
        (0, 1, "011", "000"),
        (1, 1, "001", "010"),
        (1, 2, "0110", "0001"),
        (2, 2, "010", "010"),
        (2, 0, "011100010", "011111110"),
        (0, 0, "1", "1"),
    ]
    for source, target, u, v in stages:
        assert len(u) == len(v)
        a, b = charts[source]
        c, d = charts[target]
        for x in (0, 1):
            assert step(v, a*x+b, True) == c*step(u, x, True)+d
    assert step("11111110", 0, True) == Q(128, 256)
    assert step("11111110", 1, True) == Q(2187+128, 256)
    assert 7*256 < 2187
    # Every nonempty suffix of the base input lowers every X>1 formally.
    w = "0110110011100010"
    deficits = []
    for j in range(len(w)):
        suffix = w[j:]
        assert 3**suffix.count("1") < 2**len(suffix)
        deficits.append((1-step(suffix, 1))*2**len(suffix))
    assert deficits == [
        14229, 3834, 4104, 2781, 1026, 756, 459, 189,
        54, 54, 36, 21, 9, 3, 0, 1,
    ]
    # The two optional loops lower actual inputs greater than one.
    for loop in ("001", "010"):
        assert step(loop, 1) < 1
        for j in (1, 2):
            assert step(loop[j:], 1) <= 2
    assert step(w[3:], 2) == Q(6140, 8192)
    assert step(w[7:], 2) == Q(404, 512)
    assert (14*1405+13) % 3**7 == 0
    print("Centered multiplier 7, both independent loops and suffix comparisons")


def readable(graph, word, channel):
    possible = set(graph)
    for e in word:
        possible = {v for u in possible for v, f in graph[u]
                    if (u[1] % 2, f)[channel] == int(e)}
    return bool(possible)


def verify_price():
    g = expanded()
    for channel, cutoff in enumerate((4, 6)):
        assert not readable(g, "1"*cutoff, channel)
        assert readable(g, "1"*(cutoff-1), channel)
    for r in range(2, 6):
        for tail in ("0110110", "011001011", "0110010010"):
            w = "1"*r+tail
            assert len(w) <= 15
            assert not any(readable(g, w, j) for j in range(2))
        for tail in ("000000", "000010"):
            assert not readable(g, "1"*r+tail, 0)
    assert 15+2*7+23 <= 6+52-3
    assert Q(49, 65)**8 < Q(1, 8)
    assert 7*65+6 < 8*65
    # The initial even value of a W input is 6 modulo 8.
    assert (3*6+2) % 8 == 4
    assert (9*6+8) % 8 == 6
    print("Both projections of the 34-state graph and the common weight")


def expand(gaps):
    return "".join("1"+"0"*(int(g)-1) for g in gaps)


FORM = {
    "S": (Q(1, 2), Q(5, 2)), "U": (4, 3), "I": (1, 0),
    "A": (Q(1, 4), Q(27, 4)), "Z": (1, 30), "D": (Q(1, 2), -Q(3, 2)),
}

EDGES = [
    ("S", "U", "212121221212122121212", "111111111121141111314"),
    ("U", "S", "212111212112121", "112113321411111"),
    ("U", "U", "1", "1"),
    ("S", "I", "2121212212212121212121", "1111111111211212214313"),
    ("S", "S", "212121221221211121211", "111111111121121223133"),
    ("A", "Z", "2212211", "1112121"),
    ("Z", "Z", "2211221", "1111115"),
    ("Z", "Z", "22222211111", "11112212141"),
    ("Z", "I", "2222222211222211", "1111221211213225"),
    ("D", "D", "21", "12"),
    ("D", "D", "222221212121212122", "111111111213133611"),
    ("D", "I", "222122212121212121212122212122212", "111112121371111111111111112221226"),
]


def verify_gap_graphs():
    g = expanded()
    for src, dst, left, right in EDGES:
        a, b = FORM[src]
        c, d = FORM[dst]
        # Affine identity on two points, including the different time shifts.
        for x in (0, 1):
            assert step(expand(right), a*x+b) == c*step(expand(left), x)+d
        assert len(left) == len(right)
    for a, b in FORM.values():
        assert a > 0 and 65*a+b > 2

    # Throughout every S/U itinerary the entering increase from m pays
    # for every partial step. A numerical prefix drop cannot explain it.
    for src, dst, left, _ in EDGES:
        if src not in ("S", "U"):
            continue
        w = expand(left)
        slopes = [Q(3**w[:i].count("1"), 2**i) for i in range(1, len(w)+1)]
        assert slopes[-1] > 1 and min(slopes) >= Q(177147, 262144)
        assert Q(3, 2)*min(slopes) > 1
    # Three entrances, starting with one, two and one initial odd gaps of 1.
    for chart, head in (("S", "1"), ("A", "11"), ("D", "1")):
        a, b = FORM[chart]
        assert a*step(head, 65)+b < 65
        assert a*step(head, 66)-a*step(head, 65) < 1
    starts = ["1"+e[2] for e in EDGES if e[0] == "S"]
    starts.extend("11"+e[2] for e in EDGES if e[0] == "A")
    starts.append("121212")  # Every D edge begins with 2.
    starts.extend("1"+"21"*r+e[2] for r in (0, 1)
                  for e in EDGES if e[0] == "D" and e[2] != "21")
    needed = []
    for gaps in starts:
        w = expand(gaps)
        assert w.startswith(("1101", "11101"))
        needed.append(max(next(j for j in range(1, len(w)+1)
                               if not readable(g, w[:j], i)) for i in range(2)))
    assert max(needed) == 23
    print("Gap identities", len(EDGES), "required prefix lengths", needed)


def verify_groups():
    b, r = "101", "011"
    p, q = "101001000000", "1101001001"
    for x in (0, 1):
        assert step(b, x)+7 == Q(9, 8)*(x+7)
        assert step(r, x)+10 == Q(9, 8)*(x+10)
        assert step(p, 217*x)+10 == Q(27*217, 4096)*(x+7)
        assert step(q, x) == Q(243*(x+10)-217*7, 1024)
        assert step(p+"0", 217*Q(4*x-1, 3)) == Q(1953*x-475, 2048)
    assert Q(9, 8)**7*(Q(3, 2)+Q(15, 2*65))/1024 < Q(1, 8)
    for k in (5, 6, 7, 9, 19, 61):
        old = b*k + "0"*10
        new = p+r*(k-4)+q
        assert (len(old), old.count("1")) == (len(new), new.count("1"))
        for x in (0, 1):
            assert step(new, 217*x) == 217*step(old, x)
            assert step(new[13:], Q(1953*x-475, 2048)) == 217*step(old[2:], x)
    print("Multiplier 217 and partial group entrance")


def verify_all_phases():
    """Saturate all 23-bit windows at partial blocks, including zero spacers."""
    g = expanded()

    def reject(w):
        for i in range(1, min(23, len(w))+1):
            if not any(readable(g, w[:i], j) for j in range(2)):
                return i
        return None

    def eligible(w):
        assert w.startswith("11")
        return w.lstrip("1").startswith(("01", "001", "00010"))

    def centered(w, x):
        return step(w, x, True)

    def check_drop(w, low=66):
        assert centered(w, low) < low
        assert 3**w.count("1") < 2**len(w)

    # Sevenfold blocks. No insertion contains 11 or creates a new 11
    # at either border. Eight insertions cover the 23-bit test.
    blocks = {"011"+"001"*a+"0110"+"010"*b+"011100010"
              for a in range(9) for b in range(9)}
    tails = {("1"*t+w)[:16] for w in blocks for t in range(17)}
    suffixes = {w[i:] for w in blocks for i in range(len(w))
                if w[i:].startswith("11")}
    assert min(map(len, suffixes)) == 7
    assert min(map(len, tails)) == 16
    special = {"1100010": 17, "11100010": 18}
    small = {"110010011100010": (2187, 17999),
             "110110010011100010": (19683, 154927)}
    assert special.keys() <= suffixes and small.keys() <= suffixes
    for w in suffixes:
        assert eligible(w)
        if w in small:
            a, b = small[w]
            for x in (0, 1):
                assert 2**len(w)*step(w, x) == a*x+b
            assert 8*a < 2**len(w) and 8*step(w, 65) < 65
            continue
        bound = special.get(w, 12)
        if w in special:
            assert all(reject((w+t)[:23]) <= bound for t in tails)
        else:
            assert reject(w) <= 12

    # Two other block replacements at rational multipliers.
    w1, v1 = "010010110101111", "000111111111000"
    w2, v2 = "01101101101101100110011011", "00001111111111110010101100"
    for w, v, a, width, slot, guards, early in [
            (w1, v1, Q(43, 81), 4, 11, {6: 7}, [10, 11, 11, 12]),
            (w2, v2, Q(5, 3), 2, 21, {1: 9, 4: 9, 7: 9, 10: 9, 13: 8,
                                      17: 17, 21: 13}, [9, 10, 9, 10])]:
        assert w.endswith("0"+"1"*width)
        assert set(guards) == {i for i in range(len(w)-width)
                               if w[i:].startswith("11")}
        for x in (0, 1):
            assert centered(v, a*x) == a*centered(w, x)
        for i, n in guards.items():
            paths = [(w[i:]+"1"*t+w+w)[:23] for t in range(24)]
            assert all(eligible(p) for p in paths)
            assert max(map(reject, paths)) == n
            if i < slot:
                check_drop(w[i:slot])
                if w == w2:
                    assert 3**w[i:slot].count("1")*16 <= 9*2**(slot-i)
                    assert centered(w[i:slot], 0) < 2
        for t, n in enumerate(early, 2):
            assert eligible("1"*t+w) and reject("1"*t+w) == n
            assert not eligible("1"*t+v)
        for t in range(2, 6 if w == w1 else 4):
            check_drop("1"*t+w[:slot])
    for r in (0, 1):
        check_drop(w2[21:]+"1"*r+w2[:21], 70)
    for x in range(65, 69):
        z = x
        actual = ""
        for _ in range(5):
            e = z % 2
            actual += str(e)
            z = (3**e*z+e)//2
        assert actual != "11011"
    for x in (0, 1):
        assert centered(w1[6:11], x) == (27*x+28)*Q(1, 32)
        assert centered(w1[:11], x) == (243*x+3871)*Q(1, 2048)
        assert centered(w2[21:], x)*Q(5, 3) == (135*x+60)*Q(1, 32)
        assert centered(w2[21:]+"1"+w2[:21], x) == (
            129140163*x+350922732)*Q(1, 134217728)
    assert Q(43, 16) == Q(3, 2)**4 * Q(43, 81)
    assert Q(5, 2) == Q(3, 2)*Q(5, 3)
    assert 127*(Q(43, 16)*66-1) < 512*65
    assert 64*(Q(135*66+60, 32)-1) < 512*65
    assert 64*(Q(5, 2)*66-1) < 512*65
    print("Every starting phase of the three centered comparisons")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    verify_seven()
    verify_price()
    verify_gap_graphs()
    verify_groups()
    verify_all_phases()
