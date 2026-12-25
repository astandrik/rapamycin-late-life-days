"""A feasible fixed matching with one sign reversal as the score exponent increases.

Reads only the ITP extract and the stratified whole-day calendar. There is no
assumption about the sign pattern of any other matching or calendar.
"""
import csv
import hashlib
from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import lcm
from pathlib import Path

BASE = Path(__file__).resolve().parents[1] / "inputs"


def read(name, digest):
    p = BASE / name
    assert hashlib.sha256(p.read_bytes()).hexdigest() == digest
    with p.open() as f:
        return list(csv.DictReader(f))


def calendar():
    fills = {}
    for row in read("stratified.csv", "7af484656d457fb119e22f0e2fd1e74d60ab62b2c3a039c22c4765cefda2c35b"):
        key = row["site"], int(row["year"]), int(row["removed"])
        assert key not in fills
        fills[key] = (int(row["last"]), int(row["imputed"]))
    assert len(fills) == 151
    control, active = defaultdict(list), defaultdict(list)
    counts = Counter()
    remaining = 3
    for row in read("itp.csv", "d77160c00135601f7a90e1fabc908e953071a4b27f6d441f0a688913aae90cc1"):
        site, year, arm = row["site"], int(row["year"]), row["arm"]
        day, seen = int(row["days"]), int(row["event"])
        if arm == "Control":
            if not seen:
                counts[site, year] += 1
                last, value = fills.pop((site, year, counts[site, year]))
                assert last == day <= value
                day = value
            control[site, year].append(day)
        else:
            if not seen and (site, year, arm) == ("TJL", 2009, "Rapa_lo") and remaining:
                assert day < 1600
                day = 1600
                remaining -= 1
            active[site, year, arm].append(day)
    assert not remaining and not fills and len(active) == 18
    return control, active


def matching(control, active):
    gap, diff = defaultdict(Q), defaultdict(Q)
    size = 0
    mass = Q()
    for (s, year, _), x in active.items():
        rest = [g for (site, j), g in control.items() if site == s and j != year]
        assert len(rest) == 16
        scale = lcm(10, *map(len, rest))
        need = 144 * scale // 10
        for cut, weight in sorted((t, scale // len(g)) for g in rest for t in g):
            need -= weight
            if need <= 0:
                break
        assert need <= 0
        y = control[s, year]
        n = lcm(len(x), len(y))

        def scores(group):
            return sorted([min(150, max(0, day - cut)) for day in group] * (n // len(group)))

        left, right = scores(x), scores(y)
        a = [t for t in reversed(left) if t]
        b = [t for t in right if t]
        k = max(len(a) + len(b) - n, sum(u > v for u, v in zip(a, b)))
        pairs = list(zip(a[:k], b[:k], strict=True))
        pairs += [(u, 0) for u in a[k:]] + [(0, v) for v in b[k:]]
        assert len(pairs) <= n
        pairs += [(0, 0)] * (n - len(pairs))
        assert sorted(u for u, _ in pairs) == left and sorted(v for _, v in pairs) == right
        unit = Q(1, (36 if year == 2009 else 12) * n)
        for u, v in pairs:
            sign = unit if min(u, v) == 0 else -unit
            gap[u] += sign
            gap[v] -= sign
            diff[u] += unit
            diff[v] -= unit
        size += n
        mass += n * unit
    assert mass == 1 and size == 10448
    linear_g = sum(j * v for j, v in gap.items())
    linear_d = sum(j * v for j, v in diff.items())
    assert linear_g == Q(-4349849, 5683392) and linear_d == Q(7545871, 355212)
    return gap


def enclose(gap, p):
    # Floating point only suggests a numerator. Each endpoint is certified
    # by taking integer powers with the denominator of the exponent.
    a, b = p.numerator, p.denominator
    scale = 10**8
    scale_power = scale**b
    low = high = Q()
    for t, w in gap.items():
        if not t or not w:
            continue
        proposal = round(scale * (t ** float(p)))
        assert (proposal - 1)**b <= t**a * scale_power <= (proposal + 1)**b
        low += Q(proposal * w - abs(w), scale)
        high += Q(proposal * w + abs(w), scale)
    return low, high


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O")
    c = matching(*calendar())
    tail = [sum(w for t, w in c.items() if t >= j) for j in range(1, 151)]
    assert min(tail[:63]) == Q(3599, 11366784)
    assert max(tail[63:]) == Q(-16589, 5683392)
    l, r = enclose(c, Q(9385, 10000)), enclose(c, Q(9386, 10000))
    assert Q(815, 10**6) < l[0] <= l[1] < Q(816, 10**6)
    assert Q(-140, 10**6) < r[0] <= r[1] < Q(-139, 10**6)
    print("PASS 10448 slots, positive tails 1 to 63, negative tails 64 to 150")
    print("G(0.9385) in (0.000815, 0.000816), G(0.9386) in (-0.000140, -0.000139)")
