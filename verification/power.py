"""Exact four-point check for the 150-day ITP comparison, using only the extract.

Use Python 3.10+ without -O. --csv writes the 150 width checks to stdout.
No imports from the main search or its tables. All inequalities use integers
or rational numbers. The accompanying note supplies the continuous extension.
"""
import csv
import hashlib
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import lcm
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "inputs" / "itp.csv"
DIGEST = "d77160c00135601f7a90e1fabc908e953071a4b27f6d441f0a688913aae90cc1"
YEARS = (2005, 2006, 2009, 2015)
ANCHORS = ((15, 4), (35, 5), (65, 6), (95, 4))
WIDTHS = range(1, 151)


def read():
    assert hashlib.sha256(DATA.read_bytes()).hexdigest() == DIGEST
    groups = defaultdict(list)
    arms = Counter()
    with DATA.open(encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            s, j, a = row["site"], int(row["year"]), row["arm"]
            if a != "Control":
                arms[s, j, a] += 1
            groups[s, j, a == "Control"].append((int(row["days"]), int(row["event"])))
    assert sum(map(len, groups.values())) == 5665
    assert sum(arms.values()) == 832
    for s in ("TJL", "UM", "UT"):
        d = [count for (site, j, _), count in arms.items() if site == s and j == 2009]
        assert len(d) == 3 and len(set(d)) == 1
    return groups


def bracket(groups, site, year):
    others = [v for (s, j, ctrl), v in groups.items() if s == site and j != year and ctrl]
    assert len(others) == 16
    unit = lcm(10, *map(len, others))
    target = 16 * 9 * unit // 10

    def cut(include_removed):
        mass = Counter()
        for group in others:
            for t, seen in group:
                if seen or include_removed:
                    mass[t] += unit // len(group)
        left = target
        for t in sorted(mass):
            left -= mass[t]
            if left <= 0:
                return t
        raise AssertionError("No finite cut bound")

    return cut(True), cut(False)


def mark(x, y, q, lower, scale):
    """One integer age and all positive integer widths, in common mass units."""
    px, py = scale // len(x), scale // len(y)
    a = Counter()
    b = Counter()
    for t, seen in x:
        a[max(t - q, 0) if seen else 0] += px
    for t, seen in y:
        if not seen or t > q or (t == q and q > lower):
            b[max(t - q, 0) if seen else 0] += py
    # The weighted middle value supplies a feasible price after clipping.
    # No claim of exact optimization is needed.
    remaining = scale
    for k, w in sorted((a + b).items()):
        remaining -= w
        if remaining <= 0:
            break
    assert remaining <= 0
    mx = sum(1 - seen for _, seen in x) * px
    my = sum(1 - seen for _, seen in y) * py
    for h in WIDTHS:
        twice = max(h, 2 * min(k, h))
        assert h <= twice <= 2 * h
        f = sum(w * (min(twice, 2 * min(t, h)) - min(t, h)) for t, w in a.items())
        v = sum(w * (min(t, h) - max(twice, 2 * min(t, h))) for t, w in b.items())
        fixed = sum(w * min(t, h) for t, w in a.items()) - sum(w * min(t, h) for t, w in b.items())
        yield f + v, fixed - my * h, fixed + mx * h


def compute(groups):
    bounds = [[Q(), Q(), Q()] for _ in WIDTHS]
    marks = 0
    for site in ("TJL", "UM", "UT"):
        for year in YEARS:
            x = groups[site, year, False]
            y = groups[site, year, True]
            scale = lcm(len(x), len(y))
            lo, hi = bracket(groups, site, year)
            assert all(t < lo for t, seen in x + y if not seen)
            marks += hi - lo + 1
            rows = [mark(x, y, q, lo, scale) for q in range(lo, hi + 1)]
            for dest, columns in zip(bounds, zip(*rows, strict=True), strict=True):
                g, lower, upper = zip(*columns)
                for i, value in enumerate((min(g), min(lower), max(upper))):
                    dest[i] += Q(value, 12 * scale)
    assert marks == 394
    out = []
    for h, (g, lo, hi) in zip(WIDTHS, bounds, strict=True):
        target = Q(sum(w * min(h, k) for k, w in ANCHORS) - 8 * h, 100)
        assert 0 < lo <= hi and g > target
        out.append((h, g, target, (g - target) / h, lo / h, hi / h))
    return out


def powers(slack, upper):
    for p, q, floors in ((4, 5, (1584, 3121, 5122, 6939)), (1, 2, (3162, 4830, 6582, 7958))):
        gap = Q(-8)
        for (k, w), n in zip(ANCHORS, floors, strict=True):
            assert Q(n, 10000) ** q <= Q(k, 150) ** p < Q(n + 1, 10000) ** q
            gap += w * Q(n, 10000)
        verified = gap / 100 + slack
        assert verified > 0
        ratio = Q(1, 2) + verified / (2 * upper)
        assert ratio > (Q(5009, 10000) if p == 4 else Q(538, 1000))
        yield (p, q, verified, ratio)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--csv"]):
        raise SystemExit("Use python3 -B verification/power.py [--csv] without -O")
    groups = read()
    table = compute(groups)
    slack, width = min((row[3], row[0]) for row in table)
    low = min(row[4] for row in table)
    high = max(row[5] for row in table)
    assert (slack, width) == (Q(2523919, 8525088000), 150)
    assert low == Q(79438867, 852508800) and high == Q(4210511, 11366784)
    examples = list(powers(slack, high))
    if sys.argv[1:]:
        w = csv.writer(sys.stdout, lineterminator="\n")
        w.writerow(("h", "lower_G", "anchor_value", "slack_per_day", "lower_D_per_day", "upper_D_per_day"))
        w.writerows(table)
    else:
        print("PASS 394 cut positions, 150 widths, 59100 comparisons")
        print("Minimum slack per day", slack, "at", width, "normalized D in", low, high)
        for p, q, margin, rate in examples:
            print("Power through", Q(p, q), "normalized G at least", margin, "ratio at least", rate)
