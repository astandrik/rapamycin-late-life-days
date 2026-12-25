"""A second enclosure by nested integer square roots and empirical tail counts.

The displayed digits refer only to the specified pairing. The check does
not estimate a biological parameter or optimize over all calendars.
"""
from collections import Counter
from fractions import Fraction as Q
from math import isqrt
from power_witness import calendar, matching


def coefficients(controls, active):
    """Reconstruct the signed layers from the two marginal survival functions."""
    G = [Q() for _ in range(150)]
    D = G.copy()
    for (s, y, arm), observed in active.items():
        mass = Counter()
        for (z, j), group in controls.items():
            if z == s and j != y:
                for t in group:
                    mass[t] += Q(1, len(group))
        total = Q()
        for cut in sorted(mass):
            total += mass[cut]
            if total >= Q(72, 5):
                break
        assert total >= Q(72, 5)
        def tail(group, i):
            return Q(sum(t > cut + i for t in group), len(group))
        other = controls[s, y]
        A, B = tail(observed, 0), tail(other, 0)
        w = Q(1, 36 if y == 2009 else 12)
        for i in range(150):
            a, b = tail(observed, i), tail(other, i)
            G[i] += w * (2 * max(-b, a - B, A - 1) - (a - b))
            D[i] += w * (a - b)
    # Summation by parts turns increments at j into coefficients of j^p.
    def atoms(tail):
        return {i + 1: v - u for i, (v, u) in enumerate(zip(tail, tail[1:] + [Q()]))}
    return atoms(G), atoms(D)


def power(t, p, scale=10**32, steps=96):
    """Bounds for t^p, t >= 1, 0 <= p < 1, with outward integer rounding."""
    assert t >= 1 and 0 <= p < 1
    x = y = t * scale
    lo = hi = scale
    r = p.numerator
    for _ in range(steps):
        x = isqrt(scale * x)
        y = isqrt(scale * y) + 1
        bit, r = divmod(2 * r, p.denominator)
        if bit:
            lo = lo * x // scale
            hi = (hi * y + scale - 1) // scale
    # The unused binary tail is below 2^(-steps).
    if r:
        hi = (hi * y + scale - 1) // scale
    return Q(lo, scale), Q(hi, scale)


def enclose(atoms, p):
    least = greatest = Q()
    for t, c in atoms.items():
        x, y = power(t, p)
        least += min(c * x, c * y)
        greatest += max(c * x, c * y)
    assert 0 <= greatest - least < Q(1, 10**23)
    return least, greatest


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    args = calendar()
    gap, diff = coefficients(*args)
    slots = matching(*args)
    assert all(slots[t] == gap[t] for t in range(1, 151))
    assert enclose(gap, Q("0.9385853953"))[0] > 0
    assert enclose(gap, Q("0.9385853954"))[1] < 0
    p = Q("0.9386")
    g, h = enclose(gap, p)
    d, e = enclose(diff, p)
    assert g <= h < 0 < d <= e
    low, high = Q(1, 2) + g / (2 * d), Q(1, 2) + h / (2 * e)
    print("Witness allocation at 0.9386, display only", f"{float(100*low):.12f}%")
    assert Q("0.4999956325") < low <= high < Q("0.4999956335")
    print("PASS all 150 tail coefficients and root bracket (0.9385853953, 0.9385853954)")
