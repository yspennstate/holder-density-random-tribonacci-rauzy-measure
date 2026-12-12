#!/usr/bin/env python3
"""Exact terminal-prefix coverage check for the merging lemma (Lemma 3.1)."""

from functools import cmp_to_key
from itertools import product

# Prefixes are in the original integer letter-count coordinates. Intervals
# are represented in units of physical length, or lambda**depth times it.
ZERO = (0, 0, 0)
UNITS = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
WORDS = (((0, 1), (1, 0)), ((0, 2),), ((0,),))
LIMITS = (70, 54, 15)
DEPTH = 8
EXPECTED = (2676, 2664, 2622, 2542, 2376, 2034, 1362, 372, 0)


def add(v, w):
    return tuple(a + b for a, b in zip(v, w))


def subtract(v, w):
    return tuple(a - b for a, b in zip(v, w))


def inflate(v):
    a, b, c = v
    return a + b + c, a, b


def floor_root(scale):
    """Return floor(scale * lambda) by integer bisection on [1, 2]."""
    left, right = scale, 2 * scale
    while right - left > 1:
        mid = (left + right) // 2
        value = mid**3 - mid**2 * scale - mid * scale**2 - scale**3
        assert value != 0  # P has no rational root.
        if value < 0:
            left = mid
        else:
            right = mid
    return left


SCALE = 1 << 40
ROOTS = {SCALE: floor_root(SCALE)}


def sign_polynomial(a, b, c):
    """Sign of a + b*lambda + c*lambda**2 using exact integer bounds."""
    if a == b == c == 0:
        return 0
    scale = SCALE
    while True:
        if scale not in ROOTS:
            ROOTS[scale] = floor_root(scale)
        left = ROOTS[scale]
        right = left + 1
        low = a * scale**2 + b * scale * (left if b >= 0 else right)
        low += c * (left if c >= 0 else right)**2
        high = a * scale**2 + b * scale * (right if b >= 0 else left)
        high += c * (right if c >= 0 else left)**2
        if low > 0:
            return 1
        if high < 0:
            return -1
        # A nonzero quadratic cannot vanish at the degree-three root.
        scale <<= 40


def real_sign(v):
    a, b, c = v
    return sign_polynomial(a - b - c, b - c, c)


def compare(v, w):
    return real_sign(subtract(v, w))


BY_REAL = cmp_to_key(compare)


def inside_disk(v):
    """Check |chi(v)| <= 14 via the field norm ell(v) * |chi(v)|**2."""
    a, b, c = v
    # Matrix of multiplication by ell(v) on 1, lambda, lambda**2.
    # The determinant is its norm; write ell(v) = A + B*lambda + C*lambda**2.
    A, B, C = a - b - c, b - c, c
    D, E, F = C, A + C, B + C
    G, H, I = F, D + F, E + F
    norm = A * (E * I - H * F) - D * (B * I - H * C) + G * (B * F - E * C)
    sign = real_sign(v)
    if sign == 0:
        assert v == ZERO and norm == 0
        return True
    return sign * sign_polynomial(norm - 196 * A, -196 * B, -196 * C) <= 0


def admissible_pairs():
    pairs = []
    offsets = 0
    for v in product(*(range(-limit, limit + 1) for limit in LIMITS)):
        if compare(v, UNITS[0]) > 0 or compare(v, (-1, 0, 0)) < 0:
            continue
        if not inside_disk(v):
            continue
        offsets += 1
        for i, j in product(range(3), repeat=2):
            left = max(ZERO, v, key=BY_REAL)
            right = min(UNITS[i], add(v, UNITS[j]), key=BY_REAL)
            if compare(left, right) < 0:
                pairs.append((v, i, j, left, right))
    return offsets, pairs


def prefixes_by_depth():
    events = tuple({(ZERO, source)} for source in range(3))
    yield events
    for _ in range(DEPTH):
        descendants = []
        for source_events in events:
            next_events = set()
            for prefix, parent in source_events:
                child_prefix = inflate(prefix)
                for word in WORDS[parent]:
                    cursor = child_prefix
                    for color in word:
                        next_events.add((cursor, color))
                        cursor = add(cursor, UNITS[color])
            descendants.append(next_events)
        events = tuple(descendants)
        yield events


def first_gap(events, pair):
    """Find the first missing point in the scaled, half-open interval."""
    shift, i, j, left, right = pair
    matching = [(prefix, color) for prefix, color in events[i]
                if (subtract(prefix, shift), color) in events[j]]
    covered_until = left
    for start, color in sorted(matching, key=lambda event: BY_REAL(event[0])):
        if compare(start, covered_until) > 0:
            break
        end = add(start, UNITS[color])
        if compare(end, covered_until) > 0:
            covered_until = end
        if compare(covered_until, right) >= 0:
            return None
    return covered_until


def run():
    # Field-sign and disk boundary controls.
    assert real_sign(ZERO) == 0
    assert compare(UNITS[0], UNITS[1]) > 0
    assert compare(UNITS[1], UNITS[2]) > 0
    assert compare(UNITS[2], ZERO) > 0
    assert all(inside_disk((a, 0, 0)) == (abs(a) <= 14) for a in range(-15, 16))

    # Touching half-open intervals cover across their shared endpoint.
    assert first_gap(({(ZERO, 0), (UNITS[0], 0)},), (ZERO, 0, 0, ZERO, (2, 0, 0))) is None
    assert first_gap(({(ZERO, 0)},), (ZERO, 0, 0, ZERO, (2, 0, 0))) == UNITS[0]

    offsets, pairs = admissible_pairs()
    coincident = sum(v == ZERO and i == j for v, i, j, _, _ in pairs)
    assert coincident == 3
    print("method=exact integer arithmetic; seed=none")
    print(f"box={LIMITS}; coefficient triples={141 * 109 * 31}; depth={DEPTH}")
    print(f"bounded lattice offsets={offsets}; nonempty ordered pair intervals={len(pairs)}")
    print("depth | terminal events for sources 1,2,3 | intervals with an uncovered point")
    print("field-sign, disk-boundary and half-open endpoint controls: passed")

    # The outside-disk pair is a negative control for dropping |chi(v)| <= 14.
    outside = (-83, 100, 0)
    assert compare(outside, ZERO) > 0 and compare(outside, UNITS[0]) < 0
    assert not inside_disk(outside)
    outside_pair = (outside, 0, 0, outside, UNITS[0])
    depth_seven_witness = None
    for depth, events in enumerate(prefixes_by_depth()):
        failures = 0
        for pair in pairs:
            gap = first_gap(events, pair)
            if gap is not None:
                failures += 1
                if depth == 7 and depth_seven_witness is None:
                    depth_seven_witness = pair, gap
        print(f"{depth:5} | {tuple(map(len, events))!s:31} | {failures}")
        assert failures == EXPECTED[depth], (depth, failures)
        if depth < DEPTH:
            pairs = [(inflate(v), i, j, inflate(left), inflate(right))
                     for v, i, j, left, right in pairs]
            v, i, j, left, right = outside_pair
            outside_pair = inflate(v), i, j, inflate(left), inflate(right)

    assert depth_seven_witness is not None
    print("depth-seven witness (scaled lattice shift, zero-based colors, "
          "scaled interval endpoints), first uncovered point:")
    print(depth_seven_witness)
    outside_gap = first_gap(events, outside_pair)
    assert outside_gap is not None
    print(f"outside-disk offset {outside}: depth-eight uncovered point {outside_gap}")
    print(f"largest root-enclosure denominator: {max(ROOTS)}")


if __name__ == "__main__":
    run()
