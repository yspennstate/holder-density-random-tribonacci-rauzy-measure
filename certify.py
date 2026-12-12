#!/usr/bin/env python3
"""Exact synchronization certificate for the randomized Tribonacci substitution."""
from functools import cmp_to_key, lru_cache
from itertools import product

ZERO = (0, 0, 0)
LENGTHS = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
WORDS = (((0, 1), (1, 0)), ((0, 2),), ((0,),))
DEPTH = 8


def add(v, w):
    return tuple(a + b for a, b in zip(v, w))


def subtract(v, w):
    return tuple(a - b for a, b in zip(v, w))


def times_matrix(v):
    a, b, c = v
    return a + b + c, a, b


def times_inverse(v):
    a, b, c = v
    return b, c, a - b - c


def polynomial(v):
    # Evaluation at lambda of a + b(lambda - 1) + c/lambda.
    a, b, c = v
    return a - b - c, b - c, c


def multiply(p, q):
    coefficients = [0] * 5
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            coefficients[i + j] += a * b
    for j in (4, 3):
        for k in (1, 2, 3):
            coefficients[j - k] += coefficients[j]
    return tuple(coefficients[:3])


def bisect_root(lo, hi, scale, steps):
    for _ in range(steps):
        middle = lo + hi
        scale *= 2
        value = middle**3 - middle**2 * scale - middle * scale**2 - scale**3
        if value < 0:
            lo, hi = middle, 2 * hi
        else:
            lo, hi = 2 * lo, middle
    return lo, hi, scale


ROOT = bisect_root(1, 2, 1, 48)


@lru_cache(maxsize=200000)
def sign(p):
    if p == ZERO:
        return 0
    a, b, c = p
    lo, hi, scale = ROOT
    while True:
        lower = a * scale**2 + b * (lo if b >= 0 else hi) * scale
        lower += c * (lo if c >= 0 else hi)**2
        upper = a * scale**2 + b * (hi if b >= 0 else lo) * scale
        upper += c * (hi if c >= 0 else lo)**2
        if lower > 0:
            return 1
        if upper < 0:
            return -1
        lo, hi, scale = bisect_root(lo, hi, scale, 16)


def compare(v, w):
    return sign(polynomial(subtract(v, w)))


ORDER = cmp_to_key(compare)


def lesser(v, w):
    return v if compare(v, w) <= 0 else w


def greater(v, w):
    return v if compare(v, w) >= 0 else w


def in_disk(v):
    a, b, c = v
    # 4 |chi(v)|^2 = (2 Re chi(v))^2
    #    + (b - lambda*c)^2 (4/lambda - (1-lambda)^2).
    twice_real = (2 * a - b, c - b, -c)
    imag_factor = (-5, -2, 3)
    b_minus_lam_c = (b, -c, 0)
    squared = add(multiply(twice_real, twice_real),
                  multiply(multiply(b_minus_lam_c, b_minus_lam_c),
                           imag_factor))
    return sign(subtract(squared, (4 * 14**2, 0, 0))) <= 0


def v_candidates():
    one = LENGTHS[0]
    negative_one = (-1, 0, 0)
    for b, c in product(range(-54, 55), range(-15, 16)):
        # Find the least a with ell(a,b,c) >= -1, then walk to +1.
        lo, hi = -71, 71
        assert compare((lo, b, c), negative_one) < 0
        assert compare((hi, b, c), one) > 0
        while hi - lo > 1:
            middle = (lo + hi) // 2
            if compare((middle, b, c), negative_one) < 0:
                lo = middle
            else:
                hi = middle
        for a in range(hi, hi + 3):
            v = (a, b, c)
            if compare(v, one) <= 0 and in_disk(v):
                yield v


def overlap(v, i, j):
    return greater(ZERO, v), lesser(LENGTHS[i], add(v, LENGTHS[j]))


def states():
    result = {}
    for v in v_candidates():
        for i, j in product(range(3), repeat=2):
            a, b = overlap(v, i, j)
            if compare(a, b) < 0:
                result[v, i, j] = a, b
    return result


def prefixes(word):
    d = ZERO
    for i in word:
        yield i, d
        d = add(d, LENGTHS[i])


def merge(intervals):
    output = []
    for a, b in sorted(intervals, key=lambda interval: ORDER(interval[0])):
        if compare(a, b) >= 0:
            continue
        if output and compare(a, output[-1][1]) <= 0:
            output[-1] = output[-1][0], greater(output[-1][1], b)
        else:
            output.append((a, b))
    return output


def intersection(left, right):
    output = []
    i = j = 0
    while i < len(left) and j < len(right):
        a, b = left[i]
        c, d = right[j]
        low, high = greater(a, c), lesser(b, d)
        if compare(low, high) < 0:
            output.append((low, high))
        order = compare(b, d)
        i += order <= 0
        j += order >= 0
    return output


def preimage(interval, d):
    a, b = interval
    return times_inverse(add(a, d)), times_inverse(add(b, d))


def transition_groups(state, domains):
    v, i, j = state
    for first, second in product(WORDS[i], WORDS[j]):
        group = []
        for (p, d), (q, e) in product(prefixes(first), prefixes(second)):
            w = add(times_matrix(v), subtract(e, d))
            child = w, p, q
            a, b = overlap(*child)
            if compare(a, b) < 0:
                assert child in domains
                group.append((child, d))
        partition = [preimage(domains[child], d) for child, d in group]
        assert merge(partition) == [domains[state]]
        yield group


def missing_via_transitions(domains):
    groups = {s: list(transition_groups(s, domains)) for s in domains}
    missing = {s: [I] for s, I in domains.items() if not (s[0] == ZERO and s[1] == s[2])}
    snapshots = [missing]
    for depth in range(DEPTH + 1):
        print("depth, failing states, failing intervals:",
              depth, len(missing), sum(map(len, missing.values())))
        if depth == DEPTH:
            break
        updated = {}
        for state, intervals in missing.items():
            for group in groups[state]:
                lifted = merge(preimage(I, d) for child, d in group
                               for I in missing.get(child, ()))
                intervals = intersection(intervals, lifted)
                if not intervals:
                    break
            if intervals:
                updated[state] = intervals
        missing = updated
        snapshots.append(missing)
    return snapshots


def possible_prefixes(depth):
    # For each parent and target colour, enumerate all possible prefix vectors.
    possible = [{(i, ZERO)} for i in range(3)]
    power = LENGTHS
    for _ in range(depth):
        expanded = []
        for variants in WORDS:
            positions = set()
            for word in variants:
                offset = ZERO
                for child in word:
                    positions.update((colour, add(offset, d))
                                     for colour, d in possible[child])
                    offset = add(offset, power[child])
            expanded.append(positions)
        possible = expanded
        power = tuple(map(times_matrix, power))
    return possible


def covers(interval, intervals):
    # Greedily extend from its left endpoint through overlapping intervals.
    covered, end = interval
    for a, b in sorted(intervals, key=lambda interval: ORDER(interval[0])):
        if compare(a, covered) > 0:
            return False
        covered = greater(covered, b)
        if compare(covered, end) >= 0:
            return True
    return False


def missing_via_prefixes(domains, depth):
    possible = possible_prefixes(depth)
    powers = {}
    for v, i, j in domains:
        if v not in powers:
            shifted = v
            for _ in range(depth):
                shifted = times_matrix(shifted)
            powers[v] = shifted
    missing = set()
    for state, interval in domains.items():
        v, i, j = state
        shifted = powers[v]
        matching = []
        for colour, d in possible[i]:
            if (colour, subtract(d, shifted)) not in possible[j]:
                continue
            a, b = d, add(d, LENGTHS[colour])
            for _ in range(depth):
                a, b = times_inverse(a), times_inverse(b)
            matching.append((a, b))
        if not covers(interval, matching):
            missing.add(state)
    print("depth, possible prefixes by parent, failing states:",
          depth, tuple(map(len, possible)), len(missing))
    return missing


def check_small_cases():
    for v in (ZERO, LENGTHS[0], (8, 0, 0), (14, 0, 0)):
        assert in_disk(v)
    assert not in_disk((15, 0, 0))
    assert overlap(ZERO, 0, 1) == (ZERO, LENGTHS[1])
    assert overlap(LENGTHS[0], 0, 0) == (LENGTHS[0], LENGTHS[0])
    assert all(times_inverse(times_matrix(v)) == v for v in LENGTHS)
    assert possible_prefixes(1) == [
        {(0, ZERO), (0, LENGTHS[1]), (1, ZERO), (1, LENGTHS[0])},
        {(0, ZERO), (2, LENGTHS[0])},
        {(0, ZERO)},
    ]
    assert covers((ZERO, LENGTHS[0]),
                  [(ZERO, LENGTHS[0]), (LENGTHS[0], (2, 0, 0))])
    assert not covers((ZERO, LENGTHS[0]), [(ZERO, LENGTHS[1])])


if __name__ == "__main__":
    print("command: python3 certify.py")
    print("seed: none (deterministic exact integer arithmetic)")
    print("pair bounds: |a| <= 70, |b| <= 54, |c| <= 15, |ell(v)| <= 1, |chi(v)| <= 14")
    check_small_cases()
    domains = states()
    print("geometric pair states:", len(domains))
    assert len(domains) == 2679
    snapshots = missing_via_transitions(domains)
    assert not snapshots[DEPTH]
    for depth in (0, 1, 2, 7, DEPTH):
        assert missing_via_prefixes(domains, depth) == set(snapshots[depth])
    print("all checks passed")
