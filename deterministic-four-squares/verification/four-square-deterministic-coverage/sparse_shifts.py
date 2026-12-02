"""Finite checks for the sparse-square shift proof, using only exact arithmetic.

The finite sparse runs use small substitute prime windows. The certified
asymptotic parameter rule is separately checked on the dense branch.
"""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import isqrt, lcm
from pathlib import Path
import json


def prime_table(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[:2] = b"\x00\x00"
    for prime in range(2, isqrt(limit) + 1):
        if sieve[prime]:
            start = prime * prime
            sieve[start::prime] = bytes((limit - start) // prime + 1)
    return sieve


def parameters(scale, exponent):
    if scale <= 0 or scale & (scale - 1) or exponent < 1:
        raise ValueError("scale must be a positive power of two and exponent >= 1")
    length = scale.bit_length() + 1
    square_bit_exponent = (8 * scale - 1).bit_length()
    side = 1 << ((square_bit_exponent + 1) // 2)
    return side, length ** (20 * (exponent + 6) + 50)


def linear_weights(side, window):
    flags = prime_table(2 * window)
    primes = [p for p in range(window + 1, 2 * window + 1) if flags[p]]
    common = lcm(*primes)
    weights = Counter()
    for prime in primes:
        inverse = pow(prime, -1, side)
        for b in range(prime):
            weights[b * inverse % side] += common // prime
    assert sum(weights.values()) == common * len(primes)
    return weights


def differences_mod_four(weights):
    residues = Counter()
    for x, weight in weights.items():
        residues[x % 4] += weight
    delta = Counter()
    for x, wx in residues.items():
        for y, wy in residues.items():
            delta[(x - y) % 4] += wx * wy
    return delta


def fourier_quarter(weights, frequency):
    residues = Counter()
    for x, weight in weights.items():
        residues[x * frequency % 4] += weight
    return residues[0] - residues[2], residues[1] - residues[3]


def check_box_inequality(weights, squares):
    delta = differences_mod_four(weights)
    box_counts = Counter()
    for x, wx in delta.items():
        for y, wy in delta.items():
            box_counts[(2 * x * y) % 4] += wx * wy
    total = sum(weights.values())
    checks = []
    for frequency in range(4):
        real, imaginary = fourier_quarter(squares, frequency)
        box, zero = fourier_quarter(box_counts, frequency)
        assert zero == 0 and box >= 0
        # squares has total mass total^2, box_counts has mass total^4.
        left = (real**2 + imaginary**2)**2
        right = box * total**4
        assert left <= right
        checks.append(str(Fraction(right - left, total**8)))
    return checks


def square_weights(side, weights):
    squares = Counter()
    for x, wx in weights.items():
        for y, wy in weights.items():
            squares[(x + y - (side - 1))**2] += wx * wy
    assert sum(squares.values()) == sum(weights.values())**2
    return squares


def adjacent(d, triple):
    assert sum(x * x for x in triple) == d
    odds = [x for x in triple if x % 2]
    evens = [x for x in triple if x % 2 == 0]
    x, = odds
    y, z = evens
    coordinates = [(x + 1)//2, (x - 1)//2, (y + z)//2, (y - z)//2]
    assert coordinates[0] - coordinates[1] == 1
    assert sum(x * x for x in coordinates) == (d + 1)//2
    return coordinates


def prime_pairs(limit):
    """Independent small-input two-square table; no point counting is needed."""
    prime = prime_table(limit)
    pairs = {}
    for u in range(isqrt(limit) + 1):
        for v in range(u, isqrt(limit - u*u) + 1):
            value = u*u + v*v
            if prime[value]:
                pairs[value] = (u, v)
    assert all(p in pairs for p in range(2, limit + 1) if prime[p] and (p == 2 or p % 4 == 1))
    return pairs, prime


def verify_scale(scale, window):
    side, full_window = parameters(scale, 1)
    assert side**2 >= 8 * scale > (side//2)**2
    assert side <= 4 * full_window
    assert side > 4 * window
    weights = linear_weights(side, window)
    squares = square_weights(side, weights)
    ordered_squares = sorted(squares)
    dense_weights = Counter({x: 1 for x in range(side)})
    dense = square_weights(side, dense_weights)
    assert dense[0] == side
    for h in range(1, side):
        assert dense[h*h] == 2 * (side - h)
    pairs, primes = prime_pairs(2 * scale)
    valid = solved = direct = 0
    sample = first_miss = None
    for d in range(scale + (1 - scale) % 4, 2 * scale, 4):
        valid += 1
        root = isqrt(d)
        if root * root == d:
            adjacent(d, (root, 0, 0))
            direct += 1
            continue
        witness = next((h for h in ordered_squares if h <= d - 2 and primes[d - h]), None)
        if witness is None:
            if first_miss is None:
                first_miss = d
            continue
        p = d - witness
        coords = adjacent(d, (isqrt(witness), *pairs[p]))
        if sample is None:
            sample = {"d": d, "n": (d + 1)//2, "t": isqrt(witness), "p": p, "coordinates": coords}
        solved += 1
    return {
        "scale": scale, "H": side, "reduced_P": window,
        "distinct_linear_samples": len(weights), "distinct_square_shifts": len(squares),
        "eligible_d": valid, "direct_squares": direct, "sparse_prime_hits": solved,
        "misses": valid - direct - solved, "first_miss": first_miss, "sample": sample,
        "exact_box_slack_at_k_over_four": check_box_inequality(weights, squares),
    }


if __name__ == "__main__":
    runs = [verify_scale(scale, window) for scale, window in [(1024, 3), (8192, 5), (32768, 7)]]
    output = {
        "status": "PASS",
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "sparse_windows": "reduced finite parameters; A=1 theorem rule uses its dense branch at these scales",
        "runs": runs,
    }
    print(json.dumps(output, indent=2))
