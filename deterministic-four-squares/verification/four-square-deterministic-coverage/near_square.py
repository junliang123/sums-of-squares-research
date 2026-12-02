"""Check the near-square scan, its adjacent-coordinate outputs, and local factors."""

import hashlib
import json
import sys
from fractions import Fraction
from math import gcd, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "semiprime-local-information"))
from sample_four_squares import two_squares


def prime_table(limit):
    primes = bytearray([1]) * (limit + 1)
    primes[:2] = b"\x00\x00"
    for p in range(2, isqrt(limit) + 1):
        if primes[p]:
            primes[p * p :: p] = bytes(1 + (limit - p * p) // p)
    return primes


def witness(d, j):
    x = isqrt(d) - j
    p = d - x * x
    if p < 5 or p % 8 != 5:
        return None
    root = pow(2, (p - 1) // 4, p)
    if (root * root + 1) % p:
        return None
    pair = two_squares(p, root)
    if pair is None:
        return None
    odd, even = pair if pair[0] % 2 else pair[::-1]
    output = ((odd + 1) // 2, (odd - 1) // 2, (x + even) // 2, (x - even) // 2)
    assert x % 2 == even % 2 == 0 and odd % 2 == 1
    assert output[0] - output[1] == 1
    assert sum(c * c for c in output) == (d + 1) // 2
    return output


def verify_interval(start, primes):
    budgets = (1, 4, 16, 64)
    observed = [0] * len(budgets)
    all_hits = 0
    inputs = 0
    digest = hashlib.sha256()
    most_delayed = None
    for d in range(start + 1, 2 * start + 1, 4):
        assert d % 4 == 1
        inputs += 1
        root = isqrt(d)
        first = None
        for j in range(min(root + 1, budgets[-1])):
            p = d - (root - j) ** 2
            if p % 8 != 5 or not primes[p]:
                continue
            output = witness(d, j)
            assert output is not None
            digest.update(f"{d} {j} {p} {output}\n".encode("ascii"))
            all_hits += 1
            if first is None:
                first = j
                most_delayed = max(most_delayed or (0, 0), (j, d))
        if first is not None:
            for index, budget in enumerate(budgets):
                observed[index] += first < budget
    return {
        "X": start, "eligible": inputs, "budgets": budgets,
        "prime_scan_covered": observed, "all_prime_witnesses_checked": all_hits,
        "largest_first_j_among_hits_and_example_d": most_delayed,
        "ordered_witness_sha256": digest.hexdigest(),
    }


def verify_local_counts():
    checks = 0
    for p in (3, 5, 7, 11, 13, 17, 19):
        for j in range(p + 1):
            for k in range(j + 1, p + 2):
                alive = sum(
                    (s + 2 * j * r - j * j) % p != 0
                    and (s + 2 * k * r - k * k) % p != 0
                    for r in range(p) for s in range(p)
                )
                expected = p * (p - 1) if (j - k) % p == 0 else (p - 1) ** 2
                assert alive == expected
                checks += 1
    return checks


def verify_character_identities():
    limit = 31
    # Independent small-modulus construction via actual nonzero squares.
    sieve = prime_table(limit)
    primes = [p for p in range(3, limit + 1, 2) if sieve[p]]
    square_sets = {p: {a * a % p for a in range(1, p)} for p in primes}
    characters = {}
    inverse = {}
    direct = {}
    for m in range(1, limit + 1, 2):
        factors = []
        remainder = m
        for p in primes:
            while remainder % p == 0:
                factors.append(p)
                remainder //= p
        characters[m] = []
        for residue in range(m):
            value = 1
            for p in factors:
                if residue % p == 0:
                    value = 0
                elif residue % p not in square_sets[p]:
                    value = -value
            characters[m].append(value)
        inverse[m] = Fraction(1)
        for p in factors:
            inverse[m] /= p - 1
        direct[m] = 0 if len(set(factors)) < len(factors) else (-1) ** len(factors) * inverse[m]
    mixed = orthogonality = 0
    for k in characters:
        if direct[k]:
            units = [v for v in range(k) if gcd(v, k) == 1]
            value = sum(characters[k][(a * a + v) % k] for a in range(k) for v in units)
            assert value == direct[k] * len(units) ** 2
            mixed += 1
        assert sum(direct[q] * inverse[k // q] for q in characters if k % q == 0) == (k == 1)
        for m in characters:
            period = k * m
            value = sum(characters[k][d % k] * characters[m][d % m] for d in range(period))
            expected = sum(gcd(d, period) == 1 for d in range(period)) if isqrt(period) ** 2 == period else 0
            assert value == expected
            orthogonality += 1
    return {
        "max_odd_modulus": limit, "mixed_prime_character_identities": mixed,
        "jacobi_pair_orthogonality_identities": orthogonality,
        "truncated_inverse_convolution_identities": len(direct),
    }


def nonsquare_obstruction(length):
    sieve = prime_table(2 * length)
    small_primes = [p for p in range(3, isqrt(length + 1) + 1) if sieve[p]]
    fresh_primes = iter(p for p in range(length + 1, 2 * length + 1) if sieve[p])
    modulus = 4
    for p in small_primes:
        modulus *= p
    r = 0
    divisors = {}
    patches = []
    for j in range(2, length + 1, 2):
        divisor = next((p for p in small_primes if (j * j - 1) % p == 0), None)
        if divisor is None:
            assert sieve[j - 1] and sieve[j + 1]
            divisor = next(fresh_primes)
            target = (j * j - 1) * pow(2 * j, -1, divisor) % divisor
            r += modulus * ((target - r) * pow(modulus, -1, divisor) % divisor)
            modulus *= divisor
            patches.append((j, divisor))
        divisors[j] = divisor
    if r <= 2 * length:
        r += (1 + (2 * length - r) // modulus) * modulus
    d = r * r + 1
    assert r % 4 == 0 and isqrt(d) == r and d - r * r == 1
    for j, p in divisors.items():
        candidate = d - (r - j) ** 2
        assert 1 < p < candidate and candidate % p == 0
    return {
        "prefix_through_j": length, "d_bits": d.bit_length(), "r_for_d_equals_r_squared_plus_one": hex(r),
        "all_even_positive_offsets_checked": len(divisors), "crt_prime_assignments": patches,
    }


def main():
    primes = prime_table(200_000)
    square_examples = []
    for root in (5, 17, 65, 257):
        d = root * root
        assert all(
            not primes[d - (root - j) ** 2]
            for j in range(root + 1) if (d - (root - j) ** 2) % 8 == 5
        )
        square_examples.append(d)
    large_d = (1 << 1024) ** 2 + 5
    output = witness(large_d, 0)
    assert output is not None
    results = {
        "status": "PASS",
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "cornacchia_script_sha256": hashlib.sha256(
            (HERE.parent / "semiprime-local-information" / "sample_four_squares.py").read_bytes()
        ).hexdigest(),
        "intervals": [verify_interval(x, primes) for x in (1_000, 10_000, 100_000)],
        "odd_prime_local_counts": verify_local_counts(),
        "character_moments": verify_character_identities(),
        "full_prime_scan_square_obstructions": square_examples,
        "nonsquare_prefix_obstructions": [nonsquare_obstruction(k) for k in (64, 256, 1024)],
        "large_d_formula": "2^2048 + 5", "large_rational_integer_input_bits": ((large_d + 1) // 2).bit_length(),
        "large_j": 0, "large_output": [str(c) for c in output],
    }
    (HERE / "near-square-results.json").write_text(
        json.dumps(results, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
