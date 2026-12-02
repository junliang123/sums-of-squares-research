"""Finite checks for deterministic-four-squares/reductions.py. Run with py -3 -B."""

import json
from collections import defaultdict
from hashlib import sha256
from math import gcd, isqrt, lcm
from pathlib import Path

from reductions import conic_from_oracle, conic_with_exponent, four_squares_from_conic


def check_point(n, point):
    assert point is not None
    assert all(0 <= x < n for x in point)
    assert (1 + sum(x*x for x in point)) % n == 0


def small_reverse(limit):
    pairs = defaultdict(list)
    for a in range(-isqrt(limit), isqrt(limit) + 1):
        for b in range(-isqrt(limit - a*a), isqrt(limit - a*a) + 1):
            pairs[a*a + b*b].append((a, b))
    fallback = {}
    tested = difficult = nonprimitive = 0
    for n in range(3, limit + 1, 2):
        max_content = 0
        for s in range(n + 1):
            for first in pairs[s]:
                for second in pairs[n-s]:
                    vector = first + second
                    content = gcd(*vector)
                    if content > max_content:
                        fallback[n], max_content = vector, content
                    if content == 1 and all(gcd(n, vector[0]**2 + x*x) > 1 for x in vector[1:]):
                        difficult += 1
                    if content > 1:
                        nonprimitive += 1
                    def oracle(m):
                        return vector if m == n else fallback[m]
                    check_point(n, conic_from_oracle(n, oracle))
                    tested += 1
    return {"largest_odd_modulus": limit, "signed_ordered_vectors": tested,
            "nonprimitive_vectors": nonprimitive, "primitive_with_no_global_pair_unit": difficult}


def small_forward(limit):
    count = 0
    for n in range(1, limit + 1):
        m = n // (n & -n)
        for u in range(m):
            for v in range(m):
                if (1 + u*u + v*v) % m:
                    continue
                vector = four_squares_from_conic(n, (u, v))
                assert sum(x*x for x in vector) == n
                if n % 2:
                    assert gcd(*vector) == 1
                count += 1
    return {"largest_n": limit, "input_point_pairs": count}


def odd_prime_factors(n, smallest):
    factors = []
    while n > 1:
        p = smallest[n]
        multiplicity = 0
        while n % p == 0:
            n //= p
            multiplicity += 1
        factors.append((p, multiplicity))
    return factors


def exponent_checks(limit):
    smallest = list(range(limit + 1))
    for p in range(2, isqrt(limit) + 1):
        if smallest[p] != p:
            continue
        for multiple in range(p*p, limit + 1, p):
            if smallest[multiple] == multiple:
                smallest[multiple] = p
    carmichael = []
    for n in range(3, limit + 1, 2):
        if n > 2500 and smallest[n] == n:
            continue
        factors = odd_prime_factors(n, smallest)
        if n <= 2500:
            exponent = lcm(*(p - 1 for p, _ in factors))
            check_point(n, conic_with_exponent(n, exponent))
        if len(factors) <= 1 or any(e != 1 or (n-1) % (p-1) for p, e in factors):
            continue
        point = conic_with_exponent(n, n-1)
        check_point(n, point)
        assert sum(x*x for x in four_squares_from_conic(n, point)) == n
        carmichael.append(n)
    return {"given_exponent_odd_moduli_3_through_2499": 1249,
            "korselt_sieve_limit": limit, "carmichael_numbers": carmichael}


def large_cases():
    n = 3**256
    queries = []
    def oracle(m):
        queries.append(m.bit_length())
        if m == 3:
            return 1, 1, 1, 0
        root = isqrt(m)
        assert root*root == m
        return root, 0, 0, 0
    check_point(n, conic_from_oracle(n, oracle))
    p, q = 2**127 - 1, 2**61 - 1
    large = p**3 * q**2
    point = conic_with_exponent(large, lcm(p-1, q-1))
    check_point(large, point)
    assert sum(x*x for x in four_squares_from_conic(large, point)) == large
    vector = (1, 27, -8, 31)
    m = sum(x*x for x in vector)
    denominators = [gcd(m, vector[0]**2 + x*x) for x in vector[1:]]
    assert gcd(*vector) == 1 and min(denominators) > 1
    point = conic_from_oracle(m, lambda _: vector)
    check_point(m, point)
    example = {"n": m, "vector": vector, "denominator_gcds": denominators, "point": point}
    failure = next(n for n in range(3, 500, 2) if conic_with_exponent(n, n-1) is None)
    return {"adversarial_square_chain_query_bits": queries, "large_exponent_case_bits": large.bit_length(),
            "patched_pair_example": example, "first_failed_n_minus_one_guarantee_attempt": failure}


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    paths = [here / "reductions.py", here / "check.py", here.parent / "four-square-lattices" / "sample.py",
             here.parent / "semiprime-local-information" / "sample_four_squares.py"]
    report = {"status": "PASS", "script_sha256": sha256((here / "check.py").read_bytes()).hexdigest(),
              "reverse": small_reverse(255), "forward": small_forward(64),
              "exponents": exponent_checks(1000000), "large_cases": large_cases(),
              "sha256": {path.relative_to(here.parent).as_posix(): sha256(path.read_bytes()).hexdigest() for path in paths}}
    (here / "results.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"reverse": report["reverse"], "forward": report["forward"],
                      "carmichael_count": len(report["exponents"]["carmichael_numbers"]), "large_cases": report["large_cases"]}))
