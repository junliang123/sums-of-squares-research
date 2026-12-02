"""Check the explicit lower-bound family by independent prime-factor and prime-sum counts."""

import json
from hashlib import sha256
from math import factorial, gcd, isqrt, lcm
from pathlib import Path


def prime_factors(n, least):
    while n > 1:
        p = least[n]
        yield p
        while n % p == 0:
            n //= p


def check_interval(bits, least):
    lower, upper = 1 << (bits-1), 1 << bits
    k = bits
    small_factor_count = 0
    certified = 0
    example = None
    for n in range(lower + 1, upper, 2):
        factors = list(prime_factors(n, least))
        required = lcm(*(p - 1 for p in factors))
        value = factorial(k) % required
        for j in range(1, k + 1):
            value = value * (n - j) % required
        if value == 0:
            certified += 1
        if n // max(factors) <= k:
            assert value == 0
            small_factor_count += 1
        elif value and example is None:
            missing_prime_powers = required // gcd(value, required)
            example = {"n": n, "prime_divisors": factors, "required_exponent": required,
                       "residue": value, "quotient_by_gcd": missing_prime_powers}

    # Generate the same guaranteed inputs from pairs (t,p), without factoring n.
    count_by_primes = 0
    for t in range(1, k + 1, 2):
        p_start = (lower + t - 1) // t
        p_stop = (upper - 1) // t
        count_by_primes += sum(least[p] == p for p in range(p_start, p_stop + 1))
    assert count_by_primes == small_factor_count
    return {"bits": bits, "odd_inputs": (upper-lower)//2,
            "covered_by_displayed_exponent": certified, "guaranteed_inputs": small_factor_count,
            "counted_by_prime_intervals": count_by_primes, "first_exponent_miss": example}


if __name__ == "__main__":
    max_bits = 19
    limit = 1 << max_bits
    least = list(range(limit))
    for p in range(2, isqrt(limit - 1) + 1):
        if least[p] == p:
            for v in range(p*p, limit, p):
                if least[v] == v:
                    least[v] = p
    intervals = [check_interval(b, least) for b in (10, 13, 16, 19)]
    here = Path(__file__).resolve()
    report = {"status": "PASS", "script_sha256": sha256(here.read_bytes()).hexdigest(),
              "intervals": intervals}
    here.with_name("results.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(intervals))
