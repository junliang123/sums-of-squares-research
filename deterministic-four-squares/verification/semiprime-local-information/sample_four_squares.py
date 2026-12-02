"""Sample a signed, ordered four-square representation of an odd squarefree semiprime."""

import argparse
import hashlib
import json
import random
from itertools import product
from math import gcd, isqrt
from pathlib import Path


# A Hurwitz integer is stored as its four doubled coordinates, all of one parity.
ZERO = (0, 0, 0, 0)
UNITS = tuple(
    tuple(sign if index == pos else 0 for index in range(4))
    for pos in range(4) for sign in (-2, 2)
) + tuple(product((-1, 1), repeat=4))


def multiply(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (
        (a * e - b * f - c * g - d * h) // 2,
        (a * f + b * e + c * h - d * g) // 2,
        (a * g - b * h + c * e + d * f) // 2,
        (a * h + b * g - c * f + d * e) // 2,
    )


def norm(x):
    return sum(coord * coord for coord in x) // 4


def conjugate(x):
    a, b, c, d = x
    return a, -b, -c, -d


def nearest_hurwitz(numerators, denominator):
    """Round real doubled coordinates numerators/denominator to the two parity lattices."""
    choices = []
    for parity in (0, 1):
        closest = tuple(
            2 * ((n - parity * denominator + denominator) // (2 * denominator)) + parity
            for n in numerators
        )
        error = sum((n - c * denominator) ** 2 for n, c in zip(numerators, closest))
        choices.append((error, closest))
    return min(choices)[1]


def right_gcd(a, b):
    """Return a generator of the left ideal O*a + O*b by left division."""
    while b != ZERO:
        size = norm(b)
        quotient = nearest_hurwitz(multiply(a, conjugate(b)), size)
        qb = multiply(quotient, b)
        remainder = tuple(c - d for c, d in zip(a, qb))
        if norm(remainder) >= size:
            raise ArithmeticError("Hurwitz Euclidean descent failed")
        a, b = b, remainder
    return a


def two_squares(t, s):
    """Cornacchia descent; return only an exactly verified representation."""
    larger, smaller = t, min(s, t - s)
    while smaller * smaller > t:
        larger, smaller = smaller, larger % smaller
    other = isqrt(t - smaller * smaller)
    if smaller * smaller + other * other == t:
        return smaller, other
    return None


def seed_quaternion(n, rng):
    trials = 0
    while True:
        trials += 1
        a, b = rng.randrange(n), rng.randrange(n)
        t = (-a * a - b * b) % n
        if t <= 1 or t % 4 != 1 or gcd(t, n) != 1:
            continue
        y = rng.randrange(1, t)
        s = pow(y, (t - 1) // 4, t)
        if (s * s + 1) % t:
            continue
        pair = two_squares(t, s)
        if pair is not None:
            c, d = pair
            return (2 * a, 2 * b, 2 * c, 2 * d), trials


def random_unit_mod_n(n, rng):
    # Since 2 is invertible mod n, integral coordinates also enumerate O/nO.
    trials = 0
    while True:
        trials += 1
        element = tuple(2 * rng.randrange(n) for _ in range(4))
        if gcd(norm(element), n) == 1:
            return element, trials


def sample(n, rng):
    """Only n and the source of uniformly sampled integers enter the algorithm."""
    if n < 15 or n % 2 == 0:
        raise ValueError("The input promise is a product of two distinct odd primes.")
    v, seed_trials = seed_quaternion(n, rng)
    z, unit_trials = random_unit_mod_n(n, rng)
    vz = tuple(c % (2 * n) for c in multiply(v, z))
    generator = right_gcd((2 * n, 0, 0, 0), vz)
    if norm(generator) != n:
        raise ArithmeticError("Unexpected ideal-generator norm")
    integral = []
    for unit in UNITS:
        translate = multiply(unit, generator)
        if all(c % 2 == 0 for c in translate):
            integral.append(tuple(c // 2 for c in translate))
    if len(integral) != 8:
        raise ArithmeticError("Unexpected number of integral unit translates")
    output = rng.choice(integral)
    if sum(c * c for c in output) != n:
        raise ArithmeticError("Output norm check failed")
    return output, seed_trials, unit_trials


def self_check():
    """Fixed-seed arithmetic fixtures; uniformity is a mathematical property."""
    cases = [
        (15, 100), (21, 100), (35, 100), (55, 100), (77, 100), (143, 100),
        (1000036000099, 5), (1427247692705959880439315947500961989719490561, 3),
        (((1 << 521) - 1) * ((1 << 607) - 1), 1),
    ]
    seed = 20261126
    rng = random.Random(seed)
    rows = []
    for n, repetitions in cases:
        observations = []
        seed_attempts = unit_attempts = 0
        for _ in range(repetitions):
            output, s, u = sample(n, rng)
            observations.append(output)
            seed_attempts += s
            unit_attempts += u
        rows.append({
            "N": str(n), "input_bits": n.bit_length(), "verified_outputs": repetitions,
            "distinct_observed": len(set(observations)), "seed_trials": seed_attempts,
            "unit_trials": unit_attempts, "first_representation": observations[0],
        })
    script = Path(__file__).resolve()
    report = {
        "status": "PASS", "script_sha256": hashlib.sha256(script.read_bytes()).hexdigest(),
        "scope": "Reproducible N-only sampler runs. Each representation was checked exactly; these observations do not test an asymptotic law or prove uniformity.",
        "deterministic_test_seed": seed, "runs": rows,
        "total_verified_outputs": sum(row["verified_outputs"] for row in rows),
    }
    script.with_name("sample_results.json").write_bytes(
        (json.dumps(report, indent=2) + "\n").encode("utf-8")
    )
    print(f'PASS: {report["total_verified_outputs"]} checked outputs')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("N", type=int, nargs="?", help="product of two distinct odd primes")
    parser.add_argument("--seed", type=int, help="optional reproducible pseudorandom seed")
    parser.add_argument("--self-check", action="store_true", help="rerun fixtures and save sample_results.json")
    args = parser.parse_args()
    if args.self_check and args.N is None and args.seed is None:
        self_check()
    elif args.N is not None and not args.self_check:
        rng = random.SystemRandom() if args.seed is None else random.Random(args.seed)
        output, seeds, units = sample(args.N, rng)
        print(json.dumps({"N": str(args.N), "representation": output,
                          "seed_trials": seeds, "unit_trials": units}))
    else:
        parser.error("Supply N [--seed INTEGER] or --self-check")


if __name__ == "__main__":
    main()
