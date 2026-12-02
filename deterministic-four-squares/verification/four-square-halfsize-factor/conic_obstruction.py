"""Exact finite greedy obstructions for a prescribed first conic coordinate."""

from hashlib import sha256
from math import isqrt, prod
from pathlib import Path
import json


def interval_primes(bound):
    return [p for p in range(bound + 1, 2*bound + 1)
            if all(p % j for j in range(2, isqrt(p) + 1))]


def near_square_obstruction(bits, modulus, witnesses):
    lower = 1 << (bits - 1)
    first_root = isqrt(lower - 1) + 1
    step = 2*modulus
    u = step*((first_root + step - 1)//step)
    n = u*u + modulus
    assert u % step == 0 and u == isqrt(n) and n.bit_length() == bits and n % 2
    for x, p in witnesses.items():
        assert n % p == u % p == 0
        for first_coordinate in (u + x, x + (x - 1)*u - u*u + (2*x + 1)*n):
            assert first_coordinate % p == x % p
            assert pow(-1 - first_coordinate**2, (p-1)//2, p) == p-1
    return {"U": u, "n": n, "isqrt_n": isqrt(n), "n_minus_U_squared": n - u*u,
            "candidate_polynomials": ["U+x", "x+(x-1)*U-U^2+(2*x+1)*n"],
            "polynomial_evaluations_checked": 2*len(witnesses)}


def obstruction(values, bits, bound):
    primes = interval_primes(bound)
    universe = set(values)
    killed = {}
    for p in primes:
        # Direct enumeration includes zero, which is a square modulo p.
        residues = {y*y % p for y in range(p)}
        killed[p] = {x for x in universe if (-1 - x*x) % p not in residues}
        # Check the independent Euler criterion for every coordinate and prime.
        assert killed[p] == {x for x in universe if pow(-1 - x*x, (p-1)//2, p) == p-1}
    minimum = min(sum(x in blocked for blocked in killed.values()) for x in universe)
    assert 3*minimum >= len(primes)

    remaining = universe.copy()
    used, steps = [], []
    while remaining:
        # The table is in increasing prime order, so ties take the smallest.
        p = max(primes, key=lambda q: len(remaining & killed[q]))
        covered = remaining & killed[p]
        assert p not in used and 3*len(covered) >= len(remaining)
        steps.append({"prime": p, "before": len(remaining), "removed": len(covered)})
        remaining -= covered
        used.append(p)

    modulus = prod(used)
    lower = 1 << (bits - 1)
    multiplier = (lower + modulus - 1) // modulus
    if multiplier % 2 == 0:
        multiplier += 1
    n = multiplier*modulus
    assert n % 2 and n.bit_length() == bits
    witnesses = {x: next(q for q in used if x in killed[q]) for x in universe}
    for x, p in witnesses.items():
        assert n % p == 0 and all((x*x + y*y + 1) % p for y in range(p))
    return {"input_list_length": len(values), "distinct_coordinates": len(universe),
            "input_bits": bits, "prime_interval": [bound + 1, 2*bound], "prime_count": len(primes),
            "minimum_obstructing_primes_per_coordinate": minimum, "steps": steps,
            "M": modulus, "M_bits": modulus.bit_length(), "odd_multiplier": multiplier, "n": n,
            "near_square": near_square_obstruction(bits, modulus, witnesses)}


def main():
    lists = {
        "all_signed_coordinates_through_128": list(range(-128, 129)),
        "large_signed_coordinates_with_repetitions": [0, 0, 1, -1]
        + [(-1)**(j % 2)*((1 << 120) + j*j - j - 7) for j in range(-32, 32)],
    }
    cases = {name: obstruction(values, 128, 2048) for name, values in lists.items()}
    report = {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
              "scope": "Two finite lists with directly checked coverage; no asymptotic estimate is tested.",
              "cases": cases}
    path = Path(__file__).with_name("conic-results.json")
    path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({name: {"n": result["n"], "primes": [s["prime"] for s in result["steps"]]}
                      for name, result in cases.items()}))


if __name__ == "__main__":
    main()
