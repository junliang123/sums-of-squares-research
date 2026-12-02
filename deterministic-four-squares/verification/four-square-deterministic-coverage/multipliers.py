"""Exact checks for binary multipliers, local circle counts and obstructed prefixes."""

import json
from hashlib import sha256
from math import isqrt, prod
from pathlib import Path


def factor(n):
    result = {}
    divisor = 2
    while divisor * divisor <= n:
        while n % divisor == 0:
            result[divisor] = result.get(divisor, 0) + 1
            n //= divisor
        divisor = 3 if divisor == 2 else divisor + 2
    if n > 1:
        result[n] = 1
    return result


def two_square_count(value):
    factors = factor(value)
    if any(p % 4 == 3 and e % 2 for p, e in factors.items()):
        return 0
    return 4 * prod(e + 1 for p, e in factors.items() if p % 4 == 1)


def lattice_counts(limit):
    counts = [0] * (limit + 1)
    for u in range(isqrt(limit) + 1):
        for v in range(isqrt(limit - u * u) + 1):
            counts[u * u + v * v] += (1 if u == 0 else 2) * (1 if v == 0 else 2)
    return counts


def residue_count(q, target):
    squares = [0] * q
    for u in range(q):
        squares[u * u % q] += 1
    return sum(count * squares[(target - s) % q] for s, count in enumerate(squares))


def check_local_density(n):
    direct = residue_count(4 * n, 2 * n - 1)
    expected = 8
    for p, e in factor(n).items():
        chi = 1 if p % 4 == 1 else -1
        expected *= p ** (e - 1) * (p - chi)
    assert direct == expected
    return direct


def check_gaussian_sieve():
    directions = [(5, 2, 1), (13, 3, 2), (17, 4, 1), (29, 5, 2)]
    intersections = 0
    fibers = 0
    survivors = 0
    stream = sha256()
    for n in range(3, 42, 2):
        q, a = 4 * n, 2 * n - 1
        lo, hi = n * n - 1, 2 * n * n - 1
        available = [(p, x, y) for p, x, y in directions if n % p]
        points = []
        for u in range(-isqrt(hi), isqrt(hi) + 1):
            vmax = isqrt(hi - u * u)
            for v in range(-vmax, vmax + 1):
                k = u * u + v * v
                if k > lo and k % q == a:
                    mask = 0
                    for j, (p, x, y) in enumerate(available):
                        assert x * x + y * y == p
                        if (u * x + v * y) % p == 0 and (v * x - u * y) % p == 0:
                            mask |= 1 << j
                    points.append((k, mask))
        for subset in range(1 << len(available)):
            d = prod(p for j, (p, x, y) in enumerate(available) if subset & (1 << j))
            scaled_class = a * pow(d, -1, q) % q
            direct = sum((mask & subset) == subset for k, mask in points)
            scaled = sum(two_square_count(m)
                         for m in range(lo // d + 1, hi // d + 1) if m % q == scaled_class)
            assert direct == scaled
            stream.update(f"I {n} {d} {direct}\n".encode("ascii"))
            intersections += 1
        sifted = {}
        for k, mask in points:
            if mask == 0:
                sifted[k] = sifted.get(k, 0) + 1
                survivors += 1
        sifted_primes = {p for p, x, y in available}
        for m in range(1, n + 1, 2):
            k = 2 * n * m - 1
            if k <= lo:
                continue
            factors = factor(k)
            expected = 0
            if all(p % 4 != 3 or e % 2 == 0 for p, e in factors.items()):
                expected = 4 * prod(e + 1 for p, e in factors.items()
                                    if p % 4 == 1 and p not in sifted_primes)
            assert sifted.get(k, 0) == expected
            stream.update(f"F {n} {k} {expected}\n".encode("ascii"))
            fibers += 1
    return {"odd_n_range": [3, 41], "gaussian_prime_generators": directions,
            "divisor_intersections": intersections, "fiber_counts": fibers,
            "surviving_gaussian_points": survivors, "rows_sha256": stream.hexdigest()}


def check_intervals(max_n):
    lattice = lattice_counts(2 * max_n**2 - 1)
    stream = sha256()
    selected = {}
    candidate_count = 0
    eligible_count = 0
    window_count = 0
    for n in range(3, max_n + 1, 2):
        local = check_local_density(n)
        counts = {}
        for m in range(1, n + 1, 2):
            k = 2 * m * n - 1
            a = lattice[k]
            assert a == two_square_count(k)
            counts[m] = a
            candidate_count += 1
            eligible_count += a > 0
            stream.update(f"{n} {m} {a}\n".encode("ascii"))
        for cap in sorted({isqrt(n), isqrt(isqrt(n**3)), n}):
            values = [a for m, a in counts.items() if cap < 2 * m <= 2 * cap]
            statistics = [len(values), sum(a > 0 for a in values), sum(values),
                          sum(a * a for a in values)]
            total, support, first, second = statistics
            assert first * first <= support * second
            stream.update(f"{n} {local} {cap} {total} {support} {first} {second}\n".encode("ascii"))
            if n in (9, 45, 125, 255, 511):
                selected.setdefault(n, {"eta_mod_4n": local, "windows": []})
                selected[n]["windows"].append(dict(zip(
                    ("M", "candidate_count", "support", "first_moment", "second_moment"),
                    [cap, *statistics])))
            window_count += 1
    return {
        "scope": f"odd n from 3 to {max_n}, all odd m in [1,n]",
        "n_count": (max_n - 1) // 2, "candidate_count": candidate_count,
        "binary_multipliers": eligible_count, "moment_windows": window_count,
        "rows_sha256": stream.hexdigest(), "sample_intervals": selected
    }


def check_prefix(k):
    limit = 2 * k + 1
    # The analytic proof allows any cutoff Y/(log Y)^(1/4) up to a fixed factor.
    # Use its exact integer analogue Y/(bitlength Y)^(1/4).
    modulus = 1
    large_primes = []
    for p in range(3, limit + 1, 4):
        if factor(p) != {p: 1}:
            continue
        power = p
        if p**4 * limit.bit_length() <= limit**4:
            while power <= limit:
                power *= p
        else:
            large_primes.append(p)
        modulus *= power
    forbidden = [(p, m) for p in large_primes for m in range(1, k + 1, 2)
                 if (2 * m + 1) % p == 0]
    j = next(j for j in range(1, limit**2 + 1)
             if all((4 * j * m * modulus - 2 * m - 1) % (p * p)
                    for p, m in forbidden))
    n = 2 * j * modulus - 1
    rows = []
    for m in range(1, k + 1, 2):
        p, e = next((p, e) for p, e in factor(2 * m + 1).items() if p % 4 == 3 and e % 2)
        value = 2 * n * m - 1
        assert value % p**e == 0 and value % p**(e + 1) != 0
        rows.append(f"{m} {p} {e}\n")
    return {"K": k, "scale_j": j, "large_prime_pairs": len(forbidden),
            "n": str(n), "n_bits": n.bit_length(), "blocked_odd_m": len(rows),
            "valuation_rows_sha256": sha256("".join(rows).encode("ascii")).hexdigest()}


if __name__ == "__main__":
    here = Path(__file__)
    results = {"status": "PASS", "script_sha256": sha256(here.read_bytes()).hexdigest(),
               "finite_counts": check_intervals(511),
               "gaussian_sieve": check_gaussian_sieve(),
               "prefix_obstructions": [check_prefix(k) for k in (3, 15, 63, 255)]}
    target = here.with_name("multiplier-results.json")
    target.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"status": results["status"],
                      "candidate_count": results["finite_counts"]["candidate_count"],
                      "prefix_bits": [row["n_bits"] for row in results["prefix_obstructions"]]}))
