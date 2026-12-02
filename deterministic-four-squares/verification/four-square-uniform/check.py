"""Exact small tests of the ternary reductions and adjacent-square prime scan."""

import json
import sys
from fractions import Fraction
from hashlib import sha256
from math import ceil, gcd, isqrt, lcm, log, prod
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "deterministic-four-squares"))
from reductions import four_squares_from_conic, from_primitive


def norm(v):
    return sum(x * x for x in v)


def nearest(x):
    return (2 * x.numerator + x.denominator) // (2 * x.denominator)


def rational_descent(v):
    v = list(map(Fraction, v))
    d = norm(v)
    assert d > 0 and d.denominator == 1
    steps = 0
    while (den := lcm(*(x.denominator for x in v))) > 1:
        nearest_v = [nearest(x) for x in v]
        error = [int(den * (x - y)) for x, y in zip(v, nearest_v)]
        assert norm(error) % den == 0
        new_den = norm(error) // den
        assert 0 < 4 * new_den <= 3 * den
        v = [y - (d - norm(nearest_v)) * e / new_den for y, e in zip(nearest_v, error)]
        assert norm(v) == d and new_den % lcm(*(x.denominator for x in v)) == 0
        steps += 1
    return list(map(int, v)), steps


def adjacent_four(triple):
    odd = [x for x in triple if x % 2]
    even = [x for x in triple if x % 2 == 0]
    x, = odd
    y, z = even
    four = [(x + 1) // 2, (x - 1) // 2, (y + z) // 2, (y - z) // 2]
    a, b, c, e = four
    assert a - b == 1 and (a + b, c + e, c - e) == (x, y, z)
    return four


def dot(gram, u, v):
    return sum(x * gram[i][j] * y for i, x in enumerate(u) for j, y in enumerate(v))


def gram_schmidt(gram, basis):
    stars, norms, mu = [], [], []
    for v in basis:
        row = [Fraction(dot(gram, v, s), length) for s, length in zip(stars, norms)]
        orthogonal = [x - sum(c * s[i] for c, s in zip(row, stars)) for i, x in enumerate(v)]
        stars.append(orthogonal)
        norms.append(dot(gram, orthogonal, orthogonal))
        mu.append(row)
    return norms, mu


def unit_basis(gram):
    basis = [[int(i == j) for i in range(3)] for j in range(3)]
    k = 1
    while k < 3:
        for j in reversed(range(k)):
            _, mu = gram_schmidt(gram, basis)
            t = nearest(mu[k][j])
            basis[k] = [x - t * y for x, y in zip(basis[k], basis[j])]
        lengths, mu = gram_schmidt(gram, basis)
        if lengths[k] >= (Fraction(7, 8) - mu[k][k-1] ** 2) * lengths[k-1]:
            k += 1
        else:
            basis[k-1], basis[k] = basis[k], basis[k-1]
            k = max(1, k-1)
    assert all(dot(gram, u, v) == (i == j)
               for i, u in enumerate(basis) for j, v in enumerate(basis))
    return basis


def from_root(d, a, h):
    if d <= 0 or a <= 0 or (a + 1) % d or (h*h + d) % a:
        raise ValueError("invalid modular root certificate")
    b = (h*h + d) // a
    assert (h*h + b) % d == 0
    gram = [[(1+a)//d, 0, 1], [0, (h*h+b)//d, -h], [1, -h, d]]
    basis = unit_basis(gram)
    triple = [dot(gram, v, [0, 0, 1]) for v in basis]
    assert norm(triple) == d
    return triple


def prime_table(limit):
    table = bytearray([1]) * (limit + 1)
    table[:2] = bytes(2)
    for p in range(2, isqrt(limit) + 1):
        if table[p]:
            table[p*p::p] = bytes((limit-p*p)//p + 1)
    return table


def candidate(d, j):
    if d % 4 == 1:
        return (8*j+6)*d-1, 1
    if d % 8 == 3:
        return ((8*j+5)*d-1)//2, 2
    if d % 4 == 2:
        return (4*j+2)*d-1, 1
    raise ValueError("strip powers of four and exclude residues 7 modulo 8")


def from_prime(d, prime, scale):
    if prime % 4 == 3:
        h = pow(-d, (prime+1)//4, prime)
    else:
        assert prime % 8 == 5
        h = pow(-d, (prime+3)//8, prime)
        if (h*h + d) % prime:
            h = h * pow(2, (prime-1)//4, prime) % prime
    if scale == 2 and h % 2 == 0:
        h += prime
    return from_root(d, scale*prime, h)


def interval_counts(x):
    budgets = [1, ceil(log(x)), 2*ceil(log(x))]
    prime = prime_table((8 * budgets[-1] + 6) * 2 * x)
    first = x + 1 + (-x) % 4
    inputs = range(first, 2*x+1, 4)
    counts = [sum(any(prime[candidate(d, j)[0]] for j in range(k)) for d in inputs)
              for k in budgets]
    return {"X": x, "eligible": len(inputs), "budgets": budgets, "covered": counts}


def algebra_checks():
    prime = prime_table(200000)
    represented = descended = nonintegral = adjacent = max_steps = 0
    for d in range(1, 801):
        if d % 8 not in (1, 2, 3, 5, 6):
            continue
        for j in range(60):
            p, scale = candidate(d, j)
            if p < len(prime) and prime[p]:
                break
        else:
            raise AssertionError(f"no prime in the finite test range for {d}")
        t = from_prime(d, p, scale)
        represented += 1
        for direction in ([2, 5, 7], [-19, 13, 8], [31, -12, 21]):
            projection = Fraction(2*sum(a*b for a, b in zip(t, direction)), norm(direction))
            v = [a - projection*b for a, b in zip(t, direction)]
            s, steps = rational_descent(v)
            assert norm(s) == d
            descended += 1
            nonintegral += steps > 0
            max_steps = max(max_steps, steps)
            if d % 4 == 1:
                four = adjacent_four(s)
                assert norm(four) == (d+1)//2
                adjacent += 1
    # The congruence certificate is also meaningful at composite a.
    assert norm(from_root(5, 9, 2)) == 5
    return {"reduced_inputs_up_to_800": represented, "rational_descents": descended,
            "nonintegral_starts": nonintegral, "max_descent_steps": max_steps,
            "adjacent_four_representations": adjacent, "composite_root_example": [5, 9, 2]}


def blocked_examples():
    rows = []
    for k in (1, 4, 16, 64):
        primes = prime_table(8*k+5)
        product = prod(p for p in range(2, len(primes)) if primes[p])
        d = 1 + 4*product**2
        for j in range(k):
            q, _ = candidate(d, j)
            divisor = gcd(8*j+5, q)
            assert 1 < divisor < q
        rows.append({"blocked_candidates": k, "bits_of_d": d.bit_length()})
    return rows


def flexible_multiplier_checks():
    conic_points = nontrivial_multipliers = 0
    for n in range(3, 82, 2):
        for u in range(n):
            for v in range(n):
                if (1 + u*u + v*v) % n:
                    continue
                x = u if u % 2 == 0 else u - n
                y = v if v % 2 else v - n
                m, rem = divmod(1 + x*x + y*y, 2*n)
                assert rem == 0 and 0 < m <= n and m % 2
                recovered = from_primitive(n, (1, x, y, 0))
                assert norm(four_squares_from_conic(n, recovered)) == n
                conic_points += 1
                nontrivial_multipliers += m > 1
    return {"odd_moduli_3_to_81": 40, "all_conic_points": conic_points,
            "multipliers_greater_than_one": nontrivial_multipliers}


def count_adjacent_pairs():
    limit = 255
    two = [0] * (2*limit)
    coords = range(-isqrt(2*limit), isqrt(2*limit)+1)
    for x in coords:
        for y in coords:
            if x*x+y*y < len(two):
                two[x*x+y*y] += 1
    total = restricted = 0
    for n in range(1, limit+1, 2):
        four = sum(two[k]*two[n-k] for k in range(n+1))
        adjacent = sum(two[n-a*a-(a-1)**2] for a in coords if a*a+(a-1)**2 <= n)
        three = sum(two[2*n-1-x*x] for x in coords if x*x < 2*n)
        assert 3*adjacent == three
        assert four == 8*sum(k for k in range(1, n+1) if n % k == 0)
        total += four
        restricted += adjacent
    return {"odd_inputs_up_to_255": 128, "all_four_squares": total, "fixed_difference_one": restricted}


if __name__ == "__main__":
    source = Path(__file__).resolve()
    report = {"status": "PASS", "script_sha256": sha256(source.read_bytes()).hexdigest(),
              "algebra": algebra_checks(), "intervals": [interval_counts(10**k) for k in (3, 4, 5)],
              "prime_scan_obstructions": blocked_examples(), "flexible_multiplier": flexible_multiplier_checks(),
              "adjacent_counts": count_adjacent_pairs()}
    source.with_name("results.json").write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
    print(json.dumps(report))
