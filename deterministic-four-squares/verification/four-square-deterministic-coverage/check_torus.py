"""Independent prime-support fixtures and exact norm checks for the quadratic algebra."""
import hashlib
import json
from math import lcm, prod
from pathlib import Path

from torus import conic, four_squares_from_conic, represent, seeds
from search import search


def factors(value):
    result = []
    d = 2
    while d*d <= value:
        if value % d == 0:
            result.append(d)
            while value % d == 0:
                value //= d
        d += 1
    if value > 1:
        result.append(value)
    return result


def odd_part(value):
    return value // (value & -value)


def check_output(n, point):
    assert point is not None and (1 + sum(x*x for x in point)) % n == 0
    vector = four_squares_from_conic(n, point)
    assert sum(x*x for x in vector) == n
    return vector


def main():
    here = Path(__file__).resolve()
    plus, mixed, minus_blocks, nonunit_seeds = 0, 0, 0, 0
    for n in range(3, 1400, 2):
        primes = factors(n)
        exponent = lcm(*(odd_part(p + 1) for p in primes))
        point, blocks = conic(n, exponent, use_minus=False)
        check_output(n, point)
        assert prod(block["modulus"] for block in blocks) == n
        plus += 1
        exponent = lcm(*(odd_part(p+1 if p % 8 == 3 else p-1) for p in primes))
        point, blocks = conic(n, exponent, [(1, 1)])
        check_output(n, point)
        minus_blocks += any("minus_modulus" in block for block in blocks)
        mixed += 1
        # A denominator sharing a proper divisor with the modulus is processed first.
        if len(primes) > 1:
            point, _ = conic(n, lcm(*(p+1 for p in primes)),
                             [(1, primes[0]), *seeds(16)], use_minus=False)
            check_output(n, point)
            nonunit_seeds += 1
    primes = [p for p in range(3, 800, 2) if factors(p) == [p]]
    new_only = []
    for i, p in enumerate(primes):
        for q in primes[i+1:]:
            n = p*q
            if not all(r % 8 == 3 and all((n-1) % t == 0 for t in factors(r+1))
                       for r in (p, q)):
                continue
            if all((n-1) % t == 0 for r in (p,q) for t in factors(r-1)):
                continue
            vector = represent(n)
            assert sum(x*x for x in vector) == n
            new_only.append((n, p, q, vector))
    assert new_only
    # CRT collisions, different 2-adic orders and non-squarefree local rings.
    large = 3**70 * 5**31 * 19**20 * 31**14 * 97**9
    exponent = lcm(*(odd_part(p+1) for p in (3, 5, 19, 31, 97)))
    point, blocks = conic(large, exponent, use_minus=False)
    large_vector = check_output(large, point)
    assert len(blocks) >= 2 and prod(x["modulus"] for x in blocks) == large
    methods = {}
    for n in range(1, 1025):
        output = search(n)
        assert output["status"] == "found" and sum(x*x for x in output["vector"]) == n
        method = output["method"]
        if method == "near_square":
            a, b, _, _ = output["odd_vector"]
            assert a - b == 1
        methods[method] = methods.get(method, 0) + 1
    assert search(43, near_only=True)["status"] == "budget_exhausted"
    return dict(status="PASS", script_sha256=hashlib.sha256(here.read_bytes()).hexdigest(),
                torus_sha256=hashlib.sha256(here.with_name("torus.py").read_bytes()).hexdigest(),
                search_sha256=hashlib.sha256(here.with_name("search.py").read_bytes()).hexdigest(),
                solver_by_method_for_1_to_1024=methods,
                plus_only_inputs=plus, mixed_inputs=mixed, mixed_using_old_descent=minus_blocks,
                initial_nonunit_denominators=nonunit_seeds, new_semiprimes_count=len(new_only),
                new_semiprimes_first=sorted(new_only)[:5],
                prime_limit_exclusive=800, large=dict(n=large, bits=large.bit_length(),
                exponent=exponent, point=point, blocks=blocks, vector=large_vector))


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
