"""Check specialization including poles, cancellation, mixed CRT charts and quartic divisors."""

import json
import sys
from hashlib import sha256
from math import gcd, isqrt
from pathlib import Path

from specialize import evaluate, specialize

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "deterministic-four-squares"))
from reductions import four_squares_from_conic


def verify(n, point):
    assert (1 + sum(x*x for x in point)) % n == 0
    vector = four_squares_from_conic(n, point)
    assert len(vector) == 4 and sum(x*x for x in vector) == n


def bad_denominator_cases():
    tested = naive_failures = 0
    small_example = None
    for r in range(2, 122, 2):
        n = r*r + 1
        a = [r*(n-1), n+1]
        b = [n-1, -r*(n+1)]
        denominator = 2*n
        for t in range(n):
            if (t*t + 1) % n:
                continue
            v = [evaluate(a, t), evaluate(b, t), denominator]
            h = gcd(*v)
            naive_failed = sum((x//h)**2 for x in v) % n != 0
            naive_failures += int(naive_failed)
            point = specialize(n, t, [1, 0, 1], a, b, denominator)
            verify(n, point)
            if small_example is None and naive_failed:
                small_example = {"n": n, "root": t, "primitive_unlifted": [x//h for x in v], "point": point}
            tested += 1
    return {"all_simple_roots_for_indices": 60, "tested": tested, "naive_failures": naive_failures,
            "first_naive_failure": small_example}


def quartic_cases():
    tested = 0
    for t in range(0, 51):
        value = t**4 + 7
        divisors = set()
        for d in range(1, isqrt(value) + 1):
            if value % d == 0:
                divisors.update((d, value//d))
        for n in sorted(divisors):
            if n == 1 or n % 2 == 0:
                continue
            c, d = t + 1, t - 1
            a, b = t*t - 1, 2
            inverse = pow(c*c + d*d, -1, n)
            point = (a*c + b*d) * inverse % n, (b*c-a*d) * inverse % n
            verify(n, point)
            tested += 1
    return {"indices_inclusive": [0, 50], "odd_divisors_greater_than_one_tested": tested}


if __name__ == "__main__":
    report = {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
              "specialize_sha256": sha256((HERE / "specialize.py").read_bytes()).hexdigest(),
              "bad_denominators": bad_denominator_cases(), "quartics": quartic_cases()}
    (HERE / "results.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report))
