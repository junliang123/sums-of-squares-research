"""Exact independent audit of the submitted biquadratic sum-of-squares proof.

Python standard library only. All assertions use integer arithmetic.
This checks the fixed five-square Gram obstruction, not all number fields.
"""

from collections import Counter
from functools import lru_cache
from itertools import product
from math import isqrt
import json
from pathlib import Path


@lru_cache(None)
def integer_vectors(length, squared_norm):
    """Every ordered signed integer vector of the specified norm, exactly once."""
    if length == 0:
        return ((),) if squared_norm == 0 else ()
    radius = isqrt(squared_norm)
    return tuple(
        (head,) + tail
        for head in range(-radius, radius + 1)
        for tail in integer_vectors(length - 1, squared_norm - head * head)
    )


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def square_sum_candidates(real_coefficient, radical_coefficient):
    assert radical_coefficient % 2 == 0
    return [
        (p, q)
        for m in range(real_coefficient // 3 + 1)
        for q in integer_vectors(5, m)
        for p in integer_vectors(5, real_coefficient - 3 * m)
        if dot(p, q) == radical_coefficient // 2
    ]


def canonical_a(p, q):
    """Only signed coordinate permutations; these preserve each paired Gram row."""
    return tuple(sorted(max((x, y), (-x, -y)) for x, y in zip(p, q)))


def mul(x, y):
    return (x[0] * y[0] + 3 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def add_all(values):
    values = list(values)
    return tuple(sum(v[j] for v in values) for j in range(2))


def norm(x):
    return x[0] ** 2 - 3 * x[1] ** 2


def main():
    aa = square_sum_candidates(7, 2)
    bb = square_sum_candidates(10, 2)
    assert len(aa) == len(set(aa)) == 400
    assert len(bb) == len(set(bb)) == 1840
    orbits = Counter(canonical_a(p, q) for p, q in aa)
    expected_orbits = {
        tuple(sorted(((1, 1), (1, 0), (1, 0), (1, 0), (0, 0)))): 320,
        tuple(sorted(((1, 1), (0, 1), (0, 0), (0, 0), (0, 0)))): 80,
    }
    assert orbits == expected_orbits
    matches = []
    real_cross_matches = 0
    for (p, q), (u, v) in product(aa, bb):
        if dot(p, u) + 3 * dot(q, v) == 5:
            real_cross_matches += 1
            if dot(p, v) + dot(q, u) == 1:
                matches.append((p, q, u, v))
    assert not matches

    a6 = ((1, 0), (0, 0), (0, 0), (1, 0), (1, 1), (1, 0))
    b6 = ((0, 0), (1, 0), (1, 0), (1, 0), (1, 1), (0, -1))
    A = add_all(mul(x, x) for x in a6)
    B = add_all(mul(x, y) for x, y in zip(a6, b6))
    C = add_all(mul(y, y) for y in b6)
    assert (A, B, C) == ((7, 2), (5, 1), (10, 2))
    mixed_norm_term = 2 * (A[0] * C[0] - 3 * A[1] * C[1])
    assert (norm(C), norm(A), mixed_norm_term) == (88, 37, 116)

    # For n >= 121, sqrt(n) <= n/11, so the upper bound is 104*n+357.
    # f(n)=n*n-104*n-357 is positive at 121 and strictly increases afterwards.
    assert 121 ** 2 - 104 * 121 - 357 == 1700
    assert 2 * 121 - 103 > 0  # f(n+1)-f(n)

    # Optional strengthening: n odd and n*Delta in 2R imply Delta in 2R.
    # Its quadratic norm is therefore in 4Z. For n >= 33,
    # sqrt(n) <= 2*n/11 follows from 4*n >= 121.
    # Then the upper bound is <= 120*n+357 < 4*n*n.
    assert 4 * 33 >= 121
    assert 4 * 33 ** 2 - 120 * 33 - 357 == 39
    assert 8 * 33 - 116 > 0  # difference of 4*n*n-120*n-357

    # Formal multiplication in R[t]/(t^2-n*t-k):
    # (a+b*t)^2=(a^2+k*b^2)+(2*a*b+n*b^2)*t.
    # This uses symbolic coefficient arrays, with no approximations.
    # A+k*C and 2*B+n*C match A+k*C and (n+1)*C since 2*B=C.
    assert tuple(2 * x for x in B) == C

    result = {
        "arithmetic": "exact integers only",
        "a_candidates": len(aa),
        "b_candidates": len(bb),
        "all_ordered_pairs_checked": len(aa) * len(bb),
        "pairs_with_real_cross_coefficient_5": real_cross_matches,
        "pairs_with_full_cross_term_5_plus_sqrt3": len(matches),
        "a_symmetry_orbits": [
            {"representative": key, "count": value} for key, value in sorted(orbits.items())
        ],
        "b_candidates_by_v_squared_norm": dict(sorted(Counter(dot(v, v) for u, v in bb).items())),
        "six_square_gram": {"A": A, "B": B, "C": C},
        "norm_constants": {"N(C)": norm(C), "N(A)": norm(A), "mixed": mixed_norm_term},
        "original_threshold_base_margin": 1700,
        "strengthened_threshold": {"s_strictly_greater_than": 1089, "n_at_least": 33, "base_margin": 39},
        "limitations": "No independent rerun of Dombek's field-by-field finite computations; no formal proof assistant used.",
    }
    output = Path(__file__).with_name("verification_results.json")
    output.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
