"""Exact arithmetic in the exceptional-field finite reduction and K_{3,10}."""

from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import gcd, prod
from pathlib import Path
import json


def quadratic_discriminant(radicand):
    return radicand if radicand % 4 == 1 else 4 * radicand


def multiply(left, right):
    """Radical basis (1, sqrt(3), sqrt(10), sqrt(30)), indexed by bit masks."""
    result = [Fraction(0)] * 4
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            result[i ^ j] += x * y * (1, 3, 10, 30)[i & j]
    return tuple(result)


def check():
    fields = ((3, 7), (3, 10), (3, 11), (3, 13), (3, 14), (6, 14))
    discriminants = {}
    for m, s in fields:
        t = m * s // gcd(m, s) ** 2
        discriminants[f"{m},{s}"] = prod(map(quadratic_discriminant, (m, s, t)))
    assert discriminants["3,10"] == 57600
    rank, degree = 5, 4
    base = 2 * degree * rank
    field_exponent = (degree**2 + 4 * degree) * rank**2
    log_exponent = 2 * degree * rank + rank - 1
    assert (base, field_exponent, log_exponent) == (40, 800, 44)
    eps3 = (2, 1, 0, 0)
    eps30 = (11, 0, 0, 2)
    half = Fraction(1, 2)
    v = (3, 1, half, half)
    assert multiply(v, v) == multiply(eps3, eps30)
    assert (2**2 - 3, 3**2 - 10, 11**2 - 4*30) == (1, -1, 1)

    # At each corner either the sqrt(3) or the sqrt(30) log coordinate vanishes.
    # Strip the common factor sqrt(10) from the sum of the four exponentials.
    corner_coefficients = []
    for h, k, j in product((-half, half), repeat=3):
        x_coeff, y_coeff, z_coeff = h + k, 2*j, h - k
        assert abs(y_coeff) == 1 and {abs(x_coeff), abs(z_coeff)} == {0, 1}
        corner_coefficients.append(4 * (2 if z_coeff == 0 else 11))
    factor = max(corner_coefficients)
    assert factor == 44
    fourth_power = factor**4 * 10**2
    norm_cutoff, remainder = divmod(1000**4, fourth_power)
    assert norm_cutoff == 2668 and 0 <= remainder < fourth_power
    return {
        "status": "PASS",
        "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "discriminants": discriminants,
        "rank_five_bound_parameters": [base, field_exponent, log_exponent],
        "K_3_10_corner_coefficients_of_sqrt10": corner_coefficients,
        "K_3_10_norm_cutoff_from_published_trace_1000": norm_cutoff,
        "trace_fourth_power_division_remainder": remainder,
    }


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
