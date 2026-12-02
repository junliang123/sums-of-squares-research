"""Construct one representation using a bounded deterministic near-square scan."""
import argparse
import json
import sys
from math import isqrt

from near_square import witness
from torus import conic, conic_with_exponent, four_squares_from_conic


def search(n, budget_power=3, *, near_only=False):
    if n < 1 or budget_power < 1:
        raise ValueError("expected a positive integer and a positive budget exponent")
    twos = (n & -n).bit_length() - 1
    odd = n >> twos
    d = 2*odd - 1
    root = isqrt(d)
    tested = 0
    offset = None
    if root*root == d:
        odd_vector = ((root+1)//2, (root-1)//2, 0, 0)
    else:
        odd_vector = None
        for j in range(min(root+1, d.bit_length()**budget_power)):
            tested += 1
            odd_vector = witness(d, j)
            if odd_vector is not None:
                offset = j
                break
    result = dict(n=n, odd_part=odd, removed_twos=twos, offsets_tested=tested)
    if odd_vector is None:
        if near_only:
            return dict(**result, status="budget_exhausted")
        bits = odd.bit_length()
        exponent = (odd-1)**bits
        point = conic_with_exponent(odd, exponent << bits)
        if point is None:
            point, _ = conic(odd, exponent)
        if point is None:
            return dict(**result, status="budget_exhausted")
        vector = four_squares_from_conic(n, point)
        if sum(x*x for x in vector) != n:
            raise ArithmeticError("four-square certificate failed")
        return dict(**result, status="found", method="signed_exponent",
                    conic_point=point, vector=vector)
    # Scaling by a square preserves all four coordinates up to a common factor.
    # One remaining factor of two uses (a+b)^2+(a-b)^2=2(a^2+b^2).
    scale = 1 << (twos//2)
    a, b, c, e = odd_vector
    restored = (a+b, a-b, c+e, c-e) if twos % 2 else odd_vector
    vector = tuple(scale*x for x in restored)
    if a-b != 1 or sum(x*x for x in vector) != n:
        raise ArithmeticError("four-square certificate failed")
    return dict(**result, status="found", method="near_square", offset=offset,
                odd_vector=odd_vector, vector=vector)


if __name__ == "__main__":
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=lambda value: int(value, 2) if value.lower().startswith("0b") else int(value),
                        help="positive integer in decimal or 0b-prefixed binary")
    parser.add_argument("--budget-power", type=int, default=3)
    parser.add_argument("--near-only", action="store_true",
                        help="require adjacent coordinates for the odd part")
    args = parser.parse_args()
    print(json.dumps(search(args.n, args.budget_power, near_only=args.near_only)))
