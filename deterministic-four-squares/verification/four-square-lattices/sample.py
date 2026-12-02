"""Exactly uniform signed, ordered four-square sampling from any positive integer."""

import argparse
import json
import random
import sys
from math import gcd
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "semiprime-local-information"))
from sample_four_squares import UNITS, multiply, norm, right_gcd, two_squares


def split_parameters(m, rng):
    """Find u,v with u²+v²=-1 modulo the odd integer m > 1."""
    while True:
        a, b = rng.randrange(m), rng.randrange(m)
        t = (-a*a - b*b) % m
        if gcd(t, m) != 1 or t % 4 != 1:
            continue
        if t == 1:
            c, d = 1, 0
        else:
            y = rng.randrange(1, t)
            s = pow(y, (t-1)//4, t)
            if (s*s + 1) % t:
                continue
            pair = two_squares(t, s)
            if pair is None:
                continue
            c, d = pair
        inverse = pow(t, -1, m)
        u = ((a*c + b*d)*inverse) % m
        v = ((b*c - a*d)*inverse) % m
        if (1 + u*u + v*v) % m:
            raise ArithmeticError("Invalid splitting parameters")
        return u, v


def sample_lattice(m, rng):
    """Select uniformly among row lattices of index m in Z²."""
    while True:
        width = 1 << rng.randrange(m.bit_length())
        d = width + rng.randrange(width)
        if m % d == 0 and rng.randrange(d) < width:
            a = m // d
            return a, rng.randrange(a), d


def lift_row(r, s, m, u, v):
    """Lift matrix [[r,s],[0,0]] to integral Hurwitz coordinates, doubled."""
    twice = (r, s, -u*r-v*s, -v*r+u*s)
    half = (m + 1) // 2
    return tuple(2*((entry*half) % m) for entry in twice)


def generator_for_lattice(m, params, lattice):
    if m == 1:
        return (2, 0, 0, 0)
    u, v = params
    a, b, d = lattice
    first = lift_row(a, 0, m, u, v)
    second = lift_row(b, d, m, u, v)
    generator = right_gcd(right_gcd((2*m, 0, 0, 0), first), second)
    if norm(generator) != m:
        raise ArithmeticError("Incorrect generator norm")
    return generator


def integral_outputs(generator, exponent):
    # Right multiplication by the generator comes first. Left multiplication
    # by (1+i)^exponent then transfers the entire odd-norm orbit to even norm.
    values = [multiply(unit, generator) for unit in UNITS]
    if exponent == 0:
        values = [x for x in values if x[0] % 2 == 0]
    else:
        multiplier = (2, 0, 0, 0)
        for _ in range(exponent):
            multiplier = multiply((2, 2, 0, 0), multiplier)
        values = [multiply(multiplier, x) for x in values]
    if any(c % 2 for x in values for c in x):
        raise ArithmeticError("Unexpected half-integral output")
    return [tuple(c//2 for c in x) for x in values]


def sample(n, rng):
    if n <= 0:
        raise ValueError("n must be a positive integer")
    exponent = (n & -n).bit_length() - 1
    m = n >> exponent
    params = split_parameters(m, rng) if m > 1 else None
    generator = generator_for_lattice(m, params, sample_lattice(m, rng))
    return rng.choice(integral_outputs(generator, exponent))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int)
    args = parser.parse_args()
    print(json.dumps(sample(args.n, random.SystemRandom())))
