"""Deterministic reductions for the conic u²+v² = -1 modulo an odd integer."""

import sys
from math import gcd, isqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "four-square-lattices"))
from sample import generator_for_lattice, integral_outputs


def supported_part(n, value):
    """Largest divisor of n supported on primes dividing value (also for value=0)."""
    return gcd(n, pow(value, n.bit_length(), n))


def combine(modulus, pair, other_modulus, other_pair):
    """Coordinate-wise CRT, including trivial moduli."""
    if other_modulus == 1:
        return pair
    inverse = pow(modulus, -1, other_modulus)
    return tuple(x + modulus * ((y - x) * inverse % other_modulus)
                 for x, y in zip(pair, other_pair))


def lift(pair, target):
    """Lift a conic point valid modulo every prime dividing the odd target."""
    if target == 1:
        return (0, 0)
    u, v = pair
    half = (target + 1) // 2
    for _ in range(target.bit_length().bit_length() + 1):
        error = (1 + u*u + v*v) % target
        if error == 0:
            return u % target, v % target
        multiplier = (1 + half * error) % target
        u, v = u * multiplier % target, v * multiplier % target
    raise ArithmeticError("initial point does not cover the prime support")


def from_primitive(norm, vector):
    """Convert a primitive four-square vector to a conic point at its odd norm."""
    remaining = norm
    covered, result = 1, (0, 0)
    for j in (1, 2, 3):
        if remaining == 1:
            break
        a, b = vector[0], vector[j]
        denom = a*a + b*b
        bad = supported_part(remaining, denom)
        good = remaining // bad
        if good > 1:
            c, d = (vector[k] for k in (1, 2, 3) if k != j)
            inverse = pow(denom, -1, good)
            local = (c*a + d*b) * inverse % good, (d*a - c*b) * inverse % good
            result = combine(covered, result, good, local)
            covered *= good
        remaining = bad
    if remaining != 1:
        raise ArithmeticError("pair norms do not cover the prime support")
    return result


def conic_from_oracle(n, four_square_oracle):
    if n < 1 or n % 2 == 0:
        raise ValueError("expected an odd positive modulus")
    if n == 1:
        return (0, 0)
    vector = four_square_oracle(n)
    if len(vector) != 4 or sum(x*x for x in vector) != n:
        raise ValueError("invalid four-square representation")
    content = gcd(*vector)
    t = n // (content*content)
    primitive = tuple(x // content for x in vector)
    supported = supported_part(n, t)
    point = lift(from_primitive(t, primitive), supported)
    square = n // supported
    root = isqrt(square)
    if root*root != square:
        raise ArithmeticError("complementary part should be square")
    other = lift(conic_from_oracle(root, four_square_oracle), square)
    return combine(supported, point, square, other)


def four_squares_from_conic(n, point):
    if n < 1:
        raise ValueError("expected a positive integer")
    exponent = (n & -n).bit_length() - 1
    odd_part = n >> exponent
    if (1 + point[0]**2 + point[1]**2) % odd_part:
        raise ValueError("point fails the conic equation")
    generator = generator_for_lattice(odd_part, point, (odd_part, 0, 1))
    return min(integral_outputs(generator, exponent))


def conic_with_exponent(n, exponent):
    """Guaranteed if p-1 divides exponent at each p|n. A failed witness returns None."""
    if n < 1 or n % 2 == 0 or exponent <= 0:
        raise ValueError("expected a positive odd modulus and a positive exponent")
    bound = n * exponent
    twos = (bound & -bound).bit_length() - 1
    odd = bound >> twos

    def descend(m):
        if m == 1:
            return (0, 0)

        def split(factor):
            supported = supported_part(m, factor)
            other = m // supported
            first = descend(factor)
            if first is None:
                return None
            second = descend(other)
            if second is None:
                return None
            return combine(supported, lift(first, supported), other, second)

        previous = m - 1
        negative_root = 1  # negative_root² = -previous (mod m)
        while previous > 1:
            current = previous // 2 if previous % 2 == 0 else previous - 1
            divisor = gcd(current, m)
            if divisor > 1:
                return split(divisor)
            value = pow(current, odd, m)
            root = pow(current, (odd + 1) // 2, m)
            if value == 1:
                denominator = pow(negative_root, -1, m)
                first = root if previous % 2 == 0 else 1
                return first * denominator % m, root * denominator % m
            if value == m - 1:
                previous, negative_root = current, root
                continue
            for _ in range(twos):
                squared = value*value % m
                if squared == m - 1:
                    return value, 0
                if squared == 1:
                    return split(gcd(value - 1, m))
                value = squared
            return None
        raise ArithmeticError("descent reached level zero without returning a point")

    return descend(n)
