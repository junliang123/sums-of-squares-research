"""Deterministic conic recovery from local p+1 or p-1 exponent information."""
from __future__ import annotations

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "deterministic-four-squares"))
from reductions import combine, conic_with_exponent, four_squares_from_conic, lift, supported_part


def multiply(left, right, discriminant, modulus):
    u, v = left
    x, y = right
    return ((u*x + discriminant*v*y) % modulus, (u*y + v*x) % modulus)


def power(base, exponent, discriminant, modulus):
    value = (1, 0)
    while exponent:
        if exponent & 1:
            value = multiply(value, base, discriminant, modulus)
        base = multiply(base, base, discriminant, modulus)
        exponent >>= 1
    return value


def seeds(bound):
    for a in range(1, bound + 1):
        for b in range(1, a + 1):
            yield a, b


def conic(n, exponent, pairs=None, *, use_minus=True):
    """Return a verified point and the contributing blocks, or None and partial blocks."""
    if n < 1 or not n & 1 or exponent < 1:
        raise ValueError("expected a positive odd modulus and a positive exponent")
    bits = n.bit_length()
    odd = exponent // (exponent & -exponent)
    remaining = n
    covered, point = 1, (0, 0)
    blocks = []
    for a, b in (seeds(16*bits + 40) if pairs is None else pairs):
        if remaining == 1:
            break
        modulus = remaining // supported_part(remaining, b)
        if modulus == 1:
            continue
        discriminant = a*a + b*b
        inverse = pow(b, -1, modulus)
        value = power((a*inverse % modulus, inverse), odd, discriminant, modulus)
        for j in range(bits):
            u, v = value
            pair = ((u + a*v) % modulus, b*v % modulus)
            block = supported_part(modulus, 1 + pair[0]**2 + pair[1]**2)
            if block > 1:
                point = combine(covered, point, block, lift(pair, block))
                covered *= block
                remaining //= block
                blocks.append(dict(a=a, b=b, j=j, modulus=block))
                modulus //= block
                if modulus == 1:
                    break
            value = multiply(value, value, discriminant, modulus)
    if remaining > 1:
        if not use_minus:
            return None, blocks
        rest = conic_with_exponent(remaining, exponent << bits)
        if rest is None:
            return None, blocks
        point = combine(covered, point, remaining, rest)
        blocks.append(dict(minus_modulus=remaining))
    if (1 + point[0]**2 + point[1]**2) % n:
        raise ArithmeticError("invalid final conic point")
    return point, blocks


def represent(n):
    """Use the signed radical condition with no factorization supplied."""
    if n < 1:
        raise ValueError("expected a positive integer")
    odd = n // (n & -n)
    exponent = (odd - 1)**odd.bit_length() if odd > 1 else 1
    point, _ = conic(odd, exponent)
    return four_squares_from_conic(n, point) if point is not None else None
