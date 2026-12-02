"""Specialize a rational polynomial point to an odd modulus at a simple root."""

from math import gcd


def evaluate(coefficients, value, modulus=None):
    result = 0
    for coefficient in reversed(coefficients):
        result = result * value + coefficient
        if modulus is not None:
            result %= modulus
    return result


def projective_point(n, coordinates):
    remaining = n
    covered = 1
    answer = (0, 0)
    for j, denominator in enumerate(coordinates):
        if remaining == 1:
            break
        bad = gcd(remaining, pow(denominator, remaining.bit_length(), remaining))
        good = remaining // bad
        if good > 1:
            inverse = pow(denominator, -1, good)
            local = [x * inverse % good for k, x in enumerate(coordinates) if k != j]
            join = pow(covered, -1, good)
            answer = tuple(x + covered * ((y-x)*join % good) for x, y in zip(answer, local))
            covered *= good
        remaining = bad
    if remaining != 1 or (1 + sum(x*x for x in answer)) % n:
        raise ValueError("no primitive modular conic point obtained")
    return answer


def specialize(n, t, f, a, b, denominator):
    """f is monic, f divides a²+b²+D² over Z[T]. Coefficient lists use ascending powers."""
    if n <= 1 or n % 2 == 0 or denominator <= 0 or not f or f[-1] != 1:
        raise ValueError("require an odd modulus >1, a positive denominator and monic f")
    if evaluate(f, t, n) != 0:
        raise ValueError("not a root modulo the input modulus")
    derivative = [j*c for j, c in enumerate(f) if j]
    if gcd(evaluate(derivative, t, n), n) != 1:
        raise ValueError("the supplied root must be simple")
    # If D is a unit, ordinary modular evaluation suffices.
    if gcd(denominator, n) == 1:
        inverse = pow(denominator, -1, n)
        pair = tuple(evaluate(poly, t, n) * inverse % n for poly in (a, b))
        if (1 + sum(x*x for x in pair)) % n:
            raise ValueError("invalid polynomial point")
        return pair
    depth = 1 + 2 * denominator.bit_length()
    lifted = t % n
    power = 1
    while power < depth:
        power = min(2 * power, depth)
        modulus = n**power
        correction = evaluate(f, lifted, modulus) * pow(evaluate(derivative, lifted, modulus), -1, modulus)
        lifted = (lifted - correction) % modulus
    # Reduction by n*D² preserves the gcd with D and the normalized conic congruence.
    work_modulus = n * denominator**2
    numerators = [evaluate(poly, lifted, work_modulus) for poly in (a, b)]
    content = gcd(*numerators, denominator)
    triple = tuple(x // content for x in (*numerators, denominator))
    return projective_point(n, triple)
