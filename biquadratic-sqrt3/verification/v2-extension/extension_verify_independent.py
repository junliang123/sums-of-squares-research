"""Independent finite audit of the 2026-09-09 extension research note.

Standard library only; all verification arithmetic is integer/Fraction arithmetic.
This is an independently written audit program, not the manuscript's absent script.
It does not constitute a formal proof of the infinite-parameter theorem.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import isqrt
from pathlib import Path
import hashlib
import json
import platform
import sys


ROOT = Path(__file__).resolve().parent


def gram_vectors(energy, length=5):
    """Enumerate ordered coordinates (p,q) with sum(p^2+3q^2)=energy,
    sum(pq)=1. Completeness follows from the nonnegative energy per coordinate.
    This coordinate-energy recursion differs from the older audit's two-vector
    fixed-norm enumeration. Zero coordinates and signed/permuted vectors remain.
    """
    coordinates = [(p, q, p*p + 3*q*q, p*q)
                   for p in range(-isqrt(energy), isqrt(energy) + 1)
                   for q in range(-isqrt(energy//3), isqrt(energy//3) + 1)
                   if p*p + 3*q*q <= energy]
    answer = []

    def visit(prefix, remaining, cross):
        if len(prefix) == length:
            if remaining == 0 and cross == 1:
                answer.append(tuple(prefix))
            return
        for p, q, cost, pq in coordinates:
            if cost <= remaining:
                visit(prefix + [(p, q)], remaining - cost, cross + pq)
    visit([], energy, 0)
    assert len(answer) == len(set(answer))
    return answer


def radd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def rmul(a, b):
    return (a[0]*b[0] + 3*a[1]*b[1], a[0]*b[1] + a[1]*b[0])


def rscale(a, n):
    return (a[0]*n, a[1]*n)


def qv(*coefficients):
    return tuple(Q(x) for x in coefficients)


ZERO = qv(0, 0, 0, 0)
ONE = qv(1, 0, 0, 0)
RAD3 = qv(0, 1, 0, 0)
RADS = qv(0, 0, 1, 0)
AF, BF, CF = qv(7, 2, 0, 0), qv(5, 1, 0, 0), qv(10, 2, 0, 0)


def fadd(*vectors):
    return tuple(sum(v[i] for v in vectors) for i in range(4))


def fscale(v, n):
    return tuple(n*x for x in v)


def fmul(a, b, s):
    """Basis 1,r,w,rw, with r^2=3, w^2=s; basis index uses bit masks."""
    result = [Q(0)] * 4
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            shared = i & j
            factor = (3 if shared & 1 else 1) * (s if shared & 2 else 1)
            result[i ^ j] += ai*bj*factor
    return tuple(result)


def matrix_from_columns(columns):
    return [[columns[j][i] for j in range(4)] for i in range(4)]


def determinant(matrix):
    m = [[Q(v) for v in row] for row in matrix]
    result = Q(1)
    for j in range(len(m)):
        pivot = next((i for i in range(j, len(m)) if m[i][j]), None)
        if pivot is None:
            return Q(0)
        if pivot != j:
            m[j], m[pivot] = m[pivot], m[j]
            result = -result
        value = m[j][j]
        result *= value
        for i in range(j + 1, len(m)):
            factor = m[i][j]/value
            for k in range(j + 1, len(m)):
                m[i][k] -= factor*m[j][k]
    return result


def coordinates_in_basis(basis, vector):
    m = [row + [vector[i]] for i, row in enumerate(matrix_from_columns(basis))]
    for j in range(4):
        pivot = next(i for i in range(j, 4) if m[i][j])
        m[j], m[pivot] = m[pivot], m[j]
        value = m[j][j]
        m[j] = [v/value for v in m[j]]
        for i in range(4):
            if i != j:
                factor = m[i][j]
                m[i] = [m[i][k] - factor*m[j][k] for k in range(5)]
    return tuple(m[i][4] for i in range(4))


def squarefree_parameters(limit):
    admissible = bytearray([1]) * (limit + 1)
    for d in range(2, isqrt(limit) + 1):
        for n in range(d*d, limit + 1, d*d):
            admissible[n] = 0
    return [s for s in range(2, limit + 1) if admissible[s] and s % 3]


def nearest_sqrt_div(n, divisor):
    """Nearest integer to sqrt(n)/divisor, using integer comparisons only."""
    lower = isqrt(n) // divisor
    comparison = 4*n - divisor*divisor*(2*lower + 1)**2
    assert comparison != 0, 'rounding tie'
    result = lower if comparison < 0 else lower + 1
    low, high = divisor*(2*result - 1), divisor*(2*result + 1)
    assert (low < 0 or low*low < 4*n) and 4*n < high*high
    return result


def nearest_odd_sqrt(s):
    lo = isqrt(s)
    if lo % 2 == 0:
        lo -= 1
    assert s != (lo + 1)**2, 'rounding tie'
    n = lo if s < (lo + 1)**2 else lo + 2
    assert n % 2 and (n - 1)**2 < s < (n + 1)**2
    return n


def sqrt_interval(n, denominator=1 << 24):
    low = isqrt(n*denominator*denominator)
    assert low*low <= n*denominator*denominator < (low + 1)**2
    return Q(low, denominator), Q(low + 1, denominator)


def interval_linear(coefficients, s):
    intervals = [(Q(1), Q(1)), sqrt_interval(3), sqrt_interval(s), sqrt_interval(3*s)]
    lower = upper = Q(0)
    for c, (lo, hi) in zip(coefficients, intervals):
        lower += c*(lo if c >= 0 else hi)
        upper += c*(hi if c >= 0 else lo)
    return lower, upper


def parameter_construction(s):
    cls = s % 4
    if cls == 1:
        eta = qv(Q(1, 2), 0, Q(1, 2), 0)
        basis = (ONE, RAD3, eta, qv(0, Q(1, 2), 0, Q(1, 2)))
        n = nearest_odd_sqrt(s)
        u = ((n - 1)//2, 0)
        t0, k0 = (1, 0), ((s - 1)//4, 0)
        zplus = zminus = qv(Q(n, 2), 0, Q(-1, 2), 0)
        h = Q(1, 2)
    elif cls == 3:
        eta = qv(0, Q(1, 2), Q(1, 2), 0)
        basis = (ONE, RAD3, eta, qv(Q(1, 2), 0, 0, Q(1, 2)))
        a = nearest_sqrt_div(s, 2)
        u = (a, 0)
        t0, k0 = (0, 1), ((s - 3)//4, 0)
        zplus = qv(a, Q(1, 2), Q(-1, 2), 0)
        zminus = qv(a, Q(-1, 2), Q(-1, 2), 0)
        h = Q(3, 2)
    else:
        assert cls == 2
        eta = qv(0, 0, Q(1, 2), Q(1, 2))
        basis = (ONE, RAD3, RADS, eta)
        a, b = nearest_sqrt_div(3*s, 2), nearest_sqrt_div(3*s, 6)
        u = (a, b)
        t0, k0 = (0, 0), (s, s//2)
        zplus = qv(a, b, Q(-1, 2), Q(-1, 2))
        zminus = qv(a, -b, Q(1, 2), Q(-1, 2))
        h = Q(3, 2)
    theta = fadd(eta, qv(*u, 0, 0))
    t = radd(t0, rscale(u, 2))
    k = radd(k0, rscale(radd(rmul(t0, u), rmul(u, u)), -1))
    return cls, basis, theta, t, k, (zplus, zminus), h


def check_parameter(s):
    cls, basis, theta, t, k, errors, h = parameter_construction(s)
    shifted_basis = (ONE, RAD3, theta, fmul(RAD3, theta, s))
    coordinates = tuple(coordinates_in_basis(basis, v) for v in shifted_basis)
    assert all(x.denominator == 1 for col in coordinates for x in col)
    transform_det = determinant(matrix_from_columns(coordinates))
    assert abs(transform_det) == 1
    basis_det = determinant(matrix_from_columns(basis))
    # The discriminant of (1,r,w,rw) is 4*12*4s*12s.
    computed_discriminant = 2304*s*s*basis_det*basis_det
    ds = s if s % 4 == 1 else 4*s
    d3s = 3*s if 3*s % 4 == 1 else 12*s
    assert computed_discriminant == 12*ds*d3s
    assert all(isinstance(x, int) for x in t + k)
    assert fmul(theta, theta, s) == fadd(fmul(qv(*t, 0, 0), theta, s), qv(*k, 0, 0))
    theta_sq = fmul(theta, theta, s)
    alpha = fadd(AF, fscale(fmul(BF, theta, s), 2), fmul(CF, theta_sq, s))
    theta_one = fadd(theta, ONE)
    six = (ONE, theta, theta, theta_one,
           fmul(fadd(ONE, RAD3), theta_one, s),
           fadd(ONE, fscale(fmul(RAD3, theta, s), -1)))
    assert alpha == fadd(*(fmul(v, v, s) for v in six))
    error_bound = Q(0)
    for z in errors:
        lo, hi = interval_linear(z, s)
        assert -h < lo and hi < h
        error_bound = max(error_bound, abs(lo), abs(hi))
    return cls, transform_det, error_bound


def main():
    aa, bb = gram_vectors(7), gram_vectors(10)
    real_matches = full_matches = 0
    for a, b in product(aa, bb):
        cross = (sum(x[0]*y[0] + 3*x[1]*y[1] for x, y in zip(a, b)),
                 sum(x[0]*y[1] + x[1]*y[0] for x, y in zip(a, b)))
        real_matches += cross[0] == 5
        full_matches += cross == (5, 1)
    assert (len(aa), len(bb), full_matches) == (400, 1840, 0)
    print('Gram enumeration: 400 x 1840 = 736000; full matches = 0.', flush=True)

    params = squarefree_parameters(20000)
    counts = Counter(s % 4 for s in params)
    assert counts == {1: 3028, 2: 3043, 3: 3048}
    determinants = Counter()
    max_error = {}
    for s in params:
        cls, det, bound = check_parameter(s)
        determinants[(cls, int(det))] += 1
        if cls not in max_error or bound > max_error[cls][1]:
            max_error[cls] = (s, bound)
    print('All 9119 admissible parameters passed rounding, bases, polynomials and identity.', flush=True)

    x = Q(100)
    odd = (130/x + 400/(x*x))*(62/x + 172/(x*x))
    even = (65/x + 100/(x*x))*(93/x + 387/(x*x))
    assert odd == Q(106731, 125000) < 1
    assert even == Q(319671, 500000) < 1
    # Radical comparisons underlying the manuscript's strict rational bounds.
    assert Q(5, 3)**2 < 3 < 2**2  # 5/3 < sqrt(3) < 2.
    assert 11*14 < 16**2 and 4*7 < 6**2
    assert 7 + 16 + 3*14 == 65
    assert (4 + Q(3, 2)*4)**2 == 100
    assert 4 + 6 + 3*7 == 31
    assert (2 + Q(3, 2)*3)**2 < 43
    result = {
        'status': 'PASS',
        'arithmetic': 'integers and fractions.Fraction only; sqrt bounds use math.isqrt',
        'python_version': platform.python_version(),
        'python_executable': sys.executable,
        'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'script_provenance': 'Independently written; original extension script and review ZIP absent from Downloads top-level exact-name search. Old workspace Gram audit was read, not imported.',
        'gram': {'a_candidates': len(aa), 'b_candidates': len(bb),
                 'all_ordered_pairs': len(aa)*len(bb),
                 'real_cross_matches': real_matches, 'full_cross_matches': full_matches},
        'parameter_range': {'lower_inclusive': 2, 'upper_inclusive': 20000,
                            'conditions': 'squarefree and 3 does not divide s'},
        'counts_by_s_mod_4': dict(sorted(counts.items())),
        'total_parameters': len(params),
        'rounding_checks': len(params),
        'basis_transform_checks': len(params),
        'relative_polynomial_checks': len(params),
        'six_square_identity_checks': len(params),
        'basis_transform_determinants': [{'s_mod_4': c, 'determinant': d, 'count': n}
                                         for (c, d), n in sorted(determinants.items())],
        'largest_certified_rounding_error_bound_by_class': {
            str(c): {'s': s, 'rational_upper_bound': str(bound)}
            for c, (s, bound) in sorted(max_error.items())},
        'endpoint_bounds_at_s_10000': {'odd': str(odd), 'even': str(even)},
        'limitations': [
            'The manuscript original test sample of 179 fields and absent scripts are not reproduced as historical executions.',
            'Basis checks verify unimodular changes against the three specified standard integral bases and agreement with the quadratic-subfield discriminant product; the program does not independently prove the number-theoretic maximal-order theorem.',
            'No field-by-field search excluding five scalar squares at small parameters is performed.',
            'No formal verification of the infinite-family proof or originality determination is performed.'
        ]
    }
    output = ROOT / 'extension_verification_results.json'
    output.write_text(json.dumps(result, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    print(json.dumps(result, ensure_ascii=True, indent=2))


if __name__ == '__main__':
    main()
