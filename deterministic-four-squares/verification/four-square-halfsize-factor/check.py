"""Finite certificates for the half-size factorization reduction (standard library)."""

from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import chain, permutations
from math import gcd, isqrt, prod
from pathlib import Path
import argparse
import json
import sys


def determinant(matrix):
    total = 0
    for perm in permutations(range(len(matrix))):
        inversions = sum(perm[i] > perm[j] for i in range(len(perm)) for j in range(i + 1, len(perm)))
        total += (-1)**inversions * prod(matrix[i][j] for i, j in enumerate(perm))
    return total


def inner(gram, x, y):
    return sum(x[i] * gram[i][j] * y[j] for i in range(3) for j in range(3))


def basis_gram(gram, basis):
    return [[inner(gram, x, y) for y in basis] for x in basis]


def identity():
    return [[int(i == j) for j in range(3)] for i in range(3)]


def coefficient(G, i, j):
    """Exact numerator and positive denominator of the Gram--Schmidt coefficient."""
    if j == 0:
        return G[i][0], G[0][0]
    return G[i][1]*G[0][0] - G[i][0]*G[1][0], G[1][1]*G[0][0] - G[1][0]**2


def orthonormal_basis(gram):
    """Integral delta=7/8 LLL on a positive definite unimodular ternary Gram matrix."""
    assert gram == [list(row) for row in zip(*gram)]
    assert gram[0][0] > 0 and determinant([row[:2] for row in gram[:2]]) > 0
    assert determinant(gram) == 1
    basis = identity()
    k = 1
    swaps = 0
    while k < 3:
        for j in reversed(range(k)):
            current = basis_gram(gram, basis)
            numerator, denominator = coefficient(current, k, j)
            assert denominator > 0
            multiple = (2*numerator + denominator) // (2*denominator)
            if multiple:
                basis[k] = [x - multiple*y for x, y in zip(basis[k], basis[j])]
        current = basis_gram(gram, basis)
        if k == 1:
            shorter, previous = current[1][1], current[0][0]
        else:
            shorter = current[2][2]*current[0][0] - current[2][0]**2
            previous = current[1][1]*current[0][0] - current[1][0]**2
        if 8*shorter >= 7*previous:
            k += 1
        else:
            basis[k - 1], basis[k] = basis[k], basis[k - 1]
            swaps += 1
            k = max(1, k - 1)
    assert abs(determinant(basis)) == 1 and basis_gram(gram, basis) == identity()
    return basis, swaps


def factor(value):
    """Trial division through at most sqrt(value) candidate divisors."""
    if value < 1:
        raise ValueError("positive argument required")
    work = value
    divisors = Counter()
    p = 2
    while p*p <= work:
        while work % p == 0:
            divisors[p] += 1
            work //= p
        p = 3 if p == 2 else p + 2
    if work > 1:
        divisors[work] += 1
    assert prod(p**k for p, k in divisors.items()) == value
    return divisors


@lru_cache(None)
def small_primes(bits):
    bound = (12*bits + 27)**2
    flags = bytearray(b"\x01")*(bound + 1)
    flags[:2] = b"\x00\x00"
    for p in range(2, isqrt(bound) + 1):
        if flags[p]:
            flags[p*p::p] = bytes((bound - p*p)//p + 1)
    return [p for p in range(3, bound + 1, 2) if flags[p]]


def legendre(value, prime):
    residue = pow(value, (prime - 1)//2, prime)
    return -1 if residue == prime - 1 else residue


def square_root(value, prime, nonresidue):
    """Tonelli--Shanks with the prescribed nonresidue."""
    value %= prime
    assert legendre(value, prime) == 1 and legendre(nonresidue, prime) == -1
    odd = prime - 1
    k = 0
    while odd % 2 == 0:
        odd //= 2
        k += 1
    x = pow(value, (odd + 1)//2, prime)
    term = pow(value, odd, prime)
    c = pow(nonresidue, odd, prime)
    while term != 1:
        i, probe = 0, term
        while probe != 1:
            i += 1
            probe = probe*probe % prime
        assert 0 < i < k
        h = pow(c, 1 << (k - i - 1), prime)
        x = x*h % prime
        c = h*h % prime
        term = term*c % prime
        k = i
    assert x*x % prime == value
    return x


def crt(residues):
    x, modulus = 0, 1
    for r, prime in residues:
        x += modulus*((r - x)*pow(modulus, -1, prime) % prime)
        modulus *= prime
        assert 0 <= x < modulus
    return x


def split_primes(t, odd_primes):
    """Build a basis of Legendre columns, keeping XOR witnesses."""
    pivots, nonresidue = {}, {}
    columns, primes = [], []
    # For t = 3 mod 8, split odd primes span the even-weight hyperplane
    # and (2/t) = -1 supplies a complementary column and a root of -t mod 2.
    extra_column = [2] if t % 8 == 3 else []
    for ell in chain(extra_column, small_primes(t.bit_length())):
        if ell != 2 and (t % ell == 0 or legendre(-t, ell) != 1):
            continue
        column = sum(1 << i for i, p in enumerate(odd_primes) if legendre(ell, p) == -1)
        if t % 8 == 3:
            assert column.bit_count() % 2 == int(ell == 2)
        mask = 1 << len(columns)
        columns.append(column)
        primes.append(ell)
        for i, p in enumerate(odd_primes):
            if column >> i & 1:
                nonresidue.setdefault(p, ell)
        while column:
            pivot = column.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = (column, mask)
                break
            earlier, combination = pivots[pivot]
            column ^= earlier
            mask ^= combination
        if len(pivots) == len(odd_primes):
            break
    assert len(pivots) == len(odd_primes) and len(nonresidue) == len(odd_primes)
    target = sum(1 << i for i, p in enumerate(odd_primes) if p % 4 == 3)
    remaining, mask = target, 0
    while remaining:
        vec, combination = pivots[remaining.bit_length() - 1]
        remaining ^= vec
        mask ^= combination
    selected = [ell for i, ell in enumerate(primes) if mask >> i & 1]
    a = prod(selected)
    assert (a % 2 == 0) == (t % 8 == 3)
    assert all(legendre(-a, p) == 1 for p in odd_primes)
    return a, selected, nonresidue, len(primes)


@lru_cache(None)
def ternary(squarefree_factors):
    t = prod(squarefree_factors)
    if t in (1, 2):
        triple = [1, int(t == 2), 0]
        return triple, {"t": t, "triple": triple, "direct": True}
    assert t % 4 in (1, 2) or t % 8 == 3
    odd_primes = [p for p in squarefree_factors if p % 2]
    a, selected, nonresidue, column_count = split_primes(t, odd_primes)
    v = crt([(square_root(-pow(a, -1, p), p, nonresidue[p]), p) for p in odd_primes]
            + ([(1, 2)] if t % 2 == 0 else []))
    b = crt([(next(x for x in range(ell) if (x*x + t) % ell == 0), ell) for ell in selected])
    c, rem = divmod(b*b + t, a)
    w, rem2 = divmod(1 + a*v*v, t)
    assert rem == rem2 == 0 and 0 <= b < a and 0 <= v < t
    gram = [[a, b, 0], [b, c, v], [0, v, w]]
    adj = [[c*w-v*v, -b*w, b*v], [-b*w, a*w, -a*v], [b*v, -a*v, t]]
    assert determinant(gram) == 1 and determinant(adj) == 1
    assert [[sum(x*y for x, y in zip(row, col)) for col in zip(*adj)] for row in gram] == identity()
    basis, swaps = orthonormal_basis(adj)
    triple = [inner(adj, row, [0, 0, 1]) for row in basis]
    assert sum(x*x for x in triple) == t
    certificate = {
        "t": t, "a": a, "b": b, "c": c, "v": v, "w": w,
        "odd_primes": odd_primes, "nonresidues": nonresidue,
        "selected": selected, "tested_columns": column_count,
        "gram": gram, "adjugate": adj, "unit_basis_rows": basis,
        "swaps": swaps, "triple": triple,
    }
    return triple, certificate


def represent(n):
    if n < 1:
        raise ValueError("positive input required")
    e = (n & -n).bit_length() - 1
    u = n >> e
    x = isqrt(u)
    if x % 2 != int(u % 4 == 3):
        x -= 1
    d = u - x*x
    assert 0 < d and d*d <= 16*u and d % 4 in (1, 2)
    decomposition = factor(d)
    h = prod(p**(k//2) for p, k in decomposition.items())
    squarefree = tuple(p for p, k in decomposition.items() if k % 2)
    triple, core = ternary(squarefree)
    assert h*h*core["t"] == d
    four = [x, *(h*z for z in triple)]
    assert sum(z*z for z in four) == u
    for _ in range(e):
        a, b, c, w = four
        four = [a+b, a-b, c+w, c-w]
    assert sum(z*z for z in four) == n
    return four, {"n": n, "odd_part": u, "x": x, "d": d, "d_factors": dict(decomposition),
                  "h": h, "t": core["t"], "coordinates": four}, core


def three_mod_eight_checks():
    counts = Counter()
    examples = {}
    limit = 2047
    for t in range(3, limit + 1, 8):
        factors = factor(t)
        if max(factors.values()) > 1:
            continue
        triple, core = ternary(tuple(factors))
        assert sum(x*x for x in triple) == t and 2 in core["selected"]
        assert len(factors) <= core["tested_columns"]
        counts["squarefree_kernels"] += 1
        counts["prime_kernels"] += len(factors) == 1
        counts["selected_only_two"] += core["selected"] == [2]
        counts["selected_odd_primes"] += len(core["selected"]) > 1
        if t in (3, 11, 35, 195) or (len(core["selected"]) >= 3 and "multiple_odd_primes" not in examples):
            key = str(t) if t in (3, 11, 35, 195) else "multiple_odd_primes"
            examples[key] = core
    return {"t_upper_bound": limit, "counts": dict(counts), "examples": examples}


def checks():
    limit = 10000
    digest = sha256()
    counts = Counter()
    core_examples = {}
    distinctions = set()
    maxima = Counter()
    for n in range(1, limit + 1):
        four, record, core = represent(n)
        digest.update((",".join(map(str, [n, *four])) + "\n").encode("ascii"))
        distinctions.add(core["t"])
        counts["even_inputs" if n % 2 == 0 else "odd_inputs"] += 1
        counts["squareful_remainder"] += record["h"] > 1
        maxima["largest_remainder"] = max(maxima["largest_remainder"], record["d"])
        if core.get("direct"):
            counts["direct_ternary"] += 1
            continue
        counts["Gram_reductions"] += 1
        maxima["most_LLL_swaps"] = max(maxima["most_LLL_swaps"], core["swaps"])
        maxima["largest_selected_prime_count"] = max(maxima["largest_selected_prime_count"], len(core["selected"]))
        for label, truth in [
            ("empty_prime_product", core["a"] == 1),
            ("multiple_selected_primes", len(core["selected"]) >= 2),
            ("even_squarefree_kernel", core["t"] % 2 == 0),
        ]:
            if truth:
                core_examples.setdefault(label, {"input": record, "core": core})
    fixtures = []
    # A known smooth root remainder at roughly half the input bit length.
    for t in (2*5*7*11*13*17*19, 3*7*13*17*29):
        h = 3**70
        d = h*h*t
        x = 2*d + int(t % 2 == 0)
        u = x*x + d
        for n in (u, u << 9):
            _, record, core = represent(n)
            assert record["d"] == d and record["h"] == h and core["t"] == t
            fixtures.append({"input_bits": n.bit_length(), "remainder_bits": d.bit_length(),
                             "input": record, "core": core})
    return {
        "small_interval": [1, limit], "counts": dict(counts), "distinct_ternary_kernels": len(distinctions),
        "maxima": dict(maxima), "coordinate_transcript_sha256": digest.hexdigest(),
        "examples": core_examples, "large_smooth_remainders": fixtures,
        "three_mod_eight": three_mod_eight_checks(),
    }


def positive_integer(literal):
    try:
        n = int(literal, 2 if literal.lower().startswith("0b") else 10)
    except ValueError:
        raise argparse.ArgumentTypeError("supply a decimal or 0b-prefixed binary integer") from None
    if n < 1:
        raise argparse.ArgumentTypeError("n must be positive")
    return n


def main():
    parser = argparse.ArgumentParser(description=(
        "Represent a positive integer by four squares, or run the finite certificate suite. "
        "The factor step uses trial division through at most sqrt(d) divisors for remainder d."))
    parser.add_argument("--n", type=positive_integer, help="decimal or 0b-prefixed binary integer")
    parser.add_argument("--certificate", action="store_true", help="include the construction details for --n")
    args = parser.parse_args()
    if args.n is not None:
        four, record, core = represent(args.n)
        output = {"n": args.n, "coordinates": four, "d": record["d"]}
        if args.certificate:
            output["certificate"] = {"input": record, "core": core}
        print(json.dumps(output))
        return
    if args.certificate:
        parser.error("--certificate requires --n")
    report = {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
              "evidence": checks()}
    destination = Path(__file__).with_name("results.json")
    destination.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    summary = {k: v for k, v in report["evidence"].items()
               if k not in ("examples", "large_smooth_remainders", "three_mod_eight")}
    summary["three_mod_eight"] = report["evidence"]["three_mod_eight"]["counts"]
    print(json.dumps(summary))


if __name__ == "__main__":
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    main()
