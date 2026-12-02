"""Finite determinant exceptions for binary forms over Z[sqrt(3)] with rational first entry."""

import argparse
from collections import Counter
from functools import lru_cache
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def mul(x, y):
    return x[0]*y[0] + 3*x[1]*y[1], x[0]*y[1] + x[1]*y[0]


def rational_head(a, b, c):
    n = a[0]
    if a[1] or n <= 0:
        return False
    u, v = b
    d = n*c[0] - u*u - 3*v*v
    f = n*(c[1]//2) - u*v
    if d < 0 or d*d < 12*f*f:
        return False
    # The nearest lattice point w = nz-v^2 to the centre d/6 suffices.
    z = (d + 6*v*v + 3*n) // (6*n)
    return (6*(n*z-v*v)-d)**2 <= d*d-12*f*f


def reduce_units(a, b, c):
    # Multiply each column by a unit independently until its diagonal trace
    # is minimal among its translates by powers of 2+sqrt(3).
    while abs(2*a[1]) > a[0]:
        unit = (2, -1 if a[1] > 0 else 1)
        a, b = mul(a, mul(unit, unit)), mul(b, unit)
    while abs(2*c[1]) > c[0]:
        unit = (2, -1 if c[1] > 0 else 1)
        c, b = mul(c, mul(unit, unit)), mul(b, unit)
    return a, b, c


def height(form):
    return form[0][0] + form[2][0]


def gram_rank(matrix):
    # Fraction-free positive pivots preserve the sign of the Schur complement.
    rank = 0
    while matrix:
        diagonal = matrix[0][0]
        if diagonal < 0 or (diagonal == 0 and any(matrix[0])):
            return -1
        if diagonal:
            rank += 1
            matrix = [[diagonal*matrix[i][j] - matrix[i][0]*matrix[0][j]
                       for j in range(1, len(matrix))] for i in range(1, len(matrix))]
        else:
            matrix = [row[1:] for row in matrix[1:]]
    return rank


@lru_cache(maxsize=None)
def sphere(norm, dimensions, first_min=None):
    if dimensions == 0:
        return ((),) if norm == 0 else ()
    radius = isqrt(norm)
    first = -radius if first_min is None else first_min
    return tuple((k,)+tail for k in range(first, radius+1)
                 for tail in sphere(norm-k*k, dimensions-1, None if first_min is None else k))


def six_embedding(matrix):
    order = sorted(range(4), key=lambda i: matrix[i][i])
    diagonal = [matrix[i][i] for i in order]
    required = [[matrix[i][j] for j in order] for i in order]

    def extend(columns):
        k = len(columns)
        if k == 4:
            return True
        for vector in sphere(diagonal[k], 6, 0 if k == 0 else None):
            if all(sum(x*y for x,y in zip(column, vector)) == required[k][j]
                   for j,column in enumerate(columns)) and extend(columns+[vector]):
                return True
        return False

    return extend([])


def lift_status(a, b, c):
    h, e = a[1]//2, c[1]//2
    u, v = b
    full = []
    for x in range(a[0]//3 + 1):
        p = a[0] - 3*x
        if h*h > p*x:
            continue
        for y in range(c[0]//3 + 1):
            r = c[0] - 3*y
            if e*e > r*y:
                continue
            for z in range(-isqrt(x*y), isqrt(x*y)+1):
                k = u-3*z
                if k*k > p*r:
                    continue
                low = max(-isqrt(x*r), v-isqrt(p*y))
                high = min(isqrt(x*r), v+isqrt(p*y))
                for t in range(low, high+1):
                    s = v-t
                    matrix = [[p,h,k,s],[h,x,t,z],[k,t,r,e],[s,z,e,y]]
                    rank = gram_rank(matrix)
                    if 0 <= rank <= 3:
                        return "rank_three"
                    if rank == 4:
                        full.append(matrix)
    if any(six_embedding(matrix) for matrix in full):
        return "six_embedding"
    return "seven" if full else "no_lift"


def certificate(a, b, c, known_height):
    form = reduce_units(a, b, c)
    while True:
        a, b, c = form
        if height(form) <= known_height:
            return "height"
        if rational_head(a, b, c) or rational_head(c, b, a):
            return "ternary"
        best = form
        for diag, other in ((a, c), (c, a)):
            for p in range(-2, 3):
                for q in range(-2, 3):
                    if not (p or q):
                        continue
                    t = (p, q)
                    cross = mul(b, t)
                    new = add(add(diag, add(cross, cross)), mul(other, mul(t, t)))
                    candidate = reduce_units(new, add(b, mul(t, other)), other)
                    if height(candidate) < height(best):
                        best = candidate
        if height(best) == height(form):
            return lift_status(*form)
        form = best


def exceptions(n):
    # Conjugation and Y -> -Y allow both residue coefficients to be nonnegative.
    for u in range(n//2 + 1):
        for v in range(n//2 + 1):
            residue = u*u + 3*v*v
            for c in range((residue+n-1)//n, (residue+6*n-1)//n + 1):
                d = n*c - residue
                max_f = isqrt(d*d//12)
                for e in range((u*v-max_f+n-1)//n, (u*v+max_f)//n + 1):
                    f = n*e-u*v
                    norm = d*d-12*f*f
                    if norm >= 9*n*n or d*d > 4*norm:
                        continue
                    yield (n, 0), (u, v), (c, 2*e)


def check(limit):
    here = Path(__file__).resolve().parent
    previous = json.loads((here.parent/"binary-gram-lengths"/"results.json").read_text())
    assert previous["weight_bound"] == 30 and max(map(int, previous["length_counts"])) <= 6
    rows = []
    for n in range(1, limit+1):
        counts = Counter()
        first = None
        for a, b, c in exceptions(n):
            if rational_head(a, b, c):
                counts["ternary"] += 1
                continue
            status = certificate(a, b, c, previous["weight_bound"])
            counts[status] += 1
            if status == "seven" and first is None:
                first = (a, b, c)
        rows.append({"n": n, "counts": dict(counts), "first_seven": first})
    return {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "small_height_input_sha256": sha256((here.parent/"binary-gram-lengths"/"results.json").read_bytes()).hexdigest(),
            "leading_bound": limit, "rows": rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=50)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = check(args.limit)
    if args.output:
        args.output.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print([(r["n"], r["counts"].get("seven", 0)) for r in result["rows"]])
