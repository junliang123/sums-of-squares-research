"""Exact local Brandt moments for odd prime ideals of Q(sqrt(3),sqrt(13)).

Run with py -3 verification/k313-spectrum/moments.py.
"""
from collections import Counter
from hashlib import sha256
from itertools import product
from math import isqrt
from pathlib import Path
import argparse
import json

HERE = Path(__file__).resolve().parent
RADICANDS = (1, 3, 13, 39)
ONE = (2, 0, 0, 0)


def multiply(u, v):
    a, b, c, d = u
    e, f, g, h = v
    raw = (a*e + 3*b*f + 13*c*g + 39*d*h,
           a*f + b*e + 13*(c*h + d*g),
           a*g + c*e + 3*(b*h + d*f),
           a*h + d*e + b*g + c*f)
    assert all(k % 2 == 0 for k in raw)
    return tuple(k//2 for k in raw)


def norm_numerator(v):
    a, b, c, d = v
    p = a*a + 3*b*b - 13*c*c - 39*d*d
    return p*p - 12*(a*b-13*c*d)**2


def nonnegative(v):
    if not any(v):
        return True
    a, b, c, d = v
    p = a*a + 3*b*b - 13*c*c - 39*d*d
    return a > 0 and a*a > 3*b*b and p > 0 and norm_numerator(v) > 0


def trace_square(v):
    return sum(r*x*x for r, x in zip(RADICANDS, v))


def sub(u, v):
    return tuple(x-y for x, y in zip(u, v))


def roots(limit):
    a, b, c, d = (isqrt(limit//r) for r in RADICANDS)
    for z in product(range(a+1), range(-b, b+1), range(-c, c+1), range(-d, d+1)):
        if (z[0]-z[2]) % 2 or (z[1]-z[3]) % 2:
            continue
        if next((v for v in z if v), 1) > 0 and trace_square(z) <= limit:
            yield z


def ideals(limit):
    for p in range(3, limit+1, 2):
        if any(p % i == 0 for i in range(2, isqrt(p)+1)):
            continue
        if p in (3, 13):
            norm, places = p, 2
        elif pow(3, (p-1)//2, p) == pow(13, (p-1)//2, p) == 1:
            norm, places = p, 4
        else:
            norm, places = p*p, 2
        if norm <= limit:
            yield norm, places


def count_four(t, units):
    # Greedy unit descent only chooses a cheaper equivalent target.
    while True:
        best = min([t] + [multiply(t, u) for u in units], key=trace_square)
        if trace_square(best) >= trace_square(t):
            break
        t = best
    target = multiply(t, t)
    squares = []
    for x in roots(trace_square(t)):
        y = multiply(x, x)
        if nonnegative(sub(target, y)):
            squares.append((y, 2 if any(x) else 1))
    counts = Counter()
    for i, (x, multiplicity) in enumerate(squares):
        for j in range(i+1):
            y, other = squares[j]
            z = tuple(a+b for a, b in zip(x, y))
            if nonnegative(sub(target, z)):
                counts[z] += multiplicity*other*(1 if i == j else 2)
    return sum(c*counts[sub(target, v)] for v, c in counts.items())


def run(limit):
    prime_types = dict(ideals(limit))
    gen = {}
    units = []
    # Each generator is verified by its norm. Completeness of this search
    # bound is immaterial because the list of ideal norms must be exhausted.
    for x in roots(30*(isqrt(limit)+1)):
        n, rem = divmod(abs(norm_numerator(x)), 16)
        assert rem == 0
        if n == 1 and trace_square(x) <= 1100:
            units.append(x)
        if n in prime_types and (n not in gen or trace_square(x) < trace_square(gen[n])):
            gen[n] = x
    assert prime_types.keys() == gen.keys()
    assert count_four(ONE, units) == 8
    rows = []
    for q, t in sorted(gen.items()):
        counts, moments = [8], [1]
        power = ONE
        while q**len(counts) <= limit:
            power = multiply(power, t)
            value = count_four(power, units)
            assert value > 0 and value % 8 == 0
            counts.append(value)
            moments.append(q*moments[-1]+value//8)
        rows.append(dict(q=q, places=prime_types[q], generator=t, r4=counts, moments=moments))
    return dict(cutoff=limit, source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                status="PASS", rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cutoff", type=int, default=500)
    parser.add_argument("--output", type=Path, default=HERE/"moments.json")
    options = parser.parse_args()
    data = run(options.cutoff)
    options.output.write_text(json.dumps(data, indent=2)+"\n", encoding="utf-8")
    print("PASS", len(data["rows"]), sum(row["places"] for row in data["rows"]))
