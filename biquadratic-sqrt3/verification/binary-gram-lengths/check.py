"""Exact minimum lengths for all representable binary Gram triples up to a trace bound."""

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path


def row_vectors(limit):
    bound = isqrt(limit)
    for p in range(-bound, bound + 1):
        for q in range(-isqrt((limit - p*p) // 3), isqrt((limit - p*p) // 3) + 1):
            a = p*p + 3*q*q
            for u in range(-isqrt(limit - a), isqrt(limit - a) + 1):
                vbound = isqrt((limit - a - u*u) // 3)
                for v in range(-vbound, vbound + 1):
                    vector = (p, q, u, v)
                    if next((x for x in vector if x), 0) > 0:
                        yield vector


def enumerate_forms(limit):
    # For each fixed weight h, C_0 = h - A_0. Shift each signed coefficient
    # by h so addition of keys agrees with addition of Gram matrices.
    base = 2 * limit + 1

    def encode(h, a, aq, b, bq, cq):
        key = a
        for value in (aq, b, bq, cq):
            assert abs(value) <= h
            key = base * key + h + value
        return key

    rows = defaultdict(set)
    for p, q, u, v in row_vectors(limit):
        a = p*p + 3*q*q
        h = a + u*u + 3*v*v
        rows[h].add(encode(h, a, p*q, p*u+3*q*v, p*v+q*u, u*v))

    levels = [{0: 0}]
    by_weight = []
    total = Counter()
    for h in range(1, limit + 1):
        lengths = {}
        for weight, values in rows.items():
            if weight > h:
                continue
            for key, old in levels[h-weight].items():
                candidate = old + 1
                for row in values:
                    target = key + row
                    if lengths.get(target, candidate + 1) > candidate:
                        lengths[target] = candidate
        levels.append(lengths)
        counts = Counter(lengths.values())
        by_weight.append({"h": h, "length_counts": dict(sorted(counts.items()))})
        total.update(counts)
    # Project's swapped six-square form (10+2r, 5+r, 7+2r).
    witness = None
    if limit >= 17:
        witness = levels[17][encode(17, 10, 1, 5, 1, 1)]
        assert witness == 6
    return {
        "status": "PASS",
        "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "weight_definition": "rational part of A+C; excludes the zero form",
        "weight_bound": limit,
        "number_of_distinct_nonzero_forms": sum(total.values()),
        "length_counts": dict(sorted(total.items())),
        "project_witness_length": witness,
        "by_weight": by_weight,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=30)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.limit < 1:
        parser.error("--limit must be positive")
    result = enumerate_forms(args.limit)
    data = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(data, encoding="utf-8")
    print(result["number_of_distinct_nonzero_forms"], result["length_counts"])
