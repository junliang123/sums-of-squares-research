"""Fresh exact finite check of Section 2 of the supplied V1+V2 manuscript.

No earlier verification script or audit is imported.  Exhaustiveness follows
from sum(p_i^2+3*q_i^2) <= 10: |p_i| <= 3 and |q_i| <= 1.
This checks the fixed five-slot Gram problem, not specialized number fields.
"""

import argparse
from collections import Counter
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter


def candidates(energy):
    options = [
        (p, q, p * p + 3 * q * q, p * q)
        for p in range(-3, 4)
        for q in range(-1, 2)
        if p * p + 3 * q * q <= energy
    ]
    answer = []

    def recurse(coords, remaining_energy, cross):
        if len(coords) == 5:
            if remaining_energy == 0 and cross == 1:
                answer.append(tuple(coords))
            return
        for p, q, item_energy, item_cross in options:
            if item_energy <= remaining_energy:
                recurse(
                    coords + [(p, q)],
                    remaining_energy - item_energy,
                    cross + item_cross,
                )

    recurse([], energy, 0)
    return answer


def canonical(coords):
    answer = []
    for p, q in coords:
        if q < 0 or (q == 0 and p < 0):
            p, q = -p, -q
        answer.append((p, q))
    return tuple(sorted(answer))


def gram_cross(a, b):
    return (
        sum(p * u + 3 * q * v for (p, q), (u, v) in zip(a, b)),
        sum(p * v + q * u for (p, q), (u, v) in zip(a, b)),
    )


def product(left, right):
    p, q = left
    u, v = right
    return p * u + 3 * q * v, p * v + q * u


def sum_pairs(values):
    values = list(values)
    return tuple(sum(value[i] for value in values) for i in range(2))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--manuscript", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    started = perf_counter()
    all_a = candidates(7)
    all_b = candidates(10)
    classes = Counter(map(canonical, all_a))
    matches = []
    for a in all_a:
        for b in all_b:
            if gram_cross(a, b) == (5, 1):
                matches.append({"a": a, "b": b})

    normal_forms = [
        ((1, 1), (1, 0), (1, 0), (1, 0), (0, 0)),
        ((1, 1), (0, 1), (0, 0), (0, 0), (0, 0)),
    ]
    normal_form_checks = []
    for a in normal_forms:
        constant_hits = Counter()
        full_hits = Counter()
        for b in all_b:
            constant, radical = gram_cross(a, b)
            m = sum(v * v for u, v in b)
            if constant == 5:
                constant_hits[m] += 1
            if (constant, radical) == (5, 1):
                full_hits[m] += 1
        normal_form_checks.append(
            {"a": a, "constant_hits_by_m": dict(constant_hits),
             "full_hits_by_m": dict(full_hits)}
        )

    forms = [
        ((1, 0), (0, 0)),
        ((0, 0), (1, 0)),
        ((0, 0), (1, 0)),
        ((1, 0), (1, 0)),
        ((1, 1), (1, 1)),
        ((1, 0), (0, -1)),
    ]
    actual_gram = [
        sum_pairs(product(a, a) for a, b in forms),
        sum_pairs(product(a, b) for a, b in forms),
        sum_pairs(product(b, b) for a, b in forms),
    ]
    expected_gram = [(7, 2), (5, 1), (10, 2)]
    expected_classes = Counter({
        ((0, 0), (1, 0), (1, 0), (1, 0), (1, 1)): 320,
        ((0, 0), (0, 0), (0, 0), (0, 1), (1, 1)): 80,
    })
    assert len(all_a) == 400, "Unexpected A candidate count"
    assert len(all_b) == 1840, "Unexpected C candidate count"
    assert classes == expected_classes, "Unexpected signed-permutation classes"
    assert not matches, "Five-slot Gram solution found"
    assert actual_gram == expected_gram, "Six-square identity failed"
    result = {
        "status": "PASS",
        "scope": "Exact exhaustive five-slot Gram problem over Z[sqrt(3)] only",
        "run_utc": datetime.now(timezone.utc).isoformat(),
        "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "manuscript_path": str(args.manuscript.resolve()),
        "manuscript_sha256": sha256(args.manuscript.read_bytes()).hexdigest(),
        "coordinate_bounds": {"p_or_u": [-3, 3], "q_or_v": [-1, 1]},
        "a_candidate_count": len(all_a),
        "a_signed_permutation_classes": [
            {"representative": key, "count": count}
            for key, count in sorted(classes.items())
        ],
        "b_candidate_count": len(all_b),
        "b_v_energy_counts": dict(sorted(Counter(
            sum(v * v for u, v in b) for b in all_b
        ).items())),
        "ordered_pair_count": len(all_a) * len(all_b),
        "gram_match_count": len(matches),
        "gram_matches": matches,
        "normal_form_checks": normal_form_checks,
        "six_square_identity_gram": actual_gram,
        "six_square_identity_verified": actual_gram == expected_gram,
        "elapsed_seconds": round(perf_counter() - started, 6),
        "not_checked": [
            "scalar five-square representations in any K_s",
            "Sections 3-8 mathematical arguments",
            "external literature attribution or novelty",
            "Lean formalization",
        ],
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
