"""Exact hand-certificate checks for the five small K_{3,s} gaps below 400."""

import hashlib
import json
from math import isqrt
from pathlib import Path


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def scale(n, x):
    return n * x[0], n * x[1]


def mul(x, y):
    return x[0] * y[0] + 3 * x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def norm(x):
    return x[0] ** 2 - 3 * x[1] ** 2


def determinant(s, u, delta):
    # theta=u+eta, eta^2=s+(s/2)r for even squarefree s.
    # For delta=+/-2 the Gram off-diagonal is B-u*delta.
    k = add((s, s // 2), scale(-1, mul(u, u)))
    first = add((10, 2), scale(-delta, k))
    last = add((7, 2), (delta, 0))
    cross = add((5, 1), scale(-delta, u))
    return add(mul(first, last), scale(-1, mul(cross, cross)))


def admissible(s):
    return s % 3 != 0 and all(s % (d * d) for d in range(2, isqrt(s) + 1))


def published(s):
    # Dombek, Propositions 3.10, 3.11 and 3.12 (only their initial intervals).
    if s % 4 == 1:
        return 17 <= s < 15000
    if s % 4 == 3:
        return 19 <= s <= 511
    skipped = {170, 178, 230, 238, 362, 442, 446, 454}
    return 22 <= s <= 506 and s not in skipped


def main():
    translations = {170: (-12, -4), 178: (11, 4), 230: (7, 8),
                    238: (7, 8), 362: (-17, -5)}
    small = [s for s in range(15, 400) if admissible(s)]
    uncovered = [s for s in small if not published(s)]
    if uncovered != list(translations):
        raise ValueError(("uncovered parameters", uncovered))
    rows = []
    for s, u in translations.items():
        endpoints = []
        for t in (-2, 2):
            value = determinant(s, u, t)
            if value[0] >= 0 or norm(value) <= 0:
                raise ValueError((s, t, value))
            endpoints.append({"t": t, "coefficients": value, "norm": norm(value)})
        rows.append({"s": s, "translation_coefficients": u, "endpoints": endpoints})
    result = {"status": "PASS",
              "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              "admissible_15_to_399": len(small),
              "covered_by_published_propositions": len(small) - len(uncovered),
              "five_certificates": rows}
    destination = Path(__file__).with_name("results.json")
    destination.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"{len(small)} admissible, {len(small)-len(rows)} published, "
          f"{len(rows)} exact certificates verified.")


if __name__ == "__main__":
    main()
