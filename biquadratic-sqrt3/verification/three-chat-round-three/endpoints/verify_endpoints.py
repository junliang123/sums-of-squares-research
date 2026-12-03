"""Recheck all local cutoff intervals by evaluating their actual worst endpoints.

Run from a research checkout, or supply the checkout as the first argument.
The optional second argument is the output JSON path.
"""
from functools import lru_cache
from hashlib import sha256
from itertools import product
from bisect import bisect_right
from pathlib import Path
import importlib.util
import json
import sys


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    checkout = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path.cwd()
    output = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(__file__).with_name("results.json")
    verify = checkout / "verification"
    producer = verify / "binary-third-local" / "check.py"
    frozen_table = producer.with_name("head-cutoffs-refined.txt")
    spec = importlib.util.spec_from_file_location("localcheck", producer)
    core = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(core)
    parity_classes, extra_certificates = core.window.dyadic_parities()
    assert len(parity_classes) == 256 and len(extra_certificates) == 2048

    @lru_cache(None)
    def admissible_strides(key, x):
        options = parity_classes[key]
        strides = []
        for mz, mt, my in product((1, 2), (1, 2), (1, 2, 4)):
            # Enumerate complete residue subboxes; some starting residues must work together.
            works = any(
                all((x, y, z, t) in options
                    for z in range(2) for t in range(2) for y in range(4)
                    if z % mz == z0 and t % mt == t0 and y % my == y0)
                for z0 in range(mz) for t0 in range(mt) for y0 in range(my)
            )
            if works or (key == core.window.EXTRA and x == 0 and (mz, mt, my) == (2, 2, 2)):
                strides.append((mz, mt, my))
        return strides

    def witness(choices, key, norm, lower, upper):
        # S >= max(lower, sqrt(norm)/4). Bound the product budget by d*upper/content.
        for x, d, t_gap, content in choices:
            y_gap = bisect_right(core.last_costs(d), d * upper // content) + 1
            for mz, mt, my in admissible_strides(key, x):
                penalty = max(2 * (mt * t_gap)**2 + 6 * mz**2,
                              4 * (mt * t_gap)**2 + 3 * mz**2)
                target = 3 * my * y_gap
                if norm >= 16 * lower**2:
                    valid = norm * (d - penalty) > 16 * d * target**2
                else:
                    valid = (lower**2 > target**2
                             and (4 * d * (lower**2 - target**2))**2
                             > norm * penalty**2 * lower**2)
                if valid:
                    return x, d, t_gap, content, mz, mt, my, y_gap
        return None

    rows = [tuple(map(int, line.split())) for line in frozen_table.read_text().splitlines()]
    assert len({(r[0], r[1]) for r in rows}) == len(rows)
    counts = dict(all_heads=len(rows), rational_heads=0, nonrational_heads=0,
                  rationalized_boundary_classes=0, validated_endpoints=0)
    records = sha256()
    for a, h, *bounds in rows:
        norm = a*a - 12*h*h
        assert len(bounds) == 32 and min(bounds) >= 0 and max(bounds) <= 90
        if h == 0:
            assert not any(bounds)
            counts["rational_heads"] += 1
            continue
        counts["nonrational_heads"] += 1
        choices = sorted(core.options(a, h), key=lambda row: (-row[1], row[2]))
        for index, cutoff in enumerate(bounds):
            u, v, c, e = index // 16, (index // 8) % 2, (index // 2) % 4, index % 2
            key = a % 4, h % 2, u, v, c, e
            if a == 4*h and u == v:
                assert cutoff == 0
                counts["rationalized_boundary_classes"] += 1
                continue
            # First seek a single witness for the whole interval up to 90.
            # If that fails, test each intersecting strip from its exact lower bound.
            intervals = [(cutoff, 90, True)]
            intervals.extend((max(cutoff, hi - 5), hi, False) for hi in range(5, 91, 5))
            for lo, hi, whole in intervals:
                if hi <= cutoff or norm >= 16 * hi**2:
                    continue
                result = witness(choices, key, norm, lo, hi)
                if result is None:
                    if whole:
                        continue
                    raise AssertionError((a, h, key, cutoff, lo, hi, norm))
                counts["validated_endpoints"] += 1
                entry = (a, h, index, cutoff, lo, hi, int(whole), *result)
                records.update((" ".join(map(str, entry)) + "\n").encode("ascii"))
                if whole:
                    break
    assert counts == dict(all_heads=24652, rational_heads=325, nonrational_heads=24327,
                          rationalized_boundary_classes=2592, validated_endpoints=906018)
    sources = [frozen_table, producer, verify/"binary-six-lifts"/"window.py",
               verify/"binary-six-lifts"/"check.py"]
    report = dict(status="PASS", script_sha256=digest(Path(__file__)), **counts,
                  certified_interval_stream_sha256=records.hexdigest(),
                  shared_input_sha256={p.relative_to(checkout).as_posix(): digest(p) for p in sources},
                  scope="Recomputed real endpoint inequalities and dyadic subboxes; shares head options, prime gap tables and dyadic seeds with the production verifier.")
    output.write_bytes((json.dumps(report, indent=2) + "\n").encode("utf-8"))
    print(json.dumps(counts), output, digest(output))


if __name__ == "__main__":
    main()
