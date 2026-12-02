"""Independently enumerate height slices and count the ordered lower-bound representations."""

from collections import Counter
from hashlib import sha256
from itertools import product
from math import isqrt
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import json
import os
import subprocess


HERE = Path(__file__).resolve().parent
WALLS = HERE.parent / "exceptional-frontier" / "results.json"
RADICANDS = (1, 3, 11, 33)
LIMIT = 100_000_000
HEIGHTS = (501, 537, 680, 900, 1100, 1300, 1385)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def square(vec):
    """Square an integral-coefficient radical expansion, leaving its denominator outside."""
    result = [0] * 4
    for i, x in enumerate(vec):
        for j, y in enumerate(vec):
            result[i ^ j] += RADICANDS[i & j] * x * y
    return tuple(result)


def integral(vec):
    a, b, c, d = vec
    return (a - d) % 2 == (b - c) % 2 == 0


def square_residues():
    roots = [v for v in product(range(4), repeat=4) if integral(v)]
    offsets = {tuple(2*x % 4 for x in v) for v in roots}
    result = set()
    for v in roots:
        sq = square(v)
        assert all(x % 2 == 0 for x in sq)
        for shift in offsets:
            result.add(tuple((x//2 + y) % 4 for x, y in zip(sq, shift)))
    assert result == {v for v in roots if v[1] % 2 == 0 and v[1] == v[2]}
    return result


def height_slice(a, walls, residues):
    """Intersect walls along d, then take the relative norm down to Q(sqrt(11))."""
    found = set()
    max_d = isqrt(a*a // 33)
    for b in range(0, isqrt(a*a // 3) + 1, 2):
        for c in range(b % 4, isqrt((a*a - 1) // 11) + 1, 4):
            lo, hi = -max_d, max_d
            for wa, wb, wc, wd in walls:
                s = wa*a + wb*b + wc*c
                if wd > 0:
                    lo = max(lo, -(s // wd))
                elif wd < 0:
                    hi = min(hi, s // -wd)
                elif s < 0:
                    hi = lo - 1
                if hi < lo:
                    break
            for d in range(lo + (a-lo) % 2, hi+1, 2):
                p = a*a + 11*c*c - 3*b*b - 33*d*d
                q = 2*(a*c - 3*b*d)
                norm16 = p*p - 11*q*q
                if p > 0 and 0 < norm16 <= 16*LIMIT:
                    v = (a, b, c, d)
                    assert tuple(x % 4 for x in v) in residues and norm16 % 16 == 0
                    found.add(v)
    return found


def lower_bound_counts():
    target = (68, 20, 4, 4)  # quarter numerators, like square(v)
    bounds = [isqrt(target[0] // r) for r in RADICANDS]
    singles = Counter()
    for v in product(*(range(-k, k+1) for k in bounds)):
        if integral(v):
            sq = square(v)
            if sq[0] <= target[0]:
                singles[sq] += 1
    pairs = Counter()
    for v, m in singles.items():
        for w, n in singles.items():
            total = tuple(x+y for x, y in zip(v, w))
            if total[0] <= target[0]:
                pairs[total] += m*n

    def four(t):
        return sum(m * pairs[tuple(x-y for x, y in zip(t, v))] for v, m in pairs.items())

    count4 = four(target)
    count5 = sum(m * four(tuple(x-y for x, y in zip(target, v))) for v, m in singles.items())
    assert count4 == 0 and count5 > 0
    return {"half_numerators": [x//2 for x in target], "ordered_four": count4,
            "ordered_five": count5}


def run():
    data = json.loads(WALLS.read_bytes())
    field, = (row for row in data["fields"] if row["field"] == [3, 11])
    units = field["certifying_unit_numerators"]
    walls = []
    for u in units:
        co = list(square(u))
        co[0] -= 4
        walls.append(tuple(x*r for x, r in zip(co, RADICANDS)))
    residues = square_residues()
    slices = {a: height_slice(a, walls, residues) for a in HEIGHTS}

    cpp = HERE / "enumerate.cpp"
    reported = {a: set() for a in HEIGHTS}
    with TemporaryDirectory(prefix="k311-cross-") as temp:
        work = Path(temp)
        binary = work / ("enumerate.exe" if os.name == "nt" else "enumerate")
        subprocess.run(["g++", "-std=c++17", "-O3", str(cpp), "-o", str(binary)], check=True)
        stdin = str(len(units)) + "\n" + "".join(" ".join(map(str, u))+"\n" for u in units)
        path = work / "output"
        with path.open("wb") as dest:
            subprocess.run([str(binary), str(LIMIT)], input=stdin.encode("ascii"), stdout=dest,
                           stderr=subprocess.PIPE, check=True)
        with path.open("rb") as source:
            for line in source:
                a = int(line.partition(b" ")[0])
                if a in reported:
                    v = tuple(map(int, line.split()))
                    assert v not in reported[a]
                    reported[a].add(v)
    assert reported == slices
    tuples = b"".join((" ".join(map(str, v))+"\n").encode("ascii")
                      for a in HEIGHTS for v in sorted(slices[a]))
    return {"status": "PASS", "script_sha256": digest(Path(__file__)),
            "enumerate_cpp_sha256": digest(cpp), "unit_table_sha256": digest(WALLS),
            "norm_limit": LIMIT, "square_mod_2_residues_in_half_numerators_mod_4": len(residues),
            "candidate_counts_by_a": {str(a): len(slices[a]) for a in HEIGHTS},
            "slice_tuples_sha256": sha256(tuples).hexdigest(),
            "lower_bound_check": lower_bound_counts()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    output = json.dumps(run(), indent=2) + "\n"
    if args.output:
        args.output.write_text(output, encoding="utf8")
    print(output, end="")
