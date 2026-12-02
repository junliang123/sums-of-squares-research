"""Verify the middle norm interval in Q(sqrt(3),sqrt(10)) with exact arithmetic."""

import argparse
import hashlib
import json
import os
import subprocess
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
WALLS = HERE.parent / "exceptional-frontier" / "results.json"
SOURCES = ("cover.cpp", "residual.cpp")
LIMIT = 2_000_000_000


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def multiply(x, y, field_s):
    """Multiply in (1,r,h,rh), using r²=3 and h²=s+(s/2)r."""
    answer = [0] * 4
    for i, xi in enumerate(x):
        for j, yj in enumerate(y):
            rp = i % 2 + j % 2
            hp = i // 2 + j // 2
            if hp < 2:
                answer[2*hp + rp%2] += xi*yj * 3**(rp//2)
            else:
                answer[rp%2] += field_s*xi*yj * 3**(rp//2)
                answer[(rp+1)%2] += (field_s//2)*xi*yj * 3**((rp+1)//2)
    return answer


def integral_coordinates(row):
    a, b, c, d = row
    assert a % 2 == b % 2 == (c-d) % 2 == 0
    return (a//2, b//2, (3*d-c)//2, (c-d)//2)


def signed_norm(row, field_s):
    """Take the relative norm over sqrt(s) to check an input unit."""
    a, b, c, d = row
    p = a*a + field_s*c*c - 3*b*b - 3*field_s*d*d
    q = 2*(a*c - 3*b*d)
    n = p*p - field_s*q*q
    assert n % 16 == 0
    return n//16


def verify_explicit(records, targets, field_s):
    remainder = [tuple(map(int, row.split())) for row in targets.splitlines()]
    assert len(remainder) == len(set(remainder))
    lines = records.splitlines()
    assert len(lines) == len(remainder)
    for target, line in zip(remainder, lines):
        entries = list(map(int, line.split()))
        assert len(entries) == 24 and tuple(entries[:4]) == target
        roots = [integral_coordinates(entries[i:i+4]) for i in range(4, 24, 4)]
        square_sum = tuple(map(sum, zip(*(multiply(x,x,field_s) for x in roots))))
        assert square_sum == integral_coordinates(target)
    return len(remainder)


def run(limit, saved_witnesses, field_s=10):
    assert field_s in (10, 14)
    assert __debug__ and 0 < limit <= 100_000_000_000
    wall_data = json.loads(WALLS.read_bytes())
    assert wall_data["script_sha256"] == digest(WALLS.with_name("check.py"))
    field, = (f for f in wall_data["fields"] if f["field"] == [3, field_s])
    delta = Fraction(field["minimum_norm"])
    assert delta == {10: Fraction(1,1600), 14: Fraction(169,200704)}[field_s]
    units = field["certifying_unit_numerators"]
    for unit in units:
        integral_coordinates(unit)
        assert abs(signed_norm(unit,field_s)) == 1
    stdin = (str(len(units)) + "\n" + "".join(" ".join(map(str, u)) + "\n" for u in units)).encode()
    with TemporaryDirectory(prefix=f"k3-{field_s}-compression-") as directory:
        work = Path(directory)
        cover, residual = [work / (Path(s).stem + (".exe" if os.name == "nt" else "")) for s in SOURCES]
        for source, exe in zip(SOURCES, (cover, residual)):
            subprocess.run(["g++", "-std=c++17", "-O3", "-fopenmp", *(["-DFIELD_3_14"] if field_s == 14 else []), HERE/source, "-o", exe], check=True)
        heights_file = work / "heights.txt"
        enumeration = subprocess.run([cover, str(limit), heights_file], input=stdin,
                                     stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=True)
        pairs = enumeration.stderr.decode("ascii").split()
        counts = dict(zip(pairs[::2], map(int, pairs[1::2])))
        assert counts["max_a"]**4 <= limit*16/delta < (counts["max_a"]+1)**4
        heights = [list(map(int, line.split())) for line in heights_file.read_text().splitlines()]
        assert sum(row[1] for row in heights) == counts["candidates"]
        direct = subprocess.run([residual], input=enumeration.stdout, stdout=subprocess.PIPE,
                                stderr=subprocess.PIPE, check=True)
        record = b"".join(line.rstrip() + b"\n" for line in direct.stdout.splitlines())
        n = verify_explicit(record, enumeration.stdout, field_s)
        assert direct.stderr.decode("ascii").split() == ["witnesses", str(n)]
        assert counts["candidates"] == counts["two_plus_three"] + n and counts["left"] == n
        if field_s == 10 and limit == 1_000_000_000:
            assert counts == dict(max_a=2249, columns=3070799, candidates=23080151,
                                  two_plus_three=23073780, left=6371)
        if saved_witnesses is not None:
            saved_witnesses.write_bytes(record)
        selected = {502, 538, 682, 900, 1100, 1400, 1700, 2020, counts["max_a"]}
        census = b"".join((" ".join(map(str, row))+"\n").encode("ascii") for row in heights)
        return {
            "field": [3, field_s], "status": "PASS", "absolute_trace_floor_exclusive": 1000,
            "norm_limit_inclusive": limit, **counts,
            "verified_explicit_five_root_identities": n, "unresolved": 0,
            "slice_columns": ["a", "count", "sum_b", "sum_c", "sum_d"],
            "selected_slices": [row for row in heights if row[0] in selected],
            "all_height_census_sha256_lf": hashlib.sha256(census).hexdigest(),
            "five_roots_sha256_lf": hashlib.sha256(record).hexdigest(),
            "inputs_sha256": {path.name: digest(path) for path in
                              (Path(__file__), *(HERE/s for s in SOURCES), HERE/"field.hpp", WALLS)}
        }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--norm-limit", type=int, default=LIMIT)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--witnesses", type=Path, help="Write half-numerator targets and five roots")
    args = parser.parse_args()
    result = json.dumps(run(args.norm_limit, args.witnesses), indent=2) + "\n"
    if args.output:
        args.output.write_text(result, encoding="utf8")
    print(result, end="")
