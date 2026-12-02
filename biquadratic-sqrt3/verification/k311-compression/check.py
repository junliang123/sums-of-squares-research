"""Reproduce the finite part of the five-square proof in Q(sqrt(3),sqrt(11))."""

from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import json
import os
import subprocess

HERE = Path(__file__).resolve().parent
WALLS = HERE.parent / "exceptional-frontier" / "results.json"
SOURCES = ("enumerate.cpp", "compress.cpp", "five.cpp")
LIMIT = 100_000_000


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def execute(executable, args, input_path, output_path):
    with input_path.open("rb") as source, output_path.open("wb") as output:
        result = subprocess.run([str(executable), *args], stdin=source, stdout=output,
                                stderr=subprocess.PIPE, check=True)
    return result.stderr.decode("ascii").strip()


def run():
    wall_data = json.loads(WALLS.read_bytes())
    field, = (row for row in wall_data["fields"] if row["field"] == [3, 11])
    assert field["minimum_norm"] == "1/2304"
    assert wall_data["script_sha256"] == digest(WALLS.with_name("check.py"))
    # 4 delta^(-1/4) sqrt(4) / LIMIT^(1/4) < 3/5
    assert 8**4 * 2304 * 5**4 < LIMIT * 3**4
    assert (2*LIMIT)//5 > 25_183_125
    with TemporaryDirectory(prefix="k311-five-") as temp:
        work = Path(temp)
        binaries = []
        for source in SOURCES:
            binary = work / (Path(source).stem + (".exe" if os.name == "nt" else ""))
            subprocess.run(["g++", "-O3", "-std=c++17", str(HERE/source), "-o", str(binary)],
                           check=True)
            binaries.append(binary)
        walls = field["certifying_unit_numerators"]
        wall_file = work / "walls.txt"
        wall_file.write_text(str(len(walls))+"\n"+"".join(" ".join(map(str, row))+"\n"
                                                        for row in walls), encoding="ascii")
        targets, residual, unresolved = (work / name for name in
                                         ("targets.txt", "residual.txt", "unresolved.txt"))
        enumeration = execute(binaries[0], [str(LIMIT)], wall_file, targets)
        compression = execute(binaries[1], [], targets, residual)
        direct = execute(binaries[2], [], residual, unresolved)
        assert enumeration == "checked_range 100000000 max_a 1385 targets 1702216"
        assert compression == "solved 1701401 unresolved 815"
        assert direct == "four 815 five 0 unresolved 0" and not unresolved.read_bytes()
        witness = work / "lower-bound.txt"
        witness.write_text("34 10 2 2\n", encoding="ascii")
        lower = execute(binaries[2], [], witness, unresolved)
        assert lower == "four 0 five 1 unresolved 0" and not unresolved.read_bytes()
    return {"status":"PASS", "script_sha256":digest(Path(__file__)),
            **{Path(s).stem+"_sha256":digest(HERE/s) for s in SOURCES},
            "unit_table_sha256":digest(WALLS), "norm_limit":LIMIT, "maximum_a":1385,
            "trace_floor_exclusive":1000, "candidates":1_702_216,
            "two_squares_plus_quadratic_remainder":1_701_401,
            "remaining_given_four_squares":815, "unresolved":0,
            "five_square_witness_half_numerators":[34,10,2,2],
            "witness_four_square_representation":False}


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    options=parser.parse_args()
    result=json.dumps(run(), indent=2)+"\n"
    if options.output:
        options.output.write_text(result, encoding="utf8")
    print(result, end="")
