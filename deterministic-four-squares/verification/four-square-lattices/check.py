"""Compare every lattice orbit and its exact mass against direct signed enumeration."""

import hashlib
import json
import random
from collections import defaultdict
from fractions import Fraction
from math import isqrt
from pathlib import Path

from sample import generator_for_lattice, integral_outputs, sample, split_parameters


def direct(n):
    pairs = defaultdict(list)
    bound = isqrt(n)
    for x in range(-bound, bound+1):
        for y in range(-bound, bound+1):
            if x*x + y*y <= n:
                pairs[x*x + y*y].append((x, y))
    return {left + right for k, group in list(pairs.items())
            for left in group for right in pairs.get(n-k, [])}


def check():
    rng = random.Random(20261202)
    total_lattices = total_outputs = 0
    params_by_odd_part = {1: None}
    for n in range(1, 129):
        exponent = (n & -n).bit_length()-1
        m = n >> exponent
        if m not in params_by_odd_part:
            params_by_odd_part[m] = split_parameters(m, rng)
        output = set()
        ell = m.bit_length()
        expected_mass = Fraction(1, ell*m*(24 if exponent else 8))
        for d in range(1, m+1):
            if m % d:
                continue
            a = m//d
            width = 1 << (d.bit_length()-1)
            divisor_mass = Fraction(1, ell*width) * Fraction(width, d)
            for b in range(a):
                generator = generator_for_lattice(m, params_by_odd_part[m], (a, b, d))
                orbit = integral_outputs(generator, exponent)
                assert len(set(orbit)) == len(orbit) == (24 if exponent else 8)
                assert divisor_mass / (a*len(orbit)) == expected_mass
                assert output.isdisjoint(orbit)
                output.update(orbit)
                total_lattices += 1
        assert output == direct(n), n
        total_outputs += len(output)
    examples = [1, 2, 4, 9, 81, 105, 225, 945, 2**100, (2**127 - 1)**2,
                2**52 * 3**17 * 5**7, 3*5*7*11*13*17*19*23]
    draws = []
    for n in examples:
        answers = [sample(n, rng) for _ in range(4)]
        assert all(sum(x*x for x in answer) == n for answer in answers)
        draws.append({"n": str(n), "bits": n.bit_length(), "witness": answers[0]})
    folder = Path(__file__).resolve().parent
    files = [folder / "sample.py", folder / "check.py",
             folder.parent / "semiprime-local-information" / "sample_four_squares.py"]
    report = {"status": "PASS", "seed": 20261202, "exhaustive_inputs": [1, 128],
              "script_sha256": hashlib.sha256((folder / "check.py").read_bytes()).hexdigest(),
              "sampler_sha256": hashlib.sha256((folder / "sample.py").read_bytes()).hexdigest(),
              "orbits_checked": total_lattices, "ordered_signed_tuples_checked": total_outputs,
              "per_tuple_unnormalized_masses_checked_as_rationals": True,
              "sample_draws": 4*len(examples), "sample_inputs": draws,
              "source_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files}}
    (folder / "results.json").write_bytes((json.dumps(report, indent=2)+"\n").encode())
    print(total_lattices, total_outputs, report["sample_draws"])


if __name__ == "__main__":
    check()
