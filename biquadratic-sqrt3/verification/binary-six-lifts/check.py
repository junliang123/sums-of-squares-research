"""Certify all dyadic seeds for binary Gram lifts over Z[sqrt(3)]."""

import argparse
import hashlib
import json
from collections import Counter
from itertools import combinations_with_replacement, product
from pathlib import Path


def binary_dot(a, b):
    return (a & b).bit_count() % 2


def independent(masks):
    span = {0}
    for mask in masks:
        if mask in span:
            return False
        span.update([v ^ mask for v in span])
    return True


def residue_data(cols):
    p, q, r, s = cols
    a = (p.bit_count() + 3*q.bit_count()) % 4
    c = (r.bit_count() + 3*s.bit_count()) % 4
    h, e = binary_dot(p, q), binary_dot(r, s)
    u = binary_dot(p, r) ^ binary_dot(q, s)
    v = binary_dot(p, s) ^ binary_dot(q, r)
    key = (a, h, u, v, c, e)
    lift = (q.bit_count() % 4, s.bit_count() % 4, binary_dot(q, s), binary_dot(q, r))
    return key, lift


def seed_table():
    classes = {}
    # A permutation of the six rows leaves all data and the all-ones vector invariant.
    for rows in combinations_with_replacement(range(16), 6):
        cols = tuple(sum(((row >> j) & 1) << i for i, row in enumerate(rows))
                     for j in range(4))
        if independent((*cols, 63)):
            key, lift = residue_data(cols)
            classes.setdefault(key, {}).setdefault(lift, cols)
    assert classes.keys() == set(product(range(4), range(2), range(2),
                                         range(2), range(4), range(2)))
    return classes


def gram_target(key, lift, index):
    # Arbitrarily chosen higher bits test the lift without requiring real positivity.
    a, h, u, v, c, e = [r + m*((index*index*(j+1) + 11*j + 53) % 617 - 308)
                        for j, (r, m) in enumerate(zip(key, (4, 2, 2, 2, 4, 2)))]
    x, y, z, t = [r + m*((index*(j+1) + 23*j) % 113 - 56)
                  for j, (r, m) in enumerate(zip(lift, (4, 4, 2, 2)))]
    return ((a-3*x, h, u-3*z, v-t), (h, x, t, z),
            (u-3*z, t, c-3*y, e), (v-t, z, e, y))


def inner(x, y):
    return sum(a*b for a, b in zip(x, y))


def check_hensel(cols, target, depth):
    columns = [[(mask >> i) & 1 for i in range(6)] for mask in cols]
    choices = {tuple(binary_dot(mask, v) for v in cols): mask
               for mask in range(64) if mask.bit_count() % 2 == 0}
    assert len(choices) == 16
    for k in range(1, depth+1):
        scale = 1 << k
        corrections = []
        for i in range(4):
            rhs = []
            for j in range(4):
                error = target[i][j] - inner(columns[i], columns[j])
                modulus = scale * (2 if i == j else 1)
                assert error % modulus == 0
                rhs.append((error//modulus) % 2 if j <= i else 0)
            corrections.append(choices[tuple(rhs)])
        for column, correction in zip(columns, corrections):
            for j in range(6):
                column[j] += scale * ((correction >> j) & 1)
    for i, j in product(range(4), repeat=2):
        assert (inner(columns[i], columns[j]) - target[i][j]) % (1 << (depth+1+(i==j))) == 0


def run():
    classes = seed_table()
    certificates = []
    alternative_x_seeds = []
    for i, (key, options) in enumerate(sorted(classes.items())):
        available = {lift[0] for lift in options}
        exception = key == (0, 0, 0, 0, 2, 0)
        assert available == ({0, 2, 3} if exception else {0, 1, 2, 3})
        lift, cols = min((lift, cols) for lift, cols in options.items() if lift[0] == 0)
        # Check the bits of every archived witness independently of row generation.
        assert independent((*cols, 63)) and residue_data(cols) == (key, lift)
        check_hensel(cols, gram_target(key, lift, i), depth=8)
        certificates.append([list(key), list(lift), list(cols)])
        # In the same order as certificates, one seed per additional first residue.
        extras = []
        for first in sorted(available - {0}):
            extra_lift, extra_cols = min((par, seed) for par, seed in options.items()
                                         if par[0] == first)
            assert independent((*extra_cols, 63)) and residue_data(extra_cols) == (key, extra_lift)
            extras.append([first, *extra_cols])
        alternative_x_seeds.append(extras)
    return {
        "status": "PASS", "targets": len(classes), "sorted_row_multisets": 54264,
        "lift_residue_count_distribution": dict(sorted(Counter(map(len, classes.values())).items())),
        "available_x_mod4_distribution": dict(sorted(Counter(
            len({lift[0] for lift in options}) for options in classes.values()).items())),
        "dyadic_lifts_tested": len(certificates), "offdiag_modulus": 512, "diagonal_modulus": 1024,
        "entry_legend": ["a_mod4,h_mod2,u_mod2,v_mod2,c_mod4,e_mod2",
                         "x_mod4,y_mod4,z_mod2,t_mod2", "four_binary_column_masks_in_six_rows"],
        "certificates": certificates, "all_primary_x_mod4": 0,
        "additional_x_legend": "parallel to certificates, each row is [x_mod4,mask1,mask2,mask3,mask4]",
        "additional_x_seeds": alternative_x_seeds,
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = json.dumps(run(), indent=2) + "\n"
    if args.output:
        args.output.write_bytes(result.encode("utf-8"))
    else:
        print(result, end="")
