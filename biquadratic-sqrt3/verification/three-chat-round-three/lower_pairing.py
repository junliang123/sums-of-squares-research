"""Check the trace-17 lower witness over Z[sqrt(3)] by matching row sums."""
from hashlib import sha256
from itertools import product
import json
from pathlib import Path


# A row is (x + y sqrt(3), z + w sqrt(3)). The diagonal entries store
# their rational part and half of their sqrt(3) coefficient.
def gram(row):
    x, y, z, w = row
    return (x*x + 3*y*y, x*y, x*z + 3*y*w, x*w + y*z, z*z + 3*w*w, z*w)


def add(left, right):
    return tuple(a + b for a, b in zip(left, right))


def complement(target, partial):
    return tuple(a - b for a, b in zip(target, partial))


def main():
    target = (10, 1, 5, 1, 7, 1)
    zero = (0,) * 6
    rows = {}
    for row in product(range(-3, 4), range(-1, 2), range(-2, 3), range(-1, 2)):
        entry = gram(row)
        if entry[0] <= target[0] and entry[4] <= target[4]:
            rows.setdefault(entry, row)
    assert zero in rows

    # Nonnegative rational diagonal entries bound every partial sum.
    levels = [{zero: ()}]
    for count in range(1, 4):
        expanded = {}
        for partial, witness in levels[count - 1].items():
            for entry, row in rows.items():
                if partial[0] + entry[0] <= target[0] and partial[4] + entry[4] <= target[4]:
                    expanded.setdefault(add(partial, entry), witness + (row,))
        levels.append(expanded)

    assert all(complement(target, subtotal) not in levels[3] for subtotal in levels[2])
    six_rows = next(
        witness + levels[3][complement(target, subtotal)]
        for subtotal, witness in levels[3].items() if complement(target, subtotal) in levels[3]
    )
    assert tuple(map(sum, zip(*(gram(row) for row in six_rows)))) == target
    result = dict(status="PASS", script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                  target_coefficients_a_h_u_v_c_e=target, distinct_single_rows_including_zero=len(rows),
                  two_rows=len(levels[2]), three_rows=len(levels[3]), at_most_five=False,
                  six_witness=six_rows)
    output = Path(__file__).with_name("lower-pairing-results.json")
    output.write_bytes((json.dumps(result, indent=2) + "\n").encode())


if __name__ == "__main__":
    main()
