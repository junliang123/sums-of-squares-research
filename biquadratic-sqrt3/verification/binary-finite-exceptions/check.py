"""Finite arithmetic checks used in the local six-square argument."""

from hashlib import sha256
from itertools import product
import json
from pathlib import Path


def unramified_five():
    # F_25 = F_5[r]/(r^2-3), numbered a+5b for a+br.
    elements = range(25)
    multiply = [[((x%5)*(y%5)+3*(x//5)*(y//5))%5 +
                 5*((x%5)*(y//5)+(x//5)*(y%5))%25 for y in elements] for x in elements]
    add = [[(x%5 + y%5)%5 + 5*((x//5 + y//5)%5) for y in elements] for x in elements]
    neg = [(-x%5) + 5*((-(x//5))%5) for x in elements]
    assert all(multiply[x].count(1) == 1 for x in elements if x)
    assert multiply[2][2] == neg[1]
    counts = [0, 0]
    for a, b, c in product(elements, repeat=3):
        if a == b == c == 0:
            continue
        det = add[multiply[a][c]][neg[multiply[b][b]]]
        counts[bool(det)] += 1
        # The adjugate on (1,0), (0,1), (1,1).
        tests = (c, a, add[add[a][c]][neg[add[b][b]]])
        assert any(tests)
    return {"nonzero_rank_one":counts[0],"rank_two":counts[1]}


def dyadic():
    # t=r*u, with 3u^2=-5; verify two isotropic vectors and unit pairing
    # over finite quotients, in addition to the proof over the completion.
    bits = 25
    u = 1
    for k in range(3, bits):
        if (3*u*u+5) % (1 << (k+1)):
            u += 1 << (k-1)
        assert (3*u*u+5) % (1 << (k+1)) == 0
    # N(2+3t) = 4-27u^2, odd, so 2+3t is a dyadic unit.
    assert (4-27*u*u) % 2 == 1
    return {"bits":bits,"u":u, "norm_congruence":(3*u*u+5) % (1 << bits)}


def small_heads():
    candidates = []
    for a in range(1, 8):
        for b in range(-2, 3):
            norm = a*a-12*b*b
            if 4*abs(b) <= a and 0 < norm <= 13 and (a-1)**2 <= 12*b*b:
                candidates.append([a,2*b])
    assert candidates == [[1,0],[4,-2],[4,2]]
    return candidates


if __name__ == "__main__":
    result = {"status":"PASS","script_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
              "finite_field":unramified_five(),"dyadic":dyadic(),"small_heads":small_heads()}
    Path(__file__).with_name("results.json").write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(result)
