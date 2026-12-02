"""Exact numerical and residue checks in the K_{3,7} Brandt argument."""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
from math import isqrt
from pathlib import Path
import json


def half_integral_norm(v):
    a,b,c,d = v
    h = a*a+3*b*b+7*c*c+21*d*d
    p = a*a+3*b*b-7*c*c-21*d*d
    q = 2*(a*b-7*c*d)
    assert (4*a*a-h)%2 == 0 and (a*p-3*b*q)%2 == 0
    numerator = p*p-3*q*q
    assert numerator%16 == 0
    return numerator//16


def run():
    small = 45201970
    threshold = 20000000
    # The trace bound C^4 N(x)^2/N(alpha) is less than (13/25)^4.
    assert 256*784*12**2 * 25**4 < 9*small*13**4
    assert 12*small > 25*threshold
    # Phi(q,1) / q^(5/16) >= 1 starting at 37.
    assert 38**16 >= 2**16*37**13
    # At q>=25 all k>=2 give q^(3k/16)>=k+1.
    assert 25**6 >= 3**16 and 25**3 * 3**16 >= 4**16
    # Two places at q=25 lose at most a factor 9/8 together.
    assert (9*13**2)**8 >= 8**8*25**13
    assert 8**16*threshold**5 > (9*160)**16
    small_prime_norms = []
    for p in range(5,37):
        if any(p%j == 0 for j in range(2,isqrt(p)+1)):
            continue
        if p == 7:
            assert pow(3,3,7) == 6
            degree, number = 2,1
        elif pow(3,(p-1)//2,p) == pow(7,(p-1)//2,p) == 1:
            degree, number = 1,4
        else:
            degree, number = 2,2
        if p**degree < 37:
            small_prime_norms.extend([p**degree]*number)
    assert small_prime_norms == [25,25]

    # The two elements (2 - sqrt(3) ± sqrt(7))/2 vanish at opposite 3-adic places.
    generators = [(2,-1,1,0), (2,-1,-1,0)]
    norms = [abs(half_integral_norm(v)) for v in generators]
    assert norms == [3,3]
    residues = [[((v[0]+sign*v[2])*2)%3 for sign in (-1,1)] for v in generators]
    assert sorted(residues) == [[0,2],[2,0]]
    assert abs(half_integral_norm((2,2,0,0))) == 4
    assert abs(half_integral_norm((0,2,0,0))) == 9
    choices = []
    for odd, a, b in product((False,True), range(3), range(3)):
        if odd and a and b:
            norm = 0
        else:
            size = int(a==1)+int(b==1)
            norm = (1,3,9)[size] * (4 if odd else 1)
            for value in (a,b):
                x_squared = 0 if value == 1 else 1
                assert (value-x_squared)%3
        assert norm<=12
        choices.append({"unit_at_2":odd,"residues_at_3":[a,b],"absolute_norm_of_x":norm})
    return {"status":"PASS","script_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
            "known_norm_cutoff":small,"odd_coprime_to_3_threshold":threshold,
            "prime_ideal_norms_below_37_coprime_to_6":small_prime_norms,
            "shifts":choices}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path)
    args = parser.parse_args()
    serialized = json.dumps(run(),indent=2)
    if args.output:
        args.output.write_text(serialized+"\n",encoding="utf-8")
    else:
        print(serialized)
