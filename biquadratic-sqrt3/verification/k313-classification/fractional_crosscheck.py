"""Independent checks of fractional Brandt moments for K(3,10) and K(3,14).

The only inputs are the two saved spectrum tables.  Run from any directory:
    py -3 path/to/fractional_crosscheck.py
The full shape table is checked combinatorially, and 17 moments are counted
directly in d^{-1} via a rational-prime denominator.
"""

from collections import Counter
from hashlib import sha256
from itertools import combinations_with_replacement, product
from math import isqrt
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent


def integral_coordinates(v):
    a, b, c, d = v
    assert a % 2 == b % 2 == (c-d) % 2 == 0
    return a//2, b//2, (3*d-c)//2, (c-d)//2


def multiply(x, y, s):
    """Multiply in the integral basis 1,r,h,rh with h²=s+(s/2)r."""
    z = [0]*4
    for i, u in enumerate(x):
        for j, v in enumerate(y):
            rp, hp = i % 2 + j % 2, i // 2 + j // 2
            if hp == 2:
                z[rp % 2] += u*v*s*3**(rp//2)
                z[(rp+1) % 2] += u*v*(s//2)*3**((rp+1)//2)
            else:
                z[2*hp + rp % 2] += u*v*3**(rp//2)
    return tuple(z)


def norm_of_generator(v, s):
    # Use the relative norm to Q(sqrt(s)) first.
    a, b, c, d = v
    u = a*a+s*c*c-3*b*b-3*s*d*d
    t = 2*(a*c-3*b*d)
    num = u*u-s*t*t
    assert num % 16 == 0
    return abs(num)//16


def direct_count(p, generators, s):
    # For the selected d we have (p) contained in d and (xi)=l^i*d,
    # where xi is the product below and l is the unique dyadic prime.
    # Write x=y/p in d^{-1}. For integral y, x in d^{-1} iff y*xi in pO:
    # at p the test is exact, and all other odd and dyadic places are automatic.
    xi = (1,0,0,0)
    for gen in generators:
        xi = multiply(xi, integral_coordinates(gen), s)
    budget = 4*p*p
    weights = (1,3,s,3*s)
    bounds = [isqrt(budget//q) for q in weights]
    ranges = [range(-2*(j//2),j+1,2) if i < 2 else range(-j,j+1)
              for i,j in enumerate(bounds)]
    squares = []
    for half in product(*ranges):
        if (half[2]-half[3]) % 2 or sum(z*z*q for z,q in zip(half,weights)) > budget:
            continue
        root = integral_coordinates(half)
        if any(k % p for k in multiply(root,xi,s)):
            continue
        # Both signs actually occur in the loop. The zero root occurs once.
        squares.append(multiply(root,root,s))
    pairs = Counter(tuple(a+b for a,b in zip(x,y)) for x,y in product(squares,repeat=2))
    ordered = sum(count*pairs[p*p-v[0],-v[1],-v[2],-v[3]] for v,count in pairs.items())
    assert ordered % 8 == 0
    return len(squares), ordered


def prime_norms(s, cutoff):
    result = {}
    for p in range(3,cutoff+1,2):
        if any(p % i == 0 for i in range(2,isqrt(p)+1)):
            continue
        if p in (3,s//2):
            other = s if p == 3 else 3
            # Ramification index 2, splitting governed by the other subfield.
            split = any(x*x % p == other % p for x in range(p))
            q, places, ramification = (p,2,2) if split else (p*p,1,2)
        else:
            roots_mod_p = {x*x % p for x in range((p+1)//2)}
            split = 3 % p in roots_mod_p and s % p in roots_mod_p
            q, places, ramification = (p,4,1) if split else (p*p,2,1)
        if q <= cutoff:
            result[q] = (p,places,ramification)
    return dict(sorted(result.items()))


def all_shapes(types, limit):
    shapes = {():1}
    for q, (_,places,_) in types.items():
        exponents = []
        power = q
        while power <= limit:
            exponents.append(len(exponents)+1)
            power *= q
        local = [f for length in range(1,places+1)
                 for f in combinations_with_replacement(exponents,length) if q**sum(f)<=limit]
        additions = {shape+tuple((q,k) for k in f):n*q**sum(f)
                     for shape,n in shapes.items() for f in local if n*q**sum(f)<=limit}
        shapes.update(additions)
    return shapes


def check(s):
    path = HERE.parent/f"k3{s}-spectrum"/"results.json"
    data = json.loads(path.read_bytes())
    types = prime_norms(s,data["cutoff"])
    rows = data["rows"]
    assert [(r["q"],r["places"]) for r in rows] == [(q,v[1]) for q,v in types.items()]
    envelope = {tuple(map(tuple,row["factors"])):row["upper"] for row in data["shape_bounds"]}
    theoretical_shapes = all_shapes(types,data["limit"])
    assert set(theoretical_shapes) == set(envelope)
    assert len(envelope) == len(data["shape_bounds"])
    assert set(theoretical_shapes.values()) == {int(n) for n in data["envelope"]}
    assert len(envelope) == {10:373,14:564}[s]
    for row in rows:
        q, moments = row["q"], row["moments"]
        assert norm_of_generator(row["generator"],s) == row["generator_norm"] in (q,2*q)
        assert moments[0] == 1 and q**(len(moments)-1) <= data["limit"] < q**len(moments)
        assert all(moments[k] == q*moments[k-1]+envelope[((q,k),)] for k in range(1,len(moments)))

    checks = []
    def verify(q, shape, generators):
        p, _, e = types[q]
        assert all(a == q and 1 <= k <= e for a,k in shape)
        roots, ordered = direct_count(p,generators,s)
        assert ordered//8 == envelope[shape]
        checks.append({"ideal_shape": shape, "rational_denominator": p,
                       "generator_factors": generators, "tested_signed_squares": roots,
                       "ordered_four_squares": ordered, "A": ordered//8})
    for row in rows:
        q = row["q"]
        p, _, e = types[q]
        if p > 13:
            continue
        gen = row["generator"]
        for k in range(1,e+1):
            verify(q,((q,k),),[gen]*k)
    if s == 10:
        row, = (r for r in rows if r["q"] == 3)
        a,b,c,d = gen = row["generator"]
        # sqrt(10) has two distinct roots modulo 3, so this involution interchanges the places.
        conjugate = [a,b,-c,-d]
        for i,j in ((1,1),(1,2),(2,2)):
            verify(3,((3,i),(3,j)),[gen]*i + [conjugate]*j)
    return {"s": s, "input_sha256": sha256(path.read_bytes()).hexdigest(),
            "prime_norm_cutoff": data["cutoff"], "ideal_norm_limit": data["limit"],
            "prime_norm_types": len(types), "prime_ideals": sum(n for _,n,_ in types.values()),
            "complete_valuation_shapes":len(envelope),
            "checked_nontrivial_single_power_recurrences":sum(len(row["moments"])-1 for row in rows),
            "direct_checks": checks}


if __name__ == "__main__":
    assert __debug__
    fields = [check(s) for s in (10,14)]
    assert sum(len(f["direct_checks"]) for f in fields) == 17
    result = {"status":"PASS", "source_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
              "fields":fields}
    (HERE/"fractional-results.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    for f in fields:
        print(f["s"],f["complete_valuation_shapes"],len(f["direct_checks"]))
