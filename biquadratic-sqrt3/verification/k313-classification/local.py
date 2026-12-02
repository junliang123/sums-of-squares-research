"""Independent arithmetic for the dyadic and 3-adic correction and KRS witness.

Use coordinates in Z[t][r], with t^2=t+3, r^2=3, ordered as 1,t,r,rt.
Half-numerators are used only to compare with the compression ledger.
"""
from collections import Counter
from hashlib import sha256
from itertools import product
from math import isqrt
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
ZERO = (0, 0, 0, 0)
ONE = (1, 0, 0, 0)
RADICANDS = (1, 3, 13, 39)


def quadratic_mul(z, w):
    a, b = z
    c, d = w
    return a*c + 3*b*d, a*d + b*c + b*d


def mul(z, w):
    e = quadratic_mul(z[:2], w[:2])
    f = quadratic_mul(z[2:], w[2:])
    g = quadratic_mul(z[:2], w[2:])
    h = quadratic_mul(z[2:], w[:2])
    return e[0]+3*f[0], e[1]+3*f[1], g[0]+h[0], g[1]+h[1]


def plus(z, w):
    return tuple(a+b for a, b in zip(z, w))


def minus(z, w):
    return tuple(a-b for a, b in zip(z, w))


def radical(z):
    a, c, b, d = z
    return 2*a+c, 2*b+d, c, d


def trace(z):
    return 2*radical(z)[0]


def norm(z):
    a, b = quadratic_mul(z[:2], z[:2])
    c, d = quadratic_mul(z[2:], z[2:])
    e, f = a-3*c, b-3*d
    return e*e+e*f-3*f*f


def dyadic(z):
    a, b, c, d = z
    return (a+c) % 2, (b+d) % 2


def mod3(z):
    return z[0] % 3, (z[0]+z[1]) % 3


def local():
    square_residues = {tuple(t % 2 for t in mul(z,z)) for z in product(range(2), repeat=4)}
    assert square_residues == {(i,j,0,0) for i,j in product(range(2),repeat=2)}
    table = {():ONE, (0,):(0,1,1,0), (1,):(1,-1,1,0), (0,1):(0,0,1,0)}
    assert {s:abs(norm(x)) for s,x in table.items()} == {():1,(0,):3,(1,):3,(0,1):9}
    even = (1,0,1,0)
    assert abs(norm(even)) == 4 and dyadic(even) == (0,0) and mod3(even) == (1,1)
    counts = Counter()
    for dy, v, w in product(product(range(2),repeat=2), range(3), range(3)):
        odd = dy != (0,0)
        residues = v,w
        if odd and all(residues):
            x = ZERO
        else:
            x = table[tuple(i for i in range(2) if residues[i]==1)]
            if odd:
                x = mul(x,even)
        n = abs(norm(x))
        counts[n] += 1
        for u in ((1,0), (0,1), (1,1)):
            ux = quadratic_mul(dyadic(x), u)
            y = quadratic_mul(ux,ux)
            assert tuple((a-b)%2 for a,b in zip(dy,y)) != (0,0)
        assert all((a-b*b)%3 for a,b in zip(residues,mod3(x)))
    assert max(counts)==12
    assert 256*2704*12**2*10**4 < 500_000_000*7**4
    assert 3*500_000_000//10 > 148_191_875
    # With the stronger odd tail only the one dyadic place is needed.
    assert 256*2704*5**4 < 32_000_000*2**4
    assert 3*32_000_000//5 > 18_161_752
    return {"mod_2_frobenius_image": sorted(square_residues),
            "correction_absolute_norm_frequencies":dict(sorted(counts.items())),
            "residue_patterns":sum(counts.values())}


def witness():
    h = 0,1,0,0
    krs = [ONE, ONE, (2,0,1,0), h, plus(ONE,h)]
    target = ZERO
    for x in krs:
        target = plus(target,mul(x,x))
    assert radical(target)==(36,8,4,0)
    budget = trace(target)
    # Tr(x^2)=(2a+b)^2+13b^2+3(2c+d)^2+39d^2.
    singles = Counter()
    for b in range(-isqrt(budget//13), isqrt(budget//13)+1):
        for d in range(-isqrt(budget//39), isqrt(budget//39)+1):
            for a in range(-budget,budget+1):
                if (2*a+b)**2+13*b*b+39*d*d>budget:
                    continue
                for c in range(-isqrt(budget)-abs(d),isqrt(budget)+abs(d)+1):
                    z = a,b,c,d
                    v = mul(z,z)
                    if trace(v)<=budget:
                        singles[v]+=1
    pairs = Counter()
    for v,m in singles.items():
        for w,n in singles.items():
            z=plus(v,w)
            if trace(z)<=budget:
                pairs[z]+=m*n
    def four(z):
        return sum(m*pairs[minus(z,w)] for w,m in pairs.items())
    c4=four(target)
    c5=sum(n*four(minus(target,w)) for w,n in singles.items())
    assert c4==0 and c5>=1
    return {"integral_basis_target":target, "half_numerators":radical(target),
            "trace":budget,"ordered_signed_four":c4,"ordered_signed_five":c5}


if __name__=="__main__":
    report={"status":"PASS","script_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
            "local":local(),"lower_bound":witness()}
    (HERE/"local-results.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(report)
