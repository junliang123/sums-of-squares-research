"""Compute exact local Hecke second moments in Q(sqrt(3),sqrt(11))."""

from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import product
from math import isqrt
from pathlib import Path
import json


def square(v):
    """Four times the square of an element with the given half-numerators."""
    a,b,c,d = v
    return (a*a+3*b*b+11*c*c+33*d*d, 2*(a*b+11*c*d),
            2*(a*c+3*b*d), 2*(a*d+b*c))


def multiply(u,v):
    a,b,c,d = u
    h,i,j,k = v
    coords = (a*h+3*b*i+11*c*j+33*d*k, a*i+b*h+11*(c*k+d*j),
              a*j+c*h+3*(b*k+d*i), a*k+d*h+b*j+c*i)
    assert all(k%2 == 0 for k in coords)
    return tuple(k//2 for k in coords)


def norm(v):
    a,b,c,d = v
    p = a*a+3*b*b-11*c*c-33*d*d
    q = 2*(a*b-11*c*d)
    numerator = p*p-3*q*q
    assert numerator%16 == 0
    return numerator//16


def nonnegative(v):
    if not any(v):
        return True
    a,b,c,d = v
    p = a*a+3*b*b-11*c*c-33*d*d
    q = 2*(a*b-11*c*d)
    return a>0 and a*a>3*b*b and p>0 and p*p>3*q*q


def sub(u,v):
    return tuple(i-j for i,j in zip(u,v))


def add(u,v):
    return tuple(i+j for i,j in zip(u,v))


def reduce_generator(t):
    # These small units only speed up enumeration; no generation claim is needed.
    units = ((4,2,0,0),(4,-2,0,0),(0,4,2,0),(0,4,-2,0))
    assert all(abs(norm(v))==1 for v in units)
    while True:
        h = square(t)[0]
        new = min((multiply(t,v) for v in units),key=lambda u:square(u)[0])
        if square(new)[0]>=h:
            return t
        t = new


@lru_cache(None)
def square_target_count(t):
    target = square(reduce_generator(t))
    h = target[0]
    bound = [isqrt(h//r) for r in (1,3,11,33)]
    squares = Counter()
    for v in product(*(range(-z,z+1) for z in bound)):
        a,b,c,d = v
        if (a-d)%2 or (b-c)%2 or next((x for x in v if x),1)<0:
            continue
        y = square(v)
        if y[0]<=h and nonnegative(sub(target,y)):
            squares[y] = 2 if any(v) else 1
    pairs = Counter()
    for x,nx in squares.items():
        for y,ny in squares.items():
            s = add(x,y)
            if s[0]<=h and nonnegative(sub(target,s)):
                pairs[s] += nx*ny
    return sum(count*pairs[sub(target,s)] for s,count in pairs.items())


def local_moments(t, max_exponent):
    q = abs(norm(t))
    powers = [(2,0,0,0)]
    for k in range(max_exponent):
        powers.append(multiply(powers[-1],t))
    counts = [square_target_count(v) for v in powers]
    assert counts[0] == 8 and all(x%8==0 for x in counts)
    return {"prime_norm":q,"generator_half_numerators":t,"r4_square":counts,
            "second_moments":[sum(q**(k-j)*(counts[j]//8) for j in range(k+1))
                              for k in range(max_exponent+1)]}


def is_prime(p):
    return p>=2 and all(p%k for k in range(2,isqrt(p)+1))


def prime_norms(limit):
    for p in range(3,limit+1,2):
        if not is_prime(p):
            continue
        if p==3:
            q,places = 9,1
        elif p==11:
            q,places = 11,2
        elif pow(3,(p-1)//2,p)==pow(11,(p-1)//2,p)==1:
            q,places=p,4
        else:
            q,places=p*p,2
        if q<=limit:
            yield q,places


def prime_generators(limit, primes):
    # If the generator exists, one with Tr(t^2) <= 4*2304^(1/4)*sqrt(limit)
    # exists by the previously certified reduction bound. Every returned
    # generator is individually verified; no class-number assumption is needed.
    upper = 28*(isqrt(limit)+1)
    bounds = [isqrt(upper//r) for r in (1,3,11,33)]
    generators = {}
    for v in product(range(bounds[0]+1),*(range(-z,z+1) for z in bounds[1:])):
        a,b,c,d = v
        if (a-d)%2 or (b-c)%2:
            continue
        q = abs(norm(v))
        if q not in primes:
            continue
        h = square(v)[0]
        if q not in generators or h<generators[q][0]:
            generators[q]=(h,v)
    assert set(generators)==set(primes)
    return {q:record[1] for q,record in generators.items()}



def run():
    limit = 2100
    primes = dict(prime_norms(limit))
    generators = prime_generators(limit,primes)
    rows = []
    for q in sorted(primes):
        e = 1
        while q**(e+1)<=limit:
            e += 1
        row=local_moments(generators[q],e)
        row["places"]=primes[q]
        rows.append(row)
    return {"status":"PASS","script_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
            "prime_power_cutoff":limit, "prime_moments":rows}


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    data = json.dumps(run(),indent=2)
    if args.output:
        args.output.write_text(data+"\n",encoding="utf-8")
    else:
        print(data)
