"""Check a uniform positive Gram-lift interval for binary forms over Z[sqrt(3)]."""
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from math import gcd, isqrt, prod
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
PRIMES = [p for p in range(3, 801, 2) if all(p % i for i in range(2, isqrt(p)+1))]


def smallest_factors(limit, skip=0):
    """The smallest possible distinct odd factors above an omitted prime prefix."""
    product = 1
    factors = []
    for p in PRIMES[skip:]:
        if product * p > limit:
            return factors
        factors.append(p)
        product *= p
    raise ArithmeticError("Increase the list of trial primes")


@lru_cache(None)
def wheel_extrema(w):
    bits = [int(gcd(i, w) == 1) for i in range(w)]
    prefix = [0]
    for bit in bits + bits:
        prefix.append(prefix[-1]+bit)
    lows, highs = [], []
    for size in range(w):
        counts = [prefix[i+size]-prefix[i] for i in range(w)]
        lows.append(min(counts))
        highs.append(max(counts))
    return sum(bits), lows, highs


def wheel_test(length, limit, skip):
    w = prod(PRIMES[:skip])
    phi, lows, highs = wheel_extrema(w)

    def bound(n, table):
        q, r = divmod(n, w)
        return q*phi + table[r]

    left = bound(length, lows)
    for p in smallest_factors(limit, skip):
        left -= bound((length+p-1)//p, highs)
    return left > 0


@lru_cache(None)
def gap(limit):
    """Consecutive integers sufficient to avoid one class at each odd p|n, n<=limit."""
    factors = smallest_factors(max(1,limit))
    elementary = prod(Fraction(2*p,p-1) for p in factors)
    upper = int(elementary)+1
    for length in range(1, min(upper, 257)):
        if any(wheel_test(length, limit, m) for m in (1, 2, 3)):
            return length
    return upper


def rectangle(q0, q1, s0, s1):
    q1 = min(q1, 4*s1)
    if q0 >= q1:
        return None
    # d >= Q^2/12 - 12. The factor 45Q/(Q^2-144) decreases for Q>12.
    tg = gap(q1*q1//12)
    yg = gap(7*q1*q1*s1//12)
    loss = Fraction(45*q0*(tg+2)**2, q0*q0-144)
    slack = Fraction(s0) - loss - 12*yg
    assert slack > 0, (q0,q1,s0,s1,tg,yg,slack)
    return slack


def check_grid():
    blocks = []
    # Q=sqrt(mu)>sqrt(500), S^2=N(D)/mu and Q<=4S.
    for s0 in range(356,512,4):
        for q0 in range(22,4*(s0+4),4):
            blocks.append(rectangle(q0,q0+4,s0,s0+4))
    for j in range(9,32):
        for i in range(4,j+3):
            blocks.append(rectangle(max(22,2**i),2**(i+1),2**j,2**(j+1)))
    positive = [x for x in blocks if x is not None]
    return len(positive), str(min(positive))


def check_tail():
    # 2p/(p-1) decreases, and at 23 is already <= p^(1/4).
    assert (2*23)**4 <= 23*(23-1)**4
    factor_fourth = prod(max(Fraction(1),Fraction((2*p)**4,p*(p-1)**4))
                         for p in PRIMES if p < 23)
    assert factor_fourth < 8**4
    # S>=2^32 implies S^(1/4)>=256. Using g(d)+2 <= 11 sqrt(Q),
    # the loss is <= 81*121. Also g(P) <= 1+16 S^(3/4).
    assert 45*22*22 <= 81*(22*22-144)
    assert 81*121+12 < 2**32*(1-Fraction(192,256))
    return str(factor_fourth)


def main():
    n, slack = check_grid()
    prior = HERE.parent/'binary-six-lifts'/'results.json'
    records = json.loads(prior.read_bytes())
    assert records['status']=='PASS' and records['targets']==256
    result = dict(status="PASS", minimum_norm_precondition_exclusive=500,
                  S_threshold_inclusive=356, Q_upper_exclusive=4*356,
                  minimum_norm_upper_exclusive=(4*356)**2,
                  determinant_over_minimum_upper_exclusive=356**2,
                  determinant_norm_absolute_upper_exclusive=16*356**4,
                  positive_rectangles=n, smallest_certified_slack=slack,
                  analytic_range_from=2**32,
                  inclusion_exclusion_factor_fourth=check_tail(),
                  source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                  dyadic_output_sha256=sha256(prior.read_bytes()).hexdigest())
    (HERE/'results.json').write_bytes((json.dumps(result,indent=2)+'\n').encode())
    print(json.dumps(result))


if __name__ == '__main__':
    main()
