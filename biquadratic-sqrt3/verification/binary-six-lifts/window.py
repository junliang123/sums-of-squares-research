"""Exact odd-prime covering costs and the finite intermediate six-square window."""

from bisect import bisect_right
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import product
from math import gcd, isqrt, prod
from pathlib import Path
import json

import check as dyadic


HERE = Path(__file__).resolve().parent
PRIMES = tuple(n for n in range(3, 160, 2) if all(n % d for d in range(2, isqrt(n)+1)))
LIMIT = 2_000_000_000
EXTRA = (2, 1, 1, 1, 0, 0)
HARD = {(0, 0, 1, 1, c, e) for c in (0, 2) for e in range(2)}


def det_mod8(coefficients, x, y, z, t):
    a, h, u, v, c, e = coefficients
    b = a-3*x
    d = b*x-h*h
    i, j, k, l = u-3*z, v-t, t, z
    h11 = x*i*i-2*h*i*k+b*k*k
    h12 = x*i*j-h*(i*l+j*k)+b*k*l
    h22 = x*j*j-2*h*j*l+b*l*l
    return (d*((c-3*y)*y-e*e)-h11*y-h22*(c-3*y)+2*h12*e+(i*l-j*k)**2) % 8


def available_y_step(options, x):
    for step in (1, 2, 4):
        for z, t in product(range(2), repeat=2):
            for start in range(step):
                if all((x, y, z, t) in options for y in range(start, 4, step)):
                    return step
    return None


def dyadic_parities():
    classes = dyadic.seed_table()
    assert {k for k, v in classes.items() if available_y_step(v, 0) > 2} == HARD | {EXTRA}
    for key in HARD:
        assert available_y_step(classes[key], 3) <= 2
    proof = []
    for row in product(*(range(v, 8, m) for v, m in zip(EXTRA, (4, 2, 2, 2, 4, 2)))):
        for x in (0, 4):
            for z0, t0 in product(range(2), repeat=2):
                tests = ((y, z, t) for y in range(1, 8, 2)
                         for z in range(z0, 8, 2) for t in range(t0, 8, 2))
                if all((0, y % 4, z0, t0) in classes[EXTRA]
                       or det_mod8(row, x, y, z, t) in (1, 2, 3, 5, 6)
                       for y, z, t in tests):
                    proof.append([*row, x, z0, t0])
                    break
            else:
                raise AssertionError((row, x))
    assert len(proof) == 2048
    return classes, proof


def minimum_cover(length, special=0):
    """Smallest charged prime product covering the interval, capped at LIMIT+1."""
    best = LIMIT+1
    nodes = 0
    masks = {}
    for p in PRIMES:
        if p >= length and p != special:
            if p > special:
                break
        masks[p] = [sum(1 << i for i in range(r, length, p)) for r in range(p)]
    ordinary = [p for p in masks if p != special and p < length]
    all_sites = (1 << length)-1

    def visit(index, left, used, price):
        nonlocal best, nodes
        nodes += 1
        count = left.bit_count()
        if not count:
            best = min(best, price)
            return
        allowed, cost = 0, price
        for p in PRIMES:
            if p in used:
                continue
            if cost*p >= best:
                break
            cost *= p
            allowed += 1
            if allowed == count:
                best = cost
                allowed -= 1
                break
        if not allowed or index == len(ordinary):
            return
        # At most 'allowed' more primes. Unused singleton primes hit one site each.
        gains = sum((length-1)//p for p in ordinary[index:index+allowed])
        if allowed+gains < count:
            return
        p = ordinary[index]
        if price*p < best:
            for mask in masks[p]:
                if (left & mask).bit_count() >= 2:
                    visit(index+1, left & ~mask, used | {p}, price*p)
        visit(index+1, left, used, price)

    if special:
        # A rank-zero first block forces this prime squared to divide det(T).
        for i in range(special):
            for j in range(i):
                visit(0, all_sites & ~(masks[special][i] | masks[special][j]),
                      {special}, special*special)
    else:
        visit(0, all_sites, set(), 1)
    return best, nodes


def covering_tables():
    costs, visits = {}, {}
    for special in (0, 3, 5):
        costs[special], visits[special] = [], []
        for length in range(1, 41):
            price, nodes = minimum_cover(length, special)
            costs[special].append(price)
            visits[special].append(nodes)
            if price == LIMIT+1:
                break
        assert costs[special][-1] == LIMIT+1
    return costs, visits


def gap(costs, budget):
    assert 0 <= budget <= LIMIT
    return bisect_right(costs, budget)+1


def satisfies(s0, tgap, ygap, step, num, den):
    # num/den bounds 4*Q/d above. The integer comparison proves S(S-cost)>T^2.
    return s0*(s0*den-num*(tgap*tgap+3*tgap+3)) > (3*step*ygap)**2*den


def rectangle(q, s, tables):
    d = (q+1)**2//12
    p_bound = 7*(q+1)**2*(s+1)//12
    yg = gap(tables[0], p_bound)
    tg = gap(tables[0], d)
    # All 252 ordinary and extra inputs use x a power of two and y step two.
    good = satisfies(s, tg, yg, 2, 432, 5*q)
    # The four exceptional parity inputs can use x=3 mod 4 near a/6.
    double = max(tg, gap(tables[3], d), gap(tables[5], d))
    hard = (satisfies(s, double, yg, 2, 48*q, q*q-144)
            or satisfies(s, tg, yg, 4, 48*q, q*q-144))
    return good, hard


@lru_cache(None)
def odd_factors(n):
    factors = []
    for prime in range(3, isqrt(n)+1, 2):
        if n % prime:
            continue
        factors.append(prime)
        while n % prime == 0:
            n //= prime
    while n % 2 == 0:
        n //= 2
    if n > 1 and n not in factors:
        factors.append(n)
    return tuple(sorted(factors))


@lru_cache(None)
def exact_tgap(factors, doubles):
    """All actual forbidden classes for primes in a small fixed head block."""
    def can_cover(length):
        sites = (1 << length)-1
        options = []
        for p in factors:
            masks = [sum(1 << i for i in range(r, length, p)) for r in range(min(p, length))]
            if p in doubles:
                masks = ([a | b for i,a in enumerate(masks) for b in masks[i+1:]]
                         if len(masks)>1 else masks)
            options.append(masks)

        def visit(i, left):
            if not left:
                return True
            if i==len(options):
                return False
            return any(visit(i+1, left & ~mask) for mask in options[i])
        return visit(0, sites)
    length = 1
    while can_cover(length):
        length += 1
    return length


@lru_cache(None)
def possible_heads(q):
    heads = []
    for a in range(q, 2*(q+1)):
        for h in range(isqrt(max(0,(a*a-q*q)//12))+1):
            norm = a*a - 12*h*h
            if q*q <= norm < (q+1)**2 and norm>500 and a*a<=4*norm:
                heads.append((a,h))
    return heads


@lru_cache(None)
def head_options(a,h):
    blocks = []
    for x in range(1, (a+2)//3):
        d = (a-3*x)*x-h*h
        if d<=0:
            continue
        factors = odd_factors(d)
        double = tuple(p for p in factors if a%p==h%p==x%p==0)
        blocks.append((x%4, d, exact_tgap(factors, double)))
    return blocks


def explicit_heads(q, s, tables, by_head, generic, hard):
    total = 0
    for a,h in possible_heads(q):
        if h==0:
            # Rational first entry: N(D)>=9a^2 is exactly S>=3.
            assert s>=3
            continue
        keys = by_head[a%4,h%2,generic,hard]
        if not keys:
            continue
        best = [0]*4
        for x, d, tg in head_options(a,h):
            yg = gap(tables[0], 7*d*(s+1))
            for stride in (4,2,1):
                if stride<=best[x]:
                    break
                if satisfies(s,tg,yg,stride,4*(q+1),d):
                    best[x] = stride
                    break
        for key, options in keys:
            if a==4*h and key[2]==key[3]:
                # A=h(1±sqrt(3))²; B/(1±sqrt(3)) is integral in this parity class.
                continue
            if not any(st and st<=w for st,w in zip(options,best)):
                return False, (a,h,key,q,s)
            total += 1
    return True, total


def head_filters(classes):
    steps = {k:[available_y_step(opts,i) for i in range(4)] for k,opts in classes.items()}
    steps[EXTRA][0] = 2
    return {(a,h,g,b):[(key,ds) for key,ds in steps.items()
                        if key[:2]==(a,h) and not (b if key in HARD else g)]
            for a,h,g,b in product(range(4),range(2),range(2),range(2))}


def main():
    classes, extra_certificates = dyadic_parities()
    tables, visits = covering_tables()
    start, stop = 90, 356
    by_head = head_filters(classes)
    count = specific = pairs = 0
    for s in range(start, stop):
        for q in range(22, 4*(s+1)):
            good, hard = rectangle(q, s, tables)
            if not (good and hard):
                proved, info = explicit_heads(q, s, tables, by_head, good, hard)
                assert proved, info
                specific += 1
                pairs += info
            count += 1
    result = dict(status="PASS", lower_S_inclusive=start, upper_S_exclusive=stop,
                  unit_rectangles=count, head_refined_rectangles=specific,
                  head_and_coefficient_residue_checks=pairs, covering_product_cap=LIMIT,
                  covering_costs=tables, covering_dfs_nodes=visits,
                  dyadic_generic_classes=len(classes)-5, four_near_center_classes=sorted(HARD),
                  refined_dyadic_key=EXTRA,
                  refined_dyadic_row_legend="a,h,u,v,c,e,x mod 8; z,t mod 2; all odd y work",
                  refined_dyadic_certificates=extra_certificates,
                  source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                  dyadic_source_sha256=sha256((HERE/'check.py').read_bytes()).hexdigest())
    (HERE/'window.json').write_bytes((json.dumps(result,indent=2)+'\n').encode())
    print(start, stop, count, 'PASS')


if __name__ == '__main__':
    main()
