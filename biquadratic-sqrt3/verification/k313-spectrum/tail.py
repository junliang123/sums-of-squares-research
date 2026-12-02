"""Bound admissible odd ideals using exact Brandt moments and a continuous large-prime tail."""
from fractions import Fraction
from hashlib import sha256
import argparse
import json
from pathlib import Path
from functools import lru_cache
from itertools import product
from math import prod, isqrt

HERE = Path(__file__).resolve().parent


def options(row, angle_addition=True, mass=1040):
    threshold = mass-1
    T = threshold**2
    q = row["q"]
    output = []
    # Integer upper bounds for 10^6 times the L2 norm of U_{n-1}
    # on the normalized cuspidal spectral measure.
    scale = 10**6
    costs = [0, scale]
    for k in range(1, 100):
        n = q**k
        sigma = (n*q-1)//(q-1)
        ds = (k+1)**2*n
        ratio = Fraction(sigma*sigma, ds)
        if ratio > T:
            return output
        first = Fraction(mass*row["moments"][1]-(q+1)**2, threshold*q)
        g = max(Fraction(1), (k+1)**2/(1+Fraction((k+1)**2,4)*first))
        if k < len(row["moments"]):
            diff = mass*row["moments"][k]-sigma*sigma
            assert diff > 0
            g = max(g, Fraction(threshold*ds, diff))
        square_cost = Fraction((k+1)**2*scale**2, g)
        approx = isqrt(square_cost.numerator//square_cost.denominator)
        if approx**2*square_cost.denominator < square_cost.numerator:
            approx += 1
        approximate_bound = min([approx]+[costs[j]+costs[k+1-j] for j in range(1,k+1)])
        costs.append(approximate_bound)
        if angle_addition:
            g = max(g,Fraction((k+1)**2*scale**2,approximate_bound**2))
        output.append((n, ratio, g))
    raise AssertionError("prime-power termination bound")


def partition_estimator(rows, blocks, mass):
    singles = {r["q"]:options(r, mass=mass) for r in rows}
    envelope = {int(n):v for n,v in blocks["maximum_r4_divided_by_eight"].items()}
    shapes = blocks.get("shape_envelope")
    @lru_cache(None)
    def gain(block):
        if len(block) == 1:
            q,k = block[0]
            baseline = singles[q][k-1][2]
        else:
            baseline = Fraction(1)
        n = prod(q**k for q,k in block)
        if n not in envelope:
            return baseline
        factors = [[q**j for j in range(k+1)] for q,k in block]
        m = 0
        for exponents in product(*(range(k+1) for q,k in block)):
            d = prod(q**j for (q,k),j in zip(block,exponents))
            if shapes is None:
                count = envelope[d]
            else:
                shape = tuple(sorted((q,j) for (q,k),j in zip(block,exponents) if j))
                count = shapes[shape]
            m += (n//d)*count
        sigma = prod(sum(f) for f in factors)
        dn = n*prod((k+1)**2 for q,k in block)
        diff = mass*m-sigma*sigma
        assert diff > 0
        return max(baseline,Fraction((mass-1)*dn,diff))

    def estimate(history):
        factors = tuple(map(tuple,history))
        top = (1<<len(factors))-1
        gains = [Fraction(1)]
        subset_best = [Fraction(1)]
        for mask in range(1,top+1):
            block=tuple(factors[i] for i in range(len(factors)) if mask & (1<<i))
            g=gain(block)
            gains.append(g)
            best=g
            bits=mask
            while bits:
                bit=bits & -bits
                best=max(best,subset_best[mask^bit])
                bits-=bit
            subset_best.append(best)
        return max(g*subset_best[top^m] for m,g in enumerate(gains))
    return estimate


def bound(data, blocks=None, mass=1040, three_norm=3):
    T = (mass-1)**2
    rows = sorted(data["rows"], key=lambda row: row["q"])
    primes = [row["q"] for row in rows]
    moves = [options(row, blocks is not None, mass) for row in rows]
    minimum = data["cutoff"]+1
    estimate = partition_estimator(rows,blocks,mass) if blocks is not None else (lambda history: 1)
    # The three tables restrict the number of distinct selected primes over 3.
    # Report exact maxima over the certified upper envelopes, allowing a
    # continuous (integer-rounded) final large-prime product.
    maxima = [[0, 0] for _ in range(3)]
    witnesses = [[[], []] for _ in range(3)]
    visited = 0

    def walk(start, n, ratio, g1, g2, history, places3, used):
        nonlocal visited
        visited += 1
        e = ratio*max(g1*g2,estimate(history))
        if e>T:
            return
        r = 0
        while e*Fraction(minimum,4)**(r+1) <= T:
            r += 1
        tail = (4**r*T*e.denominator)//e.numerator if r else 0
        for k in range(places3,3):
            if n > maxima[k][0]:
                maxima[k][0] = n
                witnesses[k][0] = history.copy()
            if r and n*tail > maxima[k][1]:
                maxima[k][1] = n*tail
                witnesses[k][1] = [*history, ["tail",r,tail]]
        for i in range(start,len(rows)):
            if e*moves[i][0][1] > T:
                break
            same = i == start and used
            used_count, min_exponent = same if same else (0, 1)
            for exp, (power, extra, gain) in enumerate(moves[i][min_exponent-1:], min_exponent):
                if e*extra > T:
                    break
                hi,lo = sorted((g1,g2,gain),reverse=True)[:2]
                if ratio*extra*hi*lo > T:
                    continue
                count = used_count+1
                more = count < rows[i]["places"]
                history.append([primes[i],exp])
                walk(i if more else i+1, n*power, ratio*extra, hi, lo, history,
                     places3+(primes[i]==three_norm), (count,exp) if more else None)
                history.pop()
    walk(0,1,Fraction(1),Fraction(1),Fraction(1),[],0,None)
    return dict(visited=visited, maxima_by_number_of_allowed_primes_over_3=maxima,
                witnesses=witnesses)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--moments",type=Path,default=HERE/"moments.json")
    parser.add_argument("--output",type=Path,default=HERE/"tail.json")
    args = parser.parse_args()
    raw = args.moments.read_bytes()
    data = json.loads(raw)
    assert data["source_sha256"] == sha256((HERE/"moments.py").read_bytes()).hexdigest()
    bpath=HERE/"blocks.json"
    blocks=json.loads(bpath.read_bytes())
    for name,key in [("blocks.py","source_sha256"),("count.cpp","counter_sha256"),("moments.py","common_sha256")]:
        assert blocks[key] == sha256((HERE/name).read_bytes()).hexdigest()
    assert blocks["moments_sha256"] == sha256(raw).hexdigest()
    simple = bound(data)
    full = bound(data, blocks)
    assert simple["maxima_by_number_of_allowed_primes_over_3"] == [
        [148191875,45058104],[357118125,93710763],[818534925,93710763]]
    assert full["maxima_by_number_of_allowed_primes_over_3"] == [
        [6436343,18161752],[7555707,18161752],[13286025,18161752]]
    report = dict(single_prime_tail=simple, blocks_sha256=sha256(bpath.read_bytes()).hexdigest(), status="PASS", source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                  moments_sha256=sha256(raw).hexdigest(), tail=full)
    args.output.write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
    print(report["tail"])
