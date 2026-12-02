"""Dyadic primitive densities for four squares over the six exceptional fields."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import gcd, prod
from pathlib import Path


def square_table(polynomial, unramified_degree):
    # Basis pi^j or pi^j * omega^k with omega^2=omega+1, k=0,1.
    e = len(polynomial)
    f = unramified_degree
    moduli = [8]*f + [4]*((e-1)*f)
    elements = list(product(*(range(m) for m in moduli)))
    roots = Counter()
    nonprimitive_roots = Counter()
    for v in elements:
        coefficients = [[0]*(2*f-1) for _ in range(2*e-1)]
        for i, a in enumerate(v):
            for j, b in enumerate(v):
                coefficients[i//f+j//f][i%f+j%f] += a*b
        if f == 2:
            for row in coefficients:
                row[0] += row[2]
                row[1] += row[2]
        for power in range(2*e-2,e-1,-1):
            for j, value in enumerate(polynomial):
                for k in range(f):
                    coefficients[power-e+j][k] -= value*coefficients[power][k]
        result = tuple(coefficients[i//f][i%f]%m for i,m in enumerate(moduli))
        roots[result] += 1
        if all(a%2 == 0 for a in v[:f]):
            nonprimitive_roots[result] += 1
    return elements,moduli,roots,nonprimitive_roots


def convolve(a,b,moduli):
    result = Counter()
    for x, nx in a.items():
        for y, ny in b.items():
            z = tuple((xi+yi)%m for xi,yi,m in zip(x,y,moduli))
            result[z] += nx*ny
    return result


def check_type(polynomial, f):
    elements,moduli,roots,nonunits = square_table(polynomial,f)
    e = len(polynomial)
    pairs = convolve(roots,roots,moduli)
    nonunit_pairs = convolve(nonunits,nonunits,moduli)
    fours = convolve(pairs,pairs,moduli)
    nonunit_fours = convolve(nonunit_pairs,nonunit_pairs,moduli)
    order = len(elements)
    assert sum(fours.values()) == order**4
    assert sum(nonunit_fours.values()) == (order//2**f)**4
    allowed = {tuple(x%2 for x in v) for v in roots}
    counts = Counter()
    unit_densities = set()
    for alpha in elements:
        primitive = fours[alpha]-nonunit_fours[alpha]
        if tuple(x%2 for x in alpha) not in allowed:
            assert primitive == fours[alpha] == 0
            continue
        assert primitive > 0
        density = Fraction(primitive,order**3)
        counts[density] += 1
        if any(x%2 for x in alpha[:f]):
            assert nonunit_fours[alpha] == 0
            unit_densities.add(density)
    assert len(unit_densities) == 1
    return {"e":e,"f":f,"polynomial_without_monic_term":polynomial,
            "residue_ring_size":order,"allowed_residues":sum(counts.values()),
            "primitive_density_distribution":{str(d):counts[d] for d in sorted(counts)},
            "primitive_density_lower_bound":str(min(counts)),
            "unit_target_density":str(unit_densities.pop())}


def kronecker(discriminant, denominator):
    if gcd(discriminant, denominator) != 1:
        return 0
    sign = 1
    while denominator%2 == 0:
        denominator //= 2
        if discriminant%8 in (3,5):
            sign = -sign
    a = discriminant%denominator
    while a:
        while a%2 == 0:
            a //= 2
            if denominator%8 in (3,5):
                sign = -sign
        if a%4 == denominator%4 == 3:
            sign = -sign
        a,denominator = denominator%a,a
    assert denominator == 1
    return sign


def genus_lower_bound(m,s,dyadic):
    radicands = (m,s,m*s//gcd(m,s)**2)
    values = []
    for rad in radicands:
        disc = rad if rad%4 == 1 else 4*rad
        chi = [kronecker(disc,k) for k in range(1,disc+1)]
        assert sum(chi) == sum(k*c for k,c in enumerate(chi,1)) == 0
        values.append(-Fraction(sum(k*k*c for k,c in enumerate(chi,1)),2*disc))
    zeta = -prod(values)/12
    q = 2**dyadic["f"]
    places = 4//(dyadic["e"]*dyadic["f"])
    euler = 1-Fraction(1,q*q)
    assert (Fraction(dyadic["primitive_density_lower_bound"])/euler)**places == 4
    unit_factor = (Fraction(dyadic["unit_target_density"])/euler)**places
    return {"field":[m,s],"quadratic_L_at_minus_one":list(map(str,values)),
            "zeta_at_minus_one":str(zeta),"genus_lower_coefficient":str(1/(4*zeta)),
            "odd_target_sigma_coefficient":str(unit_factor/(16*zeta))}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    results = {"K_3_7_and_K_3_13":check_type([-2,-2],2),
               "K_3_11_each_of_two_places":check_type([-2,-2],1),
               "K_3_10_and_K_3_14":check_type([6,-36,-14,4],1),
               "K_6_14":check_type([-6,0],2)}
    local_models = ((3,7,"K_3_7_and_K_3_13"),(3,10,"K_3_10_and_K_3_14"),
                    (3,11,"K_3_11_each_of_two_places"),(3,13,"K_3_7_and_K_3_13"),
                    (3,14,"K_3_10_and_K_3_14"),(6,14,"K_6_14"))
    report = {"status":"PASS","script_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
              "dyadic_types":results,
              "genus_lower_bounds":[genus_lower_bound(m,s,results[model])
                                    for m,s,model in local_models]}
    output = json.dumps(report,indent=2)
    if args.output:
        args.output.write_text(output+"\n",encoding="utf-8")
    else:
        print(output)
