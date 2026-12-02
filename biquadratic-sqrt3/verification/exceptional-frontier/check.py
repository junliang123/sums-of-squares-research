"""Rational half-space certificate for six biquadratic trace-reduction bounds."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import gcd, isqrt
from functools import reduce
from pathlib import Path
import json


FIELDS = ((3, 7), (3, 10), (3, 11), (3, 13), (3, 14), (6, 14))


def primitive(row):
    divisor = reduce(gcd, row)
    return tuple(x // divisor for x in row)


def dot(left, right):
    return sum(a*b for a, b in zip(left, right))


def norm_parts(m, s, point):
    g = gcd(m, s)
    t = m*s // g**2
    a, b, c, d = point
    return a*a + m*b*b - s*c*c - t*d*d, 2*(a*b - (s//g)*c*d)


def unit_planes(m, s, trace_limit):
    """Use only norm ±1 elements whose characteristic polynomials are integral."""
    g = gcd(m, s)
    t = m*s // g**2
    rad = (1, m, s, t)
    limits = [isqrt(trace_limit // v) for v in rad]
    ranges = [range(-maximum, maximum+1) for maximum in limits]
    ranges[0] = range(limits[0]+1)
    seeds = set()
    for a, b, c, d in product(*ranges):
        v = (a, b, c, d)
        h = sum(u*u*r for u, r in zip(v, rad))
        if h > trace_limit or h <= 4:
            continue
        p, q = norm_parts(m, s, v)
        if abs(p*p - m*q*q) != 16:
            continue
        if (4*a*a-h) % 2 or (a*p-m*b*q) % 2:
            continue
        seeds.add(v)
    # The three quadratic Pell units and their conjugates guarantee three
    # independent log directions even when an individual unit is quite large.
    for axis, radical in enumerate(rad[1:], start=1):
        for y in range(1,1000):
            for n in (-4,4):
                square = radical*y*y+n
                if square < 0:
                    continue
                x = isqrt(square)
                if x*x != square:
                    continue
                for sign in (-1,1):
                    w = [x,0,0,0]
                    w[axis] = sign*y
                    seeds.add(tuple(w))
                break
            else:
                continue
            break
    def multiply(left, right):
        a,b,c,d = left
        h,i,j,k = right
        vals = (a*h+m*b*i+s*c*j+t*d*k,
                a*i+b*h+(s//g)*(c*k+d*j),
                a*j+c*h+(m//g)*(b*k+d*i),
                a*k+d*h+g*(b*j+c*i))
        assert all(z % 2 == 0 for z in vals)
        v = tuple(z//2 for z in vals)
        return tuple(-u for u in v) if next(u for u in v if u) < 0 else v
    products = {(2,0,0,0)}
    for _ in range(3):
        products |= {multiply(v,w) for v in products for w in seeds}
    candidates = {}
    for v in sorted(products):
        a,b,c,d = v
        h = sum(u*u*r for u,r in zip(v,rad))
        if h <= 4:
            continue
        p,q = norm_parts(m,s,v)
        assert abs(p*p-m*q*q) == 16 and (4*a*a-h)%2 == (a*p-m*b*q)%2 == 0
        row = primitive((h-4, 2*m*(a*b+(s//g)*c*d),
                         2*s*(a*c+(m//g)*b*d), 2*t*(a*d+g*b*c)))
        candidates.setdefault(row, (h, v))
    return sorted((h, row, v) for row, (h, v) in candidates.items())


def test_polytope(rows):
    """Clip [-1,1]^3; homogeneous points (z,b,c,d) have z positive."""
    walls = []
    for axis in range(3):
        for sign in (-1, 1):
            row = [1, 0, 0, 0]
            row[axis+1] = sign
            walls.append(tuple(row))
    vertices = {}
    for corner in product((-1, 1), repeat=3):
        v = (1, *corner)
        vertices[v] = {i for i, row in enumerate(walls) if dot(row, v) == 0}
    for row in rows:
        values = {v: dot(row, v) for v in vertices}
        minus = [v for v, value in values.items() if value < 0]
        if not minus:
            continue
        plus = [v for v, value in values.items() if value > 0]
        assert plus  # The origin (affine coordinates zero) is strictly feasible.
        index = len(walls)
        walls.append(row)
        new_vertices = {}
        for u in minus:
            for v in plus:
                common = vertices[u] & vertices[v]
                if len(common) < 2:
                    continue
                point = primitive(tuple(values[v]*a-values[u]*b for a, b in zip(u, v)))
                new_vertices[point] = common | {index}
        for v in minus:
            del vertices[v]
        for v, active in vertices.items():
            if values[v] == 0:
                active.add(index)
        vertices.update(new_vertices)
    return walls, vertices


def det3(row1, row2, row3):
    a,b,c = row1
    d,e,f = row2
    g,h,i = row3
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


def exact_vertices(walls):
    """Independent enumeration of all feasible triple-plane intersections."""
    result = set()
    for triple in combinations(walls, 3):
        cofactors = []
        for j in range(4):
            minor = [row[:j]+row[j+1:] for row in triple]
            cofactors.append((-1)**j * det3(*minor))
        if cofactors[0] == 0:
            continue
        v = primitive(cofactors)
        if v[0] < 0:
            v = tuple(-x for x in v)
        if all(dot(row, v) >= 0 for row in walls):
            result.add(v)
    return result


def strictly_positive(m, s, v):
    """All four conjugates of a+b sqrt(m)+c sqrt(s)+d sqrt(t) are positive."""
    a,b,_,_ = v
    p,q = norm_parts(m, s, v)
    return a > 0 and a*a > m*b*b and p > 0 and p*p > m*q*q


def check_all_units_at_vertex(m, s, vertex):
    """Test all units able to improve the trace at a given ray."""
    a,b,c,d = vertex
    g = gcd(m,s)
    t = m*s//g**2
    matrix = [[a,m*b,s*c,t*d],
              [m*b,m*a,t*g*d,(m//g)*s*c],
              [s*c,t*g*d,s*a,(s//g)*m*b],
              [t*d,(m//g)*s*c,(s//g)*m*b,t*a]]
    lower = [[Fraction(int(i==j)) for j in range(4)] for i in range(4)]
    diagonal = []
    for i in range(4):
        pivot = matrix[i][i]-sum(lower[i][k]**2*diagonal[k] for k in range(i))
        assert pivot > 0
        diagonal.append(Fraction(pivot))
        for j in range(i+1,4):
            correction = sum(lower[j][k]*lower[i][k]*diagonal[k] for k in range(i))
            lower[j][i] = (matrix[j][i]-correction)/diagonal[i]
    points = 0
    units = []
    coords = [0]*4
    def visit(i, remaining):
        nonlocal points
        if i < 0:
            points += 1
            A,B,C,D = coords
            p,q = norm_parts(m,s,coords)
            h = A*A+m*B*B+s*C*C+t*D*D
            if (abs(p*p-m*q*q) == 256 and (4*A*A-h)%8 == 0
                    and (A*p-m*B*q)%16 == 0):
                value = sum(coords[k]*dot(matrix[k],coords) for k in range(4))
                assert value == 16*a-remaining
                units.append((value,tuple(coords)))
            return
        center = -sum((lower[j][i]*coords[j] for j in range(i+1,4)),Fraction(0))
        radius = isqrt(remaining//diagonal[i])+2
        base = center.numerator//center.denominator
        for n in range(base-radius,base+radius+1):
            rest = remaining-diagonal[i]*(n-center)**2
            if rest >= 0:
                coords[i]=n
                visit(i-1,rest)
    visit(3,Fraction(16*a))
    minimum, root = min(units)
    assert minimum == 16*a, (m,s,root,minimum,16*a)
    return {"quarter_lattice_points_in_ellipsoid":points, "units_in_ellipsoid":len(units),
            "minimum_scaled_trace":minimum}


def solve(m, s, limit):
    candidates = unit_planes(m, s, limit)
    walls, vertices = test_polytope([r for _, r, _ in candidates])
    facets = [r for i, r in enumerate(walls)
              if sum(i in active for active in vertices.values()) >= 3]
    # Include the original bounding cube. This makes boundedness immediate even
    # if the incremental construction accidentally reported too few facets.
    checked_walls = list(dict.fromkeys(walls[:6]+facets))
    certified = exact_vertices(checked_walls)
    assert certified == set(vertices)
    assert all(strictly_positive(m, s, v) for v in certified), (m, s, limit)
    norms = {}
    for v in certified:
        p,q = norm_parts(m,s,v)
        norms[v] = Fraction(p*p-m*q*q, v[0]**4)
    v = min(sorted(certified), key=norms.get)
    minimum = norms[v]
    bound = (1000**4 * minimum) // 4**4
    trace_step = 4 if (m,s) in ((3,10),(3,14)) else 2
    next_trace_threshold = Fraction((1000+trace_step)**4, 4**4)*minimum
    integer_cutoff = (next_trace_threshold.numerator-1)//next_trace_threshold.denominator
    witnesses = {row: root for _,row,root in candidates}
    checks = {w:check_all_units_at_vertex(m,s,w) for w in certified}
    return {"field":[m,s], "trace_limit_for_unit_search":limit,
            "certifying_unit_numerators":[witnesses[r] for r in facets if r in witnesses],
            "vertices":len(certified), "minimum_vertex":v, "minimum_norm":str(minimum),
            "norm_cutoff":bound, "trace_divisor":trace_step,
            "integer_trace_norm_cutoff":integer_cutoff, "extremal_unit_check":checks[v],
            "quarter_lattice_points_checked_over_all_vertices":
                sum(entry["quarter_lattice_points_in_ellipsoid"] for entry in checks.values())}


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trace-limit", type=int, default=150)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    fields = [solve(*field, args.trace_limit) for field in FIELDS]
    result = {"status": "PASS", "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
              "fields": fields}
    output = json.dumps(result, indent=2)
    if args.output:
        args.output.write_text(output + "\n", encoding="utf-8")
    else:
        print(output)
