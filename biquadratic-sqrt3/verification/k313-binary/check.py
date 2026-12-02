"""Certify six-square compression for binary forms over Z[sqrt(3)] with small leading norm."""
from collections import Counter, deque
from functools import lru_cache
from hashlib import sha256
from itertools import product
import argparse
import importlib.util
import json
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "rational-leading" / "check.py"
HEIGHT = HERE.parent / "binary-gram-lengths" / "results.json"
spec = importlib.util.spec_from_file_location("rational_leading", OLD)
old = importlib.util.module_from_spec(spec)
spec.loader.exec_module(old)
ZERO = (0, 0)


def plus(x, y):
    return x[0]+y[0], x[1]+y[1]


def minus(x, y):
    return x[0]-y[0], x[1]-y[1]


def times(x, y):
    return x[0]*y[0]+3*x[1]*y[1], x[0]*y[1]+x[1]*y[0]


def norm(x):
    return x[0]*x[0]-3*x[1]*x[1]


def dot(x, y):
    a = b = 0
    for u, v in zip(x, y):
        c, d = times(u, v)
        a += c
        b += d
    return a,b


def positive_or_zero(x):
    return x == ZERO or (x[0] > 0 and norm(x) > 0)


def division(x, a):
    den = norm(a)
    numerator = times(x, (a[0], -a[1]))
    if any(value % den for value in numerator):
        return None
    return tuple(value//den for value in numerator)


def residue(x, a):
    den = norm(a)
    numerator = times(x, (a[0], -a[1]))
    h = tuple((2*k+den)//(2*den) for k in numerator)
    return minus(x, times(a, h))


def roots(a):
    rad = isqrt(a[0])
    return sorted(((i, j) for i in range(rad+1) for j in range(-rad, rad+1)
                   if (i or j>0) and i*i+3*j*j<=a[0]), key=lambda v:times(v,v))


def representations(a):
    options = [(u, times(u,u)) for u in roots(a)]

    def search(start, remaining, stack):
        if remaining == ZERO:
            yield tuple(stack)
            return
        for pos in range(start, len(options)):
            u, square = options[pos]
            if square[0] > remaining[0]:
                break
            rest = minus(remaining, square)
            if positive_or_zero(rest):
                yield from search(pos, rest, stack+[u])
    yield from search(0, a, [])


def residue_witnesses(a, column):
    # Each edge stores a lift, so a single breadth-first traversal finds the whole subgroup.
    generators = []
    for i,x in enumerate(column):
        for t in ((1,0),(-1,0),(0,1),(0,-1)):
            generators.append((times(x,t), i, t))
    origin = tuple(ZERO for x in column)
    queue = deque([ZERO])
    seen = {ZERO: origin}
    while queue:
        b = queue.popleft()
        y = seen[b]
        for step, i, t in generators:
            other = residue(plus(b,step),a)
            if other in seen:
                continue
            z = list(y)
            z[i] = plus(z[i],t)
            seen[other] = tuple(z)
            queue.append(other)
    return seen


def record(a, x, y, targets):
    assert dot(x,x)==a
    b = dot(x,y)
    c = dot(y,y)
    d = minus(times(a,c),times(b,b))
    assert positive_or_zero(d)
    b = residue(b,a)
    values = targets.setdefault(b,set())
    if any(positive_or_zero(minus(d,old_d)) for old_d in values):
        return
    values.difference_update([old_d for old_d in values if positive_or_zero(minus(old_d,d))])
    values.add(d)


def ideals(a, reps):
    candidates = set()
    for column in set(tuple(sorted(set(x))) for x in reps):
        candidates.update(residue_witnesses(a,column))
        if len(candidates)==norm(a):
            break
    return candidates


def column_models(reps):
    models = []
    for x in reps:
        if len(x)<=3:
            models.append((x,(1,)*len(x)))
        if len(x)==4:
            for t in sorted(set(x)):
                if x.count(t)>=2:
                    remaining=list(x)
                    remaining.remove(t)
                    remaining.remove(t)
                    models.append(((t,*remaining),(2,1,1)))
    return models


def expand(z,weights):
    return tuple(v for v,w in zip(z,weights) for _ in range(w))


def cover(a, models):
    targets = {}
    for x,weights in models:
        expanded=expand(x,weights)
        coeffs=tuple(times(t,(w,0)) for t,w in zip(x,weights))
        for y in residue_witnesses(a,coeffs).values():
            record(a,expanded,expand(y,weights),targets)
        # Short lifts shrink the finite range. No completeness uses this box.
        options = ((0,0),(1,0),(-1,0),(0,1),(0,-1),(1,1),(-1,-1),(1,-1),(-1,1),(2,0),(-2,0))
        for y in product(options, repeat=len(x)):
            record(a,expanded,expand(y,weights),targets)
    return targets


@lru_cache(maxsize=None)
def ball(bound):
    return sorted(((i,j) for i in range(-isqrt(bound),isqrt(bound)+1)
                   for j in range(-isqrt(bound//3),isqrt(bound//3)+1) if i*i+3*j*j<=bound),
                  key=lambda z:times(z,z)[0])


def extend_three(column,weights,b,c):
    # Solve the last dot product exactly, branching over at most two scalar balls.
    if not positive_or_zero(c):
        return None
    if len(column)==1:
        weight=(weights[0],0)
        y = division(b,times(column[0],weight))
        if y is not None and positive_or_zero(minus(c,times(weight,times(y,y)))):
            return (y,)
        return None
    for y in ball(c[0]):
        w_y=times((weights[0],0),y)
        tail = extend_three(column[1:],weights[1:],minus(b,times(column[0],w_y)),minus(c,times(w_y,y)))
        if tail is not None:
            return (y,)+tail
    return None


def nearby(numerator,denominator,span):
    den=norm(denominator)
    num=times(numerator,(denominator[0],-denominator[1]))
    i,j=((2*k+den)//(2*den) for k in num)
    return product(range(i-span,i+span+1),range(j-span,j+span+1))


@lru_cache(maxsize=None)
def two_squares(bound):
    squares={times(z,z) for z in ball(bound)}
    return {plus(u,v) for u in squares for v in squares if u[0]+v[0]<=bound}


def four_costs(a,b):
    values=set()
    for x in representations(a):
        if len(x)!=4:
            continue
        pivot=next((v for v in x if abs(norm(v))==1),None)
        if pivot is None:
            continue
        tail=list(x)
        tail.remove(pivot)
        for y in product(*(nearby(times(v,b),a,1) for v in tail)):
            first=division(minus(b,dot(tail,y)),pivot)
            assert first is not None
            values.add(plus(times(first,first),dot(y,y)))
    return sorted(values)


def smaller_head(a,b,c):
    # (h,1) and (1,h) are primitive; all norms below 324 are covered separately.
    for diag,other in ((a,c),(c,a)):
        for i,j in product(range(-2,3),repeat=2):
            h=(i,j)
            term=times(b,h)
            value=plus(plus(diag,plus(term,term)),times(other,times(h,h)))
            if 0<norm(value)<324:
                return True
    return False


def third_tail(a,missing):
    # x=(1,r,1+r,4+2r) is orthogonal to v=(1,1,-1,0).
    # y=(s,t,s+t,u) has x.y=epsilon*s+(1+2r)*t+2epsilon*u.
    x=((1,0),(0,1),(1,1),(4,2))
    assert dot(x,x)==a
    report=Counter()
    all_tables=[]
    for b in missing:
        assert sum(b)%2==1 and b[0]%3
        bs=times(b,b)
        costs=four_costs(a,b)
        cones=[set() for _ in range(3)]
        for t in nearby(times(x[1],b),a,2):
            for u in nearby(times(x[3],b),a,2):
                s=times((2,-1),minus(minus(b,times((1,2),t)),times((4,2),u)))
                y=(s,t,plus(s,t),u)
                assert dot(x,y)==b
                cy=dot(y,y)
                d0=minus(times(a,cy),bs)
                for k,values in enumerate(cones):
                    if k==cy[0]%3 or any(positive_or_zero(minus(d0,old_d)) for old_d in values):
                        continue
                    values.difference_update([old_d for old_d in values if positive_or_zero(minus(old_d,d0))])
                    values.add(d0)
        for k,values in enumerate(cones):
            assert values
            all_tables.append([b,k,sorted(values)])
            radius=8*min(d[0]+2*abs(d[1]) for d in values)
            for c,d in small_diagonals(a,bs,radius):
                if c[0]%3!=k or any(positive_or_zero(minus(d,old_d)) for old_d in values):
                    continue
                if smaller_head(a,b,c):
                    status="smaller_head"
                else:
                    tail=two_squares(1<<c[0].bit_length())
                    if any(minus(c,cy) in tail for cy in costs if cy[0]<=c[0]):
                        status="four_plus_two"
                    else:
                        status=old.certificate(a,b,c,30)
                assert status!="seven",(a,b,c)
                report[status]+=1
    return dict(residues=len(missing),determinant_cones=len(all_tables),finite_complement=dict(report),
                cone_sha256=sha256(json.dumps(all_tables,separators=(",",":")).encode()).hexdigest())


def small_diagonals(a,bs,radius):
    den = norm(a)
    centre = times(bs,(a[0],-a[1]))
    # For D=(d,f), the two numerators of D/A are a0*d-3*a1*f
    # and a0*f-a1*d; |f|<=d/2.  C has even radical coefficient.
    real_max = (2*centre[0]+(2*a[0]+3*a[1])*radius)//(2*den)
    imag_low = (2*centre[1]-(a[0]+2*a[1])*radius)//(4*den)
    imag_high = (2*centre[1]+(a[0]+2*a[1])*radius)//(4*den)
    for c0 in range(real_max+1):
        for e in range(imag_low,imag_high+1):
            c = c0,2*e
            delta = minus(times(a,c),bs)
            if 2*abs(delta[1])<=delta[0]<=radius:
                yield c,delta


def check_head(a):
    reps = list(representations(a))
    all_residues = ideals(a,reps)
    models=column_models(reps)
    targets = cover(a,models)
    assert set(targets)<=all_residues
    missing = sorted(all_residues-set(targets))
    counts = Counter()
    max_d_by_search = 0
    for b, cones in sorted(targets.items()):
        # d >= 2 |f| implies d+-f sqrt(3) >= (1-sqrt(3)/2)d > d/8.
        # Each cone D0 is bounded above in both embeddings by D0_r+2|D0_s|.
        radius = 8*min(d[0]+2*abs(d[1]) for d in cones)
        max_d_by_search = max(max_d_by_search,radius)
        bs = times(b,b)
        for c,delta in small_diagonals(a,bs,radius):
            if any(positive_or_zero(minus(delta,old_d)) for old_d in cones):
                continue
            if a[0]+c[0]<=30:
                status="height"
            else:
                found=False
                for x,weights in models:
                    y = extend_three(x,weights,b,c)
                    if y is not None:
                        record(a,expand(x,weights),expand(y,weights),targets)
                        found=True
                        break
                status="extra_cone" if found else old.certificate(a,b,c,30)
            counts[status] += 1
            if status == "seven":
                raise AssertionError((a,b,c))
    table = [[*b,sorted(list(d) for d in cones)] for b,cones in sorted(targets.items())]
    supplement=third_tail(a,missing) if a==(36,18) else {}
    return dict(A=a,norm=norm(a),first_columns=len(reps),models=len(models),
                possible_residues=len(all_residues),cone_residues=len(targets),missing_residues=missing,
                third_tail=supplement,
                max_real_d=max_d_by_search,finite_complement=dict(counts),
                cone_sha256=sha256(json.dumps(table,separators=(",",":")).encode()).hexdigest())


def dyadic_witnesses():
    representatives=list(product(range(8),repeat=2))
    def square(z):
        return tuple(t%8 for t in times(z,z))
    small_squares={square(z):z for z in reversed(representatives)}
    unit_squares={square(z):z for z in reversed(representatives) if sum(z)%2}
    witnesses={}
    for (s,x),(t,y),(u,z) in product(unit_squares.items(),small_squares.items(),small_squares.items()):
        pair=tuple(v%8 for v in plus(plus(s,t),times((2,0),u)))
        witnesses.setdefault(pair,[x,y,z])
    expected={(i,j) for i in range(8) for j in range(0,8,2) if i%2 or j%4==0}
    assert set(witnesses)==expected
    # epsilon^4=97+56 sqrt(3), which is below 194 and (4/9)*437.
    assert 97**2>3*56**2 and (4*437-9*97)**2>3*(9*56)**2
    return [[*a,*x] for a,x in sorted(witnesses.items())]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit",type=int,default=500)
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    prev=json.loads(HEIGHT.read_text(encoding="utf-8"))
    assert prev["weight_bound"]==30 and max(map(int,prev["length_counts"]))<=6
    heads=[(a,b) for a in range(1,isqrt(4*args.limit)+1)
           for b in range(2,a//2+1,2) if norm((a,b))<=args.limit]
    rows=[]
    for a in heads:
        row=check_head(a)
        rows.append(row)
        print(row,flush=True)
    complete=all(not r["missing_residues"] or r["third_tail"].get("residues")==len(r["missing_residues"])
                 for r in rows)
    result=dict(status="PASS" if complete else "PARTIAL",leading_norm=args.limit,dyadic_mod8=dyadic_witnesses(),
                checker_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                prior_checker_sha256=sha256(OLD.read_bytes()).hexdigest(),
                height_input_sha256=sha256(HEIGHT.read_bytes()).hexdigest(),heads=rows)
    if args.output:
        args.output.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
