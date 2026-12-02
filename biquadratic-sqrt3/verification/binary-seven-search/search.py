"""Exact rank-four lift test and a deliberately obstructed seven-row starting sample."""

from collections import Counter
from functools import reduce
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations, product
from math import gcd, isqrt, prod
from pathlib import Path
from random import Random
import json

HERE = Path(__file__).resolve().parent
REFERENCE = HERE.parent/"rational-leading"/"check.py"


def det3(rows):
    (a,b,c),(d,e,f),(g,h,i) = rows
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


def minor3(m,i,j):
    return det3([[v for c,v in enumerate(row) if c!=j] for r,row in enumerate(m) if r!=i])


def leading(m):
    a=m[0][0]
    b=a*m[1][1]-m[0][1]**2
    c=minor3(m,3,3)
    det=sum((-1)**i*m[0][i]*minor3(m,0,i) for i in range(4))
    return 1,a,b,c,det


def odd_primes(n):
    n=abs(n)
    while n%2==0 and n:
        n//=2
    p=3
    while p*p<=n:
        if n%p==0:
            yield p
            while n%p==0:
                n//=p
        p+=2
    if n>1:
        yield n


def strip(x,p):
    assert x!=0
    v=0
    while x%p==0:
        x//=p
        v+=1
    return v,x


def hilbert(x,y,p):
    a,u=strip(x,p)
    b,v=strip(y,p)
    if p==2:
        exponent=(u-1)//2*((v-1)//2)+a*((v*v-1)//8)+b*((u*u-1)//8)
    else:
        exponent=a*b*((p-1)//2)
        exponent+=b*(pow(u%p,(p-1)//2,p)!=1)+a*(pow(v%p,(p-1)//2,p)!=1)
    return -1 if exponent%2 else 1


def local_square(x,p):
    a,u=strip(x,p)
    if a%2:
        return False
    return u%8==1 if p==2 else pow(u%p,(p-1)//2,p)==1


def test_lift(m):
    # This function classifies positive definite rank-four lifts. The caller
    # handles the positive semidefinite boundary when full enumeration is needed.
    head=leading(m)
    if min(head)<=0:
        return "not_pd",None
    det=head[-1]
    adj_divisor=reduce(gcd,(minor3(m,i,j) for i in range(4) for j in range(i+1)))
    diagonal=[head[i]*head[i+1] for i in range(4)]
    for p in [2,*odd_primes(adj_divisor)]:
        if local_square(-det,p):
            hasse=prod(hilbert(x,y,p) for x,y in combinations(diagonal,2))
            if hasse!=hilbert(det,-1,p):
                return "obstructed",p
    return "six",None


def projected(m):
    return (m[0][0]+3*m[1][1], m[0][1],
            m[0][2]+3*m[1][3], m[0][3]+m[1][2],
            m[2][2]+3*m[3][3], m[2][3])


def build_lift(form,parameters):
    a,h,u,v,c,e=form
    x,y,z,t=parameters
    return ((a-3*x,h,u-3*z,v-t),(h,x,t,z),(u-3*z,t,c-3*y,e),(v-t,z,e,y))


def pullback(weights,t):
    return tuple(tuple(sum(w*row[i]*row[j] for w,row in zip(weights,t)) for j in range(4))
                 for i in range(4))


def direct_tests():
    spec=spec_from_file_location("integer_six_embedding",REFERENCE)
    old=module_from_spec(spec)
    spec.loader.exec_module(old)
    # Full six-integer-column DFS, independent of Hilbert symbols.
    tests=[]
    for weights in [(1,1,1,k) for k in range(1,18)]+[(1,2,3,3),(1,2,5,10),(1,3,7,7)]:
        tests.append(tuple(tuple(weights[i] if i==j else 0 for j in range(4)) for i in range(4)))
    rng=Random(354051)
    while len(tests)<150:
        n=[rng.randrange(1,5) for _ in range(4)]
        m=[[0]*4 for _ in range(4)]
        for i in range(4):
            m[i][i]=n[i]
            for j in range(i):
                m[i][j]=m[j][i]=rng.randrange(-2,3)
        if min(leading(m))>0:
            tests.append(m)
    counts=Counter()
    for m in tests:
        status,p=test_lift(m)
        assert old.six_embedding(m)==(status=="six")
        counts[str(p) if p else status]+=1
    return dict(counts)


def count_search():
    # Each seed is rationally obstructed. Since rank-four forms embed in I7
    # by Ko, every projected binary target is known to admit seven summands.
    seeds=((1,1,1,7),(1,1,1,15),(1,1,1,23),(1,2,3,3),(1,2,5,10),(1,3,7,7))
    rng=Random(607518)
    offsets=sorted((v for v in product((0,-1,1),repeat=4) if any(v)),key=lambda v:sum(map(abs,v)))
    hist=Counter()
    seed_primes=Counter()
    summary=[]
    certificates=sha256()
    witnessed=set()
    duplicates=0
    rejected=0
    unique_no_nearby=[]
    minimum_lower_bound=None
    for shape in ("all_columns_large","two_columns_large"):
        for weights in seeds:
            attempts=0
            while attempts<512:
                k=rng.randrange(8,15) if shape=="all_columns_large" else rng.randrange(14,21)
                scale=(k,k,k,k) if shape=="all_columns_large" else (k,1,k,1)
                t=tuple(tuple(rng.randrange(-1,2)+(scale[i] if i==j else 0) for j in range(4)) for i in range(4))
                m=pullback(weights,t)
                if min(leading(m))<=0:
                    rejected+=1
                    continue
                form=projected(m)
                if form in witnessed:
                    duplicates+=1
                    continue
                witnessed.add(form)
                attempts+=1
                status,p=test_lift(m)
                assert status=="obstructed"
                seed_primes[str(p)]+=1
                bound=(16*(k-4)**4 if shape=="all_columns_large" else (k-8)**4)
                assert bound>500
                minimum_lower_bound=bound if minimum_lower_bound is None else min(minimum_lower_bound,bound)
                params=(m[1][1],m[3][3],m[1][3],m[1][2])
                a,h,u,v,c,e=form
                center=(round_sixth(a),round_sixth(c),round_sixth(u),v//2)
                trials=[("near_seed",tuple(x+d for x,d in zip(params,shift))) for shift in offsets]
                trials.append(("center",center))
                trials.extend(("near_center",tuple(x+d for x,d in zip(center,shift))) for shift in offsets)
                for index,(where,z) in enumerate(trials,1):
                    lift=build_lift(form,z)
                    assert projected(lift)==form
                    if test_lift(lift)[0]=="six":
                        hist[where]+=1
                        row=(shape,weights,k,t,form,bound,params,p,z,leading(lift)[-1],index)
                        certificates.update((json.dumps(row,separators=(",",":"))+"\n").encode("ascii"))
                        if not summary or index>summary[-1]["trials"]:
                            summary.append(dict(shape=shape,seed=weights,k=k,T=t,form=form,
                                                minimum_lower_bound=bound,starting_prime=p,alternate=z,trials=index))
                        break
                else:
                    unique_no_nearby.append((form,params,k))
    assert not unique_no_nearby
    return dict(tested_forms=len(witnessed),minimum_over_certified_lower_bounds=minimum_lower_bound,
                rejected_singular=rejected,duplicates_discarded=duplicates,
                original_obstruction_prime_counts=dict(seed_primes),six_square_method_counts=dict(hist),
                remaining=len(unique_no_nearby),record_hardest_examples=summary,
                all_ordered_certificate_records_sha256=certificates.hexdigest())


def round_sixth(n):
    return (n+3)//6


def parametric_check():
    count=0
    for n in range(7,64,8):
        for k in range(3,32,2):
            for m in range(-k*k,k*k+1,2):
                if not m%2 or 2*abs(m)+1>=k*k:
                    continue
                k2=k*k
                vals=[(k2-1+2*sign*m)*(n*k2-1) for sign in (-1,1)]
                assert all(strip(value,2)[0]==2 for value in vals)
                assert vals[0]//4%8!=vals[1]//4%8
                assert any(value//4%8!=7 for value in vals)
                count+=1
    assert count>0
    return count


def run():
    assert __debug__
    return dict(status="PASS",source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                reference_embedding_source_sha256=sha256(REFERENCE.read_bytes()).hexdigest(),
                direct_six_column_comparison=direct_tests(),search=count_search(),
                parametric_checks=parametric_check())


if __name__=="__main__":
    result=run()
    (HERE/"results.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")
    print(result["direct_six_column_comparison"],result["search"])
