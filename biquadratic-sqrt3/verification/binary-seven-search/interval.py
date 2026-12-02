"""Exhaust all members of a specified two-embedding spectral window above minimum 500."""

from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import product
from math import isqrt
from pathlib import Path
import json
import templates

HERE=Path(__file__).resolve().parent


def spectral_window(f):
    a,h,u,v,c,e=f
    a,c=a-23,c-23
    if a<=0 or a*a<=12*h*h:
        return False
    d=a*c+12*h*e-u*u-3*v*v
    b=a*e+c*h-u*v
    return d>0 and d*d>12*b*b


@lru_cache(None)
def blocks(a,c,index):
    # Enumerate columns of P with the required squared lengths. Mod 4
    # changes of P affect either diagonal of Q by 0 mod 8, and each
    # off-diagonal entry by 0 mod 4, so det M is unchanged mod 8.
    case=templates.TEMPLATES[index] if index>=0 else None
    bound1,bound2=isqrt(a//3),isqrt(c//3)
    vectors=[]
    for bound,maximum,offset in ((bound1,a,0),(bound2,c,1)):
        column=[]
        for i,j in product(range(-bound,bound+1),repeat=2):
            if case and ((i-case[offset])%4 or (j-case[2+offset])%4):
                continue
            n=i*i+j*j
            if n and 3*n<maximum:
                column.append((i,j,n))
        vectors.append(column)
    result={}
    for i,j,x in vectors[0]:
        for k,l,y in vectors[1]:
            z=i*k+j*l
            d=x*y-z*z
            if d>0:
                result.setdefault((x,y,z,d),(i,k,j,l))
    return list(result.items())


def three_square(n):
    while n%4==0:
        n//=4
    return n%8!=7


def find_lift(f):
    for idx in [*range(len(templates.TEMPLATES)),-1]:
        case=templates.TEMPLATES[idx] if idx>=0 else None
        g=templates.shear(f) if case and case[-1] else f
        a,h,u,v,c,e=g
        if case and templates.determinant(g,templates.parameters(case))%8 not in templates.GOOD:
            continue
        for (x,y,z,det_q),p in blocks(a,c,idx):
            radius=isqrt(x*(c-3*y))
            other=isqrt(y*(a-3*x))
            lo=max(-radius,v-other)
            hi=min(radius,v+other)
            if case:
                lo+=(case[4]-lo)%4
            for t in range(lo,hi+1,4 if case else 1):
                j=v-t
                if (a-3*x)*det_q-y*h*h+2*z*h*j-x*j*j<=0:
                    continue
                determinant=templates.determinant(g,(x,y,z,t))
                if determinant<=0:
                    continue
                if case:
                    assert determinant%8 in templates.GOOD
                if three_square(determinant):
                    return idx,p,t,determinant
    return None


def run():
    counts=Counter()
    digest=sha256()
    remaining=[]
    tested=0
    for a,c,h,e,u,v in product(range(30,39),range(30,39),(-2,-1,1,2),(-2,-1,1,2),
                                range(-4,5),range(-2,3)):
        f=a,h,u,v,c,e
        if not spectral_window(f):
            continue
        tested+=1
        answer=find_lift(f)
        if answer is None:
            remaining.append(f)
            continue
        idx,p,t,d=answer
        counts[str(idx) if idx>=0 else "other_square_block"]+=1
        digest.update((json.dumps([f,idx,p,t,d],separators=(",",":"))+"\n").encode("ascii"))
    assert tested and not remaining
    return {"status":"PASS","source_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
            "template_source_sha256":sha256((HERE/"templates.py").read_bytes()).hexdigest(),
            "raw_box":9**2*4**2*9*5,"tested":tested,"lower_minimum_strict":529,
            "first_success_counts_zero_based":dict(counts),"remaining":len(remaining),
            "positive_lift_certificate_records_sha256":digest.hexdigest()}


if __name__=="__main__":
    d=run()
    (HERE/"interval-results.json").write_text(json.dumps(d,indent=2)+"\n",encoding="utf8")
    print(d)
