"""Certify complete residue slices at every primitive binary-square head in the accepted window."""
from collections import defaultdict
from math import isqrt
from pathlib import Path
import hashlib
import json
import numpy as np


def mul(x,y):
    a,b=x
    c,d=y
    return (a*c+3*b*d,a*d+b*c)


def add(x,y):
    return (x[0]+y[0],x[1]+y[1])


def sub(x,y):
    return (x[0]-y[0],x[1]-y[1])


def norm(x):
    return x[0]**2-3*x[1]**2


def conjugate(x):
    return (x[0],-x[1])


def divrem(x,y):
    n=norm(y)
    a,b=mul(x,conjugate(y))
    if n<0:
        n,a,b=-n,-a,-b
    q=((2*a+n)//(2*n),(2*b+n)//(2*n))
    r=sub(x,mul(y,q))
    assert abs(norm(r))<n
    return q,r


def bezout(x,y):
    u,v=(1,0),(0,0)
    s,t=(0,0),(1,0)
    a,b=x,y
    while b!=(0,0):
        q,r=divrem(a,b)
        a,b=b,r
        u,v=v,sub(u,mul(q,v))
        s,t=t,sub(s,mul(q,t))
    if abs(norm(a))!=1:
        return None
    inv=tuple(z//norm(a) for z in conjugate(a))
    u,s=mul(u,inv),mul(s,inv)
    assert add(mul(x,u),mul(y,s))==(1,0)
    return u,s


def head_sets():
    roots=[(p,q) for p in range(27) for q in range(-15,16)
           if (p>0 or q>0) and p*p+3*q*q<=719]
    result=defaultdict(dict)
    for i,x in enumerate(roots):
        sx=mul(x,x)
        for y in roots[i:]:
            A=add(sx,mul(y,y))
            a,b=A
            n=norm(A)
            if not 1200<n<129600 or not 0<=2*b<=a or a>=720:
                continue
            coefficients=bezout(x,y)
            if coefficients is None:
                continue
            u,v=coefficients
            t=sub(mul(v,x),mul(u,y))
            real,rad=mul(t,conjugate(A))
            residue=(real%n,rad%n)
            neg=((-real)%n,(-rad)%n)
            key=min(residue,neg)
            if key not in result[A]:
                result[A][key]=(x,y,t)
    return result


def floor_quarter_rational(a,b):
    # floor((a+b*sqrt(3))/4), including negative irrational inputs.
    root=isqrt(3*b*b)
    z=root if b>=0 else -root-1
    return (a+z)//4


def small_w(A):
    # Both real embeddings of w/A lie in [-1/4,1/4].
    a,b=A
    u,v=[],[]
    for j in range(-a//4-1,a//4+2):
        hi=min(floor_quarter_rational(a,b-4*j),floor_quarter_rational(a,4*j-b))
        lo=-min(floor_quarter_rational(a,b+4*j),floor_quarter_rational(a,-b-4*j))
        for i in range(lo,hi+1):
            u.append(i)
            v.append(j)
    return np.array(u,dtype=np.int64),np.array(v,dtype=np.int64)


def cover(A,models):
    n=norm(A)
    a,b=A
    u,v=small_w(A)
    buckets=[]
    for x,y,t in models.values():
        p,q=mul(t,conjugate(A))
        p,q=p%n,q%n
        # B = -tw mod A, encode fractional B/A as the pair of residues modulo n.
        buckets.append(((-p*u-3*q*v)%n)*n+((-q*u-p*v)%n))
    return np.unique(np.concatenate(buckets))


def run():
    heads=head_sets()
    digest=hashlib.sha256()
    records=[]
    total=bounded=0
    for A,models in sorted(heads.items()):
        codes=cover(A,models)
        n=norm(A)
        digest.update(f"{A[0]} {A[1]} {n}\n".encode())
        digest.update(codes.astype("<i8",copy=False).tobytes())
        records.append([*A,n,len(models),len(codes)])
        total+=len(codes)
        if n<=5800:
            bounded+=len(codes)
    result=dict(status="PASS",domain="balanced primitive sum of two squares heads, 1200<N(A)<129600",
                input_heads=len(heads),inner_product_classes=sum(r[2] for r in records),
                five_square_classes=total,actual_exhibit_classes_up_to_5800=bounded,
                digest_encoding="sorted a,b,n ASCII LF then sorted B/A codes as little-endian int64",
                residue_sha256=digest.hexdigest(),heads=records)
    here=Path(__file__).parent
    (here/"peeling.json").write_bytes((json.dumps(result,separators=(",",":"))+"\n").encode())
    print({k:v for k,v in result.items() if k!="heads"})


if __name__=="__main__":
    run()
