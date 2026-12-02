"""Finite Ramanujan tail using moments only at explicitly principal small primes in K(6,14)."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import isqrt, prod
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent
RAD=(1,6,14,21)
B=1199
CUT=600
MOM=800
ONE=(2,0,0,0)


def mult(v,w):
    a,b,c,d=v
    e,f,g,h=w
    z=(a*e+6*b*f+14*c*g+21*d*h, a*f+b*e+7*(c*h+d*g),
       a*g+c*e+3*(b*h+d*f), a*h+d*e+2*(b*g+c*f))
    assert all(k%2==0 for k in z)
    return tuple(k//2 for k in z)


def norm16(v):
    a,b,c,d=v
    return (a*a+6*b*b-14*c*c-21*d*d)**2-24*(a*b-7*c*d)**2


def trace_square(v):
    return sum(r*k*k for r,k in zip(RAD,v))


def roots(h):
    bounds=[isqrt(h//r) for r in RAD]
    for z in product(range(bounds[0]+1),*(range(-j,j+1) for j in bounds[1:])):
        a,b,c,d=z
        if (a-d)%2==0 and (b-c)%2==0 and trace_square(z)<=h and next((v for v in z if v),1)>0:
            yield z


def nonnegative(z):
    a,b,c,d=z
    return not any(z) or (a>0 and a*a>6*b*b and a*a+6*b*b>14*c*c+21*d*d and norm16(z)>0)


def sub(v,w):
    return tuple(x-y for x,y in zip(v,w))


def count4(t):
    target=mult(t,t)
    squares=[]
    for v in roots(trace_square(t)):
        y=mult(v,v)
        if nonnegative(sub(target,y)):
            squares.append((y,2 if any(v) else 1))
    pairs=Counter()
    for i,(u,num) in enumerate(squares):
        for j in range(i+1):
            v,other=squares[j]
            z=tuple(x+y for x,y in zip(u,v))
            if nonnegative(sub(target,z)):
                pairs[z]+=num*other*(1 if i==j else 2)
    return sum(m*pairs[sub(target,z)] for z,m in pairs.items())


def prime_types():
    rows={}
    for p in range(3,CUT+1,2):
        if any(p%d==0 for d in range(2,isqrt(p)+1)):
            continue
        if p in (3,7):
            q,n=p*p,1
        elif pow(6,(p-1)//2,p)==pow(14,(p-1)//2,p)==1:
            q,n=p,4
        else:
            q,n=p*p,2
        if q<=CUT:
            rows[q]=n
    return dict(sorted(rows.items()))


def data():
    types=prime_types()
    # Certify principality by exhibiting a generator when the search succeeds.
    # A missing generator only disables the gain on that prime.
    bound=26*(isqrt(MOM)+1)
    elements=list(roots(bound))
    generators={}
    for v in elements:
        n=abs(norm16(v))//16
        if n in types and (n not in generators or trace_square(v)<trace_square(generators[n])):
            generators[n]=v
    units=[v for v in elements if abs(norm16(v))==16]
    records=[]
    for q,places in types.items():
        r4=[8]
        moments=[1]
        if q in generators:
            t=ONE
            while q**len(r4)<=MOM:
                t=mult(t,generators[q])
                while True:
                    new=min([t]+[mult(t,u) for u in units],key=trace_square)
                    if trace_square(new)==trace_square(t):
                        break
                    t=new
                number=count4(t)
                assert number%8==0 and number>=8
                r4.append(number)
                moments.append(q*moments[-1]+number//8)
        records.append(dict(q=q,places=places,gen=generators.get(q),r4=r4,moments=moments))
    return records


def all_options(row):
    q=row["q"]
    costs=[0,10**6]
    opts=[]
    for k in range(1,100):
        n=q**k
        sigma=(q*n-1)//(q-1)
        ds=(k+1)**2*n
        ratio=F(sigma*sigma,ds)
        if ratio>B*B:
            return opts
        g=F(1)
        if k<len(row["moments"]):
            den=(B+1)*row["moments"][k]-sigma*sigma
            assert den>0
            g=max(g,F(B*ds,den))
        cost_sq=F((k+1)**2*10**12,g)
        v=isqrt(cost_sq.numerator//cost_sq.denominator)
        v+=v*v*cost_sq.denominator<cost_sq.numerator
        cost=min([v]+[costs[j]+costs[k+1-j] for j in range(1,k+1)])
        costs.append(cost)
        opts.append((n,ratio,max(g,F((k+1)**2*10**12,cost**2))))
    raise AssertionError("unexpected prime exponent")


def tail(rows):
    factors=[(r["q"],r["places"],all_options(r)) for r in rows]
    maxima=[0,0]
    nodes=0
    def visit(start,used,minimum_exp,n,ratio,hi,lo):
        nonlocal nodes
        nodes+=1
        E=ratio*hi*lo
        maxima[0]=max(maxima[0],n)
        s=0
        while E*F(CUT+1,4)**(s+1)<=B*B:
            s+=1
        if s:
            maxima[1]=max(maxima[1],n*(4**s*B*B*E.denominator//E.numerator))
        for i in range(start,len(factors)):
            q,num,opts=factors[i]
            if E*opts[0][1]>B*B:
                break
            previous=used if i==start else 0
            first=minimum_exp if previous else 1
            for k,(power,r,g) in enumerate(opts[first-1:],first):
                if E*r>B*B:
                    break
                h,l=sorted((g,hi,lo),reverse=True)[:2]
                if ratio*r*h*l>B*B:
                    continue
                if previous+1==num:
                    visit(i+1,0,1,n*power,ratio*r,h,l)
                else:
                    visit(i,previous+1,k,n*power,ratio*r,h,l)
    visit(0,0,1,1,F(1),F(1),F(1))
    return dict(calls=nodes,small=maxima[0],large=maxima[1],odd_four_bound=max(maxima))


if __name__=="__main__":
    rows=data()
    cert={"status":"PASS","script_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
          "prime_cutoff":CUT,"moment_cutoff":MOM,"rows":rows,"tail":tail(rows)}
    (HERE/"spectrum-results.json").write_text(json.dumps(cert,indent=2)+"\n",encoding="utf-8")
    print(cert["tail"])
