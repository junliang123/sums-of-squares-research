"""Fractional-ideal Brandt moments in Q(sqrt(3),sqrt(10))."""
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
import json
from math import isqrt
from pathlib import Path
import os
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
COMMON = HERE.parent/"k313-spectrum"
sys.path.insert(0,str(COMMON))
from tail import bound



def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def roots(budget,radicand):
    a,b,c,d=(isqrt(budget//w) for w in (1,3,radicand,3*radicand))
    for t in product(range(0,a+1,2),range(-2*(b//2),b+1,2),range(-c,c+1),range(-d,d+1)):
        if (t[2]-t[3])%2==0 and trace(t,radicand)<=budget and next((z for z in t if z),1)>0:
            yield t


def trace(t,radicand):
    return sum(w*z*z for w,z in zip((1,3,radicand,3*radicand),t))


def norm(t,s):
    a,b,c,d=t
    p=a*a+3*b*b-s*c*c-3*s*d*d
    numerator=p*p-12*(a*b-s*c*d)**2
    assert numerator%16==0
    return abs(numerator)//16


def multiply(t,u,s):
    a,b,c,d=t
    e,f,g,h=u
    raw=(a*e+3*b*f+s*c*g+3*s*d*h, a*f+b*e+s*(c*h+d*g),
         a*g+c*e+3*(b*h+d*f), a*h+d*e+b*g+c*f)
    assert all(v%2==0 for v in raw)
    return tuple(v//2 for v in raw)


def prime_norms(s,cutoff):
    for p in range(3,cutoff+1,2):
        if any(p%k==0 for k in range(2,isqrt(p)+1)):
            continue
        if p==3:
            q,places=(3,2) if s==10 else (9,1)
        elif p==s//2:
            q,places=p*p,1
        elif pow(3,(p-1)//2,p)==pow(s,(p-1)//2,p)==1:
            q,places=p,4
        else:
            q,places=p*p,2
        if q<=cutoff:
            yield q,places


def conjugates(t):
    a,b,c,d=t
    return [(a,e*b,f*c,e*f*d) for e,f in product((1,-1),repeat=2)]


def prime_divisors(types,generators,s):
    # (multiplier/denominator) has ideal p^{-1} or l p^{-1}, so division
    # detects precisely positive p-valuation on integral inputs.
    output={}
    for q,places in types.items():
        reps=[]
        for y in conjugates(generators[q]):
            h=(2,0,0,0) if norm(y,s)==q else (2,2,0,0)
            for z in conjugates(y)[1:]:
                h=multiply(h,z,s)
            scalar=norm(y,s)
            if not any(divide(t,(h,scalar),s) is not None for t,_ in reps):
                reps.append((y,(h,scalar)))
        assert len(reps)==places
        output[q]=[d for t,d in reps]
    return output


def divide(t,data,s):
    multiplier,n=data
    z=multiply(t,multiplier,s)
    if any(v%n for v in z):
        return None
    a,b,c,d=(v//n for v in z)
    return (a,b,c,d) if a%2==b%2==0 and (c-d)%2==0 else None


def ideal_shape(t,n,divisors,s):
    result=[]
    for q,maps in divisors.items():
        if n%q:
            continue
        for mod in maps:
            y=t
            e=0
            while n%q==0:
                y=divide(y,mod,s)
                if y is None:
                    break
                e+=1
                n//=q
            if e:
                result.append((q,e))
    assert n==1
    return tuple(sorted(result))


def reference_count(t,s,dyadic):
    # A second implementation keeps all two-square sums. Only the cheap trace
    # bound on each square is used, since a complementary sum automatically
    # enforces the four real inequalities in any successful representation.
    target=multiply(t,t,s)
    squares=[]
    for x in roots(trace(t,s),s):
        if not dyadic or norm(x,s)%2==0:
            squares.append((multiply(x,x,s),2 if any(x) else 1))
    pairs=Counter()
    for x,u in squares:
        for y,v in squares:
            pairs[tuple(a+b for a,b in zip(x,y))]+=u*v
    return sum(c*pairs[tuple(a-b for a,b in zip(target,x))] for x,c in pairs.items())


def run(s=10, limit=8000, cutoff=1000):
    assert s in (10,14)
    types=dict(prime_norms(s,cutoff))
    budget=26*(isqrt(2*limit)+1)
    units=[v for v in roots(900,s) if norm(v,s)==1]
    targets=[]
    generators={}
    for t in roots(budget,s):
        n=norm(t,s)
        n,dyadic=(n//2, True) if n%2==0 else (n, False)
        if n<1 or n%2==0 or n>limit:
            continue
        m=n
        for q in types:
            while m%q==0:
                m//=q
        if m!=1:
            continue
        if n in types and (n not in generators or trace(t,s)<trace(generators[n],s)):
            generators[n]=t
        square=multiply(t,t,s)
        if square[1]<0 or square[2]<0 or any(trace(multiply(t,u,s),s)<trace(t,s) for u in units):
            continue
        targets.append((n,dyadic,t))
    assert types.keys()==generators.keys()
    with TemporaryDirectory(prefix=f"k3{s}-fractional-") as work:
        exe=Path(work)/("count.exe" if os.name=="nt" else "count")
        subprocess.run(["g++","-O3",f"-DFIELD_K3{s}","-std=c++17",str(COMMON/"count.cpp"),"-o",str(exe)],check=True)
        inputs="".join(" ".join(map(str,t))+"\n" for _,_,t in targets)
        result=subprocess.run([str(exe)],input=inputs,text=True,stdout=subprocess.PIPE,check=True)
    counts=list(map(int,result.stdout.split()))
    assert len(counts)==len(targets) and all(v>0 and v%8==0 for v in counts)
    envelope=defaultdict(int)
    shapes=defaultdict(int)
    divisors=prime_divisors(types,generators,s)
    crosschecked=0
    for (n,dyadic,t),c in zip(targets,counts):
        if n<=100 and trace(t,s)<=160:
            assert c==reference_count(t,s,dyadic)
            crosschecked+=1
        envelope[n]=max(envelope[n],c//8)
        shape=ideal_shape(t,n,divisors,s)
        shapes[shape]=max(shapes[shape],c//8)
    assert envelope[1]==1
    rows=[]
    for q,places in sorted(types.items()):
        t=generators[q]
        moments=[1]
        power=1
        while power*q<=limit:
            power*=q
            moments.append(q*moments[-1]+shapes[((q,len(moments)),)])
        rows.append(dict(q=q,places=places,generator=t,generator_norm=norm(t,s),moments=moments))
    data=dict(cutoff=cutoff,rows=rows)
    blocks=dict(maximum_r4_divided_by_eight=envelope,shape_envelope=shapes)
    tail=bound(data,blocks,mass=3808 if s==10 else 8640,three_norm=3 if s==10 else 9)
    return dict(status="PASS",source_sha256=digest(Path(__file__)),counter_sha256=digest(COMMON/"count.cpp"),
                tail_sha256=digest(COMMON/"tail.py"),limit=limit,cutoff=cutoff,targets=len(targets),
                python_crosschecks=crosschecked,types=len(rows),places=sum(types.values()),rows=rows,envelope=envelope,
                shape_bounds=[dict(factors=s,upper=v) for s,v in sorted(shapes.items())],tail=tail)


if __name__=="__main__":
    result=run()
    assert result["tail"]["maxima_by_number_of_allowed_primes_over_3"][-1]==[390971529,335821343]
    assert 4**4*1600*5**4 < 500000000 and 500000000*4//5 > 390971529
    (HERE/"results.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(result["targets"],len(result["envelope"]),result["tail"])
