"""Check every small-prime moment with the relative norm down to Q(sqrt(14))."""
from collections import Counter
from hashlib import sha256
from itertools import product
from math import isqrt
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent
RAD=(1,6,14,21)
W=[[isqrt(RAD[i]*RAD[j]//RAD[i^j]) for j in range(4)] for i in range(4)]


def multiply(z,v):
    co=[0]*4
    for i,x in enumerate(z):
        for j,y in enumerate(v):
            co[i^j]+=x*y*W[i][j]
    assert all(k%2==0 for k in co)
    return tuple(k//2 for k in co)


def norm16(v):
    a,b,c,d=v
    p=a*a+14*c*c-6*b*b-21*d*d
    return p*p-56*(a*c-3*b*d)**2


def positive(v):
    a,b,c,d=v
    return not any(v) or (a>0 and a*a>14*c*c and a*a+14*c*c>6*b*b+21*d*d and norm16(v)>0)


def sub(z,v):
    return tuple(x-y for x,y in zip(z,v))


def count(t):
    target=multiply(t,t)
    h=2*target[0]
    roots=Counter()
    for b in range(-isqrt(h//6),isqrt(h//6)+1):
        for c in range(-isqrt(h//14),isqrt(h//14)+1):
            if (b-c)%2: continue
            left=h-6*b*b-14*c*c
            if left<0: continue
            for d in range(-isqrt(left//21),isqrt(left//21)+1):
                amax=isqrt(left-21*d*d)
                for a in range(-amax+(amax+d)%2,amax+1,2):
                    v=(a,b,c,d)
                    sq=multiply(v,v)
                    if positive(sub(target,sq)):
                        roots[sq]+=1
    pairs=Counter()
    for v,m in roots.items():
        for z,n in roots.items():
            y=tuple(i+j for i,j in zip(z,v))
            if positive(sub(target,y)):
                pairs[y]+=m*n
    return sum(n*pairs[sub(target,z)] for z,n in pairs.items())


def run():
    rows=json.loads((HERE/"spectrum-results.json").read_bytes())["rows"]
    fields=json.loads((HERE.parent/"exceptional-frontier"/"results.json").read_bytes())["fields"]
    units=next(f for f in fields if f["field"]==[6,14])["certifying_unit_numerators"]
    weights=lambda z:sum(a*a*b for a,b in zip(z,RAD))
    total=0
    for row in rows:
        gen=tuple(row["gen"])
        assert abs(norm16(gen))==16*row["q"]
        v=(2,0,0,0)
        for k,n in enumerate(row["r4"]):
            if k:
                v=multiply(v,gen)
                while True:
                    next_v=min([v]+[multiply(v,u) for u in units],key=weights)
                    if weights(v)==weights(next_v): break
                    v=next_v
            assert count(v)==n
            total+=1
    return {"status":"PASS","script_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
            "source_results_sha256":sha256((HERE/"spectrum-results.json").read_bytes()).hexdigest(),
            "prime_norm_types":len(rows),"prime_places":sum(r["places"] for r in rows),"ordered_counts_checked":total}


if __name__=="__main__":
    result=run()
    (HERE/"moment-crosscheck.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(result)
