"""Count the KRS witnesses of length five by an independent trace-bounded convolution."""
from collections import Counter
from hashlib import sha256
from itertools import product
from math import gcd, isqrt
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent


def count(m,s):
    g=gcd(m,s)
    rad=(1,m,s,m*s//g**2)
    weights=[[isqrt(rad[i]*rad[j]//rad[i^j]) for j in range(4)] for i in range(4)]
    def square(row):
        result=[0]*4
        for i in range(4):
            for j in range(4):
                result[i^j]+=weights[i][j]*row[i]*row[j]
        return tuple(result)  # quarter-numerators
    def integral(z):
        a,b,c,d=z
        if m==6:
            return (a-d)%2==(b-c)%2==0
        return a%2==b%2==(c-d)%2==0
    one=(2,0,0,0)
    roots=([one,one,one,(2,2,0,0),(0,1,1,0)] if m==6
           else [one,one,(4,2,0,0),(0,0,1,1),(2,0,1,1)])
    assert all(integral(v) for v in roots)
    target=tuple(map(sum,zip(*(square(v) for v in roots))))
    h=target[0]
    bounds=[isqrt(h//r) for r in rad]
    singles=Counter()
    for v in product(*(range(-k,k+1) for k in bounds)):
        if integral(v):
            z=square(v)
            if z[0]<=h:
                singles[z]+=1
    pairs=Counter()
    for v,mv in singles.items():
        for z,mz in singles.items():
            if v[0]+z[0]<=h:
                pairs[tuple(x+y for x,y in zip(v,z))]+=mv*mz
    def four(t):
        return sum(m*pairs[tuple(x-y for x,y in zip(t,z))] for z,m in pairs.items())
    c4=four(target)
    c5=sum(m*four(tuple(x-y for x,y in zip(target,z))) for z,m in singles.items())
    assert c4==0 and c5>0
    return dict(field=[m,s],trace=h,half_numerators=[n//2 for n in target],
                five_roots_half_numerators=roots,ordered_four=c4,ordered_five=c5)


if __name__=="__main__":
    records={"status":"PASS","script_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
             "witnesses":[count(*z) for z in [(3,10),(3,14),(6,14)]]}
    (HERE/"witness-results.json").write_text(json.dumps(records,indent=2)+"\n",encoding="utf-8")
    print(records)
