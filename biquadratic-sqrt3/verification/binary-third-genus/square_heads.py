"""Enumerate every head with a rational two-square leading block and the uniform Schur margin."""
from pathlib import Path
from hashlib import sha256
from math import isqrt
import json


def run():
    here=Path(__file__).parent
    seed_path=here.parent/"binary-six-lifts"/"results.json"
    raw=json.loads(seed_path.read_bytes())
    good={}
    for (spec,primary,_),extra in zip(raw["certificates"],raw["additional_x_seeds"]):
        good[tuple(spec)]=set([primary[0],*(row[0] for row in extra)])
    assert len(good)==256
    squares={i*i+j*j for i in range(16) for j in range(16)}
    records=[]
    summary=dict(all_balanced_heads=0,all_ordered_B_classes=0,covered_heads=0,covered_ordered_B_classes=0)
    for a in range(1,720):
        for h in range(a//4+1):
            n=a*a-12*h*h
            if not 1200<n<129600:
                continue
            summary["all_balanced_heads"]+=1
            summary["all_ordered_B_classes"]+=n
            best={}
            for x in range(1,a//3+1):
                if x not in squares:
                    continue
                d=x*(a-3*x)-h*h
                if d<=112 or isqrt(d)**2!=d or n*(d-112)**2<=2304*d*d:
                    continue
                k=x%4
                if k not in best or best[k][0]<d:
                    best[k]=(d,x)
            if not best:
                continue
            required=[v for k,v in good.items() if k[:2]==(a%4,h%2)]
            if all(set(best)&vs for vs in required):
                records.append([a,h,n,sorted(best.values())])
                summary["covered_heads"]+=1
                summary["covered_ordered_B_classes"]+=n
    out=dict(status="PASS",**summary,heads_with_qualifying_blocks=records,
             seed_sha256=sha256(seed_path.read_bytes()).hexdigest())
    (here/"square-heads.json").write_bytes((json.dumps(out,separators=(",",":"))+"\n").encode())
    print(summary)


if __name__=="__main__":
    run()
