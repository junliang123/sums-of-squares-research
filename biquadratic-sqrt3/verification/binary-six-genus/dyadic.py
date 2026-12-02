"""Certify dyadic multiplier embeddings and reduced kernels for the four sufficient hosts."""
from collections import Counter
from pathlib import Path
import json
from check import freeze
from sixrows import enumerate_embeddings
from transfers import spaces


def typ(S,G):
    M=[[sum(x*y*(a+b) for x,row in zip(s,G) for y,(a,b) in zip(t,row))%2 for s in S] for t in S]
    if len(S)<2:
        return "rank1" if M and M[0][0] else "zero"
    a,b,c=M[0][0],M[0][1],M[1][1]
    if (a*c-b*b)%2:
        return "regular" if a or c else "symplectic"
    return "rank1" if a or c else "zero"


def run():
    here=Path(__file__).parent
    forms=json.loads((here/"rank5.json").read_text())["forms"]
    summary=[]
    output=[]
    for i in range(4):
        G=freeze(forms[i])
        scale2=enumerate_embeddings(G,(2,0))
        scaled=enumerate_embeddings(G,(4,2))
        five=next(h["columns"] for h in scaled if any(all(col[k]==[0,0] for col in h["columns"]) for k in range(6)))
        cases=Counter()
        missed=Counter()
        for s in spaces(5,2):
            t=str(len(s))+":"+typ(s,G)
            cases[t]+=1
            if not any(all(sum(v*w for v,w in zip(row,x))%2==0 for x in s for row in h["equations"]) for h in scaled):
                missed[t]+=1
        summary.append(dict(lattice=i,kernels=len(scaled),orbits=sum(r["count"] for r in scaled),
                            cases=dict(cases),missed=dict(missed)))
        output.append(dict(lattice=i,twice_six=scale2[0]["columns"],dyadic_five=five,transfers=scaled))
    print(json.dumps(summary))
    (here/"dyadic.json").write_text(json.dumps(dict(summary=summary,records=output),separators=(",",":"))+"\n",encoding="utf-8")


if __name__=="__main__":
    run()
