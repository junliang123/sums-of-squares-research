"""Check which mod-(sqrt(3)) subspaces fit in a neighbor of a specified class."""
from itertools import combinations,product
import json
from pathlib import Path
from check import freeze


def spaces(n,p=3):
    yield []
    for k in (1,2):
        for pivots in combinations(range(n),k):
            free=[(i,j) for i,p in enumerate(pivots) for j in range(p+1,n) if j not in pivots]
            for coeff in product(range(p),repeat=len(free)):
                rows=[[int(j==p) for j in range(n)] for p in pivots]
                for (i,j),x in zip(free,coeff):
                    rows[i][j]=x
                yield rows


def tag(S,G):
    vectors=[[sum(x*v[0] for x,v in zip(s,row))%3 for row in G] for s in S]
    pair=[[sum(i*j for i,j in zip(v,t))%3 for t in S] for v in vectors]
    if not S:
        return "zero",vectors
    if len(S)==1:
        return ("rank1_"+str(pair[0][0]) if pair[0][0] else "zero"),vectors
    a,b,c=pair[0][0],pair[0][1],pair[1][1]
    det=(a*c-b*b)%3
    if det:
        return "rank2_"+str(det),vectors
    if a or c:
        return "rank1_"+str(a or c),vectors
    return "zero",vectors


def transfers(data):
    lattice=[freeze(G) for G in data["forms"]]
    coverage=[]
    for i,G in enumerate(lattice):
        cases={}
        for S in spaces(len(G)):
            k,vec=tag(S,G)
            mask=0
            for edge in data["edges"][i]:
                line=edge["line"]
                if all(sum(x*y for x,y in zip(row,line))%3==0 for row in vec):
                    mask|=1<<edge["target"]
            cases.setdefault(k,[]).append(mask)
        coverage.append(cases)
    result={}
    for k in coverage[0]:
        mask=1
        ages=[]
        while True:
            after=mask
            for i,cases in enumerate(coverage):
                if all(z&mask for z in cases[k]):
                    after|=1<<i
            if mask==after:
                break
            ages.append(after)
            mask=after
        result[k]={"good_classes":[i for i in range(len(lattice)) if mask>>i&1],"stages":ages,
                   "uncovered_per_class":[sum(not(z&mask) for z in c[k]) for c in coverage]}
    return result


if __name__=="__main__":
    here=Path(__file__).parent
    print(json.dumps(transfers(json.loads((here/"rank5.json").read_text())),indent=2))
