"""Find and exactly verify dyadic edges to the six tabulated classes."""
from itertools import product
from pathlib import Path
import json
from check import R0,add,mul,dot,gram,matvec,freeze,determinant

LAM=(1,1)
LAM2=(4,2)


def divide2(x):
    assert x[0]%2==x[1]%2==0
    return mul((x[0]//2,x[1]//2),(2,-1))


def dyadic_columns(G,a,t):
    z=tuple((v,0) for v in a)
    pairing=matvec(G,z)
    k=next(i for i in range(5) if sum(pairing[i])%2 and any(a[j] for j in range(5) if j!=i))
    j=next(i for i in range(5) if i!=k and a[i])
    b=list(z)
    b[k]=add(b[k],mul(LAM,(t,0)))
    cols=[]
    for i in range(5):
        if i==j:
            cols.append(tuple(b))
        else:
            v=[R0]*5
            if i==k:
                v[k]=LAM2
            else:
                v[i]=LAM
                v[k]=mul(LAM,(-sum(pairing[i])%2,0))
            cols.append(tuple(v))
    return tuple(cols)


def generate(forms):
    from discover import reduced,Shells
    result=[]
    for i,G in enumerate(forms):
        edges=[]
        unmatched=0
        for a in product(range(2),repeat=5):
            z=tuple((v,0) for v in a)
            if not any(a) or sum(dot(z,matvec(G,z)))%2:
                continue
            for t in (0,1):
                U=dyadic_columns(G,a,t)
                H=tuple(tuple(divide2(x) for x in row) for row in gram(G,U))
                T,base=reduced(H)
                shell=Shells(T)
                for j,F in enumerate(forms):
                    match=shell.match(F)
                    if match:
                        cols=tuple(tuple(dot(tuple(v[k] for v in base),c) for k in range(5)) for c in match)
                        assert gram(H,cols)==F
                        d=determinant(cols)
                        assert abs(d[0]*d[0]-3*d[1]*d[1])==1
                        edges.append(dict(line=a,t=t,target=j,columns=cols))
                        break
                else:
                    unmatched+=1
        print(i, [sum(e["target"]==j for e in edges) for j in range(6)],unmatched,flush=True)
        assert len(edges)+unmatched==30
        result.append(edges)
    return result


if __name__=="__main__":
    here=Path(__file__).parent
    forms=[freeze(G) for G in json.loads((here/"rank5.json").read_text())["forms"]]
    edges=generate(forms)
    (here/"dyadic-edges.json").write_text(json.dumps(edges,separators=(",",":"))+"\n",encoding="utf-8")
