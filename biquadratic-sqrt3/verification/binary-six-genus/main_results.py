"""Recheck the universal multiplier certificates with Python integer arithmetic only."""
from itertools import product
from fractions import Fraction
from pathlib import Path
import hashlib
import json
from check import freeze, gram, identity, mul, verify, determinant
from dyadic_neighbors import dyadic_columns,divide2
from transfers import spaces


def confirm(columns,G,factor,rows):
    columns=freeze(columns)
    assert len(columns)==5 and all(len(v)==6 for v in columns)
    assert gram(identity(6),columns)==tuple(tuple(mul(factor,v) for v in row) for row in G)
    assert sum(any(v[k]!=(0,0) for v in columns) for k in range(6))<=rows


def run():
    here=Path(__file__).parent
    result=verify(here/"rank5.json")
    forms=[freeze(G) for G in json.loads((here/"rank5.json").read_text())["forms"]]
    edges=result["neighbors"]
    assert all(sum(edges[i][j] for j in (2,3))==sum(edges[i]) for i in (4,5))
    dyadic=json.loads((here/"dyadic.json").read_text())["records"]
    assert [record["lattice"] for record in dyadic]==list(range(4))
    for i,rec in enumerate(dyadic):
        confirm(rec["twice_six"],forms[i],(2,0),6)
        confirm(rec["dyadic_five"],forms[i],(4,2),5)
    for i in (1,2,3):
        es=json.loads((here/f"transfer{i}.json").read_text())["embeddings"]
        assert es
        for e in es:
            confirm(e["columns"],forms[i],(3,0),6)
        if i in (1,2):
            five=next(e["columns"] for e in es if any(all(v[k]==[0,0] for v in e["columns"]) for k in range(6)))
            confirm(five,forms[i],(3,0),5)
    dedges=json.loads((here/"dyadic-edges.json").read_text())
    dcounts=[]
    cover=[]
    for i,edges_i in enumerate(dedges):
        G=forms[i]
        assert len(edges_i)==len({tuple(e["line"]) for e in edges_i})==15
        for edge in edges_i:
            U=dyadic_columns(G,edge["line"],edge["t"])
            H=tuple(tuple(divide2(v) for v in row) for row in gram(G,U))
            P=freeze(edge["columns"])
            assert gram(H,P)==forms[edge["target"]]
            a,b=determinant(P)
            assert abs(a*a-3*b*b)==1
        dcounts.append([sum(e["target"]==j for e in edges_i) for j in range(6)])
        count=0
        for S in spaces(5,2):
            def pairing(v,w):
                return sum(x*y*sum(g) for x,row in zip(v,G) for y,g in zip(w,row))%2
            covered=i<3 or any(e["target"]<3 and all(pairing(s,e["line"])==0 for s in S) for e in edges_i)
            if not covered:
                assert len(S)==2
                v,w=S
                assert (pairing(v,v)*pairing(w,w)-pairing(v,w)**2)%2==0
            count+=covered
        cover.append(count)
    assert cover==[187,187,187,163,187,163]
    conditions={((p*p+3*q*q)%4,(s*s+3*t*t)%4,(p*s+3*q*t)%2,(p*t+q*s)%2)
                for p,q,s,t in product(range(2), repeat=4)}
    k=sum((Fraction(4,3)**j for j in range(4)),Fraction(0))/4
    assert k==Fraction(175,108) and (24*k)**2<Fraction(1513)
    rank1mod3={tuple((a%3,b%3) for a,b in (mul(v,v),mul(v,w),mul(w,w)))
               for x,y,z,t in product(range(3),repeat=4) for v,w in [((x,y),(z,t))]}
    assert len(rank1mod3)==37
    for a,b,c in product(range(2),repeat=3):
        if a or b or c:
            assert any(((a-p*p)*(c-q*q)-(b-p*q)**2)%2 for p,q in product(range(2),repeat=2))
    assert (6*9*k)**2<Fraction(7657) and (6*18*k)**2==30625
    result.update(sufficient_hosts=[0,1,2,3],five_multipliers=["4+2sqrt3","4","9"],
                  six_multipliers=["2","3"],peeling_minimum=1513,
                  dyadic_neighbors=dcounts,dyadic_three_times_five_cover=cover,
                  odd_peeling_classes_mod3=len(rank1mod3),odd_peeling_minimum=30626,
                  odd_peeling_symplectic_minimum=7657,
                  peeling_classes_mod_4_4_2_2=sorted(conditions))
    paths=["rank5.json","dyadic.json","dyadic-edges.json"]+[f"transfer{i}.json" for i in range(1,6)]+["closure.json"]
    result["sha256"]={p:hashlib.sha256((here/p).read_bytes()).hexdigest() for p in paths}
    return result


if __name__=="__main__":
    result=run()
    (Path(__file__).parent/"main-results.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(result))
