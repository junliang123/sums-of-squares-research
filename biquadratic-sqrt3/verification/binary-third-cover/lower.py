"""Direct five-row exclusion and six-row identity for the fixed lower witness."""
from hashlib import sha256
from itertools import combinations_with_replacement
from math import isqrt
from pathlib import Path
import json

def mul(x,y):
    return (x[0]*y[0]+3*x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def weight(x):
    return x[0]*x[0]+3*x[1]*x[1]
def columns(available,taken,budget,mixed):
    if len(taken)==5:
        if budget==mixed==0:
            yield tuple(taken)
        return
    for item in available:
        cost=weight(item)
        if cost<=budget:
            yield from columns(available,taken+[item],budget-cost,mixed-item[0]*item[1])
def inner(a,b):
    return tuple(map(sum,zip(*(mul(x,y) for x,y in zip(a,b)))))
def entries(n):
    return [(p,q) for p in range(-isqrt(n),isqrt(n)+1) for q in range(-isqrt(n//3),isqrt(n//3)+1)
            if weight((p,q))<=n]

def run():
    first=[x for x in entries(7) if x>=(0,0)]
    heads=[col for col in combinations_with_replacement(first,5) if inner(col,col)==(7,2)]
    assert len(heads)==2
    cols=list(columns(entries(10),[],10,1))
    hits=[sum(inner(x,y)==(5,1) for y in cols) for x in heads]
    assert hits==[0,0]
    first6=[(1,0),(0,0),(0,0),(1,0),(1,1),(1,0)]
    last6=[(0,0),(1,0),(1,0),(1,0),(1,1),(0,-1)]
    assert (inner(first6,first6),inner(first6,last6),inner(last6,last6))==((7,2),(5,1),(10,2))
    output=dict(status="PASS",script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                five_row_first_columns_modulo_signed_permutations=heads,
                five_row_second_columns=len(cols),matching_pairs=hits,
                six_rows=list(zip(first6,last6)),length=6)
    Path(__file__).with_name("lower-results.json").write_bytes((json.dumps(output,indent=2)+"\n").encode())
    print(len(heads),len(cols),hits,"length",6)

if __name__=="__main__":run()
