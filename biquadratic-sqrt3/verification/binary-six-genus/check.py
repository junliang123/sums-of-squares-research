"""Build Kneser neighbors at (sqrt(3)) and verify integral change-of-basis certificates."""
from itertools import product,permutations
from pathlib import Path
from fractions import Fraction
from math import isqrt
import json
import argparse
import hashlib

R0=(0,0)
R1=(1,0)
PI=(0,1)


def add(x,y):
    return (x[0]+y[0],x[1]+y[1])


def scale(x,n):
    return (n*x[0],n*x[1])


def mul(x,y):
    return (x[0]*y[0]+3*x[1]*y[1], x[0]*y[1]+x[1]*y[0])


def vec_add(x,y):
    return tuple(add(a,b) for a,b in zip(x,y))


def vec_scale(x,c):
    return tuple(mul(c,b) for b in x)


def dot(x,y):
    a=b=0
    for (u,v),(s,t) in zip(x,y):
        a+=u*s+3*v*t
        b+=u*t+v*s
    return (a,b)


def matvec(G,x):
    return tuple(dot(row,x) for row in G)


def gram(G,columns):
    images=[matvec(G,x) for x in columns]
    return tuple(tuple(dot(x,y) for y in images) for x in columns)


def identity(n):
    return tuple(tuple((int(i==j),0) for j in range(n)) for i in range(n))


def isotropic_lines(G):
    n=len(G)
    for a in product((0,1,-1),repeat=n):
        if next((v for v in a if v),0)!=1:
            continue
        z=tuple((v,0) for v in a)
        if dot(z,matvec(G,z))[0]%3==0:
            yield a


def neighbor_columns(G,a):
    n=len(G)
    z=tuple((v,0) for v in a)
    pairing=matvec(G,z)
    k=next(i for i in range(n) if pairing[i][0]%3 and any(a[j] for j in range(n) if j!=i))
    j=next(i for i in range(n) if i!=k and a[i])
    # Adjust z at the k-coordinate so Q(z) is divisible by pi^2=3.
    b=list(z)
    b[k]=add(b[k],(0,(-dot(z,pairing)[1]*pow(2*pairing[k][0],-1,3))%3))
    inv=pow(pairing[k][0],-1,3)
    # Actual neighbor basis equals these integral columns divided by pi.
    columns=[]
    for i in range(n):
        if i==j:
            column=b
        else:
            column=[R0]*n
            if i==k:
                column[k]=(3,0)
            else:
                column[i]=PI
                s=(pairing[i][0]*inv+1)%3-1
                column[k]=(0,-s)
        columns.append(tuple(column))
    return tuple(columns)


def neighbor(G,a):
    numerator=gram(G,neighbor_columns(G,a))
    assert all(u%3==v%3==0 for row in numerator for u,v in row)
    return tuple(tuple((u//3,v//3) for u,v in row) for row in numerator)


def determinant(G):
    n=len(G)
    ans=R0
    for p in permutations(range(n)):
        term=R1
        for i,j in enumerate(p):
            term=mul(term,G[i][j])
        inversions=sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
        ans=add(ans,scale(term,(-1)**inversions))
    return ans


def freeze(M):
    return tuple(tuple(tuple(x) for x in row) for row in M)


def one_vectors(G):
    """Exact enumeration on the integral half-trace form by rational LDL decomposition."""
    n=len(G)
    size=2*n
    H=[[Fraction(G[i%n][j%n][int((i<n)!=(j<n))])*(1 if i<n and j<n else 3)
        for j in range(size)] for i in range(size)]
    U=[[Fraction(int(i==j)) for j in range(size)] for i in range(size)]
    D=[]
    for i in range(size):
        d=H[i][i]-sum(D[k]*U[k][i]**2 for k in range(i))
        assert d>0
        D.append(d)
        for j in range(i+1,size):
            U[i][j]=(H[i][j]-sum(D[k]*U[k][i]*U[k][j] for k in range(i)))/d
    coords=[0]*size
    def count(i,remaining):
        if i<0:
            v=tuple(zip(coords[:n],coords[n:]))
            return int(dot(v,matvec(G,v))==R1)
        shift=sum((U[i][j]*coords[j] for j in range(i+1,size)),Fraction(0))
        m=shift.denominator
        bound=isqrt((remaining*m*m)//D[i])
        lo=-((bound+shift.numerator)//m)
        hi=(bound-shift.numerator)//m
        result=0
        for z in range(lo,hi+1):
            coords[i]=z
            result+=count(i-1,remaining-D[i]*(z+shift)**2)
        return result
    return count(size-1,Fraction(1))


def verify(path):
    raw=json.loads(path.read_text())
    forms=[freeze(G) for G in raw["forms"]]
    n=raw["rank"]
    assert forms[0]==identity(n)
    assert len(raw["edges"])==len(forms)
    graph=[]
    for i,(G,edges) in enumerate(zip(forms,raw["edges"])):
        lines=list(isotropic_lines(G))
        assert [list(a) for a in lines]==[e["line"] for e in edges]
        targets=[]
        for a,edge in zip(lines,edges):
            H=neighbor(G,a)
            j=edge["target"]
            columns=freeze(edge["columns"])
            assert len(columns)==n and all(len(x)==n for x in columns)
            assert gram(H,columns)==forms[j],(i,a,j)
            d=determinant(columns)
            assert abs(d[0]**2-3*d[1]**2)==1,(i,a,j,d)
            targets.append(j)
        graph.append([targets.count(j) for j in range(len(forms))])
    distance=[None]*len(forms)
    distance[0]=0
    queue=[0]
    while queue:
        i=queue.pop(0)
        for j,count in enumerate(graph[i]):
            if count and distance[j] is None:
                distance[j]=distance[i]+1
                queue.append(j)
    assert all(d is not None for d in distance)
    assert all(bool(graph[i][j])==bool(graph[j][i]) for i in range(len(forms)) for j in range(len(forms)))
    units=[one_vectors(G) for G in forms]
    colors=units
    while len(set(colors))<len(forms):
        labels=[(colors[i],tuple(sum(graph[i][j] for j in range(len(forms)) if colors[j]==c)
                       for c in sorted(set(colors)))) for i in range(len(forms))]
        after=[sorted(set(labels)).index(label) for label in labels]
        assert len(set(after))>len(set(colors))
        colors=after
    return dict(rank=n,representatives=len(forms),norm_one_vectors=units,distances=distance,neighbors=graph,
                shell_checks=sum(sum(row) for row in graph),certificate_sha256=hashlib.sha256(path.read_bytes()).hexdigest())


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("certificate",type=Path)
    args=parser.parse_args()
    print(json.dumps(verify(args.certificate)))
