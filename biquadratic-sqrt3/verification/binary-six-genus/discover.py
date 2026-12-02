"""Discover neighbor identifications. All returned changes of basis are checked exactly by check.py."""
from itertools import product
from collections import defaultdict
from math import sqrt,floor,ceil
import argparse
import json
from pathlib import Path
import numpy as np

from check import R0,R1,add,scale,mul,dot,vec_add,vec_scale,matvec,gram,identity,isotropic_lines,neighbor


def reduced(H):
    n=len(H)
    B=list(identity(n))
    G=H
    while True:
        best=0
        change=None
        for i in range(n):
            for u in ((2,1),(2,-1)):
                gain=G[i][i][0]-mul(G[i][i],mul(u,u))[0]
                if gain>best:
                    best,change=gain,(i,vec_scale(B[i],u))
            for j in range(n):
                if j==i:
                    continue
                a,b=G[j][j]
                c,d=G[i][j]
                den=a*a-3*b*b
                p0=-(a*c-3*b*d)//den
                q0=-(a*d-b*c)//den
                for p in range(p0-1,p0+3):
                    for q in range(q0-1,q0+3):
                        gain=-(a*(p*p+3*q*q)+6*b*p*q+2*(c*p+3*d*q))
                        if gain>best:
                            best,change=gain,(i,vec_add(B[i],vec_scale(B[j],(p,q))))
        if change is None:
            break
        B[change[0]]=change[1]
        G=gram(H,B)
    order=sorted(range(n),key=lambda i:(G[i][i][0],abs(G[i][i][1])))
    B=tuple(B[i] for i in order)
    return gram(H,B),B


class Shells:
    def __init__(self,G):
        self.G=G
        a=np.array([[x[0] for x in row] for row in G],dtype=float)
        b=np.array([[x[1] for x in row] for row in G],dtype=float)
        self.upper=np.linalg.cholesky(np.block([[a,3*b],[3*b,3*a]])).T
        self.limit=-1

    def generate(self,limit):
        if limit<=self.limit:
            return
        n=len(self.G)
        r=self.upper
        a=[0]*(2*n)
        self.by_norm=defaultdict(list)
        def rec(i,rem):
            if i<0:
                v=tuple(zip(a[:n],a[n:]))
                w=matvec(self.G,v)
                q=dot(v,w)
                if 0<q[0]<=limit:
                    self.by_norm[q].append((v,w))
                return
            offset=sum(r[i,j]*a[j] for j in range(i+1,2*n))
            width=sqrt(max(0,rem))
            for t in range(ceil((-width-offset)/r[i,i]-1e-9),floor((width-offset)/r[i,i]+1e-9)+1):
                a[i]=t
                rec(i-1,rem-(offset+r[i,i]*t)**2)
        rec(2*n-1,limit+1e-7)
        self.limit=limit

    def match(self,T):
        n=len(T)
        self.generate(max(T[i][i][0] for i in range(n)))
        items=[self.by_norm[T[i][i]] for i in range(n)]
        order=sorted(range(n),key=lambda i:len(items[i]))
        cols=[None]*n
        def build(k):
            if k==n:
                return tuple(v for v,w in cols)
            i=order[k]
            for v,w in items[i]:
                if all(dot(cols[j][0],w)==T[j][i] for j in order[:k]):
                    cols[i]=(v,w)
                    match=build(k+1)
                    if match:
                        return match
            return None
        return build(0)


def build(rank,path):
    forms=[identity(rank)]
    edges=[]
    i=0
    while i<len(forms):
        G=forms[i]
        row=[]
        for line in isotropic_lines(G):
            H=neighbor(G,line)
            T,base=reduced(H)
            shells=Shells(T)
            for j,F in enumerate(forms):
                match=shells.match(F)
                if match:
                    # The columns of base are given as a list of vectors.
                    cols=tuple(tuple(dot(tuple(v[k] for v in base),c) for k in range(rank)) for c in match)
                    break
            else:
                j=len(forms)
                forms.append(T)
                cols=base
                print("new",j,"from",i,"diagonal",[T[k][k] for k in range(rank)],flush=True)
            assert gram(H,cols)==forms[j]
            row.append(dict(line=line,target=j,columns=cols))
        edges.append(row)
        print("neighbors",i,dict((j,sum(v["target"]==j for v in row)) for j in sorted({v["target"] for v in row})),flush=True)
        i+=1
    path.write_text(json.dumps(dict(rank=rank,forms=forms,edges=edges),separators=(",",":"))+"\n",encoding="utf-8")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("rank",type=int)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    build(args.rank,args.output)
