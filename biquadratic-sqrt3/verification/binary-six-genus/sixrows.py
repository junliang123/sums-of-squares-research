"""Enumerate H^t H=3G in six rows up to signed permutations; test the induced reduction kernels."""
from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path
from math import isqrt
import argparse
import json
import numpy as np
from check import freeze, gram, identity, mul
from transfers import spaces, tag


@lru_cache(maxsize=None)
def shell(d, b):
    alphabet = [(u, v, u*u+3*v*v, 2*u*v)
                for u in range(-isqrt(d), isqrt(d)+1)
                for v in range(-isqrt(d//3), isqrt(d//3)+1) if u*u+3*v*v <= d]
    out = []
    prefix = []

    def extend(cost, coefficient, left):
        if left == 0:
            if cost == coefficient == 0:
                out.append(prefix.copy())
            return
        if coefficient**2*3 > cost**2:
            return
        for u, v, n, c in alphabet:
            if n <= cost:
                prefix.append((u,v))
                extend(cost-n, coefficient-c, left-1)
                prefix.pop()

    extend(d, b, 6)
    return np.array(out, dtype=np.int16)


def canonical(column, groups, fresh):
    for i in fresh:
        if tuple(column[i]) < (0, 0):
            return False
    for i,j in groups:
        if tuple(column[i]) > tuple(column[j]):
            return False
    return True


def intersect(domain, x, a, b):
    if not len(domain):
        return domain
    p,q = x[:,0],x[:,1]
    u,v = domain[:,:,0],domain[:,:,1]
    keep = (u@p+3*(v@q) == a) & (u@q+v@p == b)
    return domain[keep]


def row_reduce(a, p=3):
    a = [[int(v)%p for v in row] for row in a]
    k = 0
    for j in range(5):
        pivot = next((i for i in range(k,len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        a[k],a[pivot] = a[pivot],a[k]
        inv = pow(a[k][j],-1,p)
        a[k] = [(x*inv)%p for x in a[k]]
        for i in range(len(a)):
            if i != k:
                a[i] = [(x-a[i][j]*y)%p for x,y in zip(a[i],a[k])]
        k += 1
    return tuple(tuple(v) for v in a[:k])


def enumerate_embeddings(G, factor=(3,0)):
    D = [[mul(factor,v) for v in row] for row in G]
    domains = [shell(*D[i][i]) for i in range(5)]
    order = sorted(range(5), key=lambda i: len(domains[i]))
    kernels = {}
    counts = Counter()
    cols = [None]*5

    def solve(k, remaining, groups, fresh):
        i = order[k]
        for x in remaining[0]:
            if not canonical(x, groups, fresh):
                continue
            cols[i] = x
            if k == 4:
                real = np.array(cols)[:,:,0].T
                if factor == (3,0):
                    eqs = row_reduce(real)
                else:
                    eqs = row_reduce(real + np.array(cols)[:,:,1].T, 2)
                counts[eqs] += 1
                if eqs not in kernels:
                    kernels[eqs] = np.array(cols).tolist()
                continue
            following = []
            for j, domain in zip(order[k+1:],remaining[1:]):
                good = intersect(domain,x,*D[i][j])
                if not len(good):
                    break
                following.append(good)
            else:
                smaller = [(u,v) for u,v in groups if np.array_equal(x[u],x[v])]
                unused = [u for u in fresh if tuple(x[u]) == (0,0)]
                solve(k+1, following, smaller, unused)

    solve(0, [domains[i] for i in order], [(i,i+1) for i in range(5)], list(range(6)))
    for h in kernels.values():
        assert gram(identity(6),freeze(h)) == freeze(D)
    return [{"equations":r, "count":counts[r], "columns":h} for r,h in sorted(kernels.items())]


def coverage(G, embeddings):
    cases = Counter()
    missed = Counter()
    for S in spaces(len(G)):
        typ = str(len(S)) + ":" + tag(S,G)[0]
        cases[typ] += 1
        if not any(all(sum(x*y for x,y in zip(row,s))%3 == 0
                       for row in e["equations"] for s in S) for e in embeddings):
            missed[typ] += 1
    return {"cases":dict(cases),"missed":dict(missed)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("classes", type=int, nargs="*", default=list(range(6)))
    args = parser.parse_args()
    here = Path(__file__).parent
    forms = json.loads((here/"rank5.json").read_text())["forms"]
    for i in args.classes:
        G = freeze(forms[i])
        embeddings = enumerate_embeddings(G)
        report = coverage(G, embeddings)
        report.update(embeddings=embeddings, lattice=i)
        (here/f"transfer{i}.json").write_text(json.dumps(report,separators=(",",":"))+"\n", encoding="utf-8")
        print(i, len(embeddings), sum(z["count"] for z in embeddings), report["missed"], flush=True)
