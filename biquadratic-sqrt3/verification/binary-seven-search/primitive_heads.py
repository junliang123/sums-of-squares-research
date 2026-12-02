"""Primitive ideals of all three-row models on the normalized norm interval (500, 1200]."""
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from math import gcd, isqrt
from pathlib import Path


def index(gens):
    return gcd(*(abs(a*d-b*c) for (a,b),(c,d) in combinations(gens,2)))


def classify():
    roots = [(i,j,i*i+3*j*j,2*i*j) for i in range(9) for j in range(-4,5)
             if (i or j>=0) and i*i+3*j*j<=69]
    heads = {(a,b) for a in range(1,70) for b in range(2,a//2+1,2)
             if 500 < a*a-3*b*b <= 1200}
    ideals = defaultdict(set)
    for w in (1,2):
        # The singled-out root is distinguished for weight 2. Iterate it also
        # for weight 1; repetitions have no effect on the ideal data.
        for i,j,q,r in roots:
            for s,t in combinations_with_replacement(roots,2):
                a,b = w*q+s[2]+t[2], w*r+s[3]+t[3]
                if (a,b) not in heads:
                    continue
                vectors = [(w*i,w*j),s[:2],t[:2]]
                generators = tuple(vectors+[(3*v,u) for u,v in vectors])
                k = index(generators)
                ideals[a,b,w].add((k,generators))
    failures = []
    types = Counter()
    for a,b in sorted(heads):
        types[tuple(any(d==1 for d,g in ideals[a,b,w]) for w in (1,2))] += 1
        forms = set.union(ideals[a,b,1],ideals[a,b,2])
        if any(k==1 for k,g in forms):
            continue
        N = a*a-3*b*b
        classes = [(u,v) for u in range(-(a+3*b)//2-1,(a+3*b)//2+2)
                   for v in range(-(a+b)//2-1,(a+b)//2+2)
                   if -N <= 2*(a*u-3*b*v) < N and -N <= 2*(a*v-b*u) < N]
        assert len(classes) == N
        missing = [(u,v) for u,v in classes
                   if not any(all((i*v-j*u)%k==0 for i,j in g) for k,g in forms)]
        failures.append({"head":[a,b], "norm":N, "ideal_indices":sorted({k for k,g in forms}),
                         "missing_count":len(missing),
                         "missing_u_v_LF_sha256":sha256("".join(f"{u} {v}\n" for u,v in missing).encode()).hexdigest()})
    return {"status":"PASS", "script_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
            "strict_lower":500, "inclusive_upper":1200, "nonrational_heads":len(heads),
            "primitive_I3_and_weighted_V":{
                f"{int(i)} {int(j)}":count for (i,j),count in sorted(types.items())},
            "all_heads_with_neither_primitive_model":failures}


if __name__ == "__main__":
    result = classify()
    print(result)
    Path(__file__).with_name("primitive-heads-results.json").write_bytes((json.dumps(result,indent=2)+"\n").encode())
