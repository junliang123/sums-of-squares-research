"""Close certified six-row transfers under neighbors, retaining both reduction vectors."""
from collections import Counter
from itertools import product
from pathlib import Path
import json
import numpy as np
from check import freeze, neighbor_columns
from sixrows import row_reduce
from transfers import spaces, tag
from dyadic import typ
from dyadic_neighbors import dyadic_columns


def inverse3(M,p=3):
    A = np.column_stack((M%p,np.eye(len(M),dtype=int)))
    for j in range(len(M)):
        i = next(i for i in range(j,len(M)) if A[i,j]%p)
        A[[i,j]] = A[[j,i]]
        A[j] = A[j]*pow(int(A[j,j]),-1,p)%p
        for i in range(len(M)):
            if i != j:
                A[i] = (A[i]-A[i,j]*A[j])%p
    return A[:,len(M):]


def dualmul(M,N):
    A,B = M
    C,D = N
    return ((A@C)%3, (A@D+B@C)%3)


def components(A):
    return tuple(A[:,:,k] for k in (0,1))


def edge_map(G,H,edge):
    U = np.array(neighbor_columns(G,edge["line"])).transpose((1,0,2))
    P = np.array(edge["columns"]).transpose((1,0,2))
    T = dualmul(components(U),components(P))
    A,B = components(np.array(H))
    K = inverse3(A)
    W = dualmul(dualmul((K,(-K@B@K)%3), tuple(v.T for v in T)),components(np.array(G)))
    dyadic = inverse3((U.sum(axis=2)@P.sum(axis=2))%2,2)
    return W,dyadic


def run():
    here = Path(__file__).parent
    data = json.loads((here/"rank5.json").read_text())
    G = [freeze(g) for g in data["forms"]]
    planes = [tuple(tuple(x) for x in S) for S in spaces(5)]
    index = {s:i for i,s in enumerate(planes)}
    codes = np.array([1,3,9,27,81],dtype=int)
    vectors = np.array(list(product(range(3),repeat=5)),dtype=int)
    vec_to_id = {tuple(v):int(v@codes) for v in vectors}
    space_id = np.empty((243,243),dtype=int)
    for u in vectors:
        for v in vectors:
            space_id[vec_to_id[tuple(u)],vec_to_id[tuple(v)]] = index[row_reduce([u,v])]
    rows = np.array([list(S)+[(0,)*5]*(2-len(S)) for S in planes])
    good = np.zeros((6,len(planes)),dtype=bool)
    good[0] = True
    for i in range(1,6):
        records = json.loads((here/f"transfer{i}.json").read_text())["embeddings"]
        for rec in records:
            E = np.array(rec["equations"],dtype=int).reshape((-1,5))
            good[i] |= np.all((rows@E.T)%3==0,axis=(1,2))
    planes2=[tuple(tuple(x) for x in S) for S in spaces(5,2)]
    index2={s:i for i,s in enumerate(planes2)}
    dyadic_good=np.zeros((6,len(planes2)),dtype=bool)
    rows2=np.array([list(S)+[(0,)*5]*(2-len(S)) for S in planes2])
    for rec in json.loads((here/"dyadic.json").read_text())["records"]:
        for h in rec["transfers"]:
            E=np.array(h["equations"],dtype=int).reshape((-1,5))
            dyadic_good[rec["lattice"]]|=np.all((rows2@E.T)%2==0,axis=(1,2))
    lookup2=np.empty((32,32),dtype=int)
    codes2=np.array([1,2,4,8,16])
    for u in product(range(2),repeat=5):
        for v in product(range(2),repeat=5):
            lookup2[u@codes2,v@codes2]=index2[row_reduce([u,v],2)]
    transitions = []
    targets2=[]
    for i,edges in enumerate(data["edges"]):
        for e in edges:
            j = e["target"]
            (A,B),dyadic = edge_map(G[i],G[j],e)
            assert len(row_reduce(A)) == 1
            line = A[:,next(k for k in range(5) if any(A[:,k]))]
            source = np.where(np.all((rows@A.T)%3==0,axis=(1,2)))[0]
            base = rows[source]@B.T
            values = [((base+k*line)%3)@codes for k in range(3)]
            target = np.array([space_id[u[:,0], v[:,1]] for u in values for v in values]).T
            transitions.append((i,j,source,target))
            dest=(rows2@dyadic.T)%2@codes2
            targets2.append(lookup2[dest[:,0],dest[:,1]])
    direct = close(good,transitions,planes,G)
    scaled = np.zeros_like(good)
    scaled[[0,1,2]] = True
    scaled5 = close(scaled,transitions,planes,G)
    hosted = np.zeros_like(good)
    hosted[[0,1,2,3]] = True
    hosted0123 = close(hosted,transitions,planes,G)
    dtransitions=[]
    dedges=json.loads((here/"dyadic-edges.json").read_text())
    for i,edges in enumerate(dedges):
        for e in edges:
            j=e["target"]
            U=np.array(dyadic_columns(G[i],e["line"],e["t"])).transpose((1,0,2))
            P=np.array(e["columns"]).transpose((1,0,2))
            def lam_components(X):
                return [X.sum(axis=2)%2,X[:,:,1]%2]
            def lmul(M,N):
                a,b=M
                c,d=N
                return [(a@c)%2,(a@d+b@c)%2]
            a,b=lam_components(np.array(G[j]))
            inv=inverse3(a,2)
            T=lmul(lam_components(U),lam_components(P))
            W=lmul(lmul([inv,(-inv@b@inv)%2],[v.T for v in T]),lam_components(np.array(G[i])))
            A,B=W
            assert len(row_reduce(A,2))==1
            line=A[:,next(k for k in range(5) if any(A[:,k]))]
            source=np.where(np.all((rows2@A.T)%2==0,axis=(1,2)))[0]
            base=rows2[source]@B.T
            values=[((base+k*line)%2)@codes2 for k in range(2)]
            target=np.array([lookup2[u[:,0],v[:,1]] for u in values for v in values]).T
            l3=inverse3((U[:,:,0]@P[:,:,0])%3)
            dest=(rows@l3.T)%3@codes
            fixed=space_id[dest[:,0],dest[:,1]]
            dtransitions.append((i,j,source,target,fixed))
    def joint(mixed):
        stages=[mixed.sum(axis=(1,2)).tolist()]
        while True:
            improved=mixed.copy()
            for (i,j,source,target),target2 in zip(transitions,targets2):
                improved[i,source]|=np.all(mixed[j,target[:,:,None],target2],axis=1)
            for i,j,source,target,fixed in dtransitions:
                improved[i][:,source]|=np.all(mixed[j,fixed[:,None,None],target],axis=2)
            if np.array_equal(improved,mixed):
                break
            mixed=improved
            stages.append(mixed.sum(axis=(1,2)).tolist())
        primitive=[]
        for i in range(6):
            missed=Counter((tag(S,G[i])[0],typ(T,G[i])) for u,S in enumerate(planes) if len(S)==2
                           for v,T in enumerate(planes2) if len(T)==2 and not mixed[i,u,v])
            primitive.append({"/".join(t):v for t,v in sorted(missed.items())})
        return dict(stages=stages,primitive_missed=primitive)
    dsingle=np.zeros((6,len(planes2)),dtype=bool)
    dsingle[[0,1,2]]=True
    dstages=[dsingle.sum(axis=1).tolist()]
    while True:
        improved=dsingle.copy()
        for i,j,source,target,fixed in dtransitions:
            improved[i,source]|=np.all(dsingle[j,target],axis=1)
        if np.array_equal(improved,dsingle):
            break
        dsingle=improved
        dstages.append(dsingle.sum(axis=1).tolist())
    dmissed=[dict(Counter(str(len(s))+":"+typ(s,G[i]) for k,s in enumerate(planes2) if not dsingle[i,k])) for i in range(6)]
    mixed=joint(good[:,:,None]|dyadic_good[:,None,:])
    three=np.zeros((6,len(planes),len(planes2)),dtype=bool)
    three[[0,1,2]]=True
    mixed5=joint(three)
    return dict(unscaled6=direct, scaled5=scaled5,hosted0123=hosted0123,
                mixed6=mixed,mixedScaled5=mixed5,dyadicScaled5=dict(stages=dstages,missed=dmissed))


def close(good,transitions,planes,G):
    stages = [good.sum(axis=1).tolist()]
    while True:
        next_good = good.copy()
        for i,j,source,target in transitions:
            next_good[i,source] |= np.all(good[j,target],axis=1)
        if np.array_equal(next_good,good):
            break
        good = next_good
        stages.append(good.sum(axis=1).tolist())
    missed = [dict(Counter(str(len(s))+":"+tag(s,G[i])[0] for k,s in enumerate(planes) if not good[i,k]))
              for i in range(6)]
    return {"stages":stages,"missed":missed}


if __name__ == "__main__":
    output = run()
    (Path(__file__).parent/"closure.json").write_text(json.dumps(output,indent=2)+"\n", encoding="utf-8")
    print(json.dumps(output))
