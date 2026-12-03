"""Refine the endpoint using simultaneous dyadic steps and an optimal real t-centre."""
from bisect import bisect_right
from collections import Counter
from hashlib import sha256
from importlib.util import module_from_spec,spec_from_file_location
from itertools import product
from math import isqrt
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent
spec=spec_from_file_location('split_cover',HERE/'check.py')
cover=module_from_spec(spec)
spec.loader.exec_module(cover)
window=cover.window


def step_boxes():
    classes,_=window.dyadic_parities()
    pat=list(product((1,2),(1,2),(1,2,4)))
    per_head={}
    for key,opts in classes.items():
        choices=[]
        for x in range(4):
            boxes=[]
            for j,(zstep,tstep,ystep) in enumerate(pat):
                if any(all((x,y,z,t) in opts for y,z,t in product(range(y0,4,ystep),range(z0,2,zstep),
                            range(t0,2,tstep))) for z0,t0,y0 in product(range(zstep),range(tstep),range(ystep))):
                    boxes.append(j)
            if x==0 and key==window.EXTRA:boxes.append(pat.index((2,2,2)))
            boxes=sorted(set(boxes))
            choices.extend((x,j) for j in boxes if not any(i!=j and
                           all(u<=v for u,v in zip(pat[i],pat[j])) for i in boxes))
        per_head[key]=choices
    return pat,per_head


def cutoff_table():
    patterns,classes=step_boxes()
    grouped={(a,h):[(k,classes[k]) for k in sorted(classes) if k[:2]==(a,h)]
             for a in range(4) for h in range(2)}
    hist=Counter();rows=[]
    for q in range(34,360):
        for a,h in window.possible_heads(q):
            norm=a*a-12*h*h
            if norm<=1200:continue
            keys=grouped[a%4,h%2]
            cut=[90]*32 if h else [0]*32
            for hi in range(90,0,-5):
                if 4*hi<=q or not any(0<c<=hi for c in cut):break
                lo=hi-5
                best=[[91]*len(patterns) for x in range(4)]
                for x,d,g,content in cover.options(a,h):
                    yg=bisect_right(cover.last_costs(d),d*hi//content)+1
                    den=4*d
                    for j,(zs,ts,ys) in enumerate(patterns):
                        if not best[x][j]:continue
                        D=(q+1)*max(2*(ts*g)**2+6*zs*zs,4*(ts*g)**2+3*zs*zs)
                        T=3*ys*yg
                        if norm*den>16*den*T*T and (den*(norm-16*T*T))**2>16*D*D*norm:
                            b=0
                        else:b=(D+isqrt(D*D+4*den*den*T*T))//(2*den)+1
                        best[x][j]=min(best[x][j],b)
                for i,(k,choices) in enumerate(keys):
                    if a==4*h and k[2]==k[3]:cut[i]=0;continue
                    if cut[i]>hi or not cut[i]:continue
                    b=min(best[x][j] for x,j in choices)
                    if b<=lo:cut[i]=lo if 4*lo>q else 0
                    else:cut[i]=min(cut[i],b)
            hist.update(cut)
            rows.append(str(a)+' '+str(h)+' '+' '.join(map(str,cut)))
    path=HERE/'head-cutoffs-refined.txt'
    path.write_bytes(('\n'.join(rows)+'\n').encode())
    facts={'status':'PASS','head_rows':len(rows),'cutoff_histogram':dict(sorted(hist.items())),
           'head_table_sha256':sha256(path.read_bytes()).hexdigest(),
           'refine_script_sha256':sha256(Path(__file__).read_bytes()).hexdigest(),
           'cover_script_sha256':sha256((HERE/'check.py').read_bytes()).hexdigest()}
    (HERE/'results.json').write_bytes((json.dumps(facts,indent=2)+'\n').encode())
    print(facts,flush=True)


if __name__=='__main__':cutoff_table()
