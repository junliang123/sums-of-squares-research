"""Replay each stated onset directly against the Schur inequality in every active band."""
from bisect import bisect_right
from hashlib import sha256
from math import isqrt
from pathlib import Path
import json
import refine


def run():
    root=Path(__file__).resolve().parent
    table=root/'head-cutoffs-refined.txt'
    steps,classes=refine.step_boxes()
    by_head={(a,h):[(key,classes[key]) for key in sorted(classes) if key[:2]==(a,h)]
             for a in range(4) for h in range(2)}
    checked=0
    for line in table.read_bytes().splitlines():
        a,h,*thresholds=map(int,line.split())
        if not h:continue
        mu=a*a-12*h*h
        keys=by_head[a%4,h%2]
        # The bands run upwards, separate from the downward accumulation in refine.py.
        for hi in range(5,91,5):
            if mu>=16*hi*hi:continue
            jobs={}
            for k,(key,options) in zip(thresholds,keys):
                if k>=hi or (a==4*h and key[2]==key[3]):continue
                edge=max(k,hi-5)
                if 16*edge*edge<mu:edge=0   # the effective lower endpoint is sqrt(mu)/4
                jobs.setdefault(edge,[]).append(options)
            for edge, jobs_here in jobs.items():
                good=set()
                for x,d,tg,content in refine.cover.options(a,h):
                    L=bisect_right(refine.cover.last_costs(d),d*hi//content)+1
                    for j,(z,t,y) in enumerate(steps):
                        if (x,j) in good:continue
                        c=max(2*(t*tg)**2+6*z*z,4*(t*tg)**2+3*z*z)
                        v=(3*y*L)**2
                        if edge:
                            lhs=4*d*(edge*edge-v)
                            valid=lhs>0 and lhs*lhs>mu*(c*edge)**2
                        else:
                            valid=d*(mu-16*v)>mu*c
                        if valid:good.add((x,j))
                    if all(any(opt in good for opt in job) for job in jobs_here):break
                assert all(any(opt in good for opt in job) for job in jobs_here),(a,h,hi,edge)
                checked+=len(jobs_here)
    summary=dict(status='PASS',direct_band_and_residue_checks=checked,
                 table_sha256=sha256(table.read_bytes()).hexdigest(),
                 source_sha256=sha256(Path(__file__).read_bytes()).hexdigest())
    (root/'band-results.json').write_bytes((json.dumps(summary,indent=2)+'\n').encode())
    print(summary)


if __name__=='__main__':run()
