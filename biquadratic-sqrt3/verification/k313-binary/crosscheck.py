"""Cross-check bounded determinant slices by enumerating D before C."""
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import check


def determinants(a, b, radius):
    # The necessary congruence is D=-B^2 mod A and C has even radical coefficient.
    n=check.norm(a)
    bs=(b[0]**2+3*b[1]**2,2*b[0]*b[1])
    answer=set()
    for d in range(radius+1):
        for f in range(-(d//2),d//2+1):
            u,v=d+bs[0],f+bs[1]
            s,t=a[0]*u-3*a[1]*v,a[0]*v-a[1]*u
            if s%n==0 and t%(2*n)==0:
                answer.add(((s//n,t//n),(d,f)))
    return answer


def main():
    here=Path(__file__).resolve().parent
    report=json.loads((here/"results.json").read_text(encoding="utf-8"))
    assert report["status"]=="PASS" and report["leading_norm"]==500
    assert sha256((here/"check.py").read_bytes()).hexdigest()==report["checker_sha256"]
    counts=[]
    for a in ((4,2),(13,6),(21,2),(36,18),(44,22)):
        for b in ((0,0),(1,0),(-3,5),(-8,-3)):
            for radius in (37,252):
                direct=determinants(a,b,radius)
                generated=set(check.small_diagonals(a,check.times(b,b),radius))
                assert direct==generated
                counts.append(len(direct))
    # Check local witnesses without using the main checker's multiplication.
    mod8=set()
    for a,b,x,y,t in report["dyadic_mod8"]:
        assert sum(x)%2
        u=sum(w*(z[0]**2+3*z[1]**2) for w,z in ((1,x),(1,y),(2,t)))
        v=sum(2*w*z[0]*z[1] for w,z in ((1,x),(1,y),(2,t)))
        assert (u%8,v%8)==(a,b)
        mod8.add((a,b))
    assert mod8=={(i,j) for i,j in product(range(8),repeat=2) if j%2==0 and (i%2 or j%4==0)}
    special=next(r for r in report["heads"] if r["A"]==[36,18])
    assert len(set(map(tuple,special["missing_residues"])))==108
    assert all(sum(b)%2 and b[0]%3 for b in special["missing_residues"])
    assert special["third_tail"]["determinant_cones"]==324
    out=dict(status="PASS",script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
             primary_output_sha256=sha256((here/"results.json").read_bytes()).hexdigest(),
             determinant_slices=len(counts),candidates=sum(counts),slice_counts=counts,dyadic_classes=len(mod8))
    (here/"crosscheck-results.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8")
    print(out)


if __name__=="__main__":
    main()
