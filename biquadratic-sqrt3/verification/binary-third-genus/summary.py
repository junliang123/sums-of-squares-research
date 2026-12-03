"""Recheck head totals and sample wedge slices from direct integer inequalities."""
from hashlib import sha256
from pathlib import Path
import json
from peeling import head_sets,small_w,cover,mul,sub,norm,conjugate,divrem


def nonnegative(x):
    return x==(0,0) or x[0]>0 and norm(x)>0


def run():
    here=Path(__file__).parent
    data=json.loads((here/"peeling.json").read_bytes())
    rows=data["heads"]
    full=json.loads((here/"square-heads.json").read_bytes())
    six={(a,2*h) for a,h,n,rec in full["heads_with_qualifying_blocks"]}
    extra=sum(five for a,b,n,models,five in rows if (a,b) not in six)
    heads=head_sets()
    examples=[]
    for A in [(53,10),(311,42),(712,356)]:
        assert A in heads
        count=0
        a,b=A
        n=norm(A)
        W=set(zip(*small_w(A)))
        direct={(u,v) for u in range(-a,a+1) for v in range(-a,a+1)
                if nonnegative((a-4*u,b-4*v)) and nonnegative((a+4*u,b+4*v))}
        assert W==direct
        found=set()
        for x,y,t in heads[A].values():
            for w in direct:
                B=tuple(-z for z in mul(t,w))
                B=divrem(B,A)[1]
                xx,rx=divrem(sub(mul(x,B),mul(y,w)),A)
                yy,ry=divrem(sub(mul(y,B),tuple(-v for v in mul(x,w))),A)
                assert rx==ry==(0,0)
                assert sub(mul(x,yy),mul(y,xx))==w
                f=mul(B,conjugate(A))
                found.add((f[0]%n)*n+f[1]%n)
                count+=1
        assert set(map(int,cover(A,heads[A])))==found
        examples.append(dict(A=A,residues=len(found),individual_integral_witnesses=count))
    assert examples
    actual=sum(r[4] for r in rows if r[2]<=5800)
    assert actual==data["actual_exhibit_classes_up_to_5800"]==102958
    out=dict(status="PASS",sample_direct_reconstruction=examples,five_row_slices=data["five_square_classes"],
             all_six_row_head_slices=full["covered_ordered_B_classes"],additional_five_row_slices=extra,
             union_ordered_slices=full["covered_ordered_B_classes"]+extra,
             syntactic_denominator=full["all_ordered_B_classes"],certified_nonempty_five_row_slices=actual)
    files=["minimum.py","minimum_check.py","minimum-results.json","peeling.py","peeling.json","square_heads.py",
           "square-heads.json","local_audit.py","local-audit.json","archive_minimum.py","archive-minimum.json",Path(__file__).name]
    out["sha256"]={f:sha256((here/f).read_bytes()).hexdigest() for f in files}
    (here/"results.json").write_bytes((json.dumps(out,indent=2)+"\n").encode())
    print({k:v for k,v in out.items() if k!="sha256"})


if __name__=="__main__":
    run()
