"""Compare all true minima of a complete nonrational slice by two different methods."""
from collections import Counter
from hashlib import sha256
from importlib.util import spec_from_file_location,module_from_spec
from pathlib import Path
import json
import minimum

HERE=Path(__file__).resolve().parent


def run():
    source=HERE.parent/"binary-six-window"/"decide.py"
    spec=spec_from_file_location("older_slice",source)
    old=module_from_spec(spec)
    spec.loader.exec_module(old)
    head=(53,5,36,30)
    forms=set(old.candidates(*head,90))
    n=2509
    direct=set()
    # On this slice Re(B^2/A)<65 and Re(D/A)<7*90, so c<695.
    num=minimum.times(minimum.times((36,30),(36,30)),(53,-10))
    assert num[0]<65*n
    for c in range(1,695):
        for e in range(-c//3-1,c//3+2):
            f=(*head,c,e)
            if not minimum.valid(f):
                continue
            ac=minimum.times((53,10),(c,2*e))
            b2=minimum.times((36,30),(36,30))
            det=(ac[0]-b2[0],ac[1]-b2[1])
            if minimum.norm(det)<8100*n:
                direct.add(f)
    assert forms==direct and forms
    histogram=Counter()
    digest=sha256()
    points=0
    in_window=0
    examples={}
    for f in sorted(forms):
        mu,vec=minimum.minimum(f)
        cross,npoints=minimum.trace_minimum(f)
        points+=npoints
        assert mu==cross and minimum.norm(minimum.evaluate(f,*vec))==mu
        c,e=f[-2:]
        residual=(c-60,2*e-30)
        assert residual[0]>0 and minimum.norm(residual)>0
        histogram[mu]+=1
        ac=minimum.times((53,10),(c,2*e))
        b2=minimum.times((36,30),(36,30))
        Ndet=minimum.norm((ac[0]-b2[0],ac[1]-b2[1]))
        true_window=(1200<mu<129600 and mu*mu<=16*Ndet<16*8100*mu)
        in_window+=true_window
        label="head_is_minimum" if mu==n else ("other_minimum_in_true_window" if true_window else "outside_true_window")
        examples.setdefault(label,dict(form=f,minimum=mu,vector=vec))
        digest.update((" ".join(map(str,[*f,mu,*vec]))+"\n").encode())
    out=dict(status="PASS",head=head,leading_norm=n,complete_reduced_slice=len(forms),
             true_minimum_is_head=histogram[n],in_true_window=in_window,
             all_at_most_five=len(forms),four_dimensional_trace_points=points,ordered_certificate_sha256=digest.hexdigest(),
             minimum_histogram=sorted(histogram.items()),examples=examples,
             minimum_source_sha256=sha256((HERE/"minimum.py").read_bytes()).hexdigest())
    (HERE/"minimum-results.json").write_bytes((json.dumps(out,indent=2)+"\n").encode())
    print({k:v for k,v in out.items() if k!="minimum_histogram"})


if __name__=="__main__":
    run()
