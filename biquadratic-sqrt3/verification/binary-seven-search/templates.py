"""Seven fixed dyadic templates for every binary coefficient tuple modulo 8."""

from collections import Counter
from hashlib import sha256
from itertools import product
from pathlib import Path
import importlib.util
import json

HERE=Path(__file__).resolve().parent
# First four entries give P in row order, followed by t and the optional r shear.
TEMPLATES=((0,0,0,-1,1,0),(0,1,-1,0,1,0),(0,1,0,-1,1,0),(0,1,-1,0,1,1),
           (0,1,-1,-1,1,0),(0,0,-1,0,0,1),(0,0,0,-1,0,1))
GOOD={1,2,3,5,6}


def shear(f):
    a,h,u,v,c,e=f
    return a,h,u+6*h,v+a,c+6*v+3*a,e+u+3*h


def parameters(template):
    i,k,j,l,t,_=template
    return i*i+j*j,k*k+l*l,i*k+j*l,t


def determinant(f,params):
    a,h,u,v,c,e=f
    x,y,z,t=params
    aa,bb,cc,j=a-3*x,u-3*z,c-3*y,v-t
    return ((aa*cc-bb*bb)*(x*y-z*z)+(h*e-j*t)**2
            -cc*(y*h*h-2*z*h*j+x*j*j)-aa*(y*t*t-2*z*t*e+x*e*e)
            +2*bb*(y*h*t-z*(h*e+t*j)+x*e*j))


def run():
    assert __debug__
    spec=importlib.util.spec_from_file_location("gram_search",HERE/"search.py")
    gram=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(gram)
    params=[parameters(row) for row in TEMPLATES]
    by_first=Counter()
    counts=Counter()
    for f in product(range(8),repeat=6):
        for i,template in enumerate(TEMPLATES):
            transformed=shear(f) if template[-1] else f
            v=determinant(transformed,params[i])
            if v%8 in GOOD:
                # Independent expansion along the first row of the full Gram.
                assert v==gram.leading(gram.build_lift(transformed,params[i]))[-1]
                by_first[i]+=1
                counts[v%8]+=1
                break
        else:
            raise AssertionError(f)
    assert list(by_first[i] for i in range(7))==[163840,61440,21504,10240,3712,896,512]
    assert sum(by_first.values())==8**6
    # Exact constants in the large-minimum theorem; sqrt(110)<21/2.
    assert 31**2>960  # pi>31/10 implies pi²/96>1/10
    assert 4*(1+4**2*10)+4**2==660
    # For mu >=10^30 the normalized smallest eigenvalue dominates all rounding.
    # With z=sqrt(k) and k=sqrt(mu), z>=3*10^7 at this threshold.
    z=30_000_000
    assert z**4<=10**30
    assert z*z>15840*(1640*z+2041) and 2*z>15840*1640
    return {"status":"PASS","script_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
            "gram_checker_sha256":sha256((HERE/"search.py").read_bytes()).hexdigest(),
            "modulus":8,"templates":TEMPLATES,"tuples":sum(by_first.values()),
            "first_template_counts":[by_first[i] for i in range(7)],
            "certified_determinant_residue_counts":dict(sorted(counts.items())),
            "large_minimum_six_bound_inclusive":10**30}


if __name__=="__main__":
    result=run()
    (HERE/"template-results.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")
    print(result["tuples"],result["first_template_counts"])
