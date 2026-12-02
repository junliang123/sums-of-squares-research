"""Enumerate reduced principal generators and bound moments of composite ideals."""
import argparse
from collections import defaultdict
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import os
import subprocess
from tempfile import TemporaryDirectory
from moments import HERE, count_four, multiply, norm_numerator, roots, trace_square

def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def run(limit):
    assert 1 <= limit <= 16000
    input_moments = HERE/"moments.json"
    data = json.loads(input_moments.read_bytes())
    assert data["source_sha256"] == digest(HERE/"moments.py")
    rows = data["rows"]
    norm_primes = [row["q"] for row in rows]
    units = [x for x in roots(1100) if abs(norm_numerator(x)) == 16]
    targets = []
    for t in roots(29*(isqrt(limit)+1)):
        n = abs(norm_numerator(t))//16
        if not n or n%2 == 0 or n>limit:
            continue
        m = n
        for q in norm_primes:
            while m%q == 0:
                m //= q
        if m != 1:
            continue
        # Every square-unit orbit has a trace minimizer. Independent Galois
        # conjugacies make the two indicated coefficients nonnegative.
        square = multiply(t,t)
        if square[1]<0 or square[2]<0 or any(trace_square(multiply(t,u))<trace_square(t) for u in units):
            continue
        targets.append((n,t))
    targets.sort()
    with TemporaryDirectory(prefix="k313-blocks-") as tmp:
        exe = Path(tmp)/("count.exe" if os.name=="nt" else "count")
        subprocess.run(["g++","-O3","-std=c++17",str(HERE/"count.cpp"),"-o",str(exe)],check=True)
        inputs = "".join(" ".join(map(str,t))+"\n" for n,t in targets)
        result=subprocess.run([str(exe)],input=inputs,text=True,stdout=subprocess.PIPE,check=True)
    values=list(map(int,result.stdout.split()))
    assert len(values)==len(targets) and all(x>0 and x%8==0 for x in values)
    maximum=defaultdict(int)
    python_crosschecks = 0
    for (n,t),count in zip(targets,values):
        if n<=500:
            assert count == count_four(t,units)
            python_crosschecks += 1
        maximum[n]=max(maximum[n],count//8)
    for row in rows:
        # The same norm can have several distributions across conjugate primes.
        for k,value in enumerate(row["r4"]):
            if row["q"]**k <= limit:
                assert maximum[row["q"]**k] >= value//8
    return dict(status="PASS", source_sha256=digest(Path(__file__)), counter_sha256=digest(HERE/"count.cpp"),
                common_sha256=digest(HERE/"moments.py"), moments_sha256=digest(input_moments),
                limit=limit, tested=len(targets), python_crosschecks=python_crosschecks,
                maximum_r4_divided_by_eight=maximum)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit",type=int,default=16000)
    parser.add_argument("--output",type=Path,default=HERE/"blocks.json")
    args=parser.parse_args()
    data=run(args.limit)
    args.output.write_text(json.dumps(data,indent=2)+"\n",encoding="utf-8")
    print("PASS",data["tested"],len(data["maximum_r4_divided_by_eight"]))
