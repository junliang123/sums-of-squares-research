"""Independently audit every reduced height in the other three candidate fields."""
from fractions import Fraction
from hashlib import sha256
from math import gcd, isqrt
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import json
import os
import subprocess

HERE=Path(__file__).resolve().parent
UNITS=HERE.parent/"exceptional-frontier"/"results.json"


def run(m,s,primary):
    report=json.loads(primary.read_bytes())
    g=gcd(m,s)
    t=m*s//(g*g)
    field,=(f for f in json.loads(UNITS.read_bytes())["fields"] if f["field"]==[m,s])
    limit=report.get("norm_limit_inclusive") or report["norm_limit"]
    delta=Fraction(field["minimum_norm"])
    max_a=isqrt(isqrt(16*limit*delta.denominator//delta.numerator))
    assert max_a==report["max_a"]
    walls=[]
    for a,b,c,d in field["certifying_unit_numerators"]:
        # Compute coordinates of u^2-1 by multiplying all 16 pairs of basis elements.
        rad=[1,m,s,t]
        coords=[a,b,c,d]
        form=[-4,0,0,0]
        for i in range(4):
            for j in range(4):
                k=i^j
                weight=isqrt(rad[i]*rad[j]//rad[k])
                assert weight*weight*rad[k]==rad[i]*rad[j]
                form[k]+=weight*coords[i]*coords[j]
        walls.append([r*x for r,x in zip(rad,form)])
    source=HERE/"other-census.cpp"
    with TemporaryDirectory(prefix="biquad-census-") as temp:
        exe=Path(temp)/("census.exe" if os.name=="nt" else "census")
        subprocess.run(["g++","-O3","-std=c++17",source,"-o",exe],check=True)
        pre=f"{m} {s} {g} {limit} {max_a}\n{len(walls)}\n"
        stdin=pre+"".join(" ".join(map(str,row))+"\n" for row in walls)
        result=subprocess.run([exe],input=stdin,text=True,capture_output=True,check=True)
    rows=[list(map(int,z.split())) for z in result.stdout.splitlines()]
    assert [row[0] for row in rows]==list(range(501,max_a+1))
    candidates=sum(row[1] for row in rows)
    digest=sha256(result.stdout.encode("ascii")).hexdigest()
    assert candidates==report["candidates"]
    assert digest==(report.get("all_height_census_sha256_lf") or report["height_census_sha256_lf"])
    return dict(field=[m,s],norm_limit=limit,max_a=max_a,candidates=candidates,
                nonempty_heights=sum(bool(r[1]) for r in rows),height_census_sha256_lf=digest)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("m",type=int)
    parser.add_argument("s",type=int)
    parser.add_argument("report",type=Path)
    args=parser.parse_args()
    report={"status":"PASS","script_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
            "cpp_sha256":sha256((HERE/"other-census.cpp").read_bytes()).hexdigest(),
            **run(args.m,args.s,args.report)}
    (HERE/f"k{args.m}{args.s}-census.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(report)
