"""Compare the independent horizontal census with the column enumeration at every height."""
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import os
import subprocess

from local import HERE, RADICANDS, mul, radical


def from_half(v):
    a,b,c,d=v
    assert (a-c)%2==(b-d)%2==0
    return (a-c)//2,c,(b-d)//2,d


def run():
    primary=HERE.parent/"k313-compression"
    report=json.loads((primary/"results.json").read_bytes())
    unit_table=HERE.parent/"exceptional-frontier"/"results.json"
    field,=(f for f in json.loads(unit_table.read_bytes())["fields"] if f["field"]==[3,13])
    walls=[]
    for row in field["certifying_unit_numerators"]:
        z=from_half(row)
        coeff=list(radical(mul(z,z)))
        coeff[0]-=2
        walls.append([x*r for x,r in zip(coeff,RADICANDS)])
    source=HERE/"census.cpp"
    with TemporaryDirectory(prefix="k313-horizontal-") as tmp:
        exe=Path(tmp)/("census.exe" if os.name=="nt" else "census")
        subprocess.run(["g++","-O3","-std=c++17",source,"-o",exe],check=True)
        stdin=str(len(walls))+"\n"+"".join(" ".join(map(str,v))+"\n" for v in walls)
        output=subprocess.run([exe],input=stdin,text=True,capture_output=True,check=True).stdout
    rows=[list(map(int,row.split())) for row in output.splitlines()]
    assert [r[0] for r in rows]==list(range(501,2157))
    assert sum(r[1] for r in rows)==report["candidates"]
    # The main program records every height, including empty slices.
    raw="".join(" ".join(map(str,v))+"\n" for v in rows).encode("ascii")
    digest=sha256(raw).hexdigest()
    assert digest==report["all_height_census_sha256_lf"]
    return {"status":"PASS","script_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
            "cpp_sha256":sha256(source.read_bytes()).hexdigest(),"local_sha256":sha256((HERE/"local.py").read_bytes()).hexdigest(),
            "limit":500000000,"heights_including_empty":len(rows),"nonempty_heights":sum(bool(r[1]) for r in rows),
            "candidates":sum(r[1] for r in rows),"height_census_sha256_lf":digest}


if __name__=="__main__":
    data=run()
    (HERE/"census-results.json").write_text(json.dumps(data,indent=2)+"\n",encoding="utf-8")
    print(data)
