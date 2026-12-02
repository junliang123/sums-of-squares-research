"""Rebuild the K(6,14) finite certificate and verify each remaining five-root identity."""
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import os
import subprocess
from spectrum import HERE, mult, norm16

LIMIT=1_100_000_000
UNITS=HERE.parent/"exceptional-frontier"/"results.json"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def validate(z):
    a,b,c,d=z
    assert not (a-d)%2 and not (b-c)%2


def run():
    data=json.loads(UNITS.read_bytes())
    row,=(r for r in data["fields"] if r["field"]==[6,14])
    assert row["minimum_norm"]=="1/1764" and data["script_sha256"]==digest(UNITS.with_name("check.py"))
    units=row["certifying_unit_numerators"]
    for u in units:
        validate(u)
        assert abs(norm16(u))==16
    text=str(len(units))+"\n"+"".join(" ".join(map(str,u))+"\n" for u in units)
    with TemporaryDirectory(prefix="k614-check-") as tmp:
        root=Path(tmp)
        suffix=".exe" if os.name=="nt" else ""
        exes=[]
        for name in ("cover","residual"):
            exe=root/(name+suffix)
            subprocess.run(["g++","-O3","-std=c++17",HERE/(name+".cpp"),"-o",exe],check=True)
            exes.append(exe)
        heights=root/"heights"
        cover=subprocess.run([exes[0],str(LIMIT),heights],input=text,text=True,capture_output=True,check=True)
        keys=cover.stderr.split()
        counts=dict(zip(keys[::2],map(int,keys[1::2])))
        print(counts,flush=True)
        data=heights.read_text().splitlines()
        rows=[list(map(int,line.split())) for line in data]
        assert [r[0] for r in rows]==list(range(501,counts["max_a"]+1))
        assert sum(r[1] for r in rows)==counts["candidates"]
        extra=subprocess.run([exes[1]],input=cover.stdout,text=True,capture_output=True)
        if extra.returncode:
            raise RuntimeError(extra.stderr)
        targets=cover.stdout.splitlines()
        certificates=extra.stdout.splitlines()
        assert len(certificates)==len(targets)==counts["left"]
        for target,rec in zip(targets,certificates):
            v=list(map(int,rec.split()))
            assert len(v)==24 and list(map(int,target.split()))==v[:4]
            squares=[]
            for i in range(4,24,4):
                z=v[i:i+4]
                validate(z)
                squares.append(mult(z,z))
            assert tuple(map(sum,zip(*squares)))==tuple(v[:4])
        assert counts["candidates"]==counts["two_plus_three"]+len(targets)
        cert="\n".join(line.rstrip() for line in certificates)+"\n"
        (HERE/"five-roots.txt").write_bytes(cert.encode("ascii"))
        assert 256*1764*7**4<LIMIT and 6*LIMIT//7>867943125
        return {"status":"PASS","script_sha256":digest(Path(__file__)),"spectrum_source_sha256":digest(HERE/"spectrum.py"),
                "cover_sha256":digest(HERE/"cover.cpp"),"residual_sha256":digest(HERE/"residual.cpp"),
                "unit_table_sha256":digest(UNITS),"norm_limit":LIMIT,**counts,"unresolved":0,
                "witnesses_sha256_lf":sha256(cert.encode()).hexdigest(),
                "height_census_sha256_lf":sha256(("\n".join(data)+"\n").encode()).hexdigest()}


if __name__=="__main__":
    result=run()
    (HERE/"finite-results.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(result)
