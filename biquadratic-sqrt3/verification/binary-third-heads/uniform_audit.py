"""Recheck ray endpoint membership and every full-matrix certificate for the two theorem bands."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import sys

import check


HERE=check.HERE


def audit(files,jobs):
    input_hashes={}
    bands=[]
    with TemporaryDirectory() as wd:
        temp=Path(wd)
        seeds=temp/"permissions.bin"
        seeds.write_bytes(check.seed_bytes())
        exe=temp/("verify.exe" if sys.platform=="win32" else "verify")
        cpp=HERE/"verify_uniform.cpp"
        run(["g++","-O3","-std=c++17",str(cpp),"-o",str(exe)],check=True)
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            for file in files:
                data=json.loads(file.read_bytes())
                low,high,s=(data[k] for k in ("lower_norm_exclusive","upper_norm_inclusive","upper_S_exclusive"))
                def section(start):
                    result=run([str(exe),str(seeds),str(start),str(min(start+100,high)),str(s),"1"],
                               capture_output=True,check=True,text=True)
                    rows=[]
                    for line in result.stdout.splitlines():
                        kind,*v=line.split()
                        assert kind=="H",line
                        a,h,n,b,rays,total,kept,short,digest=map(int,v)
                        assert total==kept
                        rows.append([a,h,n,b,rays,kept,short,digest])
                    return rows
                rows=sorted(r for batch in pool.map(section,range(low,high,100)) for r in batch)
                assert rows==data["head_results"]
                input_hashes[file.name]=sha256(file.read_bytes()).hexdigest()
                bands.append({"lower":low,"upper":high,"S_exclusive":s,"heads":len(rows),
                              "endpoint_and_full_matrix_certificates":sum(r[4] for r in rows)})
    sources=[Path(__file__),cpp,check.CPP,Path(check.__file__),check.DYADIC]
    return {"status":"PASS","sources":{p.relative_to(HERE.parent).as_posix():sha256(p.read_bytes()).hexdigest()
                                       for p in sources},"inputs":input_hashes,"bands":bands}


if __name__=="__main__":
    result=audit([HERE/"results.json",HERE/"uniform40-results.json"],4)
    (HERE/"uniform-audit-results.json").write_bytes((json.dumps(result,indent=2)+"\n").encode())
    print(result["status"],result["bands"])
