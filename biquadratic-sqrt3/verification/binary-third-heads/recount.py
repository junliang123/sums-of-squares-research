"""Compare each saved head against an independent trace-first census."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import sys


HERE=Path(__file__).resolve().parent


def check(source,output):
    original=json.loads(source.read_bytes())
    assert original["status"]=="PASS"
    low,high,cap=(original[k] for k in ("lower_norm_exclusive","upper_norm_inclusive","upper_S_exclusive"))
    cpp=HERE/"recount.cpp"
    with TemporaryDirectory() as wd:
        exe=Path(wd)/("recount.exe" if sys.platform=="win32" else "recount")
        run(["g++","-std=c++17","-O3",str(cpp),"-o",str(exe)],check=True)
        proc=run([str(exe),*map(str,[low,high,cap])],check=True,capture_output=True,text=True)
    counts=[list(map(int,line.split())) for line in proc.stdout.splitlines()]
    assert counts==[[a,h,N,kept,short] for a,h,N,b,rays,kept,short,d in original["head_results"]]
    normalized="".join(" ".join(map(str,row))+"\n" for row in counts)
    report={"status":"PASS","per_head_counts_sha256":sha256(normalized.encode()).hexdigest(),
            "input_sha256":sha256(source.read_bytes()).hexdigest(),"recount_cpp_sha256":sha256(cpp.read_bytes()).hexdigest(),
            "script_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),"heads":len(counts),
            "covered":sum(r[3] for r in counts),"shorter":sum(r[4] for r in counts)}
    output.write_bytes((json.dumps(report,indent=2)+"\n").encode())
    print(report)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--input",type=Path,default=HERE/"results.json")
    parser.add_argument("--output",type=Path,default=HERE/"recount-results.json")
    args=parser.parse_args()
    check(args.input,args.output)
