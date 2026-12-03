"""Stream and validate complete uniform-cap minimizing-head runs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
import json
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import sys


HERE = Path(__file__).resolve().parent
CPP = HERE / "frontier.cpp"
DYADIC = HERE.parent / "binary-six-lifts" / "check.py"


def seed_bytes():
    spec = spec_from_file_location("third_seed_basis", DYADIC)
    dyadic = module_from_spec(spec)
    spec.loader.exec_module(dyadic)
    table = dyadic.seed_table()
    patterns = list(product(range(4),range(4),range(2),range(2)))
    return bytes(p in table[k] for k in sorted(table) for p in patterns)


def run_all(lower, upper, cap, jobs):
    source_hash = sha256(CPP.read_bytes()).hexdigest()
    database = seed_bytes()
    with TemporaryDirectory() as temp:
        root = Path(temp)
        exe = root / ("frontier.exe" if sys.platform == "win32" else "frontier")
        run(["g++","-O3","-std=c++17",str(CPP),"-o",str(exe)], check=True)
        seeds = root / "seeds.dat"
        seeds.write_bytes(database)
        def segment(lo):
            hi = min(lo+25,upper)
            completed = run([str(exe),str(seeds),str(lo),str(hi),str(cap),"1"],
                            check=True, capture_output=True, text=True)
            out = []
            for line in completed.stdout.splitlines():
                kind,*numbers = line.split()
                assert kind == "H", line
                a,h,N,b,rays,covered,total,short,digest = map(int,numbers)
                assert lo<N<=hi and a*a-12*h*h==N and b==N and covered==total
                out.append([a,h,N,b,rays,total,short,digest])
            return out
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            records = sorted(row for part in pool.map(segment,range(lower,upper,25)) for row in part)
    actual = {(a,h) for a,h,*rest in records}
    expected = {(a,h) for a in range(1,2*upper+1) if a*a<=4*upper
                for h in range(1,a//4+1) if lower<a*a-12*h*h<=upper}
    assert actual==expected and len(actual)==len(records)
    assert source_hash==sha256(CPP.read_bytes()).hexdigest()
    return {
        "status":"PASS","lower_norm_exclusive":lower,"upper_norm_inclusive":upper,"upper_S_exclusive":cap,
        "script_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),"frontier_cpp_sha256":source_hash,
        "seed_source_sha256":sha256(DYADIC.read_bytes()).hexdigest(),"seed_bytes_sha256":sha256(database).hexdigest(),
        "nonrational_heads":len(records),"B_residues":sum(row[3] for row in records),
        "certified_rays":sum(row[4] for row in records),"finite_targets_in_rays":sum(row[5] for row in records),
        "targets_with_smaller_vector":sum(row[6] for row in records), "uncovered":0,
        "row_schema":["a","h","N(A)","B_residues","rays","covered_targets","smaller_vector","witness_digest_u64"],
        "head_results":records,
    }


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--lower",type=int,default=1200)
    parser.add_argument("--upper",type=int,default=2500)
    parser.add_argument("--cap",type=int,default=50)
    parser.add_argument("--jobs",type=int,default=4)
    parser.add_argument("--output",type=Path,default=HERE/"results.json")
    args=parser.parse_args()
    answer=run_all(args.lower,args.upper,args.cap,args.jobs)
    args.output.write_bytes((json.dumps(answer,indent=2)+"\n").encode())
    print({key:answer[key] for key in ["status","nonrational_heads","certified_rays","finite_targets_in_rays","uncovered"]})
