"""Reproduce the old head-cone enumeration above norm 500, one exact computation per head."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from importlib.util import spec_from_file_location, module_from_spec
from math import isqrt
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
BASE = HERE.parent/"k313-binary"/"check.py"


def compute(head):
    spec = spec_from_file_location("previous_head_cones",BASE)
    old = module_from_spec(spec)
    spec.loader.exec_module(old)
    return old.check_head(head)


def needed(limit):
    return sorted(((a,b) for a in range(1,isqrt(4*limit)+1)
                   for b in range(2,a//2+1,2) if 500 < a*a-3*b*b <= limit),
                  key=lambda h:(h[0]**2-3*h[1]**2,h))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit",type=int,default=1200)
    parser.add_argument("--jobs",type=int,default=3)
    parser.add_argument("--cache",type=Path,help="Optional newline JSON of previously computed complete head records")
    parser.add_argument("--output",type=Path,default=HERE/"head-results.json")
    args=parser.parse_args()
    ordered = needed(args.limit)
    rows = {}
    if args.cache and args.cache.exists():
        for line in args.cache.read_text(encoding="utf8").splitlines():
            row=json.loads(line)
            rows[tuple(row["A"])]=row
    remaining = [h for h in ordered if h not in rows]
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for head,row in zip(remaining,pool.map(compute,remaining)):
            assert tuple(row["A"])==head
            rows[head]=row
            if args.cache:
                with args.cache.open("a",encoding="utf8") as f:
                    f.write(json.dumps(row,separators=(",",":"))+"\n")
    ordered_rows=[rows[h] for h in ordered]
    supplements=[row["A"] for row in ordered_rows if row["missing_residues"]]
    assert all(row["norm"]==a*a-3*b*b for (a,b),row in zip(ordered,ordered_rows))
    data=dict(status="PASS",scope="complete enumeration of balanced nonrational heads and their cone coverage; listed gaps need separate proofs",
              leading_norm_max=args.limit,nonrational_heads=len(ordered),heads_needing_supplement=supplements,
              possible_inner_product_residues=sum(row["possible_residues"] for row in ordered_rows),
              cone_residues=sum(row["cone_residues"] for row in ordered_rows),
              script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
              base_sha256=sha256(BASE.read_bytes()).hexdigest(),heads=ordered_rows)
    args.output.write_bytes((json.dumps(data,indent=2)+"\n").encode())
    print(len(ordered_rows),"heads,",supplements,"require supplements")


if __name__=="__main__":
    main()
