"""Exhaust the complement of the local head bounds and check all returned ray certificates."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
from itertools import product
from pathlib import Path
import gzip
import struct
import json
import os
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
VERIFY = HERE.parent
sys.path.insert(0, str(VERIFY/"binary-six-lifts"))
from check import seed_table

TABLE = VERIFY/"binary-third-local"/"head-cutoffs-refined.txt"
CORE = VERIFY/"binary-third-heads"/"frontier.cpp"
AUDIT = HERE/"verify_rays.cpp"

def digest(path):
    return sha256(path.read_bytes()).hexdigest()

def load_table():
    rows={}
    for line in TABLE.read_text().splitlines():
        a,h,*caps=map(int,line.split())
        assert len(caps)==32 and all(0<=c<=90 for c in caps) and (a,h) not in rows
        rows[a,h]=caps
    # Independent generation by trace, including rational heads and boundary ties.
    expected={(a,h) for a in range(1,720) for h in range(a//4+1) if 1200<a*a-12*h*h<129600}
    assert rows.keys()==expected
    return rows

def solve_head(exe,recount,seeds,work,head,caps):
    a,h=head
    config=work/f"caps-{a}-{h}.txt"
    config.write_text(" ".join(map(str,caps)),encoding="ascii")
    proc=subprocess.run([str(exe),str(seeds),"--head",str(a),str(h),str(config),str(work/f"rays-{a}-{h}.bin")],
                        capture_output=True,text=True)
    if proc.returncode:
        raise RuntimeError((head,proc.returncode,proc.stderr,proc.stdout[-500:]))
    summary=None
    checksum=None
    remaining=[]
    for line in proc.stdout.splitlines():
        label,*values=line.split()
        values=list(map(int,values))
        if label=="S":
            checksum,=values
        elif label=="R":
            assert values[:2]==[a,h] and len(values)==7
            remaining.append(values)
        else:
            assert label=="H" and values[:2]==[a,h] and len(values)==9 and summary is None
            summary=values
    n=a*a-12*h*h
    assert summary is not None and summary[2]==summary[3]==n
    assert summary[5]+sum(ray[-1] for ray in remaining)==summary[6]
    counts=subprocess.check_output([str(recount),str(a),str(h),str(config)],text=True)
    raw,retained,true_minimum,check=map(int,counts.split())
    assert summary[6]+summary[7]==raw and retained==summary[6] and 0<=true_minimum<=retained
    assert not remaining and checksum==check, (head,remaining,checksum,check)
    return summary+[true_minimum,check],remaining

def run(jobs):
    rows=load_table()
    needed={head:caps for head,caps in rows.items()
            if any(16*s*s>head[0]**2-12*head[1]**2 for s in caps)}
    assert all(h>0 for a,h in needed)
    classes=seed_table()
    seeds_bytes=bytes(int(w in classes[k]) for k in sorted(classes)
                      for w in product(range(4),range(4),range(2),range(2)))
    assert len(seeds_bytes)==16384
    with tempfile.TemporaryDirectory() as tmp:
        work=Path(tmp)
        exe=work/("cover.exe" if os.name=="nt" else "cover")
        seeds=work/"seeds.dat";seeds.write_bytes(seeds_bytes)
        subprocess.run(["g++","-std=c++17","-O3",str(AUDIT),"-o",str(exe)],check=True)
        recount=work/("recount.exe" if os.name=="nt" else "recount")
        subprocess.run(["g++","-std=c++17","-O3",str(HERE/"recount.cpp"),"-o",str(recount)],check=True)
        summaries=[];remaining=[]
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            pending=[pool.submit(solve_head,exe,recount,seeds,work,head,caps)
                     for head,caps in sorted(needed.items(),key=lambda row:-row[0][0])]
            for index,future in enumerate(as_completed(pending),1):
                record,rest=future.result()
                summaries.append(record);remaining.extend(rest)
                if index%100==0:print(index,"/",len(needed),"heads, residual rays",len(remaining),flush=True)
        summaries.sort();remaining.sort()
        archive=HERE/"witnesses.bin.gz"
        with archive.open("wb") as raw, gzip.GzipFile(filename="",mode="wb",fileobj=raw,mtime=0,compresslevel=6) as gz:
            gz.write(b"SQ6RAY01"+struct.pack("<I",len(summaries)))
            for row in summaries:
                a,h=row[:2]
                blob=(work/f"rays-{a}-{h}.bin").read_bytes()
                assert len(blob)==18*row[4]
                gz.write(struct.pack("<HHI",a,h,row[4])+blob)
    # Any uncovered ray is explicitly retained. A separate proof is needed if this list is nonempty.
    data=dict(status="PASS",all_rays_covered=not remaining,
              witness_archive_sha256=digest(archive),table_sha256=digest(TABLE),core_sha256=digest(CORE),
              audit_sha256=digest(AUDIT),recount_sha256=digest(HERE/'recount.cpp'),script_sha256=digest(Path(__file__)),
              dyadic_script_sha256=digest(VERIFY/"binary-six-lifts"/"check.py"),
              permission_bitmap_sha256=sha256(seeds_bytes).hexdigest(),
              all_balanced_heads=len(rows),active_heads=len(needed),
              active_classes=sum(16*k*k>a*a-12*h*h for (a,h),caps in rows.items() for k in caps),
              b_classes=sum(r[3] for r in summaries),rays=sum(r[4] for r in summaries),
              certified_candidates=sum(r[5] for r in summaries),retained_candidates=sum(r[6] for r in summaries),
              excluded_by_a_short_vector=sum(r[7] for r in summaries),
              actual_minimizing_head=sum(r[9] for r in summaries),
              row_columns=["a","h","N(A)","B_classes","rays","certified","retained","shorter","witness_stream_FNV64","actual_minimizing_head","target_set_FNV64_sum"],
              head_results=summaries,uncovered_rays=remaining)
    (HERE/"results.json").write_bytes((json.dumps(data,indent=2)+"\n").encode())
    print({k:v for k,v in data.items() if k not in ("head_results","uncovered_rays")},flush=True)
    print("uncovered rays",len(remaining),flush=True)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs",type=int,default=6)
    run(parser.parse_args().jobs)
