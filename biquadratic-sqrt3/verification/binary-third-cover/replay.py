"""Verify the saved six-square witnesses and replay an independent enumeration of their domain."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import gzip
import json
import os
import struct
import subprocess
import tempfile
import cover


def replay(jobs):
    here=Path(__file__).resolve().parent
    archive=here/"witnesses.bin.gz"
    table=cover.load_table()
    expected={head for head,caps in table.items()
              if any(16*k*k>head[0]**2-12*head[1]**2 for k in caps)}
    records=json.loads((here/"results.json").read_bytes())
    assert cover.digest(archive)==records["witness_archive_sha256"]
    previous={tuple(row[:2]):row for row in records["head_results"]}
    assert previous.keys()==expected
    with tempfile.TemporaryDirectory() as temp:
        work=Path(temp)
        exe=work/("validate.exe" if os.name=="nt" else "validate")
        count=work/("count.exe" if os.name=="nt" else "count")
        for source,out in [(cover.AUDIT,exe),(here/"recount.cpp",count)]:
            subprocess.run(["g++","-O3","-std=c++17",str(source),"-o",str(out)],check=True)
        all_seeds=cover.seed_table()
        seed=work/"seeds.dat"
        seed.write_bytes(bytes(w in all_seeds[k] for k in sorted(all_seeds)
                         for w in cover.product(range(4),range(4),range(2),range(2))))
        with gzip.open(archive,"rb") as f:
            assert f.read(8)==b"SQ6RAY01"
            heads,=struct.unpack("<I",f.read(4))
            assert heads==len(expected)
            seen=set()
            for i in range(heads):
                a,h,length=struct.unpack("<HHI",f.read(8))
                assert (a,h) in expected and (a,h) not in seen
                seen.add((a,h))
                assert length==previous[a,h][4]
                data=f.read(18*length)
                assert len(data)==18*length
                (work/f"{a}-{h}.bin").write_bytes(data)
            assert f.read(1)==b"" and seen==expected
        def verify(head):
            a,h=head;ref=previous[head]
            config=work/f"{a}-{h}.txt"
            config.write_text(" ".join(map(str,table[head])),encoding="ascii")
            out=subprocess.check_output([str(exe),str(seed),"--replay",str(a),str(h),str(config),
                                         str(work/f"{a}-{h}.bin")],text=True)
            rays,valid,fingerprint=map(int,out.split())
            out=subprocess.check_output([str(count),str(a),str(h),str(config)],text=True)
            raw,available,attains,other=map(int,out.split())
            # Each accepted point lies in the independently counted set. Disjoint
            # certified rays of equal total cardinality exhaust it; no hash assumption.
            assert valid==available==ref[6] and rays==ref[4] and attains==ref[9]
            assert raw==available+ref[7] and fingerprint==other==ref[10]
            return rays,valid,attains
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            totals=list(map(sum,zip(*pool.map(verify,sorted(expected)))))
    output=dict(status="PASS",scope="saved certificates, disjointness, independent full cardinality and true minima",
                heads=len(expected),rays=totals[0],covered=totals[1],actual_minimizing_head=totals[2],
                script_sha256=cover.digest(Path(__file__)),archive_sha256=cover.digest(archive),
                ray_checker_sha256=cover.digest(cover.AUDIT),independent_count_sha256=cover.digest(here/"recount.cpp"),
                head_data_sha256=cover.digest(here/"results.json"),local_cutoffs_sha256=cover.digest(cover.TABLE))
    (here/"replay-results.json").write_bytes((json.dumps(output,indent=2)+"\n").encode())
    print(output)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs",type=int,default=6)
    replay(parser.parse_args().jobs)
