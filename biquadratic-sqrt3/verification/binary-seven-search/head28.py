"""Rebuild every head-28 lift and independently check coverage and witnesses."""
from collections import Counter
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path
from subprocess import PIPE, Popen, run
from tempfile import TemporaryDirectory
import sys

import search


HERE = Path(__file__).resolve().parent
OLD = search.REFERENCE
CPP = HERE / "head28.cpp"
BOUND = 58**2 * 676


def independent_intervals():
    """For each (u,v,e) solve two linear walls then the monotone norm bound."""
    intervals = {}
    residues = set()
    for u in range(-23, 24):
        for v in range(-17, 18):
            center0, center1 = 28*u-18*v, 28*v-6*u
            if not (-338 <= center0 < 338 and -338 <= center1 < 338):
                continue
            residues.add((center0 % 676, center1 % 676))
            b0, b1 = u*u+3*v*v, 2*u*v
            for e in range(-150, 151):
                U0 = -24336*e - 892*b0 + 1008*b1
                V0 = 37856*e + 336*b0 - 892*b1
                first = max(1, -((U0+2*V0)//10816), -((U0-2*V0)//27040))

                def norm(c):
                    return (28*c+36*e-b0)**2 - 3*(6*c+56*e-b1)**2

                # The balanced cone consists of total-positive H plus the origin.
                # Increasing c moves H along 1/A, whose two embeddings are positive.
                if norm(first) == 0:
                    first += 1
                if first > 450 or norm(first) >= BOUND:
                    continue
                assert norm(451) >= BOUND and norm(first) > 0
                lo, hi = first, 451
                while hi-lo > 1:
                    mid = (hi+lo)//2
                    if norm(mid) < BOUND:
                        lo = mid
                    else:
                        hi = mid
                intervals[u,v,e] = [first, lo]
    assert len(residues) == 676
    return intervals


def verify_square_head(u,v,c,e,y,z,t,method):
    # p=(4,3), q=(0,1). Orthogonally project each remaining vector away from I2.
    k, l = u-3*z-3*t, v-t-3*z
    P = 16*(c-3*y-t*t)-k*k
    Q = 16*(y-z*z)-l*l
    R = 16*(e-t*z)-k*l
    numerator = P*Q-R*R
    assert min(P,Q,numerator) >= 0 and numerator % 16 == 0
    if method == 2:
        assert numerator == 0
        return
    d = numerator//16
    assert d > 0
    while d % 4 == 0:
        d //= 4
    assert d % 8 != 7


def verify():
    spec = spec_from_file_location("rational_leading", OLD)
    reference = module_from_spec(spec)
    spec.loader.exec_module(reference)
    intervals = independent_intervals()
    count = sum(last-first+1 for first,last in intervals.values())
    slices = Counter()
    methods = Counter()
    heads = Counter()
    rejected = []
    digest = sha256()
    with TemporaryDirectory() as temp:
        exe = Path(temp) / ("head28.exe" if sys.platform == "win32" else "head28")
        run(["g++", "-O3", "-std=c++17", str(CPP), "-o", str(exe)], check=True)
        with Popen([str(exe)], stdout=PIPE, stderr=PIPE) as proc:
            for raw in proc.stdout:
                digest.update(raw.rstrip()+b"\n")
                u,v,c,e,method,x,y,z,t = map(int, raw.split())
                first,last = intervals[u,v,e]
                assert first == c <= last
                intervals[u,v,e][0] += 1
                methods[method] += 1
                heads[x] += 1
                slices[u,v] += 1
                if method == 0:
                    assert reference.lift_status((28,6),(u,v),(c,2*e)) == "no_lift"
                    rejected.append([u,v,c,e])
                    continue
                assert method in (1,2)
                if x == 1:
                    verify_square_head(u,v,c,e,y,z,t,method)
                    continue
                matrix = search.build_lift((28,3,u,v,c,e),(x,y,z,t))
                if method == 1:
                    assert search.test_lift(matrix) == ("six", None)
                else:
                    assert 0 <= reference.gram_rank(matrix) <= 3
            reported = list(map(int, proc.stderr.read().split()))
            assert proc.wait() == 0
    assert all(first == last+1 for first,last in intervals.values())
    assert reported == [676,count]+[methods[i] for i in range(8)]+[heads[i] for i in range(10)]
    assert sum(methods.values()) == count and len(slices) == 676
    assert methods == {0:53,1:860744,2:3983}
    rows = [f"{u} {v} {n}\n" for (u,v),n in sorted(slices.items())]
    return {
        "status":"PASS", "script_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
        "dependencies_sha256":{path.name if path != OLD else "rational-leading/check.py":
                               sha256(path.read_bytes()).hexdigest() for path in [CPP, Path(search.__file__), OLD]},
        "head":[28,6], "norm_head":676, "strict_norm_D_upper":BOUND,
        "B_residues":len(slices), "nonempty_B_e_intervals":len(intervals), "targets":count,
        "rank_four_six":methods[1], "rank_at_most_three":methods[2],
        "no_psd_lift":methods[0], "requires_seven":0,
        "counts_by_x_including_zero_for_no_lift":dict(sorted(heads.items())),
        "LF_witness_rows_sha256":digest.hexdigest(),
        "sorted_u_v_slice_counts_sha256":sha256("".join(rows).encode()).hexdigest(),
        "all_no_lift_as_u_v_c_e":rejected,
    }


if __name__ == "__main__":
    result = verify()
    (HERE / "head28-results.json").write_bytes((json.dumps(result, indent=2)+"\n").encode())
    print(result["status"], result["targets"], result["LF_witness_rows_sha256"])
