"""Bind the four independent sets of computations for the binary six-square decision."""
from collections import Counter
from hashlib import sha256
from math import isqrt
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
VERIFY = HERE.parent
ROOT = VERIFY.parent


def read(p):
    return json.loads((VERIFY/p).read_bytes())


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def run():
    prior = read("k313-binary/results.json")
    scalar = read("rational-leading/results.json")
    new = read("binary-six-window/head-results.json")
    primitive = read("binary-seven-search/primitive-heads-results.json")
    special = read("binary-seven-search/head28-results.json")
    assert prior["status"]==scalar["status"]==new["status"]==primitive["status"]==special["status"]=="PASS"
    assert prior["leading_norm"]==500
    limit = new["leading_norm_max"]
    assert limit==1200 and isqrt(limit)<=scalar["leading_bound"]==50
    heads = {(a,b) for a in range(1,isqrt(4*limit)+1) for b in range(2,a//2+1,2)
             if 500<a*a-3*b*b<=limit}
    assert heads=={tuple(k["A"]) for k in new["heads"]}
    assert len(heads)==len(new["heads"])==primitive["nonrational_heads"]==130
    assert new["heads_needing_supplement"]==[[28,6]]
    missing, = primitive["all_heads_with_neither_primitive_model"]
    exceptional, = (row for row in new["heads"] if row["missing_residues"])
    assert exceptional["A"]==missing["head"]==special["head"]==[28,6]
    assert len(exceptional["missing_residues"])==missing["missing_count"]==338
    raw="".join("%d %d\n" % tuple(row) for row in sorted(exceptional["missing_residues"])).encode()
    assert sha256(raw).hexdigest()==missing["missing_u_v_LF_sha256"]
    assert special["requires_seven"]==0 and special["B_residues"]==676
    assert special["strict_norm_D_upper"]==676*58**2
    assert special["targets"]==sum(special[k] for k in ("rank_four_six","rank_at_most_three","no_psd_lift"))
    finite=Counter()
    for row in new["heads"]:
        assert row["cone_residues"]+len(row["missing_residues"])==row["possible_residues"]
        finite.update(row["finite_complement"])
    assert not set(finite)-{"height","extra_cone","ternary","six_embedding","rank_three","no_lift"}
    windows = read("binary-six-lifts/window.json")
    coarse = read("binary-six-window/results.json")
    tests = read("binary-seven-search/results.json")["search"]
    extra = read("binary-seven-search/interval-results.json")
    assert windows["status"]==coarse["status"]=="PASS"
    assert windows["upper_S_exclusive"]==coarse["S_threshold_inclusive"]==356
    smax = windows["lower_S_inclusive"]
    assert smax==90 and tests["tested_forms"]==6144 and tests["remaining"]==extra["remaining"]==0
    genus=read("binary-six-genus/main-results.json")
    assert genus["representatives"]==6 and all(sum(row)==40 for row in genus["neighbors"])
    assert all(digest(VERIFY/"binary-six-genus"/p)==v for p,v in genus["sha256"].items())
    data_files={}
    for name in ("binary-six-window","binary-six-lifts","binary-seven-search","binary-six-genus"):
        for p in sorted((VERIFY/name).iterdir()):
            if p.suffix in (".py",".cpp",".json") and p.name!="release-results.json":
                data_files[p.relative_to(ROOT).as_posix()]=digest(p)
    q_bound=4*smax
    a_bound=2*q_bound
    # The rational part of B^2/A is at most 7a/4, and that of D/A at most 7S.
    assert (7*a_bound)%4==0
    c_bound=7*a_bound//4 + 7*smax
    trace_bound=2*max(a_bound,c_bound)
    stabilization=324*(trace_bound+1)**2
    assert (c_bound,trace_bound,stabilization)==(1890,3780,4631891364)
    return dict(status="PASS",script_sha256=digest(Path(__file__)),
                genus_verifier_sha256=digest(VERIFY/"binary-six-genus"/"main_results.py"),
                genus_result_sha256=digest(VERIFY/"binary-six-genus"/"main-results.json"),
                head28_cpp_sha256=digest(VERIFY/"binary-seven-search"/"head28.cpp"),
                small_head_output_sha256=digest(HERE/"head-results.json"),
                coefficient_c_upper_exclusive=c_bound,embedding_upper_exclusive=trace_bound,
                sufficient_canonical_stabilization=stabilization,minimum_norm_lower_exclusive=limit,
                minimum_norm_upper_exclusive=(4*smax)**2,
                determinant_over_minimum_upper_exclusive=smax**2,
                determinant_norm_absolute_upper_exclusive=16*smax**4,
                heads=len(heads),new_possible_inner_residues=new["possible_inner_product_residues"],
                new_cone_residues=new["cone_residues"],finite_complement=dict(finite),
                exceptional_head_targets=special["targets"],matrix_windows=windows["unit_rectangles"],
                targeted_obstructed_lifts=tests["tested_forms"],separate_box=extra["tested"],files_sha256=data_files)


if __name__=="__main__":
    result=run()
    (HERE/"release-results.json").write_bytes((json.dumps(result,indent=2)+"\n").encode())
    print("PASS",result["heads"],"heads;",len(result["files_sha256"]),"files")
