"""Check the interfaces between the bound, finite certificates and original lower witness."""
from hashlib import sha256
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent
VERIFY=HERE.parent
def read(path):
    return json.loads((VERIFY/path).read_bytes())
def digest(path):
    return sha256(path.read_bytes()).hexdigest()

def run():
    previous=read("binary-six-window/release-results.json")
    local=read("binary-third-local/results.json")
    audit=read("binary-third-local/audit-results.json")
    bands=read("binary-third-local/band-results.json")
    rays=read("binary-third-cover/results.json")
    replay=read("binary-third-cover/replay-results.json")
    low=read("binary-third-cover/lower-results.json")
    exact=read("binary-third-genus/archive-minimum.json")
    supplement=read("binary-third-genus/results.json")
    cross=read("binary-third-heads/uniform-audit-results.json")
    assert all(s["status"]=="PASS" for s in (previous,local,audit,bands,rays,replay,low,exact,supplement,cross))
    assert (previous["minimum_norm_lower_exclusive"],previous["minimum_norm_upper_exclusive"],
            previous["determinant_over_minimum_upper_exclusive"])==(1200,129600,8100)
    assert local["head_rows"]==rays["all_balanced_heads"]==24652
    hist={int(k):v for k,v in local["cutoff_histogram"].items()}
    assert max(hist)==40 and sum(hist.values())==32*24652 and sum(hist.values())-hist[0]==12013
    assert rays["active_classes"]==audit["remaining_classes"]==12013
    assert rays["active_heads"]==replay["heads"]==audit["remaining_heads"]==801
    table=digest(VERIFY/"binary-third-local"/"head-cutoffs-refined.txt")
    assert all(table==s[k] for s,k in ((local,"head_table_sha256"),(audit,"table_sha256"),
               (bands,"table_sha256"),(rays,"table_sha256"),(replay,"local_cutoffs_sha256")))
    assert rays["uncovered_rays"]==[] and rays["all_rays_covered"]
    assert replay["rays"]==rays["rays"]==1230509
    assert replay["covered"]==rays["certified_candidates"]==rays["retained_candidates"]==exact["all_targets"]==1590217
    assert replay["actual_minimizing_head"]==rays["actual_minimizing_head"]==exact["minimum_is_head"]==1388759
    assert exact["in_true_numeric_window"]==1574167 and low["matching_pairs"]==[0,0] and low["length"]==6
    archive=digest(HERE/"witnesses.bin.gz")
    assert archive==exact["witness_archive_sha256"]==rays["witness_archive_sha256"]==replay["archive_sha256"]
    for p,h in supplement["sha256"].items():
        assert digest(VERIFY/"binary-third-genus"/p)==h
    for p,h in cross["sources"].items():
        assert digest(VERIFY/p)==h
    for p,h in cross["inputs"].items():
        assert digest(VERIFY/"binary-third-heads"/p)==h
    coarse=[read("binary-third-heads/"+name) for name in ("results.json","uniform40-results.json")]
    assert [(c["lower_norm_exclusive"],c["upper_norm_inclusive"],c["upper_S_exclusive"]) for c in coarse]==[(1200,2500,50),(2500,25600,40)]
    assert sum(c["certified_rays"] for c in coarse)==sum(b["endpoint_and_full_matrix_certificates"] for b in cross["bands"])==203629689
    assert all(c["uncovered"]==0 for c in coarse)
    assert sum(c["finite_targets_in_rays"] for c in coarse)==428622417
    inventory={}
    for p in sorted(VERIFY.glob("binary-third*/*")):
        if p.is_file() and p!=HERE/"release-results.json":
            inventory[p.relative_to(VERIFY).as_posix()]=digest(p)
    result=dict(status="PASS",script_sha256=digest(Path(__file__)),fixed_lower_bound=6,
                certified_upper_bound=6,canonical_s_strict_lower_bound=14,
                whole_window_local_classes=32*24652,complete_finite_rays=replay["rays"],
                complete_finite_candidates=replay["covered"],actual_minimizing_head=rays["actual_minimizing_head"],
                secondary_finite_candidates=428622417,secondary_rays=203629689,
                archive_sha256=archive,head_table_sha256=table,checksums=inventory)
    (HERE/"release-results.json").write_bytes((json.dumps(result,indent=2)+"\n").encode())
    print("PASS",len(inventory),"verified inventory entries; g=6")

if __name__=="__main__":run()
