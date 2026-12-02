"""Verify the saved four-field coverage, crosschecks, and two-variable certificate."""

from fractions import Fraction
from hashlib import sha256
from math import gcd, isqrt
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
VERIFY = HERE.parent
ROOT = VERIFY.parent
SELF = Path(__file__).resolve()
OUTPUT = HERE/"release-results.json"
DIRECTORIES = (
    "k310-compression", "k310-spectrum", "k313-binary", "k313-classification",
    "k313-compression", "k313-spectrum", "k314-compression", "k314-spectrum",
    "k614-classification",
)
UNITS = "exceptional-frontier/results.json"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read(relative):
    data = json.loads((VERIFY/relative).read_bytes())
    assert data["status"] == "PASS", relative
    return data


def bind(data, **inputs):
    for key, relative in inputs.items():
        assert data[key] == digest(VERIFY/relative), (key, relative)


def root_square(x, m, s):
    a,b,c,d = x
    g = gcd(m,s)
    if (m,s) == (3,13):
        assert (a-c)%2 == (b-d)%2 == 0
    elif m == 3:
        assert a%2 == b%2 == (c-d)%2 == 0
    else:
        assert (a-d)%2 == (b-c)%2 == 0
    diagonal = a*a+m*b*b+s*c*c+(m*s//(g*g))*d*d
    assert diagonal%2 == 0
    return diagonal//2, a*b+(s//g)*c*d, a*c+(m//g)*b*d, a*d+g*b*c


def five_roots(path, field, expected_count, expected_hash):
    assert digest(path) == expected_hash
    targets = set()
    with path.open("rb") as source:
        for line in source:
            values = tuple(map(int,line.split()))
            assert len(values)==24
            target = values[:4]
            assert target not in targets
            targets.add(target)
            squares = [root_square(values[i:i+4],*field) for i in range(4,24,4)]
            assert tuple(map(sum,zip(*squares))) == target
    assert len(targets) == expected_count


def field_evidence(m, s, expected_count, expected_left):
    prefix=f"k{m}{s}"
    special = m == 6
    directory=f"{prefix}-classification" if special else f"{prefix}-compression"
    primary = read(f"{directory}/"+("finite-results.json" if special else "results.json"))
    if special:
        bind(primary,script_sha256=f"{directory}/finite.py",spectrum_source_sha256=f"{directory}/spectrum.py",
             cover_sha256=f"{directory}/cover.cpp",residual_sha256=f"{directory}/residual.cpp",
             unit_table_sha256=UNITS)
    else:
        common="k310-compression" if s==14 else directory
        for name,value in primary["inputs_sha256"].items():
            source=UNITS if name=="results.json" else f"{common}/{name}"
            assert value==digest(VERIFY/source)
        assert primary["absolute_trace_floor_exclusive"]==1000
        if s==14:
            bind(primary,field_entry_sha256=f"{directory}/check.py")
    census_file = "census-results.json" if s==13 else f"{prefix}-census.json"
    census = read("k313-classification/"+census_file)
    if s == 13:
        bind(census,script_sha256="k313-classification/census.py",cpp_sha256="k313-classification/census.cpp",
             local_sha256="k313-classification/local.py")
        assert primary["max_a"]-500 == census["heights_including_empty"]
    else:
        bind(census,script_sha256="k313-classification/other_census.py",cpp_sha256="k313-classification/other-census.cpp")
        assert census["field"] == [m,s] and primary["max_a"] == census["max_a"]
    limit=primary["norm_limit" if special else "norm_limit_inclusive"]
    assert limit == census["limit" if s==13 else "norm_limit"]
    height_hash=primary["height_census_sha256_lf" if special else "all_height_census_sha256_lf"]
    assert height_hash == census["height_census_sha256_lf"]
    assert primary["candidates"] == census["candidates"] == expected_count
    assert primary["unresolved"] == 0 and primary["left"] == expected_left
    assert primary["two_plus_three"]+expected_left == expected_count
    if not special:
        assert primary["verified_explicit_five_root_identities"] == expected_left
    five_roots(VERIFY/directory/"five-roots.txt",(m,s),expected_left,
               primary["witnesses_sha256_lf" if special else "five_roots_sha256_lf"])

    # A strict trace-ratio upper bound t gives N(beta) > (1-t)*N(alpha).
    if special:
        spectrum=read(f"{directory}/spectrum-results.json")
        bind(spectrum,script_sha256=f"{directory}/spectrum.py")
        odd=max(spectrum["tail"][key] for key in ("small","large"))
        assert odd==spectrum["tail"]["odd_four_bound"]==867943125
        cross=read(f"{directory}/moment-crosscheck.json")
        bind(cross,script_sha256=f"{directory}/crosscheck.py",source_results_sha256=f"{directory}/spectrum-results.json")
        assert cross["ordered_counts_checked"]==69
        threshold, delta, ratio = 1_100_000_000, Fraction(1,1764), Fraction(1,7)
    elif s==13:
        moments=read("k313-spectrum/moments.json")
        blocks=read("k313-spectrum/blocks.json")
        spectrum=read("k313-spectrum/tail.json")
        bind(moments,source_sha256="k313-spectrum/moments.py")
        bind(blocks,source_sha256="k313-spectrum/blocks.py",common_sha256="k313-spectrum/moments.py",
             counter_sha256="k313-spectrum/count.cpp",moments_sha256="k313-spectrum/moments.json")
        bind(spectrum,source_sha256="k313-spectrum/tail.py",moments_sha256="k313-spectrum/moments.json",
             blocks_sha256="k313-spectrum/blocks.json")
        assert blocks["python_crosschecks"]==72
        odd=max(spectrum["tail"]["maxima_by_number_of_allowed_primes_over_3"][-1])
        assert odd==18161752
        # The alternative proof also closes using only single-prime moments.
        simple=max(spectrum["single_prime_tail"]["maxima_by_number_of_allowed_primes_over_3"][0])
        assert simple==148191875 and Fraction(3,10)*500_000_000>simple
        assert 4**4*2704*12**2 < Fraction(7,10)**4*500_000_000 <= Fraction(7,10)**4*limit
        threshold,delta,ratio=32_000_000,Fraction(1,2704),Fraction(2,5)
    else:
        spectrum=read(f"{prefix}-spectrum/results.json")
        bind(spectrum,source_sha256="k310-spectrum/check.py",tail_sha256="k313-spectrum/tail.py",
             counter_sha256="k313-spectrum/count.cpp")
        if s==14:
            bind(spectrum,entry_sha256="k314-spectrum/verify.py")
        odd=max(spectrum["tail"]["maxima_by_number_of_allowed_primes_over_3"][-1])
        assert odd=={10:390971529,14:3518743761}[s]
        threshold,delta,ratio = {10:(500_000_000,Fraction(1,1600),Fraction(1,5)),
                                14:(4_000_000_000,Fraction(169,200704),Fraction(1,10))}[s]
    assert 4**4/delta < threshold*ratio**4
    assert threshold*(1-ratio)>odd and limit>=threshold
    result={"field":[m,s],"finite_norm_inclusive":limit,"five_square_tail_exclusive":threshold,
            "odd_four_square_tail_exclusive":odd,"remainder_norm_lower_fraction":str(1-ratio),
            "candidates":expected_count,"two_plus_three":primary["two_plus_three"],
            "explicit_five_root_identities":expected_left,"height_census_sha256_lf":height_hash}
    if s==13:
        result["coprime_to_six_alternative"]={"odd_four_square_tail_exclusive":simple,
            "five_square_tail_exclusive":500_000_000,"remainder_norm_lower_fraction":"3/10"}
    return result


def other_evidence():
    fractions=read("k313-classification/fractional-results.json")
    bind(fractions,source_sha256="k313-classification/fractional_crosscheck.py")
    summary={}
    for r in fractions["fields"]:
        s=r["s"]
        bind(r,input_sha256=f"k3{s}-spectrum/results.json")
        assert r["complete_valuation_shapes"] == {10:373,14:564}[s]
        assert all(x["ordered_four_squares"]==8*x["A"] for x in r["direct_checks"])
        summary[str(s)]={"valuation_shapes":r["complete_valuation_shapes"],"direct_counts":len(r["direct_checks"])}
    assert summary["10"]["direct_counts"]==10 and summary["14"]["direct_counts"]==7
    local=read("k313-classification/local-results.json")
    bind(local,script_sha256="k313-classification/local.py")
    assert local["local"]["residue_patterns"]==sum(local["local"]["correction_absolute_norm_frequencies"].values())==36
    assert max(map(int,local["local"]["correction_absolute_norm_frequencies"]))==12
    lower=read("k313-classification/witness-results.json")
    bind(lower,script_sha256="k313-classification/witnesses.py")
    counts={(3,13):(local["lower_bound"]["ordered_signed_four"],local["lower_bound"]["ordered_signed_five"])}
    for w in lower["witnesses"]:
        field=tuple(w["field"])
        squares=[root_square(v,*field) for v in w["five_roots_half_numerators"]]
        assert list(map(sum,zip(*squares)))==w["half_numerators"] and len(squares)==5
        counts[field]=w["ordered_four"],w["ordered_five"]
    assert set(counts)=={(3,10),(3,13),(3,14),(6,14)}
    assert all(four==0 and five>0 for four,five in counts.values())
    binary=read("k313-binary/results.json")
    bind(binary,checker_sha256="k313-binary/check.py",prior_checker_sha256="rational-leading/check.py",
         height_input_sha256="binary-gram-lengths/results.json")
    cross=read("k313-binary/crosscheck-results.json")
    bind(cross,script_sha256="k313-binary/crosscheck.py",primary_output_sha256="k313-binary/results.json")
    assert cross["determinant_slices"]==len(cross["slice_counts"])==40
    assert sum(cross["slice_counts"])==cross["candidates"]==18091
    assert cross["dyadic_classes"]==len(binary["dyadic_mod8"])==24
    bound=binary["leading_norm"]
    assert bound==500
    heads={(a,b) for a in range(1,isqrt(4*bound)+1) for b in range(2,a//2+1,2) if a*a-3*b*b<=bound}
    assert heads=={tuple(r["A"]) for r in binary["heads"]} and len(heads)==len(binary["heads"])==90
    for row in binary["heads"]:
        a,b=row["A"]
        missing=len(row["missing_residues"])
        assert a*a-3*b*b==row["norm"] and row["cone_residues"]+missing==row["possible_residues"]
        assert row["third_tail"].get("residues",0)==missing
    return {"fractional_ideal_checks":summary,
            "lower_bound_counts":[{"field":list(k),"ordered_four":v[0],"ordered_five":v[1]} for k,v in sorted(counts.items())],
            "binary":{"minimum_norm_inclusive":bound,"nonrational_balanced_heads":len(heads),
                      "dyadic_classes":cross["dyadic_classes"],"independent_determinant_slices":cross["determinant_slices"],
                      "independent_slice_candidates":cross["candidates"]}}


def run():
    assert __debug__
    fields=[field_evidence(*args) for args in ((3,10,52443375,6376),(3,13,11252020,1452),
                                                (3,14,101812750,6627),(6,14,28859431,85111))]
    more=other_evidence()
    paths=[]
    for directory in DIRECTORIES:
        for p in sorted((VERIFY/directory).rglob("*")):
            if not p.is_file() or "__pycache__" in p.parts or p in (OUTPUT,SELF):
                continue
            if p.suffix.lower() in {".exe",".pyc",".o",".obj",".pyo"}:
                continue
            assert p.suffix in {".py",".cpp",".hpp",".json",".txt"}, p
            paths.append(p)
    files={p.relative_to(ROOT).as_posix():digest(p) for p in paths}
    return {"status":"PASS","script_sha256":digest(SELF),"files_sha256":files,"fields":fields,**more}


if __name__=="__main__":
    result=run()
    OUTPUT.write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")
    print("PASS",len(result["fields"]),"fields,",len(result["files_sha256"]),"other files")
