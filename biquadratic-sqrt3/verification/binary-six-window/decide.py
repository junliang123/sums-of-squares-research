"""Decide one form exactly, or exhaust a specified reduced (A,B) slice of the remaining box."""
import argparse
from collections import Counter
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from math import isqrt
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent


def load_module(name, source):
    spec = spec_from_file_location(name, source)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


local = load_module("binary_local", HERE.parent/"binary-seven-search"/"search.py")
legacy = load_module("binary_ranks", HERE.parent/"rational-leading"/"check.py")


def centered_order(low, high, first):
    middle = max(low, min(high, first))
    if low <= high:
        yield middle
    for shift in range(1, max(middle-low, high-middle)+1):
        if middle-shift >= low:
            yield middle-shift
        if middle+shift <= high:
            yield middle+shift


def decide(f):
    a,h,u,v,c,e = f
    excluded = Counter()
    digest = sha256()
    for x in centered_order(0, a//3, a//6):
        p = a-3*x
        if p*x < h*h:
            continue
        for y in centered_order(0, c//3, c//6):
            s = c-3*y
            if s*y < e*e:
                continue
            rz = isqrt(x*y)
            for z in centered_order(-rz, rz, u//6):
                if (u-3*z)**2 > p*s:
                    continue
                lo = max(-isqrt(x*s), v-isqrt(p*y))
                hi = min(isqrt(x*s), v+isqrt(p*y))
                for t in centered_order(lo, hi, v//2):
                    params = (x,y,z,t)
                    m = local.build_lift(f, params)
                    rank = legacy.gram_rank(m)
                    if rank < 0:
                        continue
                    if rank < 4:
                        return dict(decision="at_most_six", lift=params, rank=rank)
                    status, prime = local.test_lift(m)
                    assert status in {"six","obstructed"}
                    if status == "six":
                        return dict(decision="at_most_six", lift=params, rank=4)
                    excluded[prime] += 1
                    digest.update(("%d %d %d %d %d\n" % (*params, prime)).encode())
    return dict(decision="seven" if excluded else "unrepresentable",
                blocked_positive_lifts=dict(sorted(excluded.items())),
                obstruction_sha256=digest.hexdigest())


def mul(a,b,c,d):
    return (a*c+3*b*d, a*d+b*c)


def candidates(a,h,u,v,threshold):
    n = a*a-12*h*h
    assert n>500 and a>0 and 0<=4*h<=a
    ua, va = mul(u,v,a,-2*h)
    assert -n <= 2*ua < n and -n <= 2*va < n
    bu,bv = mul(*mul(u,v,u,v),a,-2*h)  # n B^2/A
    for c in range(bu//n+1, bu//n+7*threshold+1):
        w = c*n-bu
        for e in range((bv-w)//(2*n), (bv+w)//(2*n)+1):
            k = 2*n*e-bv
            # (w+k*r)/n = D/A; its norm is S^2.
            norm = w*w-3*k*k
            if norm <= 0 or norm >= (n*threshold)**2 or 16*norm < n**3:
                continue
            j0,j1 = mul(w,k,a,-2*h)  # A positive, tests balance of H = D/A^2.
            if 2*abs(j1) <= j0:
                yield (a,h,u,v,c,e)


def slice_result(args):
    threshold = json.loads((HERE.parent/"binary-six-lifts"/"window.json").read_bytes())["lower_S_inclusive"]
    counts = Counter()
    digest = sha256()
    for form in candidates(*args,threshold):
        record = decide(form)
        counts[record["decision"]] += 1
        digest.update((json.dumps([form,record],sort_keys=True)+"\n").encode())
        if record["decision"] == "seven":
            return dict(counts=counts, seven_form=form, certificate=record)
    return dict(complete_for_supplied_slice=True, slice=args, counts=counts, sha256=digest.hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--form", nargs=6, type=int, metavar=("a","h","u","v","c","e"))
    mode.add_argument("--slice", nargs=4, type=int, metavar=("a","h","u","v"))
    args = parser.parse_args()
    result = decide(tuple(args.form)) if args.form else slice_result(args.slice)
    print(json.dumps(result,indent=2))
