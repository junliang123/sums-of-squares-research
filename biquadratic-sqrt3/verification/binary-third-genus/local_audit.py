"""Check all y-gap budgets independently of the branch-and-bound covering search."""
from functools import cache
from hashlib import sha256
from importlib.util import spec_from_file_location,module_from_spec
from itertools import combinations
from math import isqrt,prod
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent
LOCAL=HERE.parent/"binary-third-local"
spec=spec_from_file_location("spectrum_core",LOCAL/"check.py")
original=module_from_spec(spec)
spec.loader.exec_module(original)


@cache
def hits(length,small):
    # Exact *maximum number of covered sites*, independent of any prime-product price.
    sites=(1<<length)-1
    if not small:
        return 0
    masks=[[sum(1<<j for j in range(i,length,p)) for i in range(p)] for p in small]
    cover={0}
    for choices in masks:
        cover={old|new for old in cover for new in choices}
    return max(m.bit_count() for m in cover)


@cache
def reference(length,primes):
    small=tuple(p for p in primes if p<length)
    best=original.CAP+1
    for size in range(len(small)+1):
        for selected in combinations(small,size):
            needed=length-hits(length,selected)
            other=[p for p in primes if p not in selected]
            if len(other)>=needed:
                best=min(best,prod(selected)*prod(other[:needed]))
    return best


def run():
    primes=[p for p in range(3,1000,2) if all(p%k for k in range(2,isqrt(p)+1))]
    budgets=0
    aggregate=sha256()
    for d in range(1,10801):
        values=original.last_costs(d)
        # For squares no prime can require this y-sieve.
        if isqrt(d)**2==d:
            assert tuple(values)==(original.CAP+1,)
            continue
        eligible=[p for p in primes if p>251 or pow(d%p,(p-1)//2,p)==p-1]
        for length,observed in enumerate(values,1):
            # Only seven prime factors may occur under CAP: the eight smallest already exceed it.
            candidates=tuple(p for p in eligible if p<length)+tuple(p for p in eligible if p>=length)[:8]
            price=reference(length,candidates)
            assert observed==price,(d,length,observed,price)
            assert length==1 or observed>=values[length-2]
            budgets+=1
            aggregate.update(f"{d} {length} {price}\n".encode())
    assert prod(primes[:8])>original.CAP
    out=dict(status="PASS",all_d=10800,square_d=isqrt(10800),nonsquare_length_costs=budgets,
             ordered_sha256=aggregate.hexdigest(),production_source_sha256=sha256((LOCAL/"check.py").read_bytes()).hexdigest(),
             audit_source_sha256=sha256(Path(__file__).read_bytes()).hexdigest())
    (HERE/"local-audit.json").write_bytes((json.dumps(out,indent=2)+"\n").encode())
    print(out)


if __name__=="__main__":
    run()
