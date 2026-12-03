"""Regenerate independent odd-prime costs and the 2-adic bitmap, then verify every cap."""
import argparse
from functools import cache
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
import json
from math import isqrt,prod
from pathlib import Path
import subprocess
import sys
import tempfile

LIMIT=7_000_000

def dyadic_bitmap():
    bitmap=bytearray(16384)
    for rows in combinations_with_replacement(range(16),6):
        cols=[sum(((r>>j)&1)<<i for i,r in enumerate(rows)) for j in range(4)]
        pivots={}
        for d in [63]+cols:
            while d and d.bit_length() in pivots:
                d ^= pivots[d.bit_length()]
            if d:pivots[d.bit_length()]=d
        if len(pivots)!=5:continue
        p,q,r,s=cols
        dot=lambda x,y:(x&y).bit_count()&1
        a=(p.bit_count()+3*q.bit_count())&3
        h=dot(p,q);u=dot(p,r)^dot(q,s);v=dot(p,s)^dot(q,r)
        c=(r.bit_count()+3*s.bit_count())&3;e=dot(r,s)
        i=((a*2+h)*32+16*u+8*v+2*c+e)*64
        o=16*(q.bit_count()&3)+4*(s.bit_count()&3)+2*dot(q,s)+dot(q,r)
        bitmap[i+o]=1
    return bytes(bitmap)

@cache
def coverage(L,small):
    subsets={0}
    for p in small:
        masks=[sum(1<<j for j in range(i,L,p)) for i in range(p)]
        subsets={old|mask for old in subsets for mask in masks}
    return max(mask.bit_count() for mask in subsets)

@cache
def cheapest(L,eligible):
    small=tuple(p for p in eligible if p<L)
    best=LIMIT+1
    for size in range(len(small)+1):
        for several in combinations(small,size):
            rest=L-coverage(L,several)
            other=[p for p in eligible if p not in several]
            if len(other)>=rest:
                best=min(best,prod(several)*prod(other[:rest]))
    return best

def costs_file(path):
    primes=[p for p in range(3,1000,2) if all(p%d for d in range(2,isqrt(p)+1))]
    assert prod(primes[:8])>LIMIT
    summary=sha256();positions=0
    with path.open("w",encoding="ascii") as f:
        for d in range(1,10801):
            prices=[]
            if d==isqrt(d)**2:prices=[LIMIT+1]
            else:
                eligible=[p for p in primes if p>251 or pow(d,(p-1)//2,p)==p-1]
                for L in range(1,25):
                    subset=tuple(p for p in eligible if p<L)+tuple(p for p in eligible if p>=L)[:8]
                    value=cheapest(L,subset)
                    prices.append(value)
                    positions+=1
                    summary.update(f"{d} {L} {value}\n".encode())
                    if value>LIMIT:break
                assert prices[-1]>LIMIT
            print(d,len(prices),*prices,file=f)
    return positions,summary.hexdigest()

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=Path.cwd(),help="research checkout")
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    source=Path(__file__).resolve().with_name("indcap.cpp")
    table=args.root.resolve()/"verification/binary-third-local/head-cutoffs-refined.txt"
    with tempfile.TemporaryDirectory() as folder:
        tmp=Path(folder)
        b=dyadic_bitmap()
        bitmap=tmp/"seeds.dat";bitmap.write_bytes(b)
        costs=tmp/"costs.txt";n,price_hash=costs_file(costs)
        exe=tmp/("cap-audit.exe" if sys.platform=="win32" else "cap-audit")
        subprocess.run(["g++","-O2","-std=c++17",str(source),"-o",str(exe)],check=True)
        output=subprocess.check_output([str(exe),str(bitmap),str(costs),str(table)],text=True).strip()
    result={"status":"PASS","scope":"Every cap is checked on its entire interval down to the exact Hermite bound; finite rays are audited separately.",
            "script_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),"cpp_sha256":sha256(source.read_bytes()).hexdigest(),
            "table_sha256":sha256(table.read_bytes()).hexdigest(),"seed_sha256":sha256(b).hexdigest(),
            "nonsquare_costs":n,"costs_sha256":price_hash,"summary":output}
    text=json.dumps(result,indent=2)+"\n"
    if args.output:args.output.write_bytes(text.encode())
    else:print(text,end="")

if __name__=="__main__":main()
