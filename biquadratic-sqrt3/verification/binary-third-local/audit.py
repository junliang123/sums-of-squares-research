"""Independent exhaustive interval-cost and periodic t-gap cross-check."""
from hashlib import sha256
import json
from math import prod
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import refine

HERE=Path(__file__).resolve().parent


def main():
    table=HERE/'head-cutoffs-refined.txt'
    rows=[tuple(map(int,line.split())) for line in table.read_bytes().splitlines()]
    heads={(a,h) for a in range(1,720) for h in range(a//4+1)
           if 1200<a*a-12*h*h<129600}
    assert len(rows)==len(heads) and {(row[0],row[1]) for row in rows}==heads
    facts=json.loads((HERE/'results.json').read_bytes())
    assert sha256(table.read_bytes()).hexdigest()==facts['head_table_sha256']
    lookup={}
    determinants=set()
    for a,h in sorted(heads):
        if not h:continue
        for x in range(1,(a+2)//3):
            d=(a-3*x)*x-h*h
            if d<=0:continue
            determinants.add(d)
            pp=refine.window.odd_factors(d)
            special=tuple(p for p in pp if all(k%p==0 for k in (a,h,x)))
            lookup[prod(pp),special]=refine.window.exact_tgap(pp,special)
    records=[]
    for d in sorted(determinants):
        costs=refine.cover.last_costs(d)
        records.append('Y '+' '.join(map(str,(d,len(costs),*costs))))
    for (radical,special),gap in sorted(lookup.items()):
        records.append('T '+' '.join(map(str,(radical,len(special),gap,*special))))
    with TemporaryDirectory() as dirname:
        exe=Path(dirname)/'gap-check.exe'
        subprocess.run(['g++','-O3','-std=c++17',str(HERE/'gap_audit.cpp'),'-o',str(exe)],check=True)
        output=subprocess.check_output([str(exe)],input=('\n'.join(records)+'\n').encode())
    yc,tc=map(int,output.split())
    rem=[(a,h,max(ks),sum(bool(v) for v in ks)) for a,h,*ks in rows if max(ks)]
    assert all(len(row)==34 for row in rows)
    result=dict(status='PASS',heads=len(rows),distinct_head_determinants=len(determinants),
                nonsquare_cost_checks=yc,periodic_gap_checks=tc,remaining_heads=len(rem),
                remaining_classes=sum(n for a,h,k,n in rem),
                maximum_remaining_mu=max(a*a-12*h*h for a,h,k,n in rem),
                exclusive_determinant_norm_limit=max((a*a-12*h*h)*k*k for a,h,k,n in rem),
                source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                cpp_sha256=sha256((HERE/'gap_audit.cpp').read_bytes()).hexdigest(),
                table_sha256=facts['head_table_sha256'])
    (HERE/'audit-results.json').write_bytes((json.dumps(result,indent=2)+'\n').encode())
    print(result)


if __name__=='__main__':main()
