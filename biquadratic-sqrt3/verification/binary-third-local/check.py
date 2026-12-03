"""Six-square lifting using the square class of the first binary block."""
from bisect import bisect_right
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import product
from math import gcd, isqrt
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / 'binary-six-lifts'
sys.path.insert(0, str(OLD))
import window

PRIMES = [p for p in range(3, 400, 2) if all(p % t for t in range(2,isqrt(p)+1))]
CAP = 7_000_000


@lru_cache(None)
def costs(primes):
    # 'primes' contains all multiple-hit primes and enough single-hit candidates.
    def minimum(length):
        multi = [p for p in primes if p < length]
        best = CAP+1
        def visit(j, todo, used, price):
            nonlocal best
            if not todo:
                best = min(best, price)
                return
            count = todo.bit_count()
            allowed, cost = 0, price
            for p in primes:
                if p in used:
                    continue
                if cost*p >= best:
                    break
                cost *= p
                allowed += 1
                if allowed == count:
                    best = cost
                    allowed -= 1
                    break
            if j >= len(multi) or not allowed:
                return
            gain = sum((length-1)//p for p in multi[j:j+allowed])
            if count > allowed + gain:
                return
            p = multi[j]
            if price*p < best:
                for r in range(p):
                    mask = sum(1<<i for i in range(r,length,p))
                    if (todo & mask).bit_count() >= 2:
                        visit(j+1, todo & ~mask, used | {p}, price*p)
            visit(j+1, todo, used, price)
        visit(0,(1<<length)-1,set(),1)
        return best

    out = []
    for length in range(1,25):
        out.append(minimum(length))
        if out[-1] > CAP:
            return out
    raise AssertionError(primes)


@lru_cache(None)
def last_costs(d):
    if isqrt(d)**2 == d:
        return (CAP+1,)
    # All eligible p<=24; the following ten can act as arbitrary singletons.
    ps = []
    for p in PRIMES:
        if p > 251 or pow(d % p,(p-1)//2,p)==p-1:
            ps.append(p)
            if p>=24 and sum(t>=24 for t in ps)>=10:
                break
    assert sum(t>=24 for t in ps)>=10
    return costs(tuple(ps))


@lru_cache(None)
def options(a,h):
    out=[]
    for x in range(1,(a+2)//3):
        d=(a-3*x)*x-h*h
        if d<=0:continue
        factors=window.odd_factors(d)
        doubles=tuple(p for p in factors if a%p==h%p==x%p==0)
        tg=window.exact_tgap(factors,doubles)
        out.append((x%4,d,tg,gcd(gcd(a,h),x)))
    return out


def scan(lower,upper,small,report):
    classes,_ = window.dyadic_parities()
    steps = {k:tuple(window.available_y_step(v,x) or 5 for x in range(4))
             for k,v in classes.items()}
    special=list(steps[window.EXTRA]);special[0]=2;steps[window.EXTRA]=tuple(special)
    grouped = {(a,h):[(key,opts) for key,opts in steps.items() if key[:2]==(a,h)]
               for a in range(4) for h in range(2)}
    counts=Counter()
    failures=[]
    for q in range(isqrt(small+1),4*upper):
        for a,h in window.possible_heads(q):
            na=a*a-12*h*h
            if na<=small or not h:continue
            # Q/4 <= S; Q <= q+1. A lower bound for 4S removes fractions.
            four_s=max(4*lower,q)
            best=[0]*4
            for x,d,tg,content in options(a,h):
                n=d*upper//content
                assert n<=CAP
                yg=bisect_right(last_costs(d),n)+1
                for m in (4,2,1):
                    if best[x]>=m:break
                    if four_s*(four_s*d-16*(q+1)*(tg*tg+3*tg+3)) > d*(12*m*yg)**2:
                        best[x]=m;break
            for key,st in grouped[a%4,h%2]:
                if a==4*h and key[2]==key[3]:
                    continue
                if any(x>=y for x,y in zip(best,st)):
                    counts['covered']+=1
                else:
                    counts['remaining']+=1
                    failures.append((na,a,h,key))
    if report:print(lower,upper,small,counts,'worst',max(failures,default=None),flush=True)
    return counts,failures


def threshold_table():
    classes,_ = window.dyadic_parities()
    steps = {k:[window.available_y_step(v,x) or 0 for x in range(4)]
             for k,v in classes.items()}
    steps[window.EXTRA][0]=2
    by_head={(a,h):[(key,steps[key]) for key in sorted(steps) if key[:2]==(a,h)]
             for a in range(4) for h in range(2)}
    histogram=Counter()
    records=[]
    for q in range(34,360):
        for a,h in window.possible_heads(q):
            norm=a*a-12*h*h
            if norm<=1200:continue
            keys=by_head[a%4,h%2]
            cutoff=[90]*len(keys)
            if not h:
                cutoff=[0]*len(keys)
            else:
                for hi in range(90,0,-10):
                    if 4*hi<=q:break
                    low=hi-10
                    if not any(c<=hi and c>0 for c in cutoff):break
                    best=[[91]*5 for _ in range(4)]
                    for x,d,tg,content in options(a,h):
                        yg=bisect_right(last_costs(d),d*hi//content)+1
                        E=4*(q+1)*(tg*tg+3*tg+3)
                        for stride in (1,2,4):
                            T=3*stride*yg
                            bound=(E+isqrt(E*E+4*d*d*T*T))//(2*d)+1
                            if norm*d-16*d*T*T>0 and (norm*d-16*d*T*T)**2>16*E*E*norm:
                                bound=0
                            best[x][stride]=min(best[x][stride],bound)
                    for i,(k,st) in enumerate(keys):
                        if a==4*h and k[2]==k[3]:
                            cutoff[i]=0;continue
                        if cutoff[i]>hi or cutoff[i]==0:continue
                        b=min(best[x][m] for x,m in enumerate(st) if m)
                        if b==0 or b<=low:
                            cutoff[i]=low if 4*low>q else 0
                        else:cutoff[i]=min(cutoff[i],b)
            histogram.update(cutoff)
            records.append(str(a)+' '+str(h)+' '+' '.join(map(str,cutoff)))
    path=HERE/'head-cutoffs.txt'
    path.write_bytes(('\n'.join(records)+'\n').encode())
    print(len(records),sorted(histogram.items()),flush=True)


if __name__=='__main__':
    threshold_table()
