"""Bound remaining odd-ideal norms using the two largest proven moment gains."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import argparse


def bound(data):
    cutoff = data["prime_power_cutoff"]
    target = 503**2
    assert cutoff > 4*503
    factors = []
    for row in data["prime_moments"]:
        q = row["prime_norm"]
        for _ in range(row["places"]):
            options = []
            k = 1
            while True:
                n = q**k
                sigma = (q*n-1)//(q-1)
                div_sq = (k+1)**2*n
                ratio = Fraction(sigma*sigma,div_sq)
                if ratio>target:
                    break
                gain = Fraction(1)
                if k<len(row["second_moments"]):
                    moment=row["second_moments"][k]
                    den=504*moment-sigma*sigma
                    assert den>0
                    gain=max(gain,Fraction(503*div_sq,den))
                # For a tempered Satake angle, U_k(cos t)^2 is bounded by
                # 1+(k+1)^2 cos(t)^2. The known first moment then controls
                # all higher prime powers, including those outside the table.
                normalized_first = Fraction(504*row["second_moments"][1]-(q+1)**2,503*q)
                power_bound = 1+Fraction((k+1)**2,4)*normalized_first
                gain=max(gain,Fraction((k+1)**2)/power_bound)
                options.append((n,ratio,gain))
                k += 1
            factors.append((q,options))
    largest_small = 1
    largest_large = 0
    small_witness = ()
    large_witness = ()
    visited = 0
    def walk(first,n,ratio,g1,g2,history):
        nonlocal visited,largest_small,largest_large,small_witness,large_witness
        visited += 1
        effective = ratio*g1*g2
        if n>largest_small:
            largest_small,small_witness=n,history
        # Any remaining prime above the cutoff occurs once (two such
        # occurrences, even for the same prime, exceed the raw spectral bound).
        possible_q = (4*target*effective.denominator)//effective.numerator
        if possible_q>cutoff and n*possible_q>largest_large:
            largest_large,large_witness=n*possible_q,history+(possible_q,)
        for index in range(first,len(factors)):
            q,options=factors[index]
            if effective*options[0][1]>target:
                break
            for power,r,g in options:
                if effective*r>target:
                    break
                hi,lo = sorted((g1,g2,g),reverse=True)[:2]
                new_ratio=ratio*r
                if new_ratio*hi*lo<=target:
                    walk(index+1,n*power,new_ratio,hi,lo,history+(power,))
    walk(0,1,Fraction(1),Fraction(1),Fraction(1),())
    return {"visited":visited,"small_part_norm_upper":largest_small,
            "small_extremizer_prime_powers":small_witness,"with_large_prime_norm_upper":largest_large,
            "large_extremizer_prime_powers_and_final_upper":large_witness}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    path=Path(__file__).with_name("results.json")
    data=json.loads(path.read_bytes())
    assert data["status"]=="PASS"
    assert data["script_sha256"]==sha256(path.with_name("check.py").read_bytes()).hexdigest()
    result=bound(data)
    assert result["small_part_norm_upper"]==25183125
    assert result["with_large_prime_norm_upper"]==3337362
    report={"status":"PASS","script_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
            "moments_sha256":sha256(path.read_bytes()).hexdigest(),
            "tail":result}
    text=json.dumps(report,indent=2)
    if args.output:
        args.output.write_text(text+"\n",encoding="utf-8")
    print(text)
