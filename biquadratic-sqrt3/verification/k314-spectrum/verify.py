"""Reproduce the fractional-ideal second-moment bound over Q(sqrt(3),sqrt(14))."""
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"k310-spectrum"))
from check import digest, run

if __name__=="__main__":
    data=run(s=14,limit=24000,cutoff=2000)
    assert data["tail"]["maxima_by_number_of_allowed_primes_over_3"][-1]==[3518743761,2939384862]
    assert 4**4*200704*10**4 < 169*4000000000 and 4000000000*9//10 > 3518743761
    data["entry_sha256"]=digest(Path(__file__))
    (HERE/"results.json").write_text(json.dumps(data,indent=2)+"\n",encoding="utf-8")
    print(data["targets"],len(data["envelope"]),data["tail"])
