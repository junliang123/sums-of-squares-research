from pathlib import Path
from hashlib import sha256
import json
from decide import slice_result
base=Path(__file__).resolve().parent
data=slice_result((35,7,3,-1))
assert data.get("complete_for_supplied_slice") and "seven" not in data["counts"]
out={"status":"PASS","scope":"one complete slice with S<90",**data,
     "decision_sha256":sha256((base/"decide.py").read_bytes()).hexdigest(),
     "window_sha256":sha256((base.parent/"binary-six-lifts"/"window.json").read_bytes()).hexdigest(),
     "script_sha256":sha256((base/"slice_check.py").read_bytes()).hexdigest()}
(base/"slice-results.json").write_bytes((json.dumps(out,indent=2)+"\n").encode())
print(out["counts"])
