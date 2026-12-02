"""Finite five-square certificate for Q(sqrt(3),sqrt(14))."""

import argparse
import importlib.util
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
COMMON = HERE.parent / "k310-compression" / "check.py"
spec = importlib.util.spec_from_file_location("even_biquadratic_certificate", COMMON)
certificate = importlib.util.module_from_spec(spec)
spec.loader.exec_module(certificate)
LIMIT = 5_000_000_000


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--norm-limit", type=int, default=LIMIT)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--witnesses", type=Path)
    args = parser.parse_args()
    result = certificate.run(args.norm_limit, args.witnesses, field_s=14)
    result["field_entry_sha256"] = certificate.digest(Path(__file__))
    output = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(output, encoding="utf8")
    print(output, end="")
