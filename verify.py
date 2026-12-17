"""Verify the paper independently. No external data, network calls, or project imports."""
import argparse
import json
import math
import os
from pathlib import Path
import sys

import exact


def compare(a, b, path):
    if isinstance(a, dict):
        exact.require(isinstance(b, dict) and a.keys() == b.keys(), path)
        for name in a:
            compare(a[name], b[name], path + "/" + name)
    elif isinstance(a, list):
        exact.require(isinstance(b, list) and len(a) == len(b), path)
        for i, (left, right) in enumerate(zip(a, b)):
            compare(left, right, path + "/" + str(i))
    elif isinstance(a, float):
        exact.require(math.isfinite(a) and math.isclose(a, b, abs_tol=5e-11, rel_tol=5e-11), path)
    else:
        exact.require(a == b, path)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--exact-only", action="store_true", help="use the standard library only")
    p.add_argument("--output", type=Path, help="write fresh JSON to a new directory")
    p.add_argument("--compare", action="store_true", help="also compare to reference JSON")
    args = p.parse_args()
    print("Python", sys.version.split()[0])
    results = {"exact": exact.verify()}
    print("PASS  594 exact rows, 4-node example, 8-flux example and pole deficit")
    if not args.exact_only:
        for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
            os.environ[name] = "1"
        import numpy
        import scipy
        import quadrature
        print("NumPy", numpy.__version__, "SciPy", scipy.__version__)
        q = results["numerical"] = quadrature.verify()
        for label, key in [("20 source pairs", "max_matrix"), ("30 shell probes", "max_probe"),
                           ("372 Jacobi rows", "max_jacobi"),
                           ("Control: light block change", "light_block_change"),
                           ("Control: mismatched-source residual", "different_source_residual")]:
            print(f"PASS  {label}  {q[key]:.12g}")
    if args.compare:
        ref = Path(__file__).resolve().parent/"reference"
        for key, obj in results.items():
            compare(obj, json.loads((ref/(key+".json")).read_text("utf-8")), key)
        print("PASS  reference comparison")
    if args.output:
        args.output.mkdir(parents=True, exist_ok=False)
        for key, obj in results.items():
            (args.output/(key+".json")).write_text(
                json.dumps(obj, indent=2, allow_nan=False)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
