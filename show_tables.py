"""Print Tables S1 and S2 from a numerical.json run as Markdown."""
import argparse
import json
from pathlib import Path


def index_rows(rows, key, fluxes, labels):
    """Reject missing or duplicated rows before taking a maximum."""
    indexed = {(row["N"], row[key]): row for row in rows}
    expected = {(flux, label) for flux in fluxes for label in labels}
    if len(indexed) != len(rows) or indexed.keys() != expected:
        raise ValueError(f"Unexpected or duplicate (N, {key}) entries")
    return indexed


def scaled(value):
    return f"{value * 1e15:.3f}"


def show(data):
    fluxes = range(1, 6)
    sources = ("complex", "real", "constant", "degree5")
    matrices = index_rows(data["matrices"], "source", fluxes, sources)
    probes = index_rows(data["probes"], "r", fluxes, range(6))
    jacobi = index_rows(data["jacobi"], "n", range(1, 13), range(31))

    print("### Table S1. Matrix residuals and signed reading errors (units of 1e-15)")
    print()
    print("| N | Complex | Real | Constant | Degree five | Signed readings |")
    print("|---:|---:|---:|---:|---:|---:|")
    for flux in fluxes:
        cells = [str(flux)]
        for source in sources:
            row = matrices[flux, source]
            cells.append(scaled(max(row["right"], row["left"])))
        cells.append(scaled(max(probes[flux, r]["error"] for r in range(6))))
        print("| " + " | ".join(cells) + " |")

    print()
    print("### Table S2. Maximum Gauss-Jacobi coefficient errors (units of 1e-15)")
    print()
    print("| N | Error | N | Error | N | Error |")
    print("|---:|---:|---:|---:|---:|---:|")
    for first in range(1, 5):
        cells = []
        for flux in (first, first + 4, first + 8):
            error = max(jacobi[flux, n]["error"] for n in range(31))
            cells.extend((str(flux), scaled(error)))
        print("| " + " | ".join(cells) + " |")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path, help="reference/numerical.json or a fresh result file")
    show(json.loads(parser.parse_args().file.read_text(encoding="utf-8")))
