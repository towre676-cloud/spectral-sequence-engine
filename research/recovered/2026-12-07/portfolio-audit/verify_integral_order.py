#!/usr/bin/env python3
"""Compare individual-class orders computed by two independent implementations.

Requires Python 3.10+ and SymPy 1.14.0 for the CRO witness generator.
Use checkouts at these commits:

  tau_crystal (branch research/cro-integral-transport)
      82eef62af64e020b369d3bbfd8ad2c4626ac67a5
  spectral-sequence-engine
      d53b1599eab24b628a1059ccca561d343e842ece

Run from any directory:

  python verify_integral_order.py path/to/tau_crystal path/to/spectral-sequence-engine

The five archived fixtures are replayed first. The two generated families use
one fixed random seed, 200 integer presentations and 100 complexes with a
nonzero outgoing differential. The program does not write into either checkout.
"""
import argparse
from collections import Counter
from importlib.util import module_from_spec, spec_from_file_location
import json
from math import prod
from pathlib import Path
import random
import sys


FIXTURES = ("circle", "glues", "higher-order", "non-cocycle", "sheared-monodromy")
SEED = 2142


def load_module(module_name, path):
    if not path.is_file():
        raise FileNotFoundError(f"Expected module at {path}. Check the checkout path and commit.")
    spec = spec_from_file_location(module_name, path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def homology_order(complex_type, data):
    """Compare H and H/<r>; both presentations use the same ambient lattice."""
    n0, d0, d1, r = (data[key] for key in ("n0", "d0", "d1", "residue"))
    if any(sum(a*b for a, b in zip(row, r, strict=True)) for row in d1):
        return "not_cocycle", None

    def middle_homology(incoming_rank, incoming):
        ranks = [len(d1), len(r), incoming_rank]
        return complex_type(ranks, {1: d1, 2: incoming}).homology()[1]

    original = middle_homology(n0, d0)
    augmented = [row + [value] for row, value in zip(d0, r, strict=True)]
    quotient = middle_homology(n0 + 1, augmented)
    rank_loss = original["free_rank"] - quotient["free_rank"]
    if rank_loss == 1:
        return "rational_obstruction", None
    if rank_loss != 0:
        raise ArithmeticError(f"Unexpected change in free rank {rank_loss}")
    order, remainder = divmod(prod(original["torsion"]), prod(quotient["torsion"]))
    if remainder or order < 1:
        raise ArithmeticError("Invalid torsion quotient")
    return ("glues", 1) if order == 1 else ("torsion_obstruction", order)


def compare(cro, complex_type, data, receipt):
    if not cro.verify(data, receipt):
        raise ValueError("CRO witness rejected")
    outcome = receipt["result"]
    order = 1 if outcome == "glues" else receipt.get("order")
    result = homology_order(complex_type, data)
    if result != (outcome, order):
        raise ArithmeticError(f"Homology returned {result}. CRO returned {(outcome, order)}.")
    return result


def presentation(rng):
    n1, n0 = rng.randint(1, 5), rng.randint(1, 5)
    d0 = [[rng.randint(-6, 6) for _ in range(n0)] for _ in range(n1)]
    residue = [rng.randint(-9, 9) for _ in range(n1)]
    return {"kind": "tau-cro-complex/1", "n0": n0, "d0": d0, "d1": [], "residue": residue}


def cochain_complex(rng, index):
    n1, n0 = rng.randint(2, 6), rng.randint(1, 5)
    kernel_rank = rng.randint(1, n1 - 1)
    d0 = [
        [rng.randint(-5, 5) for _ in range(n0)] if i < kernel_rank else [0] * n0
        for i in range(n1)
    ]
    d1 = [
        [(z + 2) * int(j == kernel_rank + z) for j in range(n1)]
        for z in range(n1 - kernel_rank)
    ]
    residue = [
        rng.randint(-7, 7) if j < kernel_rank else int(index % 4 == 0 and j == kernel_rank)
        for j in range(n1)
    ]
    # Conjugate by integral elementary shears. D1*D0 stays zero and the
    # designated noncocycles remain noncocycles after the change of basis.
    for _ in range(6):
        v, w = rng.sample(range(n1), 2)
        h = rng.choice((-2, -1, 1, 2))
        d0[v] = [a + h*b for a, b in zip(d0[v], d0[w], strict=True)]
        residue[v] += h * residue[w]
        for row in d1:
            row[w] -= h * row[v]
    return {"kind": "tau-cro-complex/1", "n0": n0, "d0": d0, "d1": d1, "residue": residue}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("tau_checkout", type=Path)
    parser.add_argument("spectral_checkout", type=Path)
    args = parser.parse_args()
    sys.dont_write_bytecode = True
    cro_dir = args.tau_checkout / "tools" / "cro"
    cro = load_module("cro_audit", cro_dir / "cro.py")
    integral = load_module("integral_audit", args.spectral_checkout / "integral.py")
    complex_type = integral.IntegralChainComplex

    for name in FIXTURES:
        fixture = cro_dir / "fixtures"
        data = json.loads((fixture / f"{name}.input.json").read_text(encoding="utf-8"))
        receipt = json.loads((fixture / f"{name}.receipt.json").read_text(encoding="utf-8"))
        print(name, *compare(cro, complex_type, data, receipt))

    rng = random.Random(SEED)
    families = (
        ("200 integer presentations", (presentation(rng) for _ in range(200))),
        ("100 complexes with nonzero D1", (cochain_complex(rng, i) for i in range(100))),
    )
    for label, family in families:
        counts = Counter()
        for data in family:
            outcome, _ = compare(cro, complex_type, data, cro.make(data))
            counts[outcome] += 1
        print(label, json.dumps(dict(counts), sort_keys=True))
    print("All 305 comparisons agreed.")


if __name__ == "__main__":
    main()
