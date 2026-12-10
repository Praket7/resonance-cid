"""Verify one full-catalog synthetic structural discrimination query."""

from fractions import Fraction
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from research.stage44b7 import engine, new_model
from research.stage44b7 import independent as verifier


def main() -> None:
    topology = "warren"
    rows = new_model.subset(topology, "full")
    site = new_model.SITES[topology][0]
    error = new_model.error(topology, "common").project(rows)
    certificate = engine.Engine(new_model).decide(
        topology, -1, site, rows, error, error
    )
    independent_error = verifier.error(topology, "common", Fraction(1), rows)
    result = verifier.verify(
        topology, -1, site, rows, independent_error, independent_error, certificate
    )
    print(f"{topology}, member {site}: {result}")
    print(f"Visited proof nodes: {certificate['nodes']}")


if __name__ == "__main__":
    main()
