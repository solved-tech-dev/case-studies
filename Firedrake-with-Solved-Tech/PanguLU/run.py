"""Run one independent static elasticity problem."""
import argparse
from importlib import import_module
from pathlib import Path
import firedrake as fd


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("case", choices=["torsion", "cantilever", "elastic2d"])
    parser.add_argument("out", type=Path, help="new output directory")
    parser.add_argument("--replay", type=Path, help="verify a previous solution.bin and reconstruct its field")
    args = parser.parse_args()
    if fd.COMM_WORLD.size != 1:
        parser.error("Use a single MPI process")
    args.out.mkdir(parents=True, exist_ok=False)
    import_module(f"cases.{args.case}.model").run(args.out, args.replay)


if __name__ == "__main__":
    main()
