#!/usr/bin/env python3
"""Prepare the original Etna DEM for the single-fissure Biagioli lava example."""
import argparse
from pathlib import Path
import sys

EXAMPLE = Path(__file__).resolve().parent
sys.path.insert(0, str(EXAMPLE.parent / "EXAMPLE_ETNA_LAVA"))
from prepare import prepare as prepare_etna

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path, default=EXAMPLE,
                        help="execution directory; default is this example directory")
    args = parser.parse_args()
    print("Verified original DEM:", prepare_etna(args.directory, EXAMPLE / "IMEX_SfloW2D.inp"))
