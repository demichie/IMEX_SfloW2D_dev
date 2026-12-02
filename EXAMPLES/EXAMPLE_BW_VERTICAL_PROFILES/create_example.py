#!/usr/bin/env python3
"""Prepare inlet propagation or closed-domain gas-particle transport cases."""
import argparse
import math
from pathlib import Path

EXAMPLE = Path(__file__).resolve().parent
LENGTH = 50000.0
CASES = ("inlet", "closed", "drag")
PROFILES = {"uniform": "", "cerminara": "cerminara.nc", "keim": "keim.nc"}
DRAG_DT = 0.02
DRAG_MAX_STEPS = 8
DRAG_SPEED = 20.0
DRAG_DEPTH = 0.6
DRAG_SOLID_VOL_PERC = 0.05


def write_raster(path, values, dx, xllcorner, yllcorner):
    """Write a one-row ESRI raster with the requested physical placement."""
    path.parent.mkdir(parents=True, exist_ok=True)
    header = (
        f"ncols {len(values)}\nnrows 1\n"
        f"xllcorner {xllcorner:.16g}\nyllcorner {yllcorner:.16g}\n"
        f"cellsize {dx:.16g}\nNODATA_value -9999\n"
    )
    path.write_text(header + " ".join(f"{value:.16e}" for value in values) + "\n",
                    encoding="ascii")


def prepare(directory, profile, cells=400, case="inlet", depth=DRAG_DEPTH, drag_steps=1):
    """Write physical primitives and inputs; do not run IMEX."""
    if case not in CASES:
        raise ValueError(f"Unknown case {case}")
    if cells < 3:
        raise ValueError("At least three computational cells are required")
    drag = case == "drag"
    if profile == "keim" and not drag:
        raise ValueError("Keim is currently validated only through the moving-column drag case")
    if drag and profile not in ("uniform", "keim"):
        raise ValueError("The drag case supports uniform or Keim profiles")
    if drag and not 0.0 < depth <= 1.5:
        raise ValueError("Drag depth must be positive and within the example table domain")
    if drag and not 1 <= drag_steps <= DRAG_MAX_STEPS:
        raise ValueError(f"Drag steps must be between 1 and {DRAG_MAX_STEPS}")
    if not drag and drag_steps != 1:
        raise ValueError("--drag-steps applies only to the drag case")
    directory.mkdir(parents=True, exist_ok=True)
    dx = LENGTH / cells
    slope = 0.0 if drag else math.sin(math.radians(3.0))
    bed = [(LENGTH - j * dx) * slope for j in range(cells + 1)]
    # The one-row DEM is sampled at y=Y0=0, as in EXAMPLE_BW.
    write_raster(directory / "DEM/topography_dem.asc", bed, dx, -dx / 2, -dx / 2)
    initialization = ""
    if case == "closed":
        thickness = [
            20.0 + 20.0 * math.exp(-(((j + 0.5) * dx - LENGTH / 2) / 2500.0) ** 2)
            for j in range(cells)
        ]
        write_raster(directory / "INITIAL_CONDITIONS/thickness.asc", thickness, dx, 0.0, 0.0)
        initialization = "&RESTART_PARAMETERS\n N_RESTART_FILES=1,\n RESTART_FILES='INITIAL_CONDITIONS/thickness.asc',\n RELEASE_TIME=0.D0,\n/\n&INITIAL_PARAMETERS\n T_INIT=300.D0,\n U_INIT=0.D0,\n V_INIT=0.D0,\n SED_VOL_PERC=0.05D0,\n/\n"
    if drag:
        write_raster(directory / "INITIAL_CONDITIONS/thickness.asc", [depth]*cells, dx, 0.0, 0.0)
        initialization = (
            "&RESTART_PARAMETERS\n N_RESTART_FILES=1,\n"
            " RESTART_FILES='INITIAL_CONDITIONS/thickness.asc',\n RELEASE_TIME=0.D0,\n/\n"
            f"&INITIAL_PARAMETERS\n T_INIT=300.D0,\n U_INIT={DRAG_SPEED},\n"
            f" V_INIT=0.D0,\n SED_VOL_PERC={DRAG_SOLID_VOL_PERC},\n/\n"
        )
    inlet = case == "inlet"
    open_boundary = inlet or drag
    alpha = DRAG_SOLID_VOL_PERC/100
    rho_air = 101300.0/(287.051*300)
    drag_xs = alpha*2000.0/(alpha*2000.0+(1-alpha)*rho_air)
    text = (EXAMPLE / "IMEX_SfloW2D.template").read_text(encoding="ascii")
    replacements = {
        "@RUN_NAME@": f"bw_{case}_{profile}",
        "@RESTART@": "F" if inlet else "T",
        "@T_END@": str(DRAG_DT*drag_steps) if drag else "20.D0",
        "@DT_OUTPUT@": str(DRAG_DT) if drag else "10.D0",
        "@DT0@": str(DRAG_DT) if drag else "1.D-4",
        "@MAX_DT@": str(DRAG_DT) if drag else "0.2D0",
        "@RHEOLOGY_FLAG@": "T" if drag else "F",
        "@FRICTION_FACTOR@": "0.01D0" if drag else "1.D-3",
        "@DIAM_S@": "1.D-4" if drag else "1.D-3",
        "@INITIALIZATION@": initialization,
        "@WEST_SCALAR_FLAG@": "0" if open_boundary else "1",
        "@WEST_DEPTH@": str(depth) if drag else ("100.D0" if inlet else "0.D0"),
        "@WEST_DISCHARGE@": str(depth*DRAG_SPEED) if drag else ("10000.D0" if inlet else "0.D0"),
        "@WEST_COMPOSITION_FLAG@": "0" if open_boundary else "1",
        "@WEST_COMPOSITION@": str(drag_xs) if drag else ("0.2D0" if inlet else "0.D0"),
        "@WEST_TEMPERATURE_FLAG@": "0" if open_boundary else "1",
        "@WEST_TEMPERATURE@": "300.D0" if open_boundary else "0.D0",
        "@EAST_DISCHARGE_FLAG@": "1" if open_boundary else "0",
        "@N_CELLS@": str(cells),
        "@DX@": f"{dx:.16g}",
        "@PROFILE_TABLE@": PROFILES[profile],
    }
    for key, value in replacements.items():
        if text.count(key) != 1:
            raise ValueError(f"Expected one template placeholder {key}")
        text = text.replace(key, value)
    (directory / "IMEX_SfloW2D.inp").write_text(text, encoding="ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("profile", choices=PROFILES)
    parser.add_argument("--case", choices=CASES, default="inlet")
    parser.add_argument("--cells", type=int, default=400)
    parser.add_argument("--depth", type=float, default=DRAG_DEPTH, help="Initial drag-case depth in metres")
    parser.add_argument("--drag-steps", type=int, default=1, help="Number of 0.02 s drag steps (1 to 8)")
    parser.add_argument("--directory", type=Path, default=Path.cwd())
    args = parser.parse_args()
    if args.cells < 3:
        parser.error("--cells must be at least three")
    try:
        prepare(args.directory, args.profile, args.cells, args.case, args.depth, args.drag_steps)
    except ValueError as exc:
        parser.error(str(exc))
    print(f"Prepared {args.case}/{args.profile} input in {args.directory.resolve()}")
    if args.profile == "cerminara":
        print("Cerminara is suspended; this input is a setup-rejection fixture, not a runnable simulation.")


if __name__ == "__main__":
    main()
