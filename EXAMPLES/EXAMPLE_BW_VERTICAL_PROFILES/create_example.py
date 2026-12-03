#!/usr/bin/env python3
"""Prepare gas-particle transport examples without running the solver."""
import argparse
import math
from pathlib import Path

EXAMPLE = Path(__file__).resolve().parent
LENGTH = 50000.0
CASES = ("inlet", "closed", "drag", "spatial", "wetdry")
PROFILES = {"uniform": "", "cerminara": "cerminara.nc", "keim": "keim.nc",
            "keim_velocity": "keim_velocity.nc"}
DRAG_DT = 0.02
DRAG_MAX_STEPS = 8
DRAG_SPEED = 20.0
DRAG_DEPTH = 0.6
DRAG_SOLID_VOL_PERC = 0.05
SPATIAL_LENGTH = 400.0
SPATIAL_DT = 0.005
SPATIAL_END = 0.32
SPATIAL_OUTPUT = 0.04
SPATIAL_AMPLITUDE = 0.12
SPATIAL_WIDTH = 15.0
WETDRY_CELLS = 1600
WETDRY_END = 0.16
WETDRY_OUTPUT = 0.04
WETDRY_DT = 0.00125
WETDRY_LEFT = 140.0
WETDRY_RIGHT = 230.0
WETDRY_TAPER = 10.0


def wetdry_depth(x, depth=DRAG_DEPTH):
    """Compact cosine-tapered depth with exact zeros beyond both shoulders."""
    distance = min(x-WETDRY_LEFT,WETDRY_RIGHT-x)
    if distance<=0:
        return 0.
    if distance>=WETDRY_TAPER:
        return depth
    return depth*0.5*(1-math.cos(math.pi*distance/WETDRY_TAPER))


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


def prepare(directory, profile, cells=400, case="inlet", depth=DRAG_DEPTH, drag_steps=1, *,
            drag_dt=DRAG_DT, speed=DRAG_SPEED, temperature=300.0,
            solid_vol_perc=DRAG_SOLID_VOL_PERC, diameter=1e-4, kin_visc=1.48e-5,
            homogeneous=False, west_discharge=None, spatial_dt=SPATIAL_DT,
            spatial_end=SPATIAL_END, spatial_output=SPATIAL_OUTPUT):
    """Write physical primitives and inputs; do not run IMEX.

    Homogeneous drag studies provide their own compatible tables and time
    intervals. The ordinary example retains its original fixture limits.
    """
    if case not in CASES:
        raise ValueError(f"Unknown case {case}")
    if cells < 3:
        raise ValueError("At least three computational cells are required")
    drag = case == "drag"
    spatial = case == "spatial"
    wetdry = case == "wetdry"
    moving = drag or spatial or wetdry
    if profile in ("keim", "keim_velocity") and not moving:
        raise ValueError("Keim requires a moving comparison case")
    if moving and profile not in ("uniform", "keim", "keim_velocity"):
        raise ValueError("The moving cases support uniform or Keim profiles")
    if homogeneous and not drag:
        raise ValueError("Homogeneous settings apply only to drag cases")
    if drag and (not math.isfinite(depth) or depth <= 0.0 or (not homogeneous and depth > 1.5)):
        raise ValueError("Invalid drag depth for the selected experiment")
    if homogeneous and not (all(math.isfinite(value) for value in
                                (drag_dt, speed, temperature, diameter, kin_visc, solid_vol_perc))
                            and drag_dt > 0 and speed > 0 and temperature > 0
                            and diameter > 0 and kin_visc > 0 and 0 <= solid_vol_perc < 100):
        raise ValueError("Invalid homogeneous column parameters")
    if spatial and not (all(math.isfinite(v) and v>0 for v in
                            (spatial_dt, spatial_end, spatial_output))
                        and spatial_dt<=spatial_output<=spatial_end):
        raise ValueError("Invalid spatial time grid")
    if spatial and not 0.2 < depth <= 1.5-SPATIAL_AMPLITUDE:
        raise ValueError("Spatial comparison must start in the full-profile thickness range")
    if wetdry and not (0.2<depth<=1.5):
        raise ValueError("Wet/dry patch must start with a fully active core")
    if drag and (drag_steps < 1 or (not homogeneous and drag_steps > DRAG_MAX_STEPS)):
        raise ValueError("Invalid number of steps for the selected drag experiment")
    if not drag and drag_steps != 1:
        raise ValueError("--drag-steps applies only to the drag case")
    directory.mkdir(parents=True, exist_ok=True)
    length = SPATIAL_LENGTH if spatial or wetdry else LENGTH
    dx = length / cells
    slope = 0.0 if moving else math.sin(math.radians(3.0))
    bed = [(length - j * dx) * slope for j in range(cells + 1)]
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
    if moving:
        thickness = [depth]*cells
        if spatial:
            thickness = [depth+SPATIAL_AMPLITUDE*math.exp(-(((j+0.5)*dx-length/2)/SPATIAL_WIDTH)**2)
                         for j in range(cells)]
        if wetdry:
            # A compact moving patch with smooth shoulders and exactly dry exterior.
            thickness = [wetdry_depth((j+0.5)*dx,depth) for j in range(cells)]
        write_raster(directory / "INITIAL_CONDITIONS/thickness.asc", thickness, dx, 0.0, 0.0)
        initialization = (
            "&RESTART_PARAMETERS\n N_RESTART_FILES=1,\n"
            " RESTART_FILES='INITIAL_CONDITIONS/thickness.asc',\n RELEASE_TIME=0.D0,\n/\n"
            f"&INITIAL_PARAMETERS\n T_INIT={temperature:.17g},\n U_INIT={speed:.17g},\n"
            f" V_INIT=0.D0,\n SED_VOL_PERC={solid_vol_perc:.17g},\n/\n"
        )
    inlet = case == "inlet"
    open_boundary = inlet or (moving and not wetdry)
    alpha = solid_vol_perc/100
    rho_air = 101300.0/(287.051*temperature)
    west_dirichlet = open_boundary
    if west_discharge is not None and (not (homogeneous or spatial) or not math.isfinite(west_discharge)
                                       or west_discharge <= 0):
        raise ValueError("Invalid prescribed moving-case inlet discharge")
    if homogeneous and west_discharge is None:
        raise ValueError("Homogeneous column requires its initial Favre inlet discharge")
    drag_xs = alpha*2000.0/(alpha*2000.0+(1-alpha)*rho_air)
    text = (EXAMPLE / "IMEX_SfloW2D.template").read_text(encoding="ascii")
    replacements = {
        "@RUN_NAME@": f"bw_{case}_{profile}",
        "@RESTART@": "F" if inlet else "T",
        "@T_END@": str(WETDRY_END) if wetdry else (str(spatial_end) if spatial else
                       (str(drag_dt*drag_steps) if drag else "20.D0")),
        "@DT_OUTPUT@": str(WETDRY_OUTPUT) if wetdry else (str(spatial_output) if spatial else
                           (str(drag_dt) if drag else "10.D0")),
        "@DT0@": str(WETDRY_DT) if wetdry else (str(spatial_dt) if spatial else
                      (str(drag_dt) if drag else "1.D-4")),
        "@MAX_DT@": str(WETDRY_DT) if wetdry else (str(spatial_dt) if spatial else
                         (str(drag_dt) if drag else "0.2D0")),
        "@RHEOLOGY_FLAG@": "T" if moving else "F",
        "@FRICTION_FACTOR@": "0.01D0" if moving else "1.D-3",
        "@DIAM_S@": f"{diameter:.17g}" if moving else "1.D-3",
        "@KIN_VISC_A@": f"{kin_visc:.17g}",
        "@INITIALIZATION@": initialization,
        "@WEST_SCALAR_FLAG@": "0" if west_dirichlet else "1",
        "@WEST_DEPTH@": str(depth) if moving and west_dirichlet else ("100.D0" if inlet else "0.D0"),
        "@WEST_DISCHARGE@": (str(west_discharge if west_discharge is not None else depth*speed) if moving and not wetdry
                              else ("10000.D0" if inlet else "0.D0")),
        "@WEST_COMPOSITION_FLAG@": "0" if west_dirichlet else "1",
        "@WEST_COMPOSITION@": str(drag_xs) if moving and west_dirichlet else ("0.2D0" if inlet else "0.D0"),
        "@WEST_TEMPERATURE_FLAG@": "0" if west_dirichlet else "1",
        "@WEST_TEMPERATURE@": str(temperature) if west_dirichlet else "0.D0",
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
    parser.add_argument("profile", choices=("uniform", "keim", "keim_velocity"))
    parser.add_argument("--case", choices=CASES, default="inlet")
    parser.add_argument("--cells", type=int, default=None,
                        help="Computational cells (1600 for wetdry, otherwise 400)")
    parser.add_argument("--depth", type=float, default=DRAG_DEPTH, help="Initial drag-case depth in metres")
    parser.add_argument("--drag-steps", type=int, default=1, help="Number of 0.02 s drag steps (1 to 8)")
    parser.add_argument("--directory", type=Path, default=Path.cwd())
    args = parser.parse_args()
    if args.cells is None:
        args.cells = WETDRY_CELLS if args.case == "wetdry" else 400
    if args.cells < 3:
        parser.error("--cells must be at least three")
    try:
        prepare(args.directory, args.profile, args.cells, args.case, args.depth, args.drag_steps)
    except ValueError as exc:
        parser.error(str(exc))
    print(f"Prepared {args.case}/{args.profile} input in {args.directory.resolve()}")


if __name__ == "__main__":
    main()
