#!/usr/bin/env python3
"""Prepare the Biagioli lava spreading and deposit-cooling example without running the solver."""
import argparse
import math
from pathlib import Path

LENGTH = 600
RHO = 2600.0
CP = 1150.0
T0 = 1200.0
TG = 300.0
END = 240
OUTPUT = 10
GRIDS = (4, 2, 1)


def initial_depth(dx):
    """Exact cell averages of the compact 0.6 m cosine-squared release."""
    def primitive(x):
        z = min(30.0, max(-30.0, x - 100.0))
        return 0.3 * (z + 30.0 + 30.0 / math.pi * math.sin(math.pi * z / 30.0))

    return [(primitive((i + 1) * dx) - primitive(i * dx)) / dx
            for i in range(LENGTH // dx)]


def prepare(directory, dx):
    if dx not in GRIDS:
        raise ValueError("The example accepts cell sizes 4, 2 and 1 m")
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=False)
    cells = LENGTH // dx
    # Match the established one-row DEM convention: terrain samples at vertices.
    bed = [0.05 * (LENGTH - j * dx) for j in range(cells + 1)]
    (directory / "topography_dem.asc").write_text(
        f"ncols {cells + 1}\nnrows 1\nxllcorner {-dx / 2:g}\n"
        f"yllcorner {-dx / 2:g}\ncellsize {dx:g}\nNODATA_value -9999\n"
        + " ".join(f"{z:.16e}" for z in bed) + "\n", encoding="ascii")
    # Conservative text initialization preserves the prescribed cell averages,
    # including the exactly dry exterior; no raster resampling of thickness.
    with (directory / "initial_0000.q_2d").open("w", encoding="ascii") as stream:
        for i, h in enumerate(initial_depth(dx)):
            mass = RHO * h
            row = ((i + 0.5) * dx, 0.5 * dx, mass, 0.0, 0.0, CP * mass * T0)
            stream.write("".join(f"{value:20.12E}" for value in row) + "\n")
        stream.write("\n")

    boundaries = ""
    for side, letter in (("WEST", "W"), ("EAST", "E"), ("SOUTH", "S"), ("NORTH", "N")):
        normal = "HU" if letter in "WE" else "HV"
        boundaries += f"&{side}_BOUNDARY_CONDITIONS\n"
        for field in ("H", "HU", "HV", "T"):
            boundaries += f" {field}_BC{letter}%FLAG={0 if field == normal else 1},\n"
            boundaries += f" {field}_BC{letter}%VALUE=0.0,\n"
        boundaries += "/\n"

    (directory / "IMEX_SfloW2D.inp").write_text(f"""&RUN_PARAMETERS
 RUN_NAME='biagioli_s1',
 RESTART=T,
 T_START=0.0,
 T_END={END}.0,
 DT_OUTPUT={OUTPUT}.0,
 OUTPUT_CONS_FLAG=T,
 OUTPUT_ESRI_FLAG=F,
 OUTPUT_NETCDF_FLAG=T,
 OUTPUT_RUNOUT_FLAG=F,
 VERBOSE_LEVEL=0,
 SERIAL_FLAG=F,
/
&NEWRUN_PARAMETERS
 X0=0.0,
 Y0=0.0,
 COMP_CELLS_X={cells},
 COMP_CELLS_Y=1,
 CELL_SIZE={dx}.0,
 N_LAYERS=1,
 N_SOLID=0,
 N_ADD_GAS=0,
 GAS_FLAG=F,
 LIQUID_FLAG=F,
 LAVA_FLAG=T,
 RHEOLOGY_FLAG=T,
 RADIAL_SOURCE_FLAG=F,
 BOTTOM_RADIAL_SOURCE_FLAG=F,
 BOTTOM_FISSURAL_SOURCE_FLAG=F,
 LATERAL_SOURCE_FLAG=F,
 COLLAPSING_VOLUME_FLAG=F,
 SUBTRACT_INIT_FLAG=F,
 SLOPE_CORRECTION_FLAG=F,
 CURVATURE_TERM_FLAG=F,
 STOCHASTIC_FLAG=F,
 PORE_PRESSURE_FLAG=F,
 SEA_MASS_REMOVAL_FLAG=F,
/
&SUBSTRATE_PARAMETERS
 SUBSTRATE%TOPOGRAPHY_FILE='topography_dem.asc',
 SUBSTRATE%TOPO_CHANGE_FLAG=F,
 SUBSTRATE%T_GROUND={TG},
 SUBSTRATE%THERMAL_CONDUCTIVITY=0.83,
/
&RESTART_PARAMETERS
 N_RESTART_FILES=1,
 RESTART_FILES='initial_0000.q_2d',
 RELEASE_TIME=0.0,
/
{boundaries}&TEMPERATURE_PARAMETERS
 THERMAL%EMISSIVITY=0.0,
 THERMAL%ATM_HEAT_TRANSF_COEFF=10.0,
 THERMAL%EXP_AREA_FRACT=1.0,
 THERMAL%C_P={CP},
 THERMAL%ENNE=2.0,
 THERMAL%EMME=2.0,
 THERMAL%THERMAL_CONDUCTIVITY=2.0,
 THERMAL%THERMAL_METHOD='NEWTON',
 THERMAL%THERMAL_GROUP=2,
 THERMAL%BASAL_CONDUCTION_FLAG=T,
 THERMAL%BASAL_CONDUCTION_METHOD='NEWTON',
 THERMAL%BASAL_CONDUCTION_GROUP=2,
/
&NUMERIC_PARAMETERS
 KT_TRACE_RECONSTRUCTION='h_x',
 DT0={dx / 16:g},
 MAX_DT={dx / 16:g},
 CFL=0.24,
 LIMITER=4*3,
 THETA=1.3,
 RECONSTR_COEFF=1.0,
/
&EXPL_TERMS_PARAMETERS
 GRAV=9.81,
 GEOMETRY_CURVATURE_METHOD='EXPLICIT',
 GEOMETRY_CURVATURE_GROUP=0,
/
&RHEOLOGY_PARAMETERS
 RHEOLOGY%RHEOLOGY_MODEL='lava',
 RHEOLOGY%VISC_PAR=0.0,
 RHEOLOGY%NU_REF=0.2,
 RHEOLOGY%T_REF={T0},
 RHEOLOGY%TAU0=0.0,
 RHEOLOGY%RHEOLOGY_METHOD='ANALYTIC',
 RHEOLOGY%RHEOLOGY_GROUP=1,
/
&MASS_EXCHANGE_PARAMETERS
 MASS_EXCHANGE%ENTRAINMENT%FLAG=F,
 MASS_EXCHANGE%EROSION%COEFFICIENT=0.0,
 MASS_EXCHANGE%CARRIER_LIQUID_LOSS%LOSS_RATE=0.0,
 MASS_EXCHANGE%LAVA_DEPOSITION%FLAG=T,
 MASS_EXCHANGE%LAVA_DEPOSITION%MODEL='CONSTANT',
 MASS_EXCHANGE%LAVA_DEPOSITION%RATE=0.003,
 MASS_EXCHANGE%METHOD='EXPLICIT',
 MASS_EXCHANGE%GROUP=4,
/
&GAS_TRANSPORT_PARAMETERS
 SP_HEAT_A=998.0,
 SP_GAS_CONST_A=287.051,
 KIN_VISC_A=1.48E-5,
 PRES=101300.0,
 T_AMBIENT={TG},
/
&LAVA_TRANSPORT_PARAMETERS
 SP_HEAT_L={CP},
 RHO_L={RHO},
/
&VERTICAL_PROFILES_PARAMETERS
 PROFILE_MODEL='biagioli',
 PROFILE_H_MIN=0.1,
 PROFILE_H_MAX=5.0,
 PROFILE_TRANSITION_RATIO=2.0,
/
""", encoding="ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path, required=True)
    parser.add_argument("--dx", type=int, choices=GRIDS, default=2)
    args = parser.parse_args()
    prepare(args.directory, args.dx)
    print(f"Prepared Biagioli lava example in {args.directory.resolve()}")


if __name__ == "__main__":
    main()
