"""Build a test-only main that records accepted times without numerical edits.

Reuse the tested executable's numerical objects and compiler flags when
available. Final canonical fields MUST subsequently match the uninstrumented
executable byte for byte. No source in src/ is changed by this observer.
"""
import argparse
import os
from pathlib import Path
import re
import shlex
import subprocess


def instrument(source, include_spatial=False, include_states=False):
    """Record accepted times before the unique production advance call.

    Read cfl_dt from prepare_spatial or the historical compute_timestep
    assignment without duplicating the numerical evaluation.
    """
    call = re.compile(r"\bCALL\s+simulation%advance_timestep\s*\(", re.IGNORECASE)
    if len(call.findall(source)) != 1:
        raise AssertionError("unexpected main signature: exactly one advance hook required")

    marker = re.compile(r"(?m)^(?P<indent> *)CALL simulation%advance_timestep\(", re.IGNORECASE)
    matches = list(marker.finditer(source))
    if len(matches) != 1:
        raise AssertionError("advance hook must start on its own source line")

    indent = matches[0].group("indent")
    record = "simulation%runtime%t, simulation%runtime%dt"
    if include_spatial:
        # Current solver and the pre-CFL baseline expose the same CFL proposal.
        hooks = ("simulation%runtime%dt=MIN(cfl_dt,dt_pos)", "cfl_dt=simulation%runtime%dt")
        if sum(source[:matches[0].start()].count(hook) for hook in hooks) != 1:
            raise AssertionError("unexpected spatial timestep proposal hook")
        record += ", cfl_dt"

    hook = (
        f"{indent}BLOCK\n"
        f"{indent}    INTEGER :: accepted_time_unit\n"
        f"{indent}    OPEN(NEWUNIT=accepted_time_unit,FILE='accepted_times.bin', &\n"
        f"{indent}        ACCESS='STREAM',FORM='UNFORMATTED',STATUS='UNKNOWN',POSITION='APPEND')\n"
        f"{indent}    WRITE(accepted_time_unit) {record}\n"
        f"{indent}    CLOSE(accepted_time_unit)\n"
        f"{indent}END BLOCK\n"
    )
    modified = source[:matches[0].start()] + hook + source[matches[0].start():]
    if include_states:
        # Inject only an observational stream write after the unique advance.
        # The solver computes and publishes q before this point. The main's
        # later diagnostics are unchanged, and the canonical output is checked
        # byte for byte against the original uninstrumented executable.
        completed = re.compile(
            r"(?m)^(?P<indent> *)CALL simulation%advance_timestep\("
            r"[^\n]*&\n[^\n]*\)\s*$", re.IGNORECASE)
        calls = list(completed.finditer(modified))
        if len(calls) != 1:
            raise AssertionError("cannot find unique complete advance statement")
        indent = calls[0].group("indent")
        state_hook = (
            f"\n{indent}BLOCK\n"
            f"{indent}    INTEGER :: state_unit\n"
            f"{indent}    OPEN(NEWUNIT=state_unit,FILE='accepted_states.bin', &\n"
            f"{indent}        ACCESS='STREAM',FORM='UNFORMATTED',STATUS='UNKNOWN',POSITION='APPEND')\n"
            f"{indent}    WRITE(state_unit) simulation%state%q(1:3,1,:,:)\n"
            f"{indent}    CLOSE(state_unit)\n"
            f"{indent}END BLOCK\n"
        )
        modified = modified[:calls[0].end()] + state_hook + modified[calls[0].end():]
    return modified


def instrument_faces(source):
    """Add an observational trace to the private face kernel, in a test-only copy."""
    marker = "    END SUBROUTINE eval_pccu_interface"
    if source.count(marker) != 1:
        raise AssertionError("unexpected PCCU face observation hook")
    hook = (
        "        WRITE(*,'(A,3(1X,I0),*(1X,ES25.16E3))') 'PCCU_FACE_TRACE', &\n"
        "            direction,face_i,face_j,t,eta_left,eta_right,h_eta_left,h_eta_right, &\n"
        "            a_minus,a_plus,gamma_left,gamma_right,qp_adv_left_use,qp_adv_right_use, &\n"
        "            q_adv_left_use(1:n_eqns),q_adv_right_use(1:n_eqns), &\n"
        "            interface_flux,path_contribution,value_left,value_right\n"
    )
    return source.replace(marker, hook + "\n" + marker)


def configured_flags(directory):
    """Use configured FCFLAGS, falling back to a conservative debug profile."""
    makefile = directory / "Makefile"
    if makefile.exists():
        match = re.search(r"^FCFLAGS\s*=\s*(.*)$", makefile.read_text(), re.M)
        if match:
            return shlex.split(match[1])
    compiler = shlex.split(os.environ.get("FC", "gfortran"))[0]
    if Path(compiler).name.startswith("ifx"):
        return ["-O0", "-g", "-traceback", "-check", "all"]
    return ["-O0", "-g", "-fcheck=all", "-fbacktrace", "-ffpe-trap=invalid,zero,overflow"]


def configured_variable(directory, name):
    """Read a configured Makefile variable when available."""
    makefile = directory / "Makefile"
    if makefile.exists():
        match = re.search(rf"^{re.escape(name)}\s*=\s*(.*)$", makefile.read_text(), re.M)
        if match:
            return shlex.split(match[1])
    return []


def build(executable, directory, repository, include_spatial=False, include_states=False,
          include_faces=False):
    """Link an observational main against the original numerical object files."""
    executable = Path(os.environ.get("IMEX_AUDIT_SOLVER", str(executable))).resolve()
    directory.mkdir()
    source = repository / "src"
    make = (source / "Makefile.am").read_text()
    section = make.split("IMEX_SfloW2D_SOURCES =", 1)[1].split("\n\n", 1)[0]
    names = section.replace("\\", " ").split()
    numerical = [name for name in names if name != "IMEX_SfloW2D.f90"]
    objects = [executable.parent / Path(name).with_suffix(".o") for name in numerical]

    compiler = shlex.split(os.environ.get("FC", "gfortran"))
    if not compiler:
        raise ValueError("FC cannot be empty")
    openmp_flags = configured_variable(executable.parent, "OPENMP_FCFLAGS")
    if not openmp_flags:
        openmp_flags = shlex.split(os.environ.get("OPENMP_FCFLAGS", "-fopenmp"))
    flags = configured_flags(executable.parent) + openmp_flags
    includes = shlex.split(subprocess.check_output(["nf-config", "--fflags"], text=True))
    libraries = ["-llapack"] + shlex.split(subprocess.check_output(["nf-config", "--flibs"], text=True))
    libraries += shlex.split(subprocess.check_output(["nc-config", "--libs"], text=True))

    if not all(path.exists() for path in objects):
        # Never link objects from a different compiler. Rebuild when necessary.
        objects = []
        c_compiler = shlex.split(os.environ.get("CC", "cc"))
        if not c_compiler:
            raise ValueError("CC cannot be empty")
        for name in numerical:
            object_path = directory / (Path(name).stem + ".o")
            if name.endswith(".c"):
                subprocess.run([*c_compiler, "-c", str(source / name),
                                "-o", str(object_path)],
                               cwd=directory, check=True)
            else:
                subprocess.run([*compiler, *flags, *includes, "-I" + str(source / "state"),
                                "-c", str(source / name)],
                               cwd=directory, check=True)
            objects.append(object_path)
        module_directory = directory
    else:
        module_directory = executable.parent

    if include_faces:
        # Compile just the observational face module with the same configured
        # flags. Keep the production objects and source files untouched.
        matches = [path for path in objects if path.name == "hyperbolic_2d.o"]
        if len(matches) != 1:
            raise AssertionError("expected one original hyperbolic object")
        face_source = directory / "observed_hyperbolic.f90"
        face_object = directory / "observed_hyperbolic.o"
        face_source.write_text(instrument_faces((source / "spatial/hyperbolic_2d.f90").read_text()))
        subprocess.run([*compiler, *flags, *includes, "-I" + str(module_directory),
                        "-c", str(face_source), "-o", str(face_object)],
                       cwd=directory, check=True)
        objects[objects.index(matches[0])] = face_object

    main = directory / "observed_main.f90"
    main.write_text(instrument((source / "IMEX_SfloW2D.f90").read_text(), include_spatial, include_states))
    output = directory / "observe_accepted_times"
    subprocess.run([*compiler, *flags, *includes, "-I" + str(module_directory),
                    str(main), *(str(path) for path in objects), *libraries,
                    "-o", str(output)], cwd=directory, check=True)
    print(output, flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("executable", type=Path)
    cli.add_argument("directory", type=Path)
    cli.add_argument("repository", type=Path)
    cli.add_argument("--include-spatial", action="store_true",
                     help="also record spatial proposals before event/growth clipping")
    cli.add_argument("--include-states", action="store_true",
                     help="also stream q after each accepted advance for full-precision comparison")
    cli.add_argument("--include-faces", action="store_true",
                     help="instrument the face kernel in a separate test-only object; run serially")
    args = cli.parse_args()
    build(args.executable.resolve(), args.directory.resolve(), args.repository.resolve(),
          args.include_spatial, args.include_states, args.include_faces)
