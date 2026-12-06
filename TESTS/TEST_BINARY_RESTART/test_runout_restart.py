"""Exercise restartable runout and safe CSV histories using the actual solver.

All inputs and outputs are temporary copies. No user simulation is modified.
Use --output to retain the cases and a machine-readable verification manifest.
"""
import argparse
import csv
import math
import hashlib
import json
import os
import platform
from pathlib import Path
import re
import shutil
import struct
import subprocess
import tempfile


def records(path):
    result = []
    with path.open('rb') as stream:
        while marker := stream.read(4):
            assert len(marker) == 4
            size = struct.unpack('<i', marker)[0]
            assert size >= 0
            payload = stream.read(size)
            assert len(payload) == size and stream.read(4) == marker
            result.append(payload)
    assert result[0].rstrip() == b'IMEX_LAYER_CKPT'
    assert len(result[1]) == 40 and struct.unpack('<i', result[1][-4:])[0] == 1
    return result


def write_records(path, payloads):
    with path.open('wb') as stream:
        for payload in payloads:
            marker = struct.pack('<i', len(payload))
            stream.write(marker+payload+marker)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def tree_hashes(directory):
    return {str(path.relative_to(directory)): sha(path)
            for path in directory.rglob('*') if path.is_file()}


def outside_output_inventory(directory, logname):
    inventory = {}
    for path in directory.rglob('*'):
        relative = path.relative_to(directory)
        if relative.parts[0] == 'OUTPUT' or relative.as_posix() == logname:
            continue
        inventory[str(relative)] = 'directory' if path.is_dir() else sha(path)
    return inventory


def parameter(text, name, value):
    text, count = re.subn(r'(?mi)^(\s*'+name+r'\s*=)[^\n]*',
                         lambda m: m[1]+' '+value+',', text)
    assert count == 1, (name, count)
    return text


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('executable', type=Path)
    cli.add_argument('--netcdf-helper', type=Path, required=True)
    cli.add_argument('--fault-injector', type=Path, required=True)
    cli.add_argument('--threads', type=int, default=int(os.environ.get('OMP_NUM_THREADS', 1)))
    cli.add_argument('--output', type=Path)
    args = cli.parse_args()
    repo = Path(__file__).resolve().parents[2]
    root = args.output or Path(tempfile.mkdtemp(prefix='imex-runout-restart-'))
    if args.output:
        root.mkdir()
    exe = args.executable.resolve()
    fixture = repo/'TESTS/TEST_2D'
    text = (fixture/'IMEX_sfloW2D.inp').read_text()
    text = parameter(text, 'OUTPUT_RUNOUT_FLAG', 'T')
    text = text.replace(' OUTPUT_RUNOUT_FLAG= T,', ' OUTPUT_RUNOUT_FLAG= T,\n SERIAL_FLAG=F,')
    text = parameter(text, 'T_END', '0.015')
    text = parameter(text, 'DT_OUTPUT', '0.015')
    text = parameter(text, 'VERBOSE_LEVEL', '0')
    text += '\n&RUNOUT_PARAMETERS\n DT_RUNOUT=0.005,\n EPS_STOP=0,\n/\n'
    checks = []
    manifest = {'executable_sha256': sha(exe), 'threads': args.threads,
                'directory': str(root), 'checks': checks}

    def prepare(name, source=text):
        case = root/name
        shutil.copytree(fixture, case)
        (case/'IMEX_SfloW2D.inp').write_text(source)
        return case

    def run(case, logname, expected_error=None):
        before = outside_output_inventory(case, logname)
        with (case/logname).open('w') as log:
            proc = subprocess.run([str(exe)], cwd=case, timeout=120,
                env={**os.environ, 'OMP_NUM_THREADS':str(args.threads), 'OMP_DYNAMIC':'FALSE'},
                stdout=log, stderr=subprocess.STDOUT)
        output = (case/logname).read_text()
        if expected_error:
            assert proc.returncode != 0 and expected_error.lower() in output.lower(), (case, output[-3000:])
        else:
            assert proc.returncode == 0, (case, output[-3000:])
            assert re.search(r'number of threads used\s+'+str(args.threads)+r'\b', output)
            assert not (case/'runout.txt').exists()
            assert outside_output_inventory(case, logname) == before, (
                'Solver created or modified files outside OUTPUT:', case)
            assert {path.name for path in (case/'OUTPUT').iterdir()} == {'TEST_2D'}, (
                'Solver created output outside the RUN_NAME directory:', case)
        return output

    def run_fault(case, logname, *, write_match=None, write_occurrence=1,
                  netcdf_time_occurrence=None):
        env = {**os.environ, 'OMP_NUM_THREADS':str(args.threads), 'OMP_DYNAMIC':'FALSE'}
        if platform.system() == 'Darwin':
            env['DYLD_INSERT_LIBRARIES'] = str(args.fault_injector.resolve())
        elif platform.system() == 'Linux':
            existing = env.get('LD_PRELOAD')
            env['LD_PRELOAD'] = str(args.fault_injector.resolve()) + (
                ':'+existing if existing else '')
        else:
            raise AssertionError('fault injection supports macOS and Linux only')
        if write_match is not None:
            env['IMEX_FAULT_WRITE_MATCH'] = write_match
            env['IMEX_FAULT_WRITE_OCCURRENCE'] = str(write_occurrence)
        if netcdf_time_occurrence is not None:
            env['IMEX_FAULT_NETCDF_TIME_OCCURRENCE'] = str(netcdf_time_occurrence)
        with (case/logname).open('w') as log:
            proc = subprocess.run([str(exe)], cwd=case, timeout=120,
                                  env=env, stdout=log, stderr=subprocess.STDOUT)
        output = (case/logname).read_text()
        assert proc.returncode == 86 and 'fault injector:' in output, (
            case, proc.returncode, output[-3000:])
        return output

    def require_output(case, filename):
        path = case/'OUTPUT'/'TEST_2D'/'diagnostics'/filename
        if path.is_file():
            return path
        details = [f'Missing expected output: {path}',
                   f'Files created: {sorted(str(p.relative_to(case)) for p in case.rglob("*") if p.is_file())}']
        inp = case/'IMEX_SfloW2D.inp'
        if inp.is_file():
            relevant_input = [line for line in inp.read_text().splitlines()
                              if any(key in line.upper() for key in
                                     ('RUN_NAME', 'OUTPUT_RUNOUT_FLAG', 'SERIAL_FLAG',
                                      'T_END', 'DT_OUTPUT', 'RUNOUT_PARAMETERS',
                                      'DT_RUNOUT', 'EPS_STOP'))]
            details.extend(['Effective input parameters:', *relevant_input])
        for logname in ('full.log', 'first.log', 'resumed.log'):
            logfile = case/logname
            if logfile.is_file():
                details.extend([f'Last lines of {logname}:',
                                *logfile.read_text(errors='replace').splitlines()[-60:]])
        raise AssertionError('\n'.join(details))

    def continuation(case, end=0.03):
        inp = case/'IMEX_SfloW2D.inp'
        value = parameter(inp.read_text(), 'T_END', str(end))
        inp.write_text(parameter(value, 'RESTART_FILES', '"restart.bin"'))

    def allow_output_reuse(case):
        inp = case/'IMEX_SfloW2D.inp'
        source, count = re.subn(r'(?mi)^&RUN_PARAMETERS\s*$',
                                '&RUN_PARAMETERS\n OUTPUT_OVERWRITE=T,', inp.read_text())
        assert count == 1
        inp.write_text(source)

    def checkpoint(case):
        return case/'OUTPUT'/'TEST_2D'/'restart'/'restart.bin'

    def netcdf_path(case):
        return case/'OUTPUT'/'TEST_2D'/'fields'/'TEST_2D.nc'

    def netcdf_helper(*arguments):
        proc = subprocess.run([str(args.netcdf_helper.resolve()), *map(str, arguments)],
                              capture_output=True, text=True, timeout=30)
        assert proc.returncode == 0, proc.stderr or proc.stdout

    def diagnostics(case):
        path = case/'OUTPUT'/'TEST_2D'/'diagnostics'
        path.mkdir(parents=True, exist_ok=True)
        return path

    def snapshot(case, filename):
        matches = list((case/'OUTPUT'/'TEST_2D'/'snapshots').glob('*/'+filename))
        assert len(matches) == 1, (case, filename, matches)
        return matches[0]

    def passed(name):
        checks.append({'name': name, 'status':'pass'})
        print('PASS:', name, flush=True)

    def check_progress(output, enabled):
        lines = [line for line in output.splitlines() if re.match(r'^\s*t\s*=.*\bdt\s*=', line)]
        assert len(lines) >= 2, 'Missing initial or timestep progress records'
        for line in lines:
            assert ('solid mass =' in line and ('runout =' in line) == enabled), line

    disabled = prepare('runout-screen-disabled', parameter(text, 'OUTPUT_RUNOUT_FLAG', 'F'))
    check_progress(run(disabled, 'disabled.log'), False)
    passed('runout disabled: progress records omit the runout field')

    for mode in ('automatic', 'explicit'):
        source = text if mode == 'automatic' else text.replace(' EPS_STOP=0,',
                                         ' EPS_STOP=0,\n X0_RUNOUT=5,\n Y0_RUNOUT=0,')
        full = prepare(mode+'-full', parameter(source, 'T_END', '0.03'))
        split = prepare(mode+'-split', source)
        check_progress(run(full, 'full.log'), True)
        run(split, 'first.log')
        shutil.copy2(checkpoint(split), split/'split_checkpoint.bin')
        continuation(split); run(split, 'resumed.log')
        assert records(checkpoint(full)) == records(checkpoint(split))
        for suffix in ('runout', 'mass_center'):
            filename = 'TEST_2D_'+suffix+'.csv'
            assert require_output(full, filename).read_bytes() == \
                require_output(split, filename).read_bytes()
        assert snapshot(full, 'TEST_2D_0002.q_2d').read_bytes() == \
            snapshot(split, 'TEST_2D_0002.q_2d').read_bytes()
        passed(mode+' origin: exact checkpoint, physical output and complete CSV history')

    # Same timestep/output schedule, with and without the opt-in ledger.
    budget_source = text.replace('&RUN_PARAMETERS',
                                 '&RUN_PARAMETERS\n CONSERVATION_BUDGET_DIAGNOSTIC_FLAG=T,', 1)
    budget_full = prepare('budget-full', parameter(budget_source, 'T_END', '0.03'))
    budget_split = prepare('budget-split', budget_source)
    run(budget_full, 'full.log')
    run(budget_split, 'first.log')
    budget_name = 'conservation_budget.csv'

    # Validate the actual generated records before invoking the restart reader.
    # An unlimited Fortran format must not emit a trailing separator.
    for case, expected_rows in ((budget_full, 3), (budget_split, 2)):
        with require_output(case, budget_name).open(newline='') as stream:
            rows = list(csv.reader(stream))
        assert len(rows) == expected_rows + 1, (case, len(rows))
        assert len(rows[0]) == 54 and len(set(rows[0])) == 54, (case, rows[0])
        for row in rows[1:]:
            assert len(row) == len(rows[0]), (case, 'incorrect CSV field count', row)
            assert all(value.strip() and math.isfinite(float(value)) for value in row), (case, row)

    continuation(budget_split)
    run(budget_split, 'resumed.log')
    assert not (diagnostics(root/'automatic-full')/budget_name).exists()
    assert require_output(budget_full, budget_name).read_bytes() == (
        require_output(budget_split, budget_name).read_bytes())
    assert records(checkpoint(budget_full)) == records(checkpoint(budget_split))
    # Compare canonical fluid and physical substrate records to diagnostic-off.
    assert records(checkpoint(budget_full))[5:14] == records(checkpoint(root/'automatic-full'))[5:14]
    with require_output(budget_full, budget_name).open(newline='') as stream:
        budget_rows = list(csv.DictReader(stream))
    assert len(budget_rows) == 3
    assert [float(row['time']) for row in budget_rows] == [0., 0.015, 0.03]
    for row in budget_rows:
        assert all(math.isfinite(float(value)) for value in row.values())
        for inventory, quantity in (('mass','mass'), ('thermal_energy','thermal')):
            scale = max(1., abs(float(row['initial_mobile_'+inventory])),
                        abs(float(row['mobile_'+inventory])),
                        abs(float(row['boundary_'+inventory+'_in'])))
            for residual in ('flux_assembly_', 'spatial_update_', 'source_', 'mobile_', 'system_'):
                assert abs(float(row[residual+quantity+'_residual'])) <= 1.e-8*scale, row
    passed('opt-in conservation ledger: transport, bitwise physical state and exact restart history')

    source_case = root/'automatic-full'
    high_index_input = parameter(text, 'T_END', '0.045')
    high_index_input = parameter(high_index_input, 'OUTPUT_ESRI_FLAG', 'T')
    case = prepare('high-index-manifest', high_index_input)
    (case/'OUTPUT').mkdir()
    shutil.copytree(source_case/'OUTPUT'/'TEST_2D', case/'OUTPUT'/'TEST_2D')
    manifest_path = case/'OUTPUT'/'TEST_2D'/'metadata'/'output_manifest.csv'

    payloads = records(checkpoint(case))
    original_output_index = struct.unpack('<i', payloads[4][:4])[0]
    assert original_output_index < 10000
    checkpoint_time = struct.unpack('<5d', payloads[3])[0]
    synthetic_rows = ['snapshot_index,time_seconds'] + [
        f'{index},{checkpoint_time*index/10000:.16E}' for index in range(10000)
    ]
    manifest_path.write_text('\n'.join(synthetic_rows)+'\n')
    previous_manifest_rows = manifest_path.read_text().splitlines()
    payloads[4] = struct.pack('<i', 10000)+payloads[4][4:]
    write_records(checkpoint(case), payloads)
    continuation(case, end=0.045)
    run(case, 'high-index.log')

    manifest_rows = manifest_path.read_text().splitlines()
    assert manifest_rows[:len(previous_manifest_rows)] == previous_manifest_rows
    new_manifest_rows = manifest_rows[len(previous_manifest_rows):]
    assert new_manifest_rows, 'Restart did not append high-index manifest records'
    previous_time = float(previous_manifest_rows[-1].split(',')[1])
    appended_times = []
    for offset, row in enumerate(new_manifest_rows):
        fields = row.split(',')
        assert len(fields) == 2 and fields[0] == str(10000+offset), row
        appended_times.append(float(fields[1]))
    assert all(later > earlier for earlier, later in
               zip([previous_time]+appended_times, appended_times))
    manifest_indices = [int(row.split(',')[0]) for row in manifest_rows[1:]]
    assert len(manifest_indices) == len(set(manifest_indices))
    assert list((case/'OUTPUT'/'TEST_2D'/'snapshots').glob(
        '10000_t_*/TEST_2D_10000.q_2d'))
    assert list((case/'OUTPUT'/'TEST_2D'/'snapshots').glob(
        '10000_t_*/TEST_2D_10000.asc'))
    passed('high-index restart: manifest and snapshot append at index 10000')

    snapshot_names = list((case/'OUTPUT'/'TEST_2D'/'snapshots').glob('10000_t_*'))
    assert len(snapshot_names) == 1
    time_label = snapshot_names[0].name.split('_t_', 1)[1]
    case = prepare('interrupted-snapshot', parameter(text, 'T_END', '0.045'))
    (case/'OUTPUT').mkdir()
    shutil.copytree(source_case/'OUTPUT'/'TEST_2D', case/'OUTPUT'/'TEST_2D')
    snapshot_dir = case/'OUTPUT'/'TEST_2D'/'snapshots'/f'0003_t_{time_label}'
    snapshot_dir.mkdir()
    partial_snapshot = snapshot_dir/'TEST_2D_0003.q_2d'
    partial_snapshot.write_bytes(b'partial snapshot from interrupted output\n')
    output_hashes_before = tree_hashes(case/'OUTPUT'/'TEST_2D')
    intact_manifest = (case/'OUTPUT'/'TEST_2D'/'metadata'/'output_manifest.csv').read_bytes()
    checkpoint_before = sha(checkpoint(case))
    continuation(case, end=0.045)
    run(case, 'snapshot-rejected.log', 'uncommitted snapshot directory')
    assert tree_hashes(case/'OUTPUT'/'TEST_2D') == output_hashes_before
    assert (case/'OUTPUT'/'TEST_2D'/'metadata'/'output_manifest.csv').read_bytes() == \
        intact_manifest
    assert sha(checkpoint(case)) == checkpoint_before

    shutil.rmtree(snapshot_dir)
    run(case, 'snapshot-recovered.log')
    assert list((case/'OUTPUT'/'TEST_2D'/'snapshots').glob(
        '0003_t_*/TEST_2D_0003.q_2d'))
    resumed_manifest_rows = (case/'OUTPUT'/'TEST_2D'/'metadata'/
                             'output_manifest.csv').read_text().splitlines()
    assert resumed_manifest_rows[-1].split(',')[0] == '3'
    passed('interrupted snapshot: preserve orphan, then resume after explicit cleanup')

    netcdf_source, netcdf_flag_count = re.subn(
        r'(?mi)^(\s*OUTPUT_CONS_FLAG\s*=[^\n]*)',
        lambda match: ' OUTPUT_NETCDF_FLAG= T,\n'+match[1], text)
    assert netcdf_flag_count == 1
    netcdf_split = prepare('netcdf-interrupted-append', netcdf_source)
    run(netcdf_split, 'netcdf-first.log')
    continuation(netcdf_split, end=0.03)
    run(netcdf_split, 'netcdf-second.log')

    netcdf_control = prepare('netcdf-control',
                             parameter(netcdf_source, 'T_END', '0.045'))
    (netcdf_control/'OUTPUT').mkdir()
    shutil.copytree(netcdf_split/'OUTPUT'/'TEST_2D',
                    netcdf_control/'OUTPUT'/'TEST_2D')
    continuation(netcdf_control, end=0.045)
    run(netcdf_control, 'netcdf-control.log')

    nc_file = netcdf_path(netcdf_split)
    netcdf_helper('partial', nc_file, '0.045')
    partial_netcdf_hash = sha(nc_file)
    manifest_before = (netcdf_split/'OUTPUT'/'TEST_2D'/'metadata'/
                       'output_manifest.csv').read_bytes()
    checkpoint_before = sha(checkpoint(netcdf_split))
    continuation(netcdf_split, end=0.045)
    run(netcdf_split, 'netcdf-recovered.log')
    assert sha(nc_file) != partial_netcdf_hash
    assert (netcdf_split/'OUTPUT'/'TEST_2D'/'metadata'/'output_manifest.csv').read_bytes() != \
        manifest_before
    assert sha(checkpoint(netcdf_split)) != checkpoint_before
    assert records(checkpoint(netcdf_control)) == records(checkpoint(netcdf_split))
    netcdf_helper('compare', netcdf_path(netcdf_control), nc_file)
    passed('interrupted NetCDF append: overwrite one uncommitted record and match full run')

    case = prepare('reject-multiple-netcdf-tails',
                   parameter(netcdf_source, 'T_END', '0.045'))
    (case/'OUTPUT').mkdir()
    shutil.copytree(netcdf_split/'OUTPUT'/'TEST_2D', case/'OUTPUT'/'TEST_2D')
    nc_file = netcdf_path(case)
    netcdf_helper('partial', nc_file, '0.06')
    netcdf_helper('partial', nc_file, '0.075')
    netcdf_hash_before = sha(nc_file)
    continuation(case, end=0.06)
    run(case, 'netcdf-rejected.log', 'more than one uncommitted time record')
    assert sha(nc_file) == netcdf_hash_before
    passed('reject multiple uncommitted NetCDF records without modifying the dataset')

    case = prepare('interrupted-manifest', parameter(text, 'T_END', '0.045'))
    (case/'OUTPUT').mkdir()
    shutil.copytree(root/'automatic-full'/'OUTPUT'/'TEST_2D', case/'OUTPUT'/'TEST_2D')
    manifest_path = case/'OUTPUT'/'TEST_2D'/'metadata'/'output_manifest.csv'
    intact_manifest = manifest_path.read_bytes()
    checkpoint_before = sha(checkpoint(case))
    manifest_path.write_bytes(intact_manifest+b'3,')
    interrupted_manifest = manifest_path.read_bytes()
    output_hashes_before = tree_hashes(case/'OUTPUT'/'TEST_2D')
    continuation(case, end=0.045)
    run(case, 'manifest-rejected.log', 'Output manifest has a malformed row')
    assert manifest_path.read_bytes() == interrupted_manifest
    assert sha(checkpoint(case)) == checkpoint_before
    assert tree_hashes(case/'OUTPUT'/'TEST_2D') == output_hashes_before

    manifest_path.write_bytes(intact_manifest)
    run(case, 'manifest-resumed.log')
    resumed_manifest_rows = manifest_path.read_text().splitlines()
    assert resumed_manifest_rows[:-1] == intact_manifest.decode().splitlines()
    assert resumed_manifest_rows[-1].split(',')[0] == '3'
    assert float(resumed_manifest_rows[-1].split(',')[1]) > \
        float(resumed_manifest_rows[-2].split(',')[1])
    passed('interrupted manifest: reject partial row unchanged, then resume after repair')

    source_case = root/'automatic-split'
    full = root/'automatic-full'
    for mode in ('both_missing', 'one_missing'):
        case = prepare(mode)
        shutil.copy2(source_case/'split_checkpoint.bin', case/'restart.bin')
        if mode == 'one_missing':
            diagnostics(case)
            original = require_output(full, 'TEST_2D_runout.csv').read_text().splitlines(keepends=True)
            prefix = [original[0]]+[line for line in original[1:] if float(line.split(',')[0]) <= 0.015]
            (diagnostics(case)/'TEST_2D_runout.csv').write_text(''.join(prefix))
        continuation(case)
        if mode == 'one_missing':
            allow_output_reuse(case)
        run(case, 'resumed.log')
        for suffix in ('runout', 'mass_center'):
            filename = 'TEST_2D_'+suffix+'.csv'
            original = require_output(full, filename).read_text().splitlines()
            expected = [original[0]]+[line for line in original[1:] if
                        (mode == 'one_missing' and suffix == 'runout') or float(line.split(',')[0]) > 0.015]
            assert require_output(case, filename).read_text().splitlines() == expected
        assert records(checkpoint(full)) == records(checkpoint(case))
        passed(mode+': headered segments with exact diagnostic suffix and final checkpoint')

    mutations = {
        'future': lambda s: s+'       4.000,       0.000,         0.000,         0.000,         0.000\n',
        'old': lambda s: ''.join(s.splitlines(keepends=True)[:-1]),
        'wrong_tail': lambda s: s.rsplit(',',1)[0]+',        42.000\n',
        'header': lambda s: s.replace('Time (s)', 'Wrong column'),
        'duplicate': lambda s: s+s.splitlines(keepends=True)[-1],
        'truncated': lambda s: s[:-12]+'\n',
        'nonfinite': lambda s: s.replace('       0.000,', '         NaN,', 1),
        'overflow': lambda s: s.replace('       0.000,', '       1e999,', 1),
        'empty': lambda s: '',
    }
    for name, mutate in mutations.items():
        case = prepare('reject-'+name)
        shutil.copy2(source_case/'split_checkpoint.bin', case/'restart.bin')
        diagnostics(case)
        for suffix in ('runout', 'mass_center'):
            filename = 'TEST_2D_'+suffix+'.csv'
            rows = require_output(full, filename).read_text().splitlines(keepends=True)
            prefix = [rows[0]]+[line for line in rows[1:] if float(line.split(',')[0]) <= 0.015]
            content = ''.join(prefix)
            if suffix == 'mass_center':
                content = mutate(content)
            (diagnostics(case)/filename).write_text(content)
        continuation(case)
        allow_output_reuse(case)
        before = {p.name: sha(p) for p in (case/'OUTPUT'/'TEST_2D'/'diagnostics').glob('*.csv')}
        checkpoint_before = sha(case/'restart.bin')
        run(case, 'rejected.log', 'Diagnostic CSV')
        assert before == {p.name:sha(p) for p in (case/'OUTPUT'/'TEST_2D'/'diagnostics').glob('*.csv')}
        assert checkpoint_before == sha(case/'restart.bin')
        passed('reject '+name+': both CSVs and checkpoint preserved')

    for name, key, value in (('cadence','DT_RUNOUT','0.25'),
                              ('threshold','EPS_STOP','1'), ('origin','X0_RUNOUT','6')):
        case = prepare('reject-'+name)
        shutil.copy2(source_case/'split_checkpoint.bin', case/'restart.bin')
        continuation(case)
        inp = case/'IMEX_SfloW2D.inp'
        content = inp.read_text()
        content = parameter(content, key, value) if name != 'origin' else content.replace(
            ' EPS_STOP=0,', ' EPS_STOP=0,\n X0_RUNOUT=6,\n Y0_RUNOUT=0,')
        inp.write_text(content)
        run(case, 'rejected.log', 'Restart runout cadence')
        assert not list((case/'OUTPUT'/'TEST_2D'/'diagnostics').glob('*.csv'))
        passed('reject incompatible '+name+' before opening CSVs')

    fault_control = prepare('fault-control', parameter(text, 'T_END', '0.045'))
    run(fault_control, 'full.log')

    case = prepare('fault-injected-snapshot')
    run(case, 'snapshot-initial.log')
    diagnostic_dir = diagnostics(case)
    intact_diagnostics = {path.name:path.read_bytes()
                          for path in diagnostic_dir.glob('*.csv')}
    continuation(case, end=0.045)
    run_fault(case, 'snapshot-interruption.log',
              write_match='TEST_2D_0002.q_2d')
    partial_snapshot = snapshot(case, 'TEST_2D_0002.q_2d')
    complete_snapshot = snapshot(fault_control, 'TEST_2D_0002.q_2d')
    assert 0 < partial_snapshot.stat().st_size < complete_snapshot.stat().st_size
    assert partial_snapshot.read_bytes() != complete_snapshot.read_bytes()
    manifest_path = case/'OUTPUT'/'TEST_2D'/'metadata'/'output_manifest.csv'
    manifest_before = manifest_path.read_bytes()
    hashes_before = tree_hashes(case/'OUTPUT'/'TEST_2D')
    continuation(case, end=0.045)
    run(case, 'snapshot-orphan-rejected.log', 'uncommitted snapshot directory')
    assert tree_hashes(case/'OUTPUT'/'TEST_2D') == hashes_before
    assert manifest_path.read_bytes() == manifest_before
    assert any((diagnostic_dir/name).read_bytes() != content
               for name, content in intact_diagnostics.items())
    shutil.rmtree(partial_snapshot.parent)
    for name, content in intact_diagnostics.items():
        (diagnostic_dir/name).write_bytes(content)
    run(case, 'snapshot-recovered.log')
    assert records(checkpoint(fault_control)) == records(checkpoint(case))
    assert snapshot(fault_control, 'TEST_2D_0003.q_2d').read_bytes() == \
        snapshot(case, 'TEST_2D_0003.q_2d').read_bytes()
    assert manifest_path.read_bytes() == (fault_control/'OUTPUT'/'TEST_2D'/
                                          'metadata'/'output_manifest.csv').read_bytes()
    for filename in ('TEST_2D_runout.csv', 'TEST_2D_mass_center.csv'):
        assert (diagnostic_dir/filename).read_bytes() == \
            require_output(fault_control, filename).read_bytes()
    passed('real snapshot interruption: partial file preserved, rejected, then recovered')

    case = prepare('fault-injected-manifest')
    run(case, 'manifest-initial.log')
    intact_manifest = (case/'OUTPUT'/'TEST_2D'/'metadata'/
                       'output_manifest.csv').read_bytes()
    diagnostic_dir = diagnostics(case)
    intact_diagnostics = {path.name:path.read_bytes()
                          for path in diagnostic_dir.glob('*.csv')}
    continuation(case, end=0.045)
    run_fault(case, 'manifest-interruption.log',
              write_match='output_manifest.csv')
    manifest_path = case/'OUTPUT'/'TEST_2D'/'metadata'/'output_manifest.csv'
    manifest_after_fault = manifest_path.read_bytes()
    assert manifest_after_fault.endswith(b'\n') is False
    hashes_before = tree_hashes(case/'OUTPUT'/'TEST_2D')
    checkpoint_time = struct.unpack('<5d', records(checkpoint(case))[3])[0]
    continuation(case, end=0.045)
    run(case, 'manifest-fault-rejected.log', 'manifest')
    assert tree_hashes(case/'OUTPUT'/'TEST_2D') == hashes_before

    checkpoint_payloads = records(checkpoint(case))
    next_output_index = struct.unpack('<i', checkpoint_payloads[4][:4])[0]
    recovered_rows = intact_manifest.decode().splitlines()
    assert len(recovered_rows) == next_output_index+1
    assert float(recovered_rows[-1].split(',')[1]) == checkpoint_time
    manifest_path.write_text('\n'.join(recovered_rows)+'\n')
    for directory in (case/'OUTPUT'/'TEST_2D'/'snapshots').iterdir():
        match = re.match(r'(\d+)_t_', directory.name)
        if match and int(match[1]) >= next_output_index:
            shutil.rmtree(directory)
    for name, content in intact_diagnostics.items():
        (diagnostic_dir/name).write_bytes(content)
    run(case, 'manifest-recovered.log')
    assert records(checkpoint(fault_control)) == records(checkpoint(case))
    assert (fault_control/'OUTPUT'/'TEST_2D'/'metadata'/
            'output_manifest.csv').read_bytes() == manifest_path.read_bytes()
    assert snapshot(case, 'TEST_2D_0003.q_2d').read_bytes() == \
        snapshot(fault_control, 'TEST_2D_0003.q_2d').read_bytes()
    for filename in ('TEST_2D_runout.csv', 'TEST_2D_mass_center.csv'):
        assert (diagnostic_dir/filename).read_bytes() == \
            require_output(fault_control, filename).read_bytes()
    passed('real manifest interruption: partial row rejected, then repaired and recovered')

    case = prepare('fault-injected-csv')
    run(case, 'csv-initial.log')
    diagnostic_dir = diagnostics(case)
    intact_diagnostics = {path.name:path.read_bytes()
                          for path in diagnostic_dir.glob('*.csv')}
    manifest_path = case/'OUTPUT'/'TEST_2D'/'metadata'/'output_manifest.csv'
    manifest_before = manifest_path.read_bytes()
    checkpoint_before = sha(checkpoint(case))
    continuation(case, end=0.045)
    run_fault(case, 'csv-interruption.log',
              write_match='TEST_2D_runout.csv')
    runout_path = diagnostic_dir/'TEST_2D_runout.csv'
    partial_runout = runout_path.read_bytes()
    assert partial_runout.startswith(intact_diagnostics[runout_path.name])
    assert len(partial_runout) > len(intact_diagnostics[runout_path.name])
    assert not partial_runout.endswith(b'\n')
    assert manifest_path.read_bytes() == manifest_before
    assert sha(checkpoint(case)) == checkpoint_before
    hashes_before = tree_hashes(case/'OUTPUT'/'TEST_2D')
    continuation(case, end=0.045)
    run(case, 'csv-fault-rejected.log', 'Diagnostic CSV')
    hashes_after = tree_hashes(case/'OUTPUT'/'TEST_2D')
    changed = {name: (hashes_before.get(name), hashes_after.get(name))
               for name in set(hashes_before) | set(hashes_after)
               if hashes_before.get(name) != hashes_after.get(name)}
    assert not changed, (
        'Rejected malformed diagnostic CSV modified output files:', changed)
    for name, content in intact_diagnostics.items():
        (diagnostic_dir/name).write_bytes(content)
    run(case, 'csv-recovered.log')
    assert records(checkpoint(fault_control)) == records(checkpoint(case))
    assert manifest_path.read_bytes() == (fault_control/'OUTPUT'/'TEST_2D'/
                                          'metadata'/'output_manifest.csv').read_bytes()
    for filename in ('TEST_2D_runout.csv', 'TEST_2D_mass_center.csv'):
        assert (diagnostic_dir/filename).read_bytes() == \
            require_output(fault_control, filename).read_bytes()
    assert snapshot(case, 'TEST_2D_0003.q_2d').read_bytes() == \
        snapshot(fault_control, 'TEST_2D_0003.q_2d').read_bytes()
    passed('real CSV write interruption: partial row rejected, repaired, and recovered')

    netcdf_fault_source = netcdf_source
    netcdf_fault_control = prepare(
        'netcdf-fault-control', parameter(netcdf_fault_source, 'T_END', '0.045'))
    run(netcdf_fault_control, 'full.log')
    case = prepare('fault-injected-netcdf', netcdf_fault_source)
    run(case, 'netcdf-initial.log')
    diagnostic_dir = diagnostics(case)
    intact_diagnostics = {path.name:path.read_bytes()
                          for path in diagnostic_dir.glob('*.csv')}
    continuation(case, end=0.045)
    run_fault(case, 'netcdf-interruption.log', netcdf_time_occurrence=1)
    netcdf_helper('partial-check', netcdf_path(case), '0.03')
    netcdf_hash_before = sha(netcdf_path(case))
    manifest_before = (case/'OUTPUT'/'TEST_2D'/'metadata'/
                       'output_manifest.csv').read_bytes()
    checkpoint_before = sha(checkpoint(case))
    output_hashes_before = tree_hashes(case/'OUTPUT'/'TEST_2D')
    run(case, 'netcdf-fault-orphan-rejected.log',
        'uncommitted snapshot directory')
    assert tree_hashes(case/'OUTPUT'/'TEST_2D') == output_hashes_before
    next_output_index = struct.unpack('<i', records(checkpoint(case))[4][:4])[0]
    for directory in (case/'OUTPUT'/'TEST_2D'/'snapshots').iterdir():
        match = re.match(r'(\d+)_t_', directory.name)
        if match and int(match[1]) >= next_output_index:
            shutil.rmtree(directory)
    for name, content in intact_diagnostics.items():
        (diagnostic_dir/name).write_bytes(content)
    run(case, 'netcdf-fault-recovered.log')
    assert sha(netcdf_path(case)) != netcdf_hash_before
    assert (case/'OUTPUT'/'TEST_2D'/'metadata'/'output_manifest.csv').read_bytes() != \
        manifest_before
    assert sha(checkpoint(case)) != checkpoint_before
    assert records(checkpoint(netcdf_fault_control)) == records(checkpoint(case))
    netcdf_helper('compare', netcdf_path(netcdf_fault_control), netcdf_path(case))
    assert (case/'OUTPUT'/'TEST_2D'/'metadata'/'output_manifest.csv').read_bytes() == \
        (netcdf_fault_control/'OUTPUT'/'TEST_2D'/'metadata'/
         'output_manifest.csv').read_bytes()
    assert snapshot(case, 'TEST_2D_0003.q_2d').read_bytes() == \
        snapshot(netcdf_fault_control, 'TEST_2D_0003.q_2d').read_bytes()
    for filename in ('TEST_2D_runout.csv', 'TEST_2D_mass_center.csv'):
        assert require_output(netcdf_fault_control, filename).read_bytes() == \
            require_output(case, filename).read_bytes()
    passed('real NetCDF interruption after synced time record: partial field repaired and recovered')

    case = prepare('reject-incompatible-layout')
    payloads = records(source_case/'split_checkpoint.bin')
    dims = list(struct.unpack('<10i', payloads[1]))
    dims[-1] = 2
    payloads[1] = struct.pack('<10i',*dims)
    write_records(case/'restart.bin',payloads)
    continuation(case); run(case,'rejected.log','Restart dimensions or equation layout do not match')
    passed('reject a checkpoint whose canonical layer layout is incompatible')

    source = text.replace(' EPS_STOP=0,', ' EPS_STOP=1.0E99,')
    full = prepare('positive-stop-full', parameter(source, 'T_END','0.03'))
    split = prepare('positive-stop-split', source)
    run(full, 'full.log'); run(split,'first.log')
    assert struct.unpack('<5d',records(checkpoint(full))[3])[0] == 0.015
    continuation(split); run(split,'resumed.log')
    assert records(checkpoint(full)) == records(checkpoint(split))
    for suffix in ('runout','mass_center'):
        filename = 'TEST_2D_'+suffix+'.csv'
        assert require_output(full, filename).read_bytes() == \
            require_output(split, filename).read_bytes()
    passed('positive EPS_STOP: restored stop deadline prevents unintended additional evolution')
    manifest['status'] = 'pass'
    (root/'evidence.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('Evidence:',root/'evidence.json',flush=True)


if __name__ == '__main__':
    main()
