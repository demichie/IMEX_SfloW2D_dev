#!/bin/sh
set -eu
test_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ "$#" -ne 1 ]; then
    echo "Usage: $0 /path/to/IMEX_SfloW2D" >&2
    exit 2
fi
work_dir=${SPATIAL_EVOLUTION_WORK_DIR:-$(mktemp -d /tmp/imex-spatial-evolution.XXXXXX)}
echo "Spatial evolution evidence directory: $work_dir"
exec "${PYTHON:-python3}" "$test_dir/check_cases.py" --solver "$1" --workdir "$work_dir"
