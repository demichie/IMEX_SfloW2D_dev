#!/bin/sh
set -eu
test_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ "$#" -ne 1 ]; then
    echo "Usage: $0 /path/to/IMEX_SfloW2D" >&2
    exit 2
fi
work_dir=${LIE_CONVERGENCE_WORK_DIR:-$(mktemp -d /tmp/imex-lie-convergence.XXXXXX)}
echo "Lie convergence evidence directory: $work_dir"
exec "${PYTHON:-python3}" "$test_dir/check_convergence.py" --solver "$1" --workdir "$work_dir"
