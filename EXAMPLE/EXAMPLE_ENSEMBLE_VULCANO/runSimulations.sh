#!/bin/bash

set -e
example_dir=$(cd "$(dirname "$0")" && pwd)
exec bash "$example_dir/SCRIPTS/run_simulations_parallel.sh" "$@"
