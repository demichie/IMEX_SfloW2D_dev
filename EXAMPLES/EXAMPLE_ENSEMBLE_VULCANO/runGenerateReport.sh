#!/bin/bash
#
# This script runs the automated report generator.
# It reads all previously generated results and creates a comprehensive
# Markdown report summarizing the entire ensemble study.
#
set -e
cd "$(dirname "$0")"

./prepareRasters.sh

echo "--- STARTING AUTOMATED REPORT GENERATION ---"

python3 SCRIPTS/generate_report.py "$@"
