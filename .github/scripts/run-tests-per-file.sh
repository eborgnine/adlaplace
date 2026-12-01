#!/usr/bin/env bash
# TEMPORARY debug helper for the Windows-only crash in the scheduled
# R-CMD-check (run 46248917266: R died ~9s into test_check("adlaplace")
# with zero test output). Runs the adlaplace testthat suite twice:
#
#   Phase 1: whole suite in ONE process (mirrors test_check() under
#            R CMD check) to confirm the crash reproduces in this job.
#   Phase 2: one test file per R process, so a hard crash (segfault/abort)
#            is attributed to exactly one file.
#
# This script always exits 0; the job log is the deliverable.
# Delete this file once the crash is fixed.

set -u
pkg_dir="${1:?usage: run-tests-per-file.sh <pkg-source-dir>}"

run_r () {  # $1 = R expression
  Rscript --vanilla -e "$1"
}

echo "=== PHASE 1: full suite, one process (mirrors R CMD check) ==="
date -u +%FT%TZ
run_r 'library(testthat); library(adlaplace); data.table::setDTthreads(1L); testthat::test_dir("'"${pkg_dir}"'/tests/testthat")'
echo "=== PHASE 1 exit code: $? ==="

echo ""
echo "=== PHASE 2: one test file per process ==="
for f in "${pkg_dir}"/tests/testthat/test-*.R; do
  echo "=== FILE $(basename "$f") ==="
  date -u +%FT%TZ
  run_r 'library(testthat); library(adlaplace); data.table::setDTthreads(1L); testthat::test_file("'"$f"'")'
  echo "=== EXIT $(basename "$f") code=$? ==="
done
echo "=== PHASE 2 done ==="
