#!/usr/bin/env bash
# R CMD check the local packages under a clang UndefinedBehaviorSanitizer R.
# CRAN's clang-UBSAN check keeps going after a sanitizer report and can still
# finish Status: OK. This script fails if any check errors, or if the check
# directory contains a sanitizer runtime report (including build_vignettes.log).
set -euo pipefail

packages=(
  RCppAD
  adlaplace
  adlaplaceExample
  adlaplaceHgp
  adlaplaceFem
  captaintvp
)

root="${1:-.ci-check/ubsan}"
mkdir -p "$root"
: >"$root/check-failures"

export ADL_KEEP_TARBALL=1

for pkg in "${packages[@]}"; do
  echo "===== install $pkg ====="
  bash .github/scripts/install-local-pkg.sh "$pkg"
  tarball=$(ls -t "${pkg}"_*.tar.gz | head -n 1)
  if [ -z "$tarball" ] || [ ! -f "$tarball" ]; then
    echo "error: tarball missing after install of $pkg" >&2
    exit 1
  fi

  echo "===== check $pkg ====="
  set +e
  R CMD check --no-manual --no-stop-on-test-error -o "$root" "$tarball"
  ec=$?
  set -e
  rm -f "$tarball"
  log="$root/${pkg}.Rcheck/00check.log"
  if [ -f "$log" ]; then
    echo "----- $pkg 00check.log (tail) -----"
    tail -n 40 "$log"
  fi
  if [ "$ec" -ne 0 ]; then
    echo "$pkg exit $ec" | tee -a "$root/check-failures"
  fi
done

echo "===== sanitizer scan ====="
hits=$(mktemp)
set +e
grep -RIna -E 'runtime error:|SUMMARY: UndefinedBehaviorSanitizer' "$root" >"$hits"
grep_ec=$?
set -e
if [ "$grep_ec" -eq 0 ]; then
  cp "$hits" "$root/ubsan-hits.txt"
  echo "UndefinedBehaviorSanitizer reported:"
  cat "$hits"
elif [ "$grep_ec" -gt 1 ]; then
  echo "sanitizer scan failed (grep exit $grep_ec)" >&2
  exit "$grep_ec"
else
  echo "No UndefinedBehaviorSanitizer diagnostics."
  : >"$root/ubsan-hits.txt"
fi
rm -f "$hits"

if [ -s "$root/check-failures" ] || [ -s "$root/ubsan-hits.txt" ]; then
  exit 1
fi
