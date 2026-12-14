#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DEFAULT_BIN="$ROOT_DIR/target/debug/kira-scg"
if [[ ! -x "$DEFAULT_BIN" && -x "$DEFAULT_BIN.exe" ]]; then
  DEFAULT_BIN="$DEFAULT_BIN.exe"
fi
BIN="${KIRA_SCG_BIN:-$DEFAULT_BIN}"
GOLDEN_DIR="$ROOT_DIR/tests/golden"
FIXTURE_DIR="$ROOT_DIR/tests/fixtures"
NODE_NORMALIZE="$ROOT_DIR/scripts/normalize-summary.mjs"

UPDATE=0
if [[ "${1:-}" == "--update" ]]; then
  UPDATE=1
fi

if [[ ! -x "$BIN" ]]; then
  echo "Binary not found or not executable: $BIN"
  echo "Set KIRA_SCG_BIN=/path/to/kira-scg(.exe) and rerun."
  exit 1
fi

is_windows_bin() {
  [[ "$BIN" == *.exe ]]
}

bin_path_arg() {
  local p="$1"
  if is_windows_bin; then
    wslpath -w "$p"
  else
    printf '%s' "$p"
  fi
}

mkdir -p "$GOLDEN_DIR"
TMP_DIR="$(mktemp -d)"
trap 'rm -rf "$TMP_DIR"' EXIT

run_load_case() {
  local case_name="$1"
  local input_dir="$FIXTURE_DIR/$case_name"
  local raw="$TMP_DIR/load_${case_name}.raw.json"
  local norm="$TMP_DIR/load_${case_name}.json"
  local expected="$GOLDEN_DIR/load_${case_name}.json"

  "$BIN" load --input "$(bin_path_arg "$input_dir")" --out "$(bin_path_arg "$raw")" >/dev/null
  node "$NODE_NORMALIZE" load "$raw" "$norm"
  compare_or_update "$expected" "$norm" "load/$case_name"
}

run_qc_case() {
  local scenario="$1"
  local input_case="$2"
  shift 2

  local input_dir="$FIXTURE_DIR/$input_case"
  local raw="$TMP_DIR/qc_${scenario}.raw.json"
  local norm="$TMP_DIR/qc_${scenario}.json"
  local expected="$GOLDEN_DIR/qc_${scenario}.json"

  "$BIN" qc --input "$(bin_path_arg "$input_dir")" --out "$(bin_path_arg "$raw")" "$@" >/dev/null
  node "$NODE_NORMALIZE" qc "$raw" "$norm"
  compare_or_update "$expected" "$norm" "qc/$scenario"

  local report
  report="$(node -e '
    const fs = require("fs");
    const j = JSON.parse(fs.readFileSync(process.argv[1], "utf8"));
    const b = j.before || {};
    const a = j.after || {};
    const r = j.removed || {};
    process.stdout.write(`(${b.n_cells ?? 0},${b.n_genes ?? 0},${b.nnz ?? 0})|(${a.n_cells ?? 0},${a.n_genes ?? 0},${a.nnz ?? 0})|(${r.cells ?? 0},${r.genes ?? 0})`);
  ' "$norm")"

  local before after removed
  before="${report%%|*}"
  local rest="${report#*|}"
  after="${rest%%|*}"
  removed="${rest#*|}"

  printf "%-20s %-8s %-16s %-15s %s\n" "$scenario" "$LAST_STATUS" "$before" "$after" "$removed"
}

LAST_STATUS=""
FAIL=0

compare_or_update() {
  local expected="$1"
  local actual="$2"
  local label="$3"

  if [[ "$UPDATE" -eq 1 ]]; then
    cp "$actual" "$expected"
    LAST_STATUS="UPDATED"
    printf "[%s] %s\n" "$LAST_STATUS" "$label"
    return
  fi

  if [[ ! -f "$expected" ]]; then
    LAST_STATUS="MISSING"
    printf "[%s] %s -> missing expected file: %s\n" "$LAST_STATUS" "$label" "$expected"
    FAIL=1
    return
  fi

  if diff -u "$expected" "$actual" > "$TMP_DIR/diff.txt"; then
    LAST_STATUS="PASS"
    printf "[%s] %s\n" "$LAST_STATUS" "$label"
  else
    LAST_STATUS="FAIL"
    printf "[%s] %s\n" "$LAST_STATUS" "$label"
    sed -n '1,80p' "$TMP_DIR/diff.txt"
    FAIL=1
  fi
}

echo "== Load Golden Checks =="
run_load_case "clean_10x"
run_load_case "dirty_10x"

echo
echo "== QC Golden Checks =="
printf "%-20s %-8s %-16s %-15s %s\n" "scenario" "status" "before(c,g,nnz)" "after(c,g,nnz)" "removed(c,g)"
run_qc_case "clean_strict" "clean_10x" --min-genes 2 --min-cells 1 --max-mt 0.5
run_qc_case "dirty_strict" "dirty_10x" --min-genes 2 --min-cells 1 --max-mt 0.2
run_qc_case "clean_norm_hvg" "clean_10x" --min-genes 1 --min-cells 1 --max-mt 1.0 --normalize --hvg-mode legacy-dispersion --hvg-top 2 --hvg-bins 5

echo
if [[ "$UPDATE" -eq 1 ]]; then
  echo "Golden files updated."
  exit 0
fi

if [[ "$FAIL" -eq 1 ]]; then
  echo "Golden checks failed."
  exit 1
fi

echo "All golden checks passed."
