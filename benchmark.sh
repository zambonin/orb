#!/usr/bin/env bash
set -eo pipefail

n_max=${N:-8}
k_max=${K:-8}
samples=${SAMPLES:-32}
seed=${SEED:-42}
jobs=${JOBS:-$(nproc)}
operation=${OP:-unrank}
measure=all

while getopts n:k:i:s:j:rutmh option; do
  case "$option" in
    n) n_max=$OPTARG ;;
    k) k_max=$OPTARG ;;
    i) samples=$OPTARG ;;
    s) seed=$OPTARG ;;
    j) jobs=$OPTARG ;;
    r) operation=rank ;;
    u) operation=unrank ;;
    t) measure='time' ;;
    m) measure=memory ;;
    h)
      cat <<HELP
Usage: ${0##*/} [options]
  -n N  Measure word lengths 2..N (default 8).
  -k K  Measure alphabet sizes 2..K (default 8).
  -i I  Use I random ranks per cell (default 32).
  -s S  Use random seed S (default 42).
  -j J  Run J cells in parallel (default: available CPUs).
  -r    Benchmark ranking.
  -u    Benchmark unranking (default).
  -t    Measure time only.
  -m    Measure memory only.
  -h    Show this help.
HELP
      exit 0 ;;
    *) exit 2 ;;
  esac
done

make --silent --no-print-directory src/bench/compare
results=$(mktemp)
trap 'rm -f "$results"' EXIT

parallel --jobs "$jobs" --keep-order --halt soon,fail=1 \
  ./src/bench/compare -n '{1}' -k '{2}' -i "$samples" \
  -s "$seed" --"$operation" --"$measure" \
  ::: $(seq 2 "$n_max") ::: $(seq 2 "$k_max") |
  awk 'NR == 1 || $0 !~ /^method,/' |
  tee "$results"

plots=(time memory)
[[ $measure == all ]] || plots=("$measure")
for plot in "${plots[@]}"; do
  gnuplot -e "data='$results';output='$plot.tex'" \
    "src/bench/plot/$plot.gnuplot" src/bench/plot/layout.gnuplot >&2
done
