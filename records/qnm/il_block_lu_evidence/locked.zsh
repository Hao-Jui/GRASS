#!/bin/zsh
set -eu
repo=$(git rev-parse --show-toplevel)
cd "$repo"
evidence=records/qnm/il_block_lu_evidence
lock=/tmp/GRASS-suite.lock.d
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
start=$SECONDS
while ! mkdir "$lock" 2>/dev/null; do
  pid=$(cat "$lock/pid" 2>/dev/null || true)
  if [[ $pid = <-> ]] && ! ps -p "$pid" -o pid= >/dev/null 2>&1; then
    if [[ $(cat "$lock/pid" 2>/dev/null || true) = "$pid" ]]; then
      rm -f "$lock/pid"
      rmdir "$lock" 2>/dev/null || true
    fi
  fi
  (( SECONDS-start < 10800 )) || exit 75
  sleep 2
done
print -r -- $$ > "$lock/pid"
trap 'rm -f "$lock/pid"; rmdir "$lock"' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
sysctl vm.swapusage
ls -td /Library/Logs/DiagnosticReports/JetsamEvent-*.ips(N) | head -4
memory_pressure -Q
uptime

tree() {
  ps -axo pid=,ppid=,rss= | awk -v root="$1" '
    {par[$1]=$2; rss[$1]=$3}
    END {for (p in par) {
      q=p; while (q>1 && q!=root) q=par[q]
      if (q==root) print p, rss[p]
    }}'
}
timed() {
  print -r -- "RUN $*"
  /usr/bin/time -l "$@" &
  job=$!
  highest=0
  while kill -0 "$job" 2>/dev/null; do
    nodes=$(tree "$job")
    rss=$(print -r -- "$nodes" | awk '{sum+=$2} END{print sum+0}')
    (( rss <= highest )) || highest=$rss
    if (( rss > 10485760 || SECONDS-start >= 10800 )); then
      print -u2 "STOP rss_KiB=$rss elapsed=$((SECONDS-start))"
      print -r -- "$nodes" | awk -v root="$job" '$1!=root {print $1}' | xargs -r kill -TERM
      kill -TERM "$job" 2>/dev/null || true
      wait "$job" || true
      return 75
    fi
    sleep 1
  done
  code=0
  wait "$job" || code=$?
  print -r -- "TREE_PEAK_RSS_KiB $highest"
  return "$code"
}
case "$1" in
  build)
    print -r -- 'Estimated peak RSS 1.2 GB (two compiler jobs)'
    cp tests/CI/para_panel.f90 src/para_panel.f90
    timed cmake -B build -DCMAKE_BUILD_TYPE=Release
    timed cmake --build build -j 2 --target grass_ci_lib neutral_polytrope_table
    timed ctest --test-dir build -R '^neutral_polytrope_table$' --output-on-failure
    ;;
  measure)
    print -r -- 'Estimated peak RSS 4 GB IL, 5 GB displacement comparisons and 3 GB production-only census (after measured high-water marks)'
    timed zsh "$evidence/link.zsh"
    run=$repo/build/il_block_lu/run
    # The numerical MPA1_SR table is local input in the main checkout.
    if [[ -L "$run/eos" ]]; then rm "$run/eos"; fi
    mkdir -p "$run/Cont" "$run/Res" "$run/Dat" "$run/eos"
    ln -sf "$repo/eos/neutral_N1_K100.dat" "$run/eos/neutral_N1_K100.dat"
    for case_name in "${@:2}"; do
      if [[ "$case_name" = mpa1 ]]; then
        main=$(git rev-parse --path-format=absolute --git-common-dir)
        table=${GRASS_MPA1_TABLE:-${main:h}/eos/MPA1_SR.dat}
        shasum -a 256 "$table"
        ln -sf "$table" "$run/eos/MPA1_SR.dat"
      fi
    done
    cd "$run"
    shift
    for case_name in "$@"; do
      timed ../measure "$case_name" > "$repo/$evidence/$case_name.log" 2>&1
    done
    ;;
  *) exit 64 ;;
esac
