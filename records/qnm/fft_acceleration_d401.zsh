#!/bin/zsh -f
set -eu
setopt no_bgnice
export LC_ALL=C
root=${0:A:h:h:h}
inputs="$root/build/fft_qnm_inputs"

if [[ $1 == link ]]; then
  binary=${2:-$inputs/survey_time}
  sed -e '/use scratch_timing_mod/d' -e "/'SLOT_/d" \
    -e 's/only: survey_displacement_background$/only: survey_displacement_background, scratch_displacement_arm/' \
    -e '/character(64) :: arg/a\
  character(2) :: arms\
  integer :: pass\
  real(wp) :: cpu_start, cpu_end
' \
    -e '/call get_command_argument(5, arg)/a\
  call get_command_argument(6, arms)
' \
    -e '/call system_clock(started, rate)/i\
  do pass = 1, len_trim(arms)\
    read(arms(pass:pass),*) scratch_displacement_arm\
    write(*,*) "D401_ARM_BEGIN", scratch_displacement_arm\
    flush(6)\
    call cpu_time(cpu_start)
' \
    -e '/call system_clock(finished)/a\
    call cpu_time(cpu_end)
' \
    -e '/end program survey_time/i\
    write(*,*) "D401_ARM_END", scratch_displacement_arm, cpu_end-cpu_start\
    flush(6)\
    if (status /= 0 .or. any(root_counts /= [19,0])) error stop "D401 changed catalogue count or status"\
  end do
' -e 's/3ES25\.16/3ES26.17E3/' -e 's/F12\.3/F14.6/' "$inputs/survey_time_timed.f90" > "$inputs/survey_time.f90"
  /opt/homebrew/bin/gfortran -ffree-line-length-none -O3 -march=native -I"$root/build/mod" "$inputs/survey_time.f90" \
    "$root/bin/libgrass.a" -L/opt/homebrew/opt/fftw/lib -lfftw3 -framework Accelerate -o "$binary"
  exit
fi

case $1 in
  identity|identity2) arm=2 ;;
  AB) arm=13 ;;
  BA) arm=31 ;;
  *) exit 2 ;;
esac
run="$root/build/fft_qnm_$1"
binary="$inputs/survey_time"
if [[ $1 == AB || $1 == BA ]]; then binary="$inputs/survey_pair"; fi
mkdir "$run"
cd "$run"
mkdir Res Cont eos
cp "$inputs/donor.rst" Res/res.rst
cp "$inputs/SLy_HP.dat" eos/SLy_HP.dat
md5 Res/res.rst eos/SLy_HP.dat "$inputs"/{para_panel.f90,survey_time_timed.f90} "$binary" > input.md5
/usr/sbin/sysctl vm.swapusage > resources
/usr/bin/memory_pressure -Q >> resources
/usr/bin/uptime >> resources
/bin/date >> resources
/usr/bin/vm_stat >> resources
baseline=$(awk '/^Swapouts:/ {print int($2)}' resources)
[[ -n $baseline ]]
zmodload zsh/zselect
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
print -r -- "OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 /usr/bin/time -l $binary SLy_HP 0.100 1.0 2.0 401 $arm" > command
/usr/bin/time -l "$binary" SLy_HP 0.100 1.0 2.0 401 "$arm" > log 2> time &
timer_pid=$!
stop_child() {
  local child
  child=$(/bin/ps -axo pid=,ppid= | awk -v p="$timer_pid" '$2 == p {print $1; exit}')
  if [[ -n $child ]]; then
    kill -TERM "$child" 2>/dev/null || true
  fi
}
trap stop_child INT TERM HUP
stop_reason=
sample_arm=
while kill -0 "$timer_pid" 2>/dev/null; do
  rss=$(/bin/ps -axo ppid=,rss= | awk -v p="$timer_pid" '$1 == p {r += $2} END {print r+0}')
  swap=$(/usr/bin/vm_stat | awk '/^Swapouts:/ {print int($2)}')
  if (( swap > baseline )); then stop_reason=swapout; fi
  if (( rss >= 10485760 )); then stop_reason=rss; fi
  if (( SECONDS >= 14400 )); then stop_reason=wall; fi
  if [[ -n $stop_reason ]]; then
    stop_child
    break
  fi
  if [[ $1 == AB || $1 == BA ]]; then
    arm_marker=$(awk '/D401_ARM_BEGIN|D401_ARM_END/ {marker=$1" "$2} END {print marker}' log)
    if [[ $arm_marker != "$sample_arm" ]]; then
      sample_arm=$arm_marker
      /usr/bin/uptime >> resources
    fi
    [[ $arm_marker != D401_ARM_BEGIN* ]] || print -r -- "${arm_marker#* } $rss" >> arm_rss_kib
  fi
  zselect -t 40 || true
done
rc=0
wait "$timer_pid" || rc=$?
/usr/bin/vm_stat >> resources
/usr/sbin/sysctl vm.swapusage >> resources
/usr/bin/memory_pressure -Q >> resources
/usr/bin/uptime >> resources
md5 Res/res.rst > output.md5
if (( $(awk '/^Swapouts:/ {last=int($2)} END {print last}' resources) > baseline )); then stop_reason=swapout; fi
if (( $(awk '/maximum resident set size/ {print $1+0}' time) >= 10737418240 )); then stop_reason=rss; fi
if [[ -n $stop_reason ]]; then
  print -r -- "STOP $stop_reason" | tee -a resources
  rc=125
fi
print -r -- "$rc" > exit
exit "$rc"
