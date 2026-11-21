#!/bin/bash
# Measurement harness. Run via neutral_surface_moments_run.sh with an absolute scratch path.
set -euo pipefail
scratch=$1
stage=$2
action=$3
build=$scratch/build
output=$scratch/$stage
mkdir -p "$output"
cd "$scratch/export"

case "$action" in
  capture)
    # Scratch-only output probes. Keep the six CTest routes and their assertions.
    for source in tests/neutral/test_{static_tide,m0_radial,m0_rotating}.f90 tests/qnm/test_displacement_qnm.f90; do
      sed -E "s/ES[0-9]+\.[0-9]+/ES27.17E3/g" "$source" > "$source.probe"
      mv "$source.probe" "$source"
    done
    source=tests/neutral/test_static_tide.f90
    awk '
      /integer :: resolution/ {print "  integer :: bit_unit"}
      /diagnose = trim\(argument\)/ {
        print "  open(newunit=bit_unit,file=\"Cont/tide_bits_\"//trim(argument), &"
        print "    status=\"replace\",access=\"stream\",form=\"unformatted\")"
      }
      /if \(tied%status \/= NEUTRAL_OK\)/ {
        print
        print "    write(bit_unit) tide%r,tide%mu,tide%s,tide%h,tide%K,tide%areal_r,tide%y"
        print "    write(bit_unit) tied%r,tied%mu,tied%s,tied%h,tied%K,tied%areal_r,tied%y"
        next
      }
      {print}
    ' "$source" > "$source.probe"
    mv "$source.probe" "$source"
    cmake --build "$build" -j 2 --target test_static_tide test_m0_radial test_m0_rotating test_displacement_qnm
    exit
    ;;
  driver)
    # Enable the strict equilibrium tolerance for the fixed-coordinate donors.
    # The SHOOT_2D branch still calls the production shooting routine verbatim.
    awk '
      /neutral_point_tol$/ && /&/ == 0 && !seen {
        sub(/neutral_point_tol$/, "neutral_point_tol,neutral_equilibrium_tol")
        seen = 1
      }
      /use eos_mod, only: loadEos,e_at_h/ {
        print "  use ad_mod, only: dual, dual_var"
        sub(/e_at_h/, "e_at_h,p_at_e_dual")
      }
      /type\(physical_mode\) :: result/ {print "  type(dual) :: central_pressure"}
      /else$/ {
        if (previous ~ /result=last_neutral_mode/) {
          print
          print "    shooting=SHOOT_2D; FIX2=\"neutral\""
          next
        }
      }
      /if \(result%normalization_residual/ {
        print "  central_pressure=p_at_e_dual(dual_var(e_at_h(h_center)))"
        print "  write(*,\"(A,ES25.16)\") \"CENTRAL_CS2 \",central_pressure%der"
        print "  write(*,\"(A,2ES25.16)\") \"MASS_OVERLAP \",mass/MSUN,result%mode%overlap"
        print "  write(*,\"(A,*(1X,I0))\") \"NATIVE_MASK\", &"
        print "    (count(result%support(:,i)>0._wp),i=1,result%n_mu)"
      }
      {print; previous=$0}
    ' tests/neutral/physical_f_mode_driver.f90 > "$scratch/driver.f90"
    gfortran -O3 -march=native -ffree-line-length-none -I"$build/ci_mod" "$scratch/driver.f90" \
      "$build/libgrass_ci.a" -framework Accelerate $(pkg-config --libs fftw3) -o "$scratch/driver"
    exit
    ;;
  sentinel|final|extract)
    if [ "$action" = sentinel ]; then bash "$0" "$scratch" "$stage" capture; fi
    sentinel='test_static_tide(_low_compactness)?|test_m0_radial|test_m0_rotating|test_displacement_qnm|test_gr_uniform'
    regex="^($sentinel)$"
    if [ "$action" = final ]; then
      regex="^($sentinel|test_neutral_.*|test_m0_tangent|test_stationary_metric|test_axisymmetric_fluid_rows|physical_f_mode_.*|test_qnm_surface_moments)$"
    fi
    status=0
    if [ "$action" != extract ]; then
      ctest --test-dir "$build" -j 1 -V -R "$regex" > "$output/ctest.log" || status=$?
      cp Cont/tide_bits_ Cont/tide_bits_low-compactness Cont/properties.dat "$output"
    fi
    awk -v required="^($sentinel)$" -v dest="$output" '
      $1=="Start" {id=$2; sub(/:$/, "", id); names[id]=$3; next}
      /^[0-9]+: / {
        id=$1; sub(/:$/, "", id)
        name=names[id]
        if (name !~ required) next
        sub(/^[0-9]+: /, "")
        if (/^(Test command|Working Directory|Environment variables|Test timeout computed):|STATIC_CPU_SECONDS|DQNM_COST/) next
        if (/^[[:space:]]*Off-loading data \.\.\.[[:space:]]+took /) next
        sub(/,? cpu s .*$/, "")
        sub(/Elapsed [Tt]ime \[s\]:.*$/, "")
        print > (dest "/" name ".capture")
      }
    ' "$output/ctest.log"
    exit "$status"
    ;;
esac

model() {
  mode=$1
  res=$2
  if [ "$mode" = 2 ]; then
    j=6; k=3; seed=0.7084664973
  elif [ "$mode" = 4 ]; then
    j=4; k=2; seed=0.8601910271
  else
    j=4; k=2; seed=0.8893702081
  fi
}

donor() {
  local tag=$1 axis=$2 target=${3:-0} shoot=.false.
  if [ "$target" != 0 ]; then shoot=.true.; fi
  cat > "$output/$tag.nml" <<NML
&f_mode_test
 m_mode=$mode, epsilon_bar=0.34, axis_ratio=$axis, SDIV=$res, MDIV=13, j_max=$j, k_max=$k,
 do_shoot=$shoot, target_mass=$target, mode_file='$output/$tag.dat',
 neutral_equilibrium_tol=1e-12
/
NML
  /usr/bin/time -l "$scratch/driver" "$output/$tag.nml" > "$output/$tag.log" 2>&1 &&
    grep -q '^PHYSICAL_STATUS 0 ' "$output/$tag.log"
}

case "$action" in
  crossing)
    while read -r m grid ray node center l2 l1 r1 r2; do
      model "$m" "$grid"
      tags=(L2 L1 R1 R2)
      axes=("$l2" "$l1" "$r1" "$r2")
      for ((n=0; n<4; n++)); do donor "m${m}_${tags[n]}" "${axes[n]}"; done
      awk -v mode="$m" -v at="$center" -v ray="$ray" -v node="$node" '
        /^NATIVE_MASK/ {
          n++; mask[n]=$0
          if ($(ray+1) != node-(n<=2)-1) bad=1
        }
        /^PHYSICAL_RESULT/ { i++; x[i]=$3; s[i]=$6 }
        /^CENTRAL_CS2/ { q++; cs2[q]=$2 }
        END {
          if (i!=4 || n!=4 || q!=4 || bad || mask[1]!=mask[2] || mask[3]!=mask[4]) exit 1
          split(mask[2], left, " "); split(mask[3], right, " ")
          for (a in left) if (a!=ray+1 && left[a]!=right[a]) exit 1
          for (a=2; a<=4; a++) if (cs2[a]!=cs2[1]) exit 1
          dl=(s[2]-s[1])/(x[2]-x[1]); dr=(s[4]-s[3])/(x[4]-x[3])
          l=s[2]+dl*(at-x[2]); r=s[3]+dr*(at-x[3])
          printf "%d %.16g %.16g %.16g %.16g %.16g %.16g\n", mode,l,r,dl,dr,r-l,cs2[1]*(r-l)
        }' "$output/m${m}_L2.log" "$output/m${m}_L1.log" "$output/m${m}_R1.log" "$output/m${m}_R2.log"
    done <<'INPUTS'
2 401 3 194 0.706327956722583 0.7063256250997979 0.7063267909111904 0.7063291225339755 0.706330288345368
4 801 3 397 0.8561646638029979 0.8561513906437381 0.8561580272233681 0.8561713003826278 0.8561779369622577
5 801 2 400 0.8935977479664927 0.8935945526051495 0.8935961502858212 0.8935993456471643 0.8936009433278359
INPUTS
    ;;
  fixtures)
    for m in 2 4 5; do
      case "$m" in 2) model "$m" 401;; *) model "$m" 801;; esac
      donor "m${m}_fixture" "$seed"
      grep -E '^(PHYSICAL_RESULT|MASS_OVERLAP)' "$output/m${m}_fixture.log"
    done
    ;;
  shoot|shoot_close)
    # Newton/secant on the external mass input. The inner shoot owns its own tolerances.
    while read -r m grid; do
      model "$m" "$grid"
      target=$(awk '/^MASS_OVERLAP/{print $2; exit}' "$scratch/base/m${m}_fixture.log")
      prefix=m${m}_${grid}_shoot
      old_error=0
      old_target=0
      matched=0
      if [ "$action" = shoot_close ]; then
        goal=1.5e-5
        if [ "$stage" = base ] && [ -f "$scratch/base-shoot.log" ]; then
          prior=$(awk -v tag="${prefix}_" '$1=="MATCHED" && index($2,tag)==1 {print; exit}' "$scratch/base-shoot.log")
          if [ -n "$prior" ]; then
            read -r marker tag target error <<< "$prior"
            grep -E '^(PHYSICAL_RESULT|PHYSICAL_LOCAL|MASS_OVERLAP|neutral: local Euler|neutral: enrichment)' "$output/$tag.log"
            printf '%s\n' "$prior"
            continue
          fi
        fi
        if [ "$stage" = new ]; then
          base_tag=$(awk -v tag="m${m}_${grid}_" '$1=="MATCHED" && index($2,tag)==1 {print $2; exit}' "$scratch/base-shoot-close.log")
          # Comparable stationary residuals make the projected-null comparison meaningful.
          if [ -n "$base_tag" ]; then
            goal=$(awk '/^PHYSICAL_RESULT/{s=3*sqrt($6*$6); print (s<1e-8)?1e-8:((s>1.5e-5)?1.5e-5:s)}' "$scratch/base/$base_tag.log")
          fi
        fi
        prefix=m${m}_${grid}_close
        coarse=801; if [ "$m" = 2 ]; then coarse=401; fi
        file=$output/m${m}_fixture.log
        if [ "$grid" != "$coarse" ]; then
          donor "${prefix}_seed_0" "$seed"
          file=$output/${prefix}_seed_0.log
        fi
        slope=$(awk -v m="$m" '$1==m {print ($4+$5)/2}' "$scratch/$stage-crossing.log")
        prior_axis=0; prior_sigma=0
        for ((probe=1; probe<=5; probe++)); do
          read -r seed sigma < <(awk '/^PHYSICAL_RESULT/{print $3,$6}' "$file")
          target=$(awk '/^MASS_OVERLAP/{print $2; exit}' "$file")
          printf 'SHOOT_SEED %s %s %s %s\n' "$file" "$seed" "$sigma" "$target"
          if awk -v s="$sigma" -v g="$goal" 'BEGIN{exit !(s>=-g && s<=g)}'; then break; fi
          if [ "$probe" = 5 ]; then
            if awk -v s="$sigma" 'BEGIN{exit !(s>=-1.5e-5 && s<=1.5e-5)}'; then break; fi
            printf 'SEED_NOT_CONVERGED %s\n' "$prefix"
            continue 2
          fi
          next=$(awk -v x="$seed" -v f="$sigma" -v px="$prior_axis" -v pf="$prior_sigma" -v d="$slope" 'BEGIN{
            if (px>0 && x!=px) { secant=(f-pf)/(x-px); if (secant<0) d=secant }
            printf "%.16g",x-f/d
          }')
          prior_axis=$seed; prior_sigma=$sigma
          donor "${prefix}_seed_$probe" "$next"
          file=$output/${prefix}_seed_$probe.log
        done
      fi
      for ((n=1; n<=4; n++)); do
        tag=${prefix}_$n
        if ! donor "$tag" "$seed" "$target"; then
          printf 'SHOOT_REFUSED %s %s\n' "$tag" "$target"
          continue 2
        fi
        grep -E '^(PHYSICAL_RESULT|PHYSICAL_LOCAL|MASS_OVERLAP|neutral: local Euler|neutral: enrichment)' "$output/$tag.log"
        error=$(awk '/^PHYSICAL_RESULT/{printf "%.16g", $2-0.34}' "$output/$tag.log")
        if awk -v e="$error" 'BEGIN{exit !(e<=5e-7 && e>=-5e-7)}'; then
          printf 'MATCHED %s %s %s\n' "$tag" "$target" "$error"
          matched=1
          break
        fi
        next=$(awk -v m="$target" -v e="$error" -v om="$old_target" -v oe="$old_error" 'BEGIN{
          slope=2; if(om>0 && e!=oe) slope=(m-om)/(e-oe)
          printf "%.16g",m-slope*e
        }')
        old_target=$target; old_error=$error; target=$next
      done
      if [ "$matched" = 0 ]; then printf 'MATCH_NOT_CONVERGED %s\n' "$prefix"; fi
    done <<'INPUTS'
2 401
2 801
4 801
4 1201
5 801
5 1201
INPUTS
    ;;
  *) exit 2;;
esac
