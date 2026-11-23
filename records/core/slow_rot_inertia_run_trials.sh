#!/bin/bash
# Disposable: builds both exports through the machine build lock, then runs the rows that reach solution_properties or
# moment_inertia plus sentinels, one at a time under the suite lock, keeping each row's properties file.
S=/Users/horay/ptmp/GRASS.wt/slow_rot_inertia/scratch
export CELEPHAIS_LOCK_PREFIX=/tmp/Celephais
for name in base patched; do
  T=$S/trial_$name
  cmake -S $T -B $T/build -G Ninja -DCMAKE_BUILD_TYPE=Release > $T/cfg.log 2>&1 || { echo "$name configure failed"; exit 1; }
  /usr/bin/time -l zsh /Users/horay/ptmp/Celephais/developer/build_lock.zsh -j 2 -C $T/build all > $T/build.log 2>&1 || { echo "$name build failed"; tail -20 $T/build.log; exit 1; }
  echo "$name built rss=$(awk '/maximum resident/{print $1}' $T/build.log) $(grep 'BUILD_LOCK wall' $T/build.log | cut -c1-90)"
done
cat > $S/run_rows.sh <<'ROWS'
#!/bin/bash
S=/Users/horay/ptmp/GRASS.wt/slow_rot_inertia/scratch
ulimit -s 65520
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
ROWS="test_gr_uniform test_gr_constj test_gr_uryu test_st_uniform test_st_spherical test_restart test_static_tide
test_static_tide_low_compactness test_static_tide_refined test_tov_love test_shoot_fix2_rp test_dirac_qnm
test_quasiradial_block test_quasiradial_block_rotating test_nonradial_block test_nonradial_block_rotating
test_nonradial_block_off physical_f_mode_fixed_mass"
for name in base patched; do
  T=$S/trial_$name; mkdir -p $T/kept
  for row in $ROWS; do
    touch $T/kept/mark
    /usr/bin/time -l ctest --test-dir $T/build -R "^${row}\$" --output-on-failure > $T/kept/$row.log 2>&1
    code=$?
    cp $T/build/Testing/Temporary/LastTest.log $T/kept/$row.last
    for p in properties.dat properties_st.dat; do
      if [ $T/Cont/$p -nt $T/kept/mark ]; then cp $T/Cont/$p $T/kept/$row.$p; fi
    done
    echo "$name $row exit=$code rss=$(awk '/maximum resident/{print $1}' $T/kept/$row.log) $(grep -E '^Total Test time|No tests were found' $T/kept/$row.log)"
  done
done
ROWS
for i in $(seq 1 60); do bash $S/with_lock.sh bash $S/run_rows.sh; code=$?; [ $code -eq 75 ] || break; done
echo "rows finished exit=$code"
