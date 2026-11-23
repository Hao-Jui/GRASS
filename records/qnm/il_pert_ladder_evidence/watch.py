#!/usr/bin/env python3
"""Disposable measurement wrapper for the IL perturbation-grid record."""
import ctypes
import os
from pathlib import Path
import re
import shlex
import signal
import subprocess
import sys
import time

label, estimate, *command = sys.argv[1:]
lock = Path("/tmp/GRASS-suite.lock.d")
deadline = time.monotonic() + 3600
while True:
    try:
        lock.mkdir()
        break
    except FileExistsError:
        if time.monotonic() >= deadline:
            raise
        time.sleep(1)

def swapouts():
    data = subprocess.check_output(["vm_stat"], text=True)
    return int(re.search(r"^Swapouts:\s+(\d+)", data, re.M)[1])

libproc = ctypes.CDLL("/usr/lib/libproc.dylib", use_errno=True)
libproc.proc_listchildpids.argtypes = [ctypes.c_int, ctypes.c_void_p, ctypes.c_int]
libproc.proc_pid_rusage.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_void_p]

def aggregate_bytes(root):
    children = (ctypes.c_int * 256)()
    usage = (ctypes.c_uint64 * 64)()
    pending = [root]
    total = 0
    while pending:
        pid = pending.pop()
        if libproc.proc_pid_rusage(pid, 0, ctypes.byref(usage)) == 0:
            total += usage[8]  # Darwin rusage_info_v0.ri_resident_size
        count = libproc.proc_listchildpids(pid, children, ctypes.sizeof(children))
        pending.extend(children[:max(0, count)])
    return total

process = None
status = 1

def interrupted(signum, _):
    raise SystemExit(128+signum)

try:
    for signum in (signal.SIGINT, signal.SIGTERM, signal.SIGHUP):
        signal.signal(signum, interrupted)
    (lock / "pid").write_text(f"{os.getpid()}\n")
    print(f"cwd={os.getcwd()}\nlabel={label} estimated_peak_GiB={estimate}\ncommand={shlex.join(command)}", flush=True)
    subprocess.run(["sysctl", "vm.swapusage"], check=False)
    before = swapouts()
    print(f"swapouts_before={before}", flush=True)
    started = time.monotonic()
    process = subprocess.Popen(command, start_new_session=True)
    peak = 0
    stopped = False
    while True:
        done, code, usage = os.wait4(process.pid, os.WNOHANG)
        if done:
            break
        peak = max(peak, aggregate_bytes(process.pid))
        if not stopped and (peak > 10 * 1024**3 or swapouts() > before):
            print("STOP: 10 GiB RSS or system swapout threshold exceeded", flush=True)
            try:
                os.killpg(process.pid, signal.SIGTERM)
            except ProcessLookupError:
                pass
            stopped = True
        time.sleep(0.2)
    result = os.waitstatus_to_exitcode(code)
    process.returncode = result
    after = swapouts()
    print(f"real_s={time.monotonic()-started:.6f} user_s={usage.ru_utime:.6f} sys_s={usage.ru_stime:.6f}", flush=True)
    print(f"maxrss_bytes={usage.ru_maxrss} tree_peak_sample_bytes={peak} swaps_process={usage.ru_nswap}", flush=True)
    print(f"swapouts_after={after} exit={result}", flush=True)
    status = result if result > 0 else int(result < 0 or stopped or after > before or usage.ru_maxrss > 10 * 1024**3)

finally:
    if process is not None and process.poll() is None:
        os.killpg(process.pid, signal.SIGTERM)
        process.wait()
    (lock / "pid").unlink(missing_ok=True)
    lock.rmdir()
sys.exit(status)
