"""Test child for run_capped: allocates memory step by step and says what it thinks it holds.

  alloc_child.py --total-mb T [--step-mb S] [--kind bytes|numpy-ones|numpy-zeros]
                 [--exit-code C] [--grandchild-mb G] [--hold-sec H] [--pid-file F] [--print-env]
"""
import argparse
import json
import os
import subprocess
import sys
import time

p = argparse.ArgumentParser()
p.add_argument("--total-mb", type=float, default=0)
p.add_argument("--step-mb", type=float, default=50)
p.add_argument("--kind", default="bytes", choices=["bytes", "numpy-ones", "numpy-zeros"])
p.add_argument("--exit-code", type=int, default=0)
p.add_argument("--grandchild-mb", type=float, default=None,
               help="after own allocation, start a grandchild that allocates this much")
p.add_argument("--hold-sec", type=float, default=0)
p.add_argument("--pid-file")
p.add_argument("--print-env", action="store_true")
p.add_argument("--tag", default="child")
a = p.parse_args()

if a.pid_file:
    with open(a.pid_file, "w") as f:
        f.write(str(os.getpid()))
if a.print_env:
    keys = ["OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS",
            "CAP_THREADS", "CAP_MEM_MB"]
    print("ENV " + json.dumps({k: os.environ.get(k) for k in keys}), flush=True)

if a.kind != "bytes":
    import numpy as np

held = []
have = 0.0
step = a.step_mb
try:
    while have < a.total_mb:
        s = min(step, a.total_mb - have)
        n = int(s * 1024 * 1024)
        if a.kind == "bytes":
            held.append(bytearray(n))
        elif a.kind == "numpy-ones":
            held.append(np.ones(n, dtype=np.uint8))
        else:
            held.append(np.zeros(n, dtype=np.uint8))
        have += s
        print(f"{a.tag} ALLOCATED {have:.0f} MB", flush=True)
except MemoryError:
    print(f"{a.tag} MEMORYERROR holding {have:.0f} MB, asked for {s:.0f} MB more", flush=True)
    sys.exit(3)

if a.grandchild_mb is not None:
    gc = [sys.executable, os.path.abspath(__file__), "--total-mb", str(a.grandchild_mb),
          "--step-mb", str(a.step_mb), "--tag", "grandchild", "--hold-sec", str(a.hold_sec)]
    r = subprocess.call(gc)
    print(f"{a.tag} grandchild exit {r}", flush=True)

if a.hold_sec:
    time.sleep(a.hold_sec)
print(f"{a.tag} DONE holding {have:.0f} MB", flush=True)
sys.exit(a.exit_code)
