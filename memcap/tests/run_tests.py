"""Tests for run_capped.py. Run:  python -I tests\\run_tests.py
Every case is itself capped (at most 900 MB), so the tests stay under 1 GB of memory."""
import ctypes
import os
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
LAUNCHER = os.path.join(ROOT, "run_capped.py")
# The interpreter that runs the launcher, and one with numpy for the child programs. Both default to the
# Python running this file; set MEMCAP_BASE_PY and MEMCAP_VENV_PY to test other interpreters (for example
# a virtual-environment python.exe, which starts as two processes).
BASE_PY = os.environ.get("MEMCAP_BASE_PY", sys.executable)
VENV_PY = os.environ.get("MEMCAP_VENV_PY", sys.executable)
CHILD = os.path.join(HERE, "alloc_child.py")
TMP = os.path.join(HERE, "tmp")
BUILD = os.path.join(HERE, "build")
CSC = r"C:\Windows\Microsoft.NET\Framework64\v4.0.30319\csc.exe"
os.makedirs(TMP, exist_ok=True)
os.makedirs(BUILD, exist_ok=True)

results = []


def run(opts, cmd, launcher_py=BASE_PY, timeout=120):
    t = time.monotonic()
    p = subprocess.run([launcher_py, "-I", LAUNCHER] + opts + ["--"] + cmd,
                       capture_output=True, text=True, timeout=timeout)
    wall = time.monotonic() - t
    m = re.findall(r"run_capped END (.*)", p.stderr)
    end = dict(tok.split("=", 1) for tok in m[-1].split() if "=" in tok) if m else {}
    allocs = re.findall(r"(child|grandchild) ALLOCATED (\d+) MB", p.stdout)
    last = {}
    for who, mb in allocs:
        last[who] = int(mb)
    return p, end, last, wall


def check(name, ok, detail):
    results.append((name, ok, detail))
    print(f"{'PASS' if ok else 'FAIL'}  {name}: {detail}", flush=True)


def child(*args, py=VENV_PY):
    return [py, CHILD] + [str(x) for x in args]


def thought(last):
    return " + ".join(f"{k} {v} MB" for k, v in last.items()) or "0 MB"


# 1. Over the limit, plain Python bytes, 50 MB steps.
p, e, last, _ = run(["--mem-mb", "500"], child("--total-mb", 3000, "--step-mb", 50))
check("over_limit_bytes", p.returncode == 86 and e.get("limit_hit") == "yes"
      and "STOPPED AT MEMORY LIMIT" in p.stderr and float(e["peak_mb"]) <= 500,
      f"exit {p.returncode}, child thought it held {thought(last)}; peak_mb {e.get('peak_mb')}, "
      f"asked_mb {e.get('asked_mb')}, limit 500, {e.get('elapsed_s')} s")

# 2. Over the limit with numpy arrays that are written to (np.ones), threads 2.
p, e, last, _ = run(["--mem-mb", "500", "--threads", "2"],
                    child("--total-mb", 3000, "--step-mb", 100, "--kind", "numpy-ones"))
check("over_limit_numpy", p.returncode == 86 and e.get("limit_hit") == "yes" and float(e["peak_mb"]) <= 500,
      f"exit {p.returncode}, child thought {thought(last)}; peak_mb {e.get('peak_mb')}, asked_mb {e.get('asked_mb')}")

# 3. Under the limit: must finish with its own exit code (7) and a sensible peak.
p, e, last, _ = run(["--mem-mb", "800"], child("--total-mb", 400, "--step-mb", 50, "--exit-code", 7))
pk = float(e.get("peak_mb", 0))
check("under_limit_bytes", p.returncode == 7 and e.get("exit") == "7" and e.get("limit_hit") == "no"
      and 400 <= pk <= 440, f"exit {p.returncode}, child thought {thought(last)}; peak_mb {pk} "
      f"(overhead {pk - sum(last.values()):.1f} MB)")

# 4. Under the limit with np.zeros (never written): does untouched memory count?
p, e, last, _ = run(["--mem-mb", "800", "--threads", "1"],
                    child("--total-mb", 400, "--step-mb", 100, "--kind", "numpy-zeros"))
pk = float(e.get("peak_mb", 0))
check("under_limit_numpy_zeros", p.returncode == 0 and e.get("limit_hit") == "no",
      f"exit {p.returncode}, child thought {thought(last)} (pages never written); peak_mb {pk} "
      f"(overhead {pk - sum(last.values()):.1f} MB)")

# 5. The child itself holds nothing; its grandchild allocates past the limit.
p, e, last, _ = run(["--mem-mb", "500"], child("--total-mb", 0, "--grandchild-mb", 3000, "--step-mb", 50))
check("grandchild_over", e.get("limit_hit") == "yes" and p.returncode == 86 and float(e["peak_mb"]) <= 500
      and "grandchild" in last, f"exit {p.returncode}, thought {thought(last)}; peak_mb {e.get('peak_mb')}, "
      f"processes {e.get('processes')}")

# 6. Job-wide, not per process: child 350 MB + grandchild 350 MB, each under 600, together over.
p, e, last, _ = run(["--mem-mb", "600"], child("--total-mb", 350, "--grandchild-mb", 350, "--step-mb", 50))
check("child_plus_grandchild_over", e.get("limit_hit") == "yes" and p.returncode == 86
      and float(e["peak_mb"]) <= 600 and float(e["max_process_peak_mb"]) < 600,
      f"exit {p.returncode}, thought {thought(last)}; job peak_mb {e.get('peak_mb')}, "
      f"largest single process {e.get('max_process_peak_mb')} MB, processes {e.get('processes')}")

# 7. Same pair under a 900 MB limit: finishes, and the job peak is the sum.
p, e, last, _ = run(["--mem-mb", "900"], child("--total-mb", 300, "--grandchild-mb", 300, "--step-mb", 50))
pk = float(e.get("peak_mb", 0))
check("child_plus_grandchild_under", p.returncode == 0 and e.get("limit_hit") == "no" and 600 <= pk <= 660,
      f"exit {p.returncode}, thought {thought(last)}; job peak_mb {pk}, largest single process "
      f"{e.get('max_process_peak_mb')} MB")

# 8. Launcher itself started through the venv python (a redirector that uses its own job).
p, e, last, _ = run(["--mem-mb", "500"], child("--total-mb", 3000, "--step-mb", 50), launcher_py=VENV_PY)
check("launcher_via_venv_python", p.returncode == 86 and e.get("limit_hit") == "yes",
      f"exit {p.returncode}, thought {thought(last)}; peak_mb {e.get('peak_mb')}")

# 9. --on-limit refuse: the allocation fails, the program handles it and ends itself (exit 3).
p, e, last, _ = run(["--mem-mb", "400", "--on-limit", "refuse"], child("--total-mb", 3000, "--step-mb", 50))
check("refuse_mode", p.returncode == 86 and e.get("exit") == "3" and "MEMORY LIMIT HIT" in p.stderr
      and "MEMORYERROR" in p.stdout, f"launcher exit {p.returncode}, program exit {e.get('exit')}, "
      f"thought {thought(last)}; peak_mb {e.get('peak_mb')}")

# 10. Large file writes are not charged: 1024 MB file under a 200 MB limit, C# and Python.
cs_exe = os.path.join(BUILD, "bigwrite.exe")
if os.path.exists(CSC):
    subprocess.run([CSC, "/nologo", "/optimize", f"/out:{cs_exe}", os.path.join(HERE, "bigwrite.cs")], check=True)
    out = os.path.join(TMP, "big_cs.bin")
    p, e, last, wall = run(["--mem-mb", "200"], [cs_exe, out, "1024"])
    size = os.path.getsize(out) // (1024 * 1024) if os.path.exists(out) else 0
    check("bigwrite_csharp", p.returncode == 0 and e.get("limit_hit") == "no" and size == 1024,
          f"exit {p.returncode}, file {size} MB, peak_mb {e.get('peak_mb')}, limit 200, {e.get('elapsed_s')} s")
    if os.path.exists(out):
        os.remove(out)
else:
    check("bigwrite_csharp", False, "csc.exe not found")
out = os.path.join(TMP, "big_py.bin")
p, e, last, wall = run(["--mem-mb", "200"], [VENV_PY, os.path.join(HERE, "bigwrite.py"), out, "1024"])
size = os.path.getsize(out) // (1024 * 1024) if os.path.exists(out) else 0
check("bigwrite_python", p.returncode == 0 and e.get("limit_hit") == "no" and size == 1024,
      f"exit {p.returncode}, file {size} MB, peak_mb {e.get('peak_mb')}, limit 200, {e.get('elapsed_s')} s")
if os.path.exists(out):
    os.remove(out)

# 11. Thread variables reach the program.
p, e, last, _ = run(["--mem-mb", "300", "--threads", "3"], child("--print-env"))
envline = re.search(r"ENV (\{.*\})", p.stdout)
import json  # noqa: E402
env = json.loads(envline.group(1)) if envline else {}
want = ["OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS", "CAP_THREADS"]
check("threads_env", p.returncode == 0 and all(env.get(k) == "3" for k in want) and env.get("CAP_MEM_MB") == "300",
      f"seen {env}")

# 12. --max-procs 2: the venv python is already 2 processes, so starting a grandchild must fail.
p, e, last, _ = run(["--mem-mb", "500", "--max-procs", "2"], child("--total-mb", 0, "--grandchild-mb", 10))
check("max_procs", p.returncode != 0 and "PROCESS LIMIT HIT" in p.stderr and "grandchild" not in last,
      f"exit {p.returncode}, processes {e.get('processes')}, also={e.get('also')}")

# 13. --wall-sec 2 on a program that would sleep 30 s.
p, e, last, wall = run(["--mem-mb", "300", "--wall-sec", "2"], child("--hold-sec", 30))
check("wall_time", p.returncode == 124 and "STOPPED AT TIME LIMIT" in p.stderr and wall < 10,
      f"exit {p.returncode}, took {wall:.1f} s")

# 14. Killing the launcher kills the program (KILL_ON_JOB_CLOSE).
pidf = os.path.join(TMP, "pid.txt")
if os.path.exists(pidf):
    os.remove(pidf)
lp = subprocess.Popen([BASE_PY, "-I", LAUNCHER, "--mem-mb", "300", "--"] +
                      child("--hold-sec", 60, "--pid-file", pidf),
                      stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
t = time.monotonic()
while not os.path.exists(pidf) and time.monotonic() - t < 20:
    time.sleep(0.1)
time.sleep(0.3)
cpid = int(open(pidf).read())
k32 = ctypes.WinDLL("kernel32", use_last_error=True)
k32.OpenProcess.restype = ctypes.c_void_p
h = k32.OpenProcess(0x00100000 | 0x1000, False, cpid)  # SYNCHRONIZE | QUERY_LIMITED_INFORMATION
lp.kill()  # TerminateProcess on the launcher only
lp.wait()
gone = (k32.WaitForSingleObject(ctypes.c_void_p(h), 5000) == 0) if h else True
if h:
    k32.CloseHandle(ctypes.c_void_p(h))
check("kill_launcher_kills_program", gone, f"program pid {cpid} {'ended' if gone else 'STILL RUNNING'} "
      f"after the launcher was killed")
os.remove(pidf)

# 15. One huge request (3000 MB at once) under a 400 MB limit.
p, e, last, _ = run(["--mem-mb", "400"], child("--total-mb", 3000, "--step-mb", 3000))
check("single_huge_request", p.returncode == 86 and e.get("limit_hit") == "yes" and float(e["peak_mb"]) <= 400,
      f"exit {p.returncode}, thought {thought(last)}; peak_mb {e.get('peak_mb')} asked_mb {e.get('asked_mb')}")

# 16. Repeat the over-limit case 20 times: the job message must arrive (and stop the job) every time.
seen = 0
for i in range(20):
    p, e, last, _ = run(["--mem-mb", "300"], child("--total-mb", 3000, "--step-mb", 25))
    seen += (p.returncode == 86 and "STOPPED AT MEMORY LIMIT" in p.stderr)
check("repeat_20_stops", seen == 20, f"stopped by the job message in {seen} of 20 runs")

# 17. --log gets the start line, the STOPPED line and the closing line.
logf = os.path.join(TMP, "test.log")
if os.path.exists(logf):
    os.remove(logf)
p, e, last, _ = run(["--mem-mb", "300", "--log", logf], child("--total-mb", 3000, "--step-mb", 50))
txt = open(logf, encoding="utf-8").read() if os.path.exists(logf) else ""
check("log_file", "run_capped START" in txt and "STOPPED AT MEMORY LIMIT" in txt and "run_capped END" in txt,
      f"{len(txt.splitlines())} lines logged")
if os.path.exists(logf):
    os.remove(logf)

n_ok =sum(ok for _, ok, _ in results)
summary = f"{n_ok} of {len(results)} passed"
print(summary)
with open(os.path.join(HERE, "last_results.txt"), "w", encoding="utf-8") as f:
    f.write(time.strftime("%Y-%m-%d %H:%M:%S") + "\n")
    for name, ok, detail in results:
        f.write(f"{'PASS' if ok else 'FAIL'}  {name}: {detail}\n")
    f.write(summary + "\n")
sys.exit(0 if n_ok == len(results) else 1)
