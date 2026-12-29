#!/usr/bin/env python3
# run_jobs2.py (Linux server, run from its own folder): as run_jobs.py, but a job line may end in AUTO for its thread
# count: it becomes 8 while another job's cover2 workers run (process name cover2; only looked at, never touched), else 16.
import os, re, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
jobs = sys.argv[1]
os.makedirs(os.path.join(HERE, "out"), exist_ok=True)
summ = open(os.path.join(HERE, "out", "summary.tsv"), "a")
lines = open(jobs).read().splitlines()
for line in lines:
    parts = line.split()
    if not parts or parts[0].startswith("#"):
        continue
    tag, prog, args = parts[0], parts[1], parts[2:]
    out = os.path.join(HERE, "out", tag + ".txt")
    if os.path.exists(out):
        txt = open(out).read()
        if re.search(r"^(RESULT|WITNESS|NO_WITNESS)", txt, re.M):
            continue
    if args and args[-1] == "AUTO":
        busy = subprocess.run(["pgrep", "-x", "cover2"], capture_output=True, text=True).stdout.split()
        args = args[:-1] + ["8" if busy else "16"]
    t0 = time.time()
    with open(out, "w") as f:
        f.write("THREADS %s\n" % args[-1]); f.flush()
        p = subprocess.run(["nice", "-n", "19", "/usr/bin/time", "-v", os.path.join(HERE, prog)] + args,
                           stdout=f, stderr=subprocess.STDOUT, cwd=HERE)
    txt = open(out).read()
    m = re.search(r"Maximum resident set size \(kbytes\): (\d+)", txt)
    rss = int(m.group(1)) // 1024 if m else -1
    res = [l for l in txt.splitlines() if l.startswith(("RESULT", "WITNESS", "NO_WITNESS", "LIGHTER", "STRING"))]
    summ.write("%s\t%.1f\t%d\t%d\t%s\n" % (tag, time.time() - t0, rss, p.returncode, " || ".join(res)[:2000]))
    summ.flush()
