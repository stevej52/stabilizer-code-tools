#!/usr/bin/env python3
# run_jobs.py (Linux server, run from its own folder): run the lines of a jobs file one after another, each with
# nice -n 19 and /usr/bin/time -v; output in out/<tag>.txt, one summary line per job in out/summary.tsv.
# A job whose output file already ends with a RESULT / WITNESS / NO_WITNESS line is skipped (restartable).
# Line format: <tag> <program> <args...>
import os, re, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
jobs = sys.argv[1]
os.makedirs(os.path.join(HERE, "out"), exist_ok=True)
summ = open(os.path.join(HERE, "out", "summary.tsv"), "a")
for line in open(jobs):
    parts = line.split()
    if not parts or parts[0].startswith("#"):
        continue
    tag, prog, args = parts[0], parts[1], parts[2:]
    out = os.path.join(HERE, "out", tag + ".txt")
    if os.path.exists(out):
        txt = open(out).read()
        if re.search(r"^(RESULT|WITNESS|NO_WITNESS)", txt, re.M):
            continue
    t0 = time.time()
    with open(out, "w") as f:
        p = subprocess.run(["nice", "-n", "19", "/usr/bin/time", "-v", os.path.join(HERE, prog)] + args,
                           stdout=f, stderr=subprocess.STDOUT, cwd=HERE)
    txt = open(out).read()
    m = re.search(r"Maximum resident set size \(kbytes\): (\d+)", txt)
    rss = int(m.group(1)) // 1024 if m else -1
    res = [l for l in txt.splitlines() if l.startswith(("RESULT", "WITNESS", "NO_WITNESS", "LIGHTER", "STRING"))]
    summ.write("%s\t%.1f\t%d\t%d\t%s\n" % (tag, time.time() - t0, rss, p.returncode, " || ".join(res)[:2000]))
    summ.flush()
