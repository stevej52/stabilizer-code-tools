# gpu_all.py: exact distance by the whole weight count of the check group (gpu/gpu_weights.py on the graphics card), for
# every prepared file with r = n - k <= RMAX, smallest r first. Each run goes through run_capped.py (2000 MB).
# Appends one line per code to gpu-results.csv (row, n, k, d_inventory, distance, harmful_at_d, seconds, peak_mb).
import csv, json, os, re, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
# The Python with numpy and pyopencl, the memory-capped launcher and the GPU counter (paths relative to this repository
# unless set in the environment).
PY = os.environ.get("GPU_PY", sys.executable)
CAP = os.environ.get("MEMCAP", os.path.join(os.path.dirname(HERE), "memcap", "run_capped.py"))
GW = os.environ.get("GPU_WEIGHTS", os.path.join(HERE, "gpu", "gpu_weights.py"))
RMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 42
RMIN = int(sys.argv[2]) if len(sys.argv) > 2 else 0
src = sys.argv[3] if len(sys.argv) > 3 else "prep-results.csv"
OUTCSV = os.path.join(os.getcwd(), sys.argv[4] if len(sys.argv) > 4 else "gpu-results.csv")
done = set()
if os.path.exists(OUTCSV):
    done = {r["row"] for r in csv.DictReader(open(OUTCSV, encoding="utf-8"))}
todo = []
for r in csv.DictReader(open(os.path.join(os.getcwd(), src), encoding="utf-8")):
    if r.get("error") or r.get("commute_ok") != "True" or r["row"] in done:
        continue
    rr = int(r["n_file"]) - int(r["k_file"])
    if RMIN <= rr <= RMAX:
        todo.append((rr, int(r["n_file"]), r))
if not (len(sys.argv) > 5 and sys.argv[5] == "keep"):
    todo.sort(key=lambda x: (x[0], x[1]))
print("to do:", len(todo), flush=True)
new = not os.path.exists(OUTCSV)
f = open(OUTCSV, "a", newline="", encoding="utf-8")
w = csv.writer(f)
if new:
    w.writerow(["row", "n", "k", "d_inventory", "file", "distance", "harmful_at_d", "seconds", "peak_mb", "exit", "note"])
    f.flush()
for rr, n, r in todo:
    tag = "r" + r["row"]
    t0 = time.time()
    cmd = [PY, "-I", CAP, "--mem-mb", "2000", "--threads", "4", "--", PY, "-I", "-B", GW, r["file"], "--out",
           os.path.join(os.getcwd(), "gpu-out"), "--tag", tag, "--quiet"]
    p = subprocess.run(cmd, capture_output=True, text=True)
    m = re.search(r"peak_mb=([\d.]+)", p.stderr)
    peak = m.group(1) if m else ""
    stem = os.path.splitext(os.path.basename(r["file"]))[0]
    js = os.path.join(os.getcwd(), "gpu-out", "%s.%s.gpu.json" % (stem, tag))
    dist = harm = note = ""
    if os.path.exists(js):
        j = json.load(open(js))
        dist, harm = j.get("distance"), j.get("harmful_at_distance")
        if j.get("sha256") and r.get("sha_ok") == "yes":
            pass
    else:
        note = (p.stdout + p.stderr)[-300:].replace("\n", " | ")
    w.writerow([r["row"], r["n_file"], r["k_file"], r["d"], r["file"], dist, harm, round(time.time() - t0, 1), peak, p.returncode, note])
    f.flush()
    print(r["row"], r["n_file"], r["k_file"], r["d"], "->", dist, round(time.time() - t0, 1), flush=True)
