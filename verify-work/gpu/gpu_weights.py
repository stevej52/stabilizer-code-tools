"""gpu_weights.py : exact distance of a qubit stabilizer code from the weight count of its whole stabilizer group,
with the counting done on the graphics card (OpenCL; kernel in weights_kernel.cl in the same folder).

Usage (from anywhere; use the Python of the venv folder next to this file):
    venv\\Scripts\\python.exe -B gpu_weights.py <code file> [--out DIR] [--tag NAME] [--inner B] [--mid M] [--regs C]
                 [--hist l8|l16] [--local LS] [--order-seed S] [--no-factor] [--fresh] [--max-temp 85] [--quiet]

The code file holds one check string per line: letters I, X, Y, Z (an optional + or - in front is ignored; blank
lines and lines starting with # are skipped).  The program refuses checks that do not commute or are dependent.

What it does
  1. reads the checks; n = sites, r = number of checks = n - k
  2. counts, for every weight w, the number A_w of elements of the stabilizer group (2^r elements) of weight w.
     Sites where a single-site check sits in the group ("fixed sites") are split off first: the group is then a
     direct product, and the count of the whole group is the count of the rest times (1 + x) per fixed site.  This
     is exact; --no-factor switches it off (the two ways must agree).  Sites that no check touches are left out of
     the counting as well (they never add weight).
  3. turns A_w into B_w, the number of Pauli strings of weight w that commute with every check, by the quantum
     MacWilliams identity in whole-number arithmetic, and refuses to go on unless every B_w is a whole number that
     is at least A_w, B_0 = 1 and the B_w add up to 2^(n+k)
  4. distance d = smallest w >= 1 with B_w > A_w; "harmful strings at the distance" = B_d - A_d
  5. writes <out>\\<file stem>[.tag].gpu.json and appends a line to <out>\\gpu_weights.log

Large jobs can be stopped and started again: after each stretch of work a checkpoint file is written, and a new run
with the same file and the same split goes on from it (--fresh throws it away).

The split (how the r rows are divided for the card): --inner B rows are walked inside each thread, --mid M rows are
in a table on the card (2^M threads per call), the others are fed one product per call.  --order-seed shuffles the
rows first.  Two runs with different splits walk the group in different orders and with different work per thread;
their counts must be identical.
"""
import argparse
import ctypes
import hashlib
import json
import os
import random
import subprocess
import sys
import time
import warnings

sys.dont_write_bytecode = True
os.environ.setdefault("PYOPENCL_NO_CACHE", "1")          # keep compiled kernels out of the user's cache folders
os.environ.setdefault("CUDA_CACHE_DISABLE", "1")
HERE = os.path.dirname(os.path.abspath(__file__))
KERNEL_FILE = os.path.join(HERE, "weights_kernel.cl")
DEFAULT_OUT = os.path.join(HERE, "results")
LETTER = {"I": (0, 0), "X": (1, 0), "Z": (0, 1), "Y": (1, 1)}
VERSION = "gpu_weights 2026-12-26"


class CodeError(Exception):
    """The file is not a usable set of checks (plain message for the person running the program)."""


class Stopped(Exception):
    """Raised by count() when it was asked to stop after a number of calls (used to test stopping and resuming)."""


# ---------------------------------------------------------------------------------------------- reading the code

def read_code(path):
    rows = []
    with open(path, encoding="utf-8-sig") as f:
        for ln, s in enumerate(f.read().splitlines(), 1):
            s = s.strip()
            if not s or s.startswith("#"):
                continue
            s = s.lstrip("+-").strip().upper()
            bad = sorted(set(s) - set("IXYZ"))
            if bad:
                raise CodeError("line %d has a character that is not I, X, Y or Z: %r" % (ln, bad[0]))
            if not s:
                raise CodeError("line %d has a sign but no letters" % ln)
            rows.append(s)
    if not rows:
        raise CodeError("the file has no check strings")
    n = len(rows[0])
    for i, s in enumerate(rows):
        if len(s) != n:
            raise CodeError("check %d has %d letters, the first one has %d" % (i + 1, len(s), n))
    return rows


def to_xz(s):
    x = z = 0
    for i, c in enumerate(s):
        a, b = LETTER[c]
        x |= a << i
        z |= b << i
    return x, z


def first_anticommuting_pair(xz):
    for i in range(len(xz)):
        xi, zi = xz[i]
        for j in range(i + 1, len(xz)):
            xj, zj = xz[j]
            if ((xi & zj) ^ (zi & xj)).bit_count() & 1:
                return i, j
    return None


def echelon(vecs):
    """Row reduction over GF(2) of whole numbers used as bit vectors.
    Returns (basis: highest bit -> reduced vector, list of positions in vecs that added to the rank)."""
    basis, kept = {}, []
    for idx, v in enumerate(vecs):
        while v:
            h = v.bit_length() - 1
            b = basis.get(h)
            if b is None:
                basis[h] = v
                kept.append(idx)
                break
            v ^= b
    return basis, kept


def in_span(basis, v):
    while v:
        b = basis.get(v.bit_length() - 1)
        if b is None:
            return False
        v ^= b
    return True


def check_code(rows):
    """rows: check strings.  Returns (n, list of (x, z)); raises CodeError for checks that cannot be used."""
    n = len(rows[0])
    xz = [to_xz(s) for s in rows]
    pair = first_anticommuting_pair(xz)
    if pair:
        raise CodeError("checks %d and %d do not commute, so this is not a stabilizer code" % (pair[0] + 1, pair[1] + 1))
    basis, kept = echelon([x | (z << n) for x, z in xz])
    if len(kept) != len(xz):
        raise CodeError("the checks are dependent: %d lines but only %d independent ones (rank %d)"
                        % (len(xz), len(kept), len(kept)))
    return n, xz


# --------------------------------------------------------------------------------- fixed sites and unused sites

def split_fixed_sites(xz, n):
    """Finds the sites i where a single-site Pauli P_i is in the group.  Every group element then has I or P_i there
    (it commutes with P_i), so group = core x <P_i ...>, where the core is the subgroup that is I on those sites.
    Returns (fixed: site -> (px, pz), core: list of (x, z) that are independent and I on every fixed site)."""
    basis, _ = echelon([x | (z << n) for x, z in xz])
    fixed = {}
    for i in range(n):
        for px, pz in ((1, 0), (0, 1), (1, 1)):
            if in_span(basis, (px << i) | (pz << (n + i))):
                fixed[i] = (px, pz)
                break
    if not fixed:
        return fixed, list(xz)
    clear = 0
    for i in fixed:
        clear |= 1 << i
    cleared = []
    for x, z in xz:
        for i, (px, pz) in fixed.items():
            lx, lz = (x >> i) & 1, (z >> i) & 1
            if (lx, lz) not in ((0, 0), (px, pz)):
                raise AssertionError("a check does not commute with a single-site group element (cannot happen)")
        cleared.append((x & ~clear, z & ~clear))
    _, kept = echelon([x | (z << n) for x, z in cleared])
    core = [cleared[i] for i in kept]
    if len(core) != len(xz) - len(fixed):
        raise AssertionError("core rank %d, expected %d" % (len(core), len(xz) - len(fixed)))
    return fixed, core


def compact_sites(xz, n, drop):
    """Removes the sites in 'drop' (a set) from every row and closes the gaps.  Returns (rows, sites left)."""
    keep = [i for i in range(n) if i not in drop]
    out = []
    for x, z in xz:
        nx = nz = 0
        for j, i in enumerate(keep):
            nx |= ((x >> i) & 1) << j
            nz |= ((z >> i) & 1) << j
        out.append((nx, nz))
    return out, len(keep)


def poly_times_one_plus_x(a, times):
    a = list(a)
    for _ in range(times):
        a = [a[0]] + [a[i] + a[i - 1] for i in range(1, len(a))] + [a[-1]]
    return a


# ------------------------------------------------------------------------------------------ MacWilliams and distance

def macwilliams(A, n, r):
    """B(y) = 2^-r * sum_i A_i (1 - y)^i (1 + 3y)^(n - i), in whole numbers (Horner over i from n down to 0).
    Raises ValueError unless the result passes every exactness test."""
    if len(A) != n + 1:
        raise ValueError("A must have n + 1 entries")
    if sum(A) != 1 << r or A[0] != 1 or min(A) < 0:
        raise ValueError("the group counts are not sane (they must add up to 2^r, with exactly one element of weight 0)")
    T = [0] * (n + 1)
    Q = [1] + [0] * n                        # (1 + 3y)^(n - i)
    for i in range(n, -1, -1):
        a = A[i]
        newT = [0] * (n + 1)
        prev = 0
        for j in range(n + 1):
            t = T[j]
            newT[j] = t - prev + a * Q[j]
            prev = t
        T = newT
        if i:
            prev = 0
            for j in range(n + 1):
                q = Q[j]
                Q[j] = q + 3 * prev
                prev = q
    mask = (1 << r) - 1
    B = []
    for j, t in enumerate(T):
        if t < 0 or t & mask:
            raise ValueError("MacWilliams gives no whole non-negative number at weight %d: the group counts are wrong" % j)
        B.append(t >> r)
    if B[0] != 1 or sum(B) != 1 << (2 * n - r):
        raise ValueError("MacWilliams totals are wrong: the group counts are wrong")
    for j in range(n + 1):
        if B[j] < A[j]:
            raise ValueError("fewer commuting strings than group elements at weight %d: the group counts are wrong" % j)
    return B


def distance_from_counts(A, B, n, r):
    """Returns (d, harmful strings at d, lightest group element weight or None)."""
    lightest = next((w for w in range(1, n + 1) if A[w]), None)
    if r == n:                               # no logical qubit: every commuting string is in the group
        return lightest, (A[lightest] if lightest else 0), lightest
    for w in range(1, n + 1):
        if B[w] > A[w]:
            return w, B[w] - A[w], lightest
    raise ValueError("no harmful string at any weight although k > 0 (cannot happen)")


# ------------------------------------------------------------------------------------------------- the card

def gpu_status():
    """(temperature in C, utilisation %, memory used MiB) from nvidia-smi, or None if it cannot be read."""
    try:
        out = subprocess.run(["nvidia-smi", "--query-gpu=temperature.gpu,utilization.gpu,memory.used",
                              "--format=csv,noheader,nounits"], capture_output=True, text=True, timeout=10,
                             creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0)).stdout.strip().splitlines()[0]
        t, u, m = [int(float(v)) for v in out.split(",")]
        return t, u, m
    except Exception:
        return None


def below_normal_priority():
    try:
        k32 = ctypes.windll.kernel32
        k32.GetCurrentProcess.restype = ctypes.c_void_p
        k32.SetPriorityClass.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
        k32.SetPriorityClass(k32.GetCurrentProcess(), 0x00004000)       # BELOW_NORMAL_PRIORITY_CLASS
    except Exception:
        pass


class GpuCounter:
    """Holds the OpenCL context; count() lists a whole group and returns its weight counts."""

    def __init__(self, device_hint="NVIDIA"):
        warnings.filterwarnings("ignore", message=".*compiler output.*")
        import numpy as np
        import pyopencl as cl
        self.np, self.cl = np, cl
        dev = None
        for p in cl.get_platforms():
            for d in p.get_devices():
                if device_hint.lower() in (p.name + " " + d.name).lower() and d.type & cl.device_type.GPU:
                    dev = d
                    break
            if dev:
                break
        if dev is None:
            raise RuntimeError("no OpenCL graphics device whose name contains %r" % device_hint)
        self.device = dev
        self.device_name = "%s | %s | driver %s" % (dev.name.strip(), dev.version.strip(), dev.driver_version.strip())
        self.local_mem = int(dev.local_mem_size)
        self.ctx = cl.Context([dev])
        self.queue = cl.CommandQueue(self.ctx)
        self.src = open(KERNEL_FILE, encoding="ascii").read()
        self.kernel_sha = hashlib.sha256(self.src.encode("ascii")).hexdigest()
        self.programs = {}
        self.max_temp_seen = None

    def _kernel(self, W, NB, B, C, hist):
        key = (W, NB, B, C, hist)
        if key not in self.programs:
            opts = ["-D", "W=%d" % W, "-D", "NB=%d" % NB, "-D", "B=%d" % B, "-D", "C=%d" % C,
                    "-D", "HIST_LOCAL8" if hist == "l8" else "HIST_LOCAL16"]
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                prg = self.cl.Program(self.ctx, self.src).build(options=opts)
            self.programs[key] = self.cl.Kernel(prg, "count")
        return self.programs[key]

    def plan(self, r, n, inner=None, mid=None, regs=None, hist=None, local=None):
        """Chooses the split.  Returns a dict with W, NB, B, C, m, high, hist, LS."""
        W = (n + 31) // 32
        if not 1 <= W <= 8:
            raise CodeError("this program handles 1 to 256 sites after fixed and unused sites are removed, not %d" % n)
        NB = n + 1
        if hist is None:
            hist = "l8" if W >= 7 else "l16"
        if hist not in ("l8", "l16"):
            raise ValueError("hist must be l8 or l16")
        B = 14 if inner is None else int(inner)
        B = max(0, min(B, r, 15 if hist == "l16" else 20))
        C = 4 if regs is None else int(regs)
        C = max(0, min(C, B, 4))
        m = 17 if mid is None else int(mid)
        m = max(0, min(m, r - B, 31 - B, 22))
        LS = (128 if hist == "l8" else 64) if local is None else int(local)
        LS = max(1, min(LS, 1 << m, int(self.device.max_work_group_size)))
        while LS & (LS - 1):                             # a power of two, so that it divides 2^m
            LS &= LS - 1
        per = NB * (1 if hist == "l8" else 2)
        while LS > 1 and LS * per > self.local_mem:
            LS //= 2
        if LS * per > self.local_mem:
            raise RuntimeError("the card's local memory is too small for one thread's counters")
        return {"W": W, "NB": NB, "B": B, "C": C, "m": m, "high": r - B - m, "hist": hist, "LS": LS}

    def count(self, xz, n, inner=None, mid=None, regs=None, hist=None, local=None, order_seed=None,
              checkpoint=None, fresh=False, say=None, max_temp=85, progress_seconds=10.0, checkpoint_seconds=20.0,
              stop_after_calls=None, should_stop=None):
        """xz: independent rows (x, z) on n sites.  Returns a dict: A (list of n + 1 whole numbers), seconds, calls,
        elements, plan, resumed_from, max_temp, pauses."""
        np, cl = self.np, self.cl
        r = len(xz)
        if r == 0:
            return {"A": [1] + [0] * n, "seconds": 0.0, "calls": 0, "elements": 1, "plan": None, "resumed_from": 0,
                    "max_temp": None, "pauses": 0, "rest_fraction": 0.0}
        say = say or (lambda *a: None)
        order = list(range(r))
        if order_seed is not None:
            random.Random(order_seed).shuffle(order)
        rows = [xz[i] for i in order]
        p = self.plan(r, n, inner, mid, regs, hist, local)
        W, NB, B, C, m, high, hist, LS = p["W"], p["NB"], p["B"], p["C"], p["m"], p["high"], p["hist"], p["LS"]
        p["order_seed"] = order_seed

        def words(x, z):
            return [(x >> (32 * i)) & 0xFFFFFFFF for i in range(W)] + [(z >> (32 * i)) & 0xFFFFFFFF for i in range(W)]

        g = np.array([words(x, z) for x, z in rows], dtype=np.uint32).reshape(r, 2 * W)
        low = g[:B] if B else np.zeros((1, 2 * W), dtype=np.uint32)
        midg = g[B:B + m]
        highg = g[B + m:]
        table = np.zeros((1 << m, 2 * W), dtype=np.uint32)
        for j in range(m):
            table[1 << j: 2 << j] = table[: 1 << j] ^ midg[j]
        kbits = min(high, 10)
        K = 1 << kbits
        ht = np.zeros((K, 2 * W), dtype=np.uint32)
        for j in range(kbits):
            ht[1 << j: 2 << j] = ht[: 1 << j] ^ highg[j]
        upper = highg[kbits:]
        total_calls = 1 << high
        per_call = 1 << (m + B)
        T = 1 << m

        sig = hashlib.sha256(json.dumps({"rows": [[int(v) for v in row] for row in g.tolist()], "n": n, "B": B, "C": C,
                                         "m": m, "hist": hist, "kernel": self.kernel_sha}).encode()).hexdigest()
        acc = np.zeros(NB, dtype=np.int64)
        calls_done, seconds_before = 0, 0.0
        if checkpoint and os.path.exists(checkpoint):
            if fresh:
                os.remove(checkpoint)
            else:
                ck = json.load(open(checkpoint, encoding="ascii"))
                if ck.get("signature") != sig:
                    raise CodeError("the checkpoint %s belongs to another file or another split; "
                                    "use --fresh to start again" % checkpoint)
                calls_done = int(ck["calls_done"])
                seconds_before = float(ck["seconds"])
                acc = np.array([int(v) for v in ck["counts"]], dtype=np.int64)
                if int(acc.sum()) != calls_done * per_call:
                    raise CodeError("the checkpoint %s does not add up; use --fresh to start again" % checkpoint)
                say("resuming from the checkpoint: %d of %d calls done (%.1f s of earlier work)"
                    % (calls_done, total_calls, seconds_before))
        resumed_from = calls_done

        mf = cl.mem_flags
        b_mid = cl.Buffer(self.ctx, mf.READ_ONLY | mf.COPY_HOST_PTR, hostbuf=table)
        b_low = cl.Buffer(self.ctx, mf.READ_ONLY | mf.COPY_HOST_PTR, hostbuf=np.ascontiguousarray(low))
        b_bas = cl.Buffer(self.ctx, mf.READ_ONLY | mf.COPY_HOST_PTR, hostbuf=ht)
        zero = np.zeros(NB, dtype=np.uint32)
        b_gh = cl.Buffer(self.ctx, mf.READ_WRITE | mf.COPY_HOST_PTR, hostbuf=zero)
        local_mem = cl.LocalMemory(LS * NB * (1 if hist == "l8" else 2))
        kern = self._kernel(W, NB, B, C, hist)
        kern.set_args(b_mid, b_low, b_bas, np.uint32(0), b_gh, local_mem)
        prev = zero.copy()
        cur = np.empty(NB, dtype=np.uint32)

        def save_checkpoint(elapsed):
            if not checkpoint:
                return
            tmp = checkpoint + ".tmp"
            with open(tmp, "w", encoding="ascii", newline="\n") as f:
                json.dump({"signature": sig, "calls_done": calls_done, "total_calls": total_calls,
                           "seconds": elapsed, "counts": [int(v) for v in acc]}, f)
            os.replace(tmp, checkpoint)

        t0 = time.perf_counter()
        t_prog = t_ck = t0
        rest_fraction, pauses, max_seen = 0.0, 0, None
        paused_seconds = 0.0
        last_batch = -1
        try:
            while calls_done < total_calls:
                q, c = divmod(calls_done, K)
                if q != last_batch:
                    up = np.zeros(2 * W, dtype=np.uint32)
                    for j in range(high - kbits):
                        if (q >> j) & 1:
                            up ^= upper[j]
                    bases = np.ascontiguousarray(ht ^ up)
                    cl.enqueue_copy(self.queue, b_bas, bases)
                    last_batch = q
                tc = time.perf_counter()
                kern.set_arg(3, np.uint32(c))
                cl.enqueue_nd_range_kernel(self.queue, kern, (T,), (LS,))
                cl.enqueue_copy(self.queue, cur, b_gh)                    # waits for the call to end
                delta = (cur - prev).astype(np.int64)                    # exact: a call counts fewer than 2^32
                if int(delta.sum()) != per_call:
                    raise RuntimeError("call %d returned %d counts instead of %d: stopping, nothing is trusted"
                                       % (calls_done, int(delta.sum()), per_call))
                acc += delta
                prev, cur = cur, prev
                calls_done += 1
                now = time.perf_counter()
                if stop_after_calls is not None and calls_done - resumed_from >= stop_after_calls \
                        and calls_done < total_calls:
                    save_checkpoint(seconds_before + now - t0)
                    raise Stopped("stopped on request after %d calls" % (calls_done - resumed_from))
                if rest_fraction > 0:
                    time.sleep((now - tc) * rest_fraction)
                    now = time.perf_counter()
                if now - t_ck >= checkpoint_seconds and calls_done < total_calls:
                    save_checkpoint(seconds_before + now - t0)
                    t_ck = now
                if now - t_prog >= progress_seconds and calls_done < total_calls:
                    why = should_stop() if should_stop else None
                    if why:
                        save_checkpoint(seconds_before + now - t0)
                        raise Stopped(str(why))
                    st = gpu_status()
                    temp = st[0] if st else None
                    if temp is not None:
                        max_seen = temp if max_seen is None else max(max_seen, temp)
                    done_here = calls_done - resumed_from
                    rate = done_here * per_call / max(1e-9, now - t0 - paused_seconds)
                    left = (total_calls - calls_done) * per_call / max(1.0, rate)
                    say("   %5.1f%%  %.2fe9 elements/s  about %s left  card %s C"
                        % (100.0 * calls_done / total_calls, rate / 1e9, fmt_time(left), temp if temp is not None else "?"))
                    if temp is not None and temp >= max_temp:
                        pauses += 1
                        rest_fraction = min(1.0, rest_fraction + 0.25)
                        save_checkpoint(seconds_before + now - t0)
                        say("   card at %d C: pausing until it is below %d C, then resting %.0f%% of each call's time"
                            % (temp, max_temp - 10, 100 * rest_fraction))
                        tp = time.perf_counter()
                        while True:
                            time.sleep(5)
                            st = gpu_status()
                            if st is None or st[0] <= max_temp - 10:
                                break
                        paused_seconds += time.perf_counter() - tp
                        now = time.perf_counter()
                    t_prog = now
        except KeyboardInterrupt:
            save_checkpoint(seconds_before + time.perf_counter() - t0)
            raise
        elapsed = time.perf_counter() - t0
        st = gpu_status()
        if st:
            max_seen = st[0] if max_seen is None else max(max_seen, st[0])
        if max_seen is not None:
            self.max_temp_seen = max_seen if self.max_temp_seen is None else max(self.max_temp_seen, max_seen)
        A = [int(v) for v in acc]
        if sum(A) != 1 << r:
            raise RuntimeError("the counts add up to %d, not 2^%d" % (sum(A), r))
        for b in (b_mid, b_low, b_bas, b_gh):
            b.release()
        if checkpoint and os.path.exists(checkpoint):
            os.remove(checkpoint)
        return {"A": A, "seconds": seconds_before + elapsed, "seconds_this_run": elapsed, "calls": total_calls,
                "elements": 1 << r, "plan": p, "resumed_from": resumed_from, "max_temp": max_seen, "pauses": pauses,
                "rest_fraction": rest_fraction, "paused_seconds": paused_seconds}


def fmt_time(s):
    s = int(round(s))
    if s < 90:
        return "%d s" % s
    if s < 5400:
        return "%.1f min" % (s / 60.0)
    return "%.1f h" % (s / 3600.0)


# ------------------------------------------------------------------------------------------------ whole job

def analyse_file(path, counter=None, out_dir=None, tag=None, inner=None, mid=None, regs=None, hist=None, local=None,
                 order_seed=None, factor=True, fresh=False, max_temp=85, say=print, write=True, should_stop=None,
                 progress_seconds=10.0):
    """Everything for one code file.  Returns the result dict (also written as JSON unless write is False)."""
    t_start = time.perf_counter()
    rows = read_code(path)
    n, xz = check_code(rows)
    r = len(xz)
    k = n - r
    sha = hashlib.sha256(open(path, "rb").read()).hexdigest()
    stem = os.path.splitext(os.path.basename(path))[0] + ("." + tag if tag else "")
    say("%s: n = %d sites, %d independent commuting checks, k = %d" % (os.path.basename(path), n, r, k))

    fixed, core = split_fixed_sites(xz, n) if factor else ({}, list(xz))
    used = 0
    for x, z in core:
        used |= x | z
    idle = [i for i in range(n) if not (used >> i) & 1 and i not in fixed]
    core_c, n_core = compact_sites(core, n, set(fixed) | set(idle))
    if fixed:
        say("   %d fixed sites (a single-site check is in the group) are split off: sites %s"
            % (len(fixed), " ".join(str(i + 1) for i in sorted(fixed))))
    if idle:
        say("   %d sites that no check touches are left out of the counting" % len(idle))
    r_core = len(core_c)
    if counter is None and r_core:
        counter = GpuCounter()
    ck = None
    if write:
        out_dir = out_dir or DEFAULT_OUT
        os.makedirs(out_dir, exist_ok=True)
        ck = os.path.join(out_dir, stem + ".ckpt.json")
    if r_core:
        pl = counter.plan(r_core, n_core, inner, mid, regs, hist, local)
        say("   counting 2^%d = %d elements on %d sites: %d rows inside each thread (%d in registers), 2^%d threads "
            "per call, 2^%d calls, %s counters" % (r_core, 1 << r_core, n_core, pl["B"], pl["C"], pl["m"], pl["high"],
                                                  "8-bit" if pl["hist"] == "l8" else "16-bit"))
        res = counter.count(core_c, n_core, inner, mid, regs, hist, local, order_seed, checkpoint=ck, fresh=fresh,
                            say=say, max_temp=max_temp, should_stop=should_stop, progress_seconds=progress_seconds)
    else:
        res = {"A": [1] + [0] * n_core, "seconds": 0.0, "seconds_this_run": 0.0, "calls": 0, "elements": 1,
               "plan": None, "resumed_from": 0, "max_temp": None, "pauses": 0, "rest_fraction": 0.0}
    A_core = res["A"]
    A = poly_times_one_plus_x(A_core, len(fixed))
    A = A + [0] * (n + 1 - len(A))
    if len(A) != n + 1:
        raise AssertionError("length of the counts")
    B = macwilliams(A, n, r)
    d, harmful, lightest = distance_from_counts(A, B, n, r)
    total = time.perf_counter() - t_start
    rate = (1 << r_core) / res["seconds"] if res["seconds"] > 0 else None
    out = {
        "program": VERSION, "file": os.path.abspath(path), "sha256": sha, "n": n, "rank": r, "k": k,
        "distance": d, "harmful_at_distance": harmful, "lightest_group_element": lightest,
        "group_elements_below_distance": sum(A[1:d]) if d else None,
        "note_k0": "k = 0: the distance given is the lightest group element" if k == 0 else None,
        "fixed_sites_split_off": [i + 1 for i in sorted(fixed)], "unused_sites_left_out": [i + 1 for i in idle],
        "elements_counted_on_card": 1 << r_core, "sites_counted_on_card": n_core,
        "split": res["plan"], "device": counter.device_name if counter else None,
        "seconds_counting": round(res["seconds"], 3), "seconds_total": round(total + res["seconds"] - res["seconds_this_run"], 3),
        "elements_per_second": rate, "resumed_from_call": res["resumed_from"], "calls": res["calls"],
        "card_max_temp_C": res["max_temp"], "card_pauses": res["pauses"],
        "checks_passed": ["checks commute", "checks independent", "every call returned exactly its number of elements",
                          "counts add up to 2^r with one element of weight 0",
                          "MacWilliams: every B_w a whole number >= A_w, B_0 = 1, total 2^(n+k)"],
        "A": {str(w): A[w] for w in range(n + 1) if A[w]},
        "B": {str(w): str(B[w]) for w in range(n + 1) if B[w]},
    }
    say("   distance %s; harmful strings at the distance: %s; lightest group element: weight %s; %.2f s counting%s"
        % (d, harmful, lightest, res["seconds"], (" (%.2fe9 elements/s)" % (rate / 1e9)) if rate else ""))
    if write:
        with open(os.path.join(out_dir, stem + ".gpu.json"), "w", encoding="ascii", newline="\n") as f:
            json.dump(out, f, indent=1)
        with open(os.path.join(out_dir, "gpu_weights.log"), "a", encoding="ascii", newline="\n") as f:
            f.write("%s %s n=%d r=%d k=%d d=%s harmful_at_d=%s counted=2^%d seconds=%.2f rate=%s max_temp=%s\n"
                    % (time.strftime("%Y-%m-%d %H:%M:%S"), stem, n, r, k, d, harmful, r_core, res["seconds"],
                       ("%.3ge9/s" % (rate / 1e9)) if rate else "-", res["max_temp"]))
    return out


def main():
    ap = argparse.ArgumentParser(description="Exact weight count of a stabilizer group on the graphics card, and the distance.")
    ap.add_argument("file")
    ap.add_argument("--out", default=None, help="folder for the result (default: results next to this program)")
    ap.add_argument("--tag", default=None, help="extra word in the result's file name")
    ap.add_argument("--inner", type=int, default=None, help="rows walked inside each thread (default 14)")
    ap.add_argument("--mid", type=int, default=None, help="rows in the table on the card (default 17)")
    ap.add_argument("--regs", type=int, default=None, help="inner rows kept in registers, 0 to 4 (default 4)")
    ap.add_argument("--hist", choices=["l8", "l16"], default=None, help="8-bit or 16-bit private counters")
    ap.add_argument("--local", type=int, default=None, help="threads per work group")
    ap.add_argument("--order-seed", type=int, default=None, help="shuffle the rows with this seed before splitting")
    ap.add_argument("--no-factor", action="store_true", help="do not split off fixed sites: list the whole group")
    ap.add_argument("--fresh", action="store_true", help="ignore an existing checkpoint")
    ap.add_argument("--max-temp", type=int, default=85, help="pause above this card temperature (default 85 C)")
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args()
    below_normal_priority()
    say = (lambda *x: None) if a.quiet else (lambda *x: print(*x, flush=True))
    try:
        out = analyse_file(a.file, out_dir=a.out, tag=a.tag, inner=a.inner, mid=a.mid, regs=a.regs, hist=a.hist,
                           local=a.local, order_seed=a.order_seed, factor=not a.no_factor, fresh=a.fresh,
                           max_temp=a.max_temp, say=say)
    except CodeError as e:
        print("NOT USABLE: %s" % e)
        return 2
    except KeyboardInterrupt:
        print("stopped; a checkpoint was written, the same command goes on from it")
        return 130
    except ValueError as e:
        print("FAILED: %s" % e)
        return 3
    print("n %d  k %d  distance %s  harmful strings at the distance %s  (%.2f s on the card)"
          % (out["n"], out["k"], out["distance"], out["harmful_at_distance"], out["seconds_counting"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
