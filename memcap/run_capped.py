"""run_capped.py - run a program under a hard memory limit (Windows Job Object).

    python -I run_capped.py --mem-mb 2500 [--threads 4] [--max-procs N] [--wall-sec S]
                            [--on-limit stop|refuse] [--log FILE] -- <program> <args...>

The program is started suspended, put into a new Job Object, and only then let run, so it and
everything it starts (children, grandchildren) share one job-wide limit on committed memory
(JOB_OBJECT_LIMIT_JOB_MEMORY). KILL_ON_JOB_CLOSE makes every process in the job die when this
launcher exits or is killed. Standard library only (ctypes).

Closing line (always printed to stderr, and appended to --log):
    run_capped END peak_mb=... [asked_mb=...] limit_mb=... elapsed_s=... exit=... limit_hit=yes|no
                   processes=... max_process_peak_mb=...
peak_mb is the highest committed memory the job held (exact, from the kernel, when nothing was
refused). When an allocation was refused, the kernel's peak also counts the refused request; it is
then shown as asked_mb, and peak_mb is the commit held at the refusal. See README.md.

Exit code of this launcher: the program's own exit code; 86 if the memory limit was hit;
124 if --wall-sec ran out; 2 if the job could not be set up (the program is then not run).
"""
import argparse
import ctypes
import os
import shutil
import subprocess
import sys
import time
from ctypes import wintypes

if os.name != "nt":
    sys.exit("run_capped: Windows only (uses Job Objects)")

EXIT_MEMCAP = 86
EXIT_WALL = 124
EXIT_SETUP = 2

# Job object constants
JOB_OBJECT_LIMIT_ACTIVE_PROCESS = 0x00000008
JOB_OBJECT_LIMIT_JOB_MEMORY = 0x00000200
JOB_OBJECT_LIMIT_DIE_ON_UNHANDLED_EXCEPTION = 0x00000400
JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE = 0x00002000
JobObjectBasicAccountingInformation = 1
JobObjectAssociateCompletionPortInformation = 7
JobObjectExtendedLimitInformation = 9
JobObjectMemoryUsageInformation = 28
JOB_OBJECT_MSG_ACTIVE_PROCESS_LIMIT = 3
JOB_OBJECT_MSG_ACTIVE_PROCESS_ZERO = 4
JOB_OBJECT_MSG_NEW_PROCESS = 6
JOB_OBJECT_MSG_JOB_MEMORY_LIMIT = 10
CREATE_SUSPENDED = 0x00000004
WAIT_TIMEOUT = 258


class BASIC_LIMIT(ctypes.Structure):
    _fields_ = [("PerProcessUserTimeLimit", ctypes.c_int64),
                ("PerJobUserTimeLimit", ctypes.c_int64),
                ("LimitFlags", wintypes.DWORD),
                ("MinimumWorkingSetSize", ctypes.c_size_t),
                ("MaximumWorkingSetSize", ctypes.c_size_t),
                ("ActiveProcessLimit", wintypes.DWORD),
                ("Affinity", ctypes.c_size_t),
                ("PriorityClass", wintypes.DWORD),
                ("SchedulingClass", wintypes.DWORD)]


class IO_COUNTERS(ctypes.Structure):
    _fields_ = [(n, ctypes.c_uint64) for n in (
        "ReadOperationCount", "WriteOperationCount", "OtherOperationCount",
        "ReadTransferCount", "WriteTransferCount", "OtherTransferCount")]


class EXTENDED_LIMIT(ctypes.Structure):
    _fields_ = [("BasicLimitInformation", BASIC_LIMIT),
                ("IoInfo", IO_COUNTERS),
                ("ProcessMemoryLimit", ctypes.c_size_t),
                ("JobMemoryLimit", ctypes.c_size_t),
                ("PeakProcessMemoryUsed", ctypes.c_size_t),
                ("PeakJobMemoryUsed", ctypes.c_size_t)]


class BASIC_ACCOUNTING(ctypes.Structure):
    _fields_ = [("TotalUserTime", ctypes.c_int64),
                ("TotalKernelTime", ctypes.c_int64),
                ("ThisPeriodTotalUserTime", ctypes.c_int64),
                ("ThisPeriodTotalKernelTime", ctypes.c_int64),
                ("TotalPageFaultCount", wintypes.DWORD),
                ("TotalProcesses", wintypes.DWORD),
                ("ActiveProcesses", wintypes.DWORD),
                ("TotalTerminatedProcesses", wintypes.DWORD)]


class MEMORY_USAGE(ctypes.Structure):  # JobObjectMemoryUsageInformation (28): current and peak commit
    _fields_ = [("JobMemory", ctypes.c_uint64), ("PeakJobMemoryUsed", ctypes.c_uint64)]


class ASSOC_PORT(ctypes.Structure):
    _fields_ = [("CompletionKey", ctypes.c_void_p), ("CompletionPort", wintypes.HANDLE)]


if ctypes.sizeof(ctypes.c_void_p) == 8:
    assert ctypes.sizeof(EXTENDED_LIMIT) == 144, ctypes.sizeof(EXTENDED_LIMIT)

k32 = ctypes.WinDLL("kernel32", use_last_error=True)
ntdll = ctypes.WinDLL("ntdll")

k32.CreateJobObjectW.argtypes = [ctypes.c_void_p, wintypes.LPCWSTR]
k32.CreateJobObjectW.restype = wintypes.HANDLE
k32.SetInformationJobObject.argtypes = [wintypes.HANDLE, ctypes.c_int, ctypes.c_void_p, wintypes.DWORD]
k32.SetInformationJobObject.restype = wintypes.BOOL
k32.QueryInformationJobObject.argtypes = [wintypes.HANDLE, ctypes.c_int, ctypes.c_void_p,
                                          wintypes.DWORD, ctypes.POINTER(wintypes.DWORD)]
k32.QueryInformationJobObject.restype = wintypes.BOOL
k32.AssignProcessToJobObject.argtypes = [wintypes.HANDLE, wintypes.HANDLE]
k32.AssignProcessToJobObject.restype = wintypes.BOOL
k32.TerminateJobObject.argtypes = [wintypes.HANDLE, wintypes.UINT]
k32.TerminateJobObject.restype = wintypes.BOOL
k32.CreateIoCompletionPort.argtypes = [wintypes.HANDLE, wintypes.HANDLE, ctypes.c_size_t, wintypes.DWORD]
k32.CreateIoCompletionPort.restype = wintypes.HANDLE
k32.GetQueuedCompletionStatus.argtypes = [wintypes.HANDLE, ctypes.POINTER(wintypes.DWORD),
                                          ctypes.POINTER(ctypes.c_size_t),
                                          ctypes.POINTER(ctypes.c_void_p), wintypes.DWORD]
k32.GetQueuedCompletionStatus.restype = wintypes.BOOL
k32.CloseHandle.argtypes = [wintypes.HANDLE]
k32.CloseHandle.restype = wintypes.BOOL
ntdll.NtResumeProcess.argtypes = [wintypes.HANDLE]
ntdll.NtResumeProcess.restype = ctypes.c_long

INVALID_HANDLE_VALUE = wintypes.HANDLE(ctypes.c_void_p(-1).value)
MB = 1024 * 1024


def win_error(what):
    err = ctypes.get_last_error()
    return f"{what} failed: {ctypes.FormatError(err).strip()} (Windows error {err})"


class Job:
    def __init__(self, mem_bytes, max_procs=None):
        self.handle = k32.CreateJobObjectW(None, None)
        if not self.handle:
            raise OSError(win_error("CreateJobObject"))
        info = EXTENDED_LIMIT()
        flags = (JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE | JOB_OBJECT_LIMIT_JOB_MEMORY
                 | JOB_OBJECT_LIMIT_DIE_ON_UNHANDLED_EXCEPTION)
        if max_procs:
            flags |= JOB_OBJECT_LIMIT_ACTIVE_PROCESS
            info.BasicLimitInformation.ActiveProcessLimit = int(max_procs)
        info.BasicLimitInformation.LimitFlags = flags
        info.JobMemoryLimit = int(mem_bytes)
        if not k32.SetInformationJobObject(self.handle, JobObjectExtendedLimitInformation,
                                           ctypes.byref(info), ctypes.sizeof(info)):
            raise OSError(win_error("SetInformationJobObject(limits)"))
        self.port = k32.CreateIoCompletionPort(INVALID_HANDLE_VALUE, None, 0, 1)
        if not self.port:
            raise OSError(win_error("CreateIoCompletionPort"))
        assoc = ASSOC_PORT(ctypes.c_void_p(1), self.port)
        if not k32.SetInformationJobObject(self.handle, JobObjectAssociateCompletionPortInformation,
                                           ctypes.byref(assoc), ctypes.sizeof(assoc)):
            raise OSError(win_error("SetInformationJobObject(completion port)"))

    def assign(self, proc_handle):
        if not k32.AssignProcessToJobObject(self.handle, wintypes.HANDLE(proc_handle)):
            raise OSError(win_error("AssignProcessToJobObject"))

    def next_message(self, timeout_ms):
        """Return (message_id, pid) or None on timeout."""
        msg = wintypes.DWORD()
        key = ctypes.c_size_t()
        ov = ctypes.c_void_p()
        ok = k32.GetQueuedCompletionStatus(self.port, ctypes.byref(msg), ctypes.byref(key),
                                           ctypes.byref(ov), int(timeout_ms))
        if not ok:
            return None
        return msg.value, (ov.value or 0)

    def extended(self):
        info = EXTENDED_LIMIT()
        k32.QueryInformationJobObject(self.handle, JobObjectExtendedLimitInformation,
                                      ctypes.byref(info), ctypes.sizeof(info), None)
        return info

    def current_mb(self):
        """Commit the job holds right now, in MB (None if this Windows does not answer)."""
        info = MEMORY_USAGE()
        if not k32.QueryInformationJobObject(self.handle, JobObjectMemoryUsageInformation,
                                             ctypes.byref(info), ctypes.sizeof(info), None):
            return None
        return info.JobMemory / MB

    def accounting(self):
        info = BASIC_ACCOUNTING()
        k32.QueryInformationJobObject(self.handle, JobObjectBasicAccountingInformation,
                                      ctypes.byref(info), ctypes.sizeof(info), None)
        return info

    def terminate(self, code):
        k32.TerminateJobObject(self.handle, code)

    def close(self):
        if self.port:
            k32.CloseHandle(self.port)
            self.port = None
        if self.handle:
            k32.CloseHandle(self.handle)  # KILL_ON_JOB_CLOSE: anything still running dies here
            self.handle = None


def say(text, log):
    print(text, file=sys.stderr, flush=True)
    if log:
        try:
            with open(log, "a", encoding="utf-8") as f:
                f.write(time.strftime("%Y-%m-%d %H:%M:%S ") + text + "\n")
        except OSError as e:
            print(f"run_capped: could not write log {log}: {e}", file=sys.stderr, flush=True)


def fmt_code(code):
    if code is None:
        return "none"
    if code < 0:
        code &= 0xFFFFFFFF
    return f"{code} (0x{code:08X})" if code > 255 else str(code)


def to_process_exit(code):
    code &= 0xFFFFFFFF
    return code - (1 << 32) if code > 0x7FFFFFFF else code


def parse(argv):
    if "--" not in argv:
        print("run_capped: put -- before the program, e.g.\n"
              "  python -I run_capped.py --mem-mb 2500 -- python myjob.py args", file=sys.stderr)
        raise SystemExit(EXIT_SETUP)
    i = argv.index("--")
    opts, cmd = argv[:i], argv[i + 1:]
    p = argparse.ArgumentParser(prog="run_capped.py",
                                description="Run a program inside a Windows Job Object with a hard memory limit.")
    p.add_argument("--mem-mb", type=float, required=True,
                   help="job-wide limit on committed memory, in MB (program + all its children)")
    p.add_argument("--threads", type=int, help="set OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS and CAP_THREADS")
    p.add_argument("--max-procs", type=int, help="most processes alive at once in the job")
    p.add_argument("--wall-sec", type=float, help="stop the whole job after this many seconds")
    p.add_argument("--on-limit", choices=["stop", "refuse"], default="stop",
                   help="stop (default): end the whole job at the first refused allocation; "
                        "refuse: only refuse the allocation and let the program handle it")
    p.add_argument("--log", help="append the start and closing lines to this file")
    a = p.parse_args(opts)
    if not cmd:
        p.error("no program given after --")
    if a.mem_mb <= 0:
        p.error("--mem-mb must be positive")
    return a, cmd


def main(argv=None):
    a, cmd = parse(sys.argv[1:] if argv is None else argv)
    limit_mb = a.mem_mb
    log = a.log
    t0 = time.monotonic()
    state = {"limit_hit": False, "limit_pid": None, "procs_hit": False, "wall": False,
             "interrupted": False, "held_at_refusal": None, "held_sampled": 0.0}

    def held_peak_text(job):
        """Kernel peak is exact when nothing was refused. When an allocation was refused, the
        kernel's peak also counts the refused request, so report what was held (<= limit)."""
        ext = job.extended()
        kernel_peak = ext.PeakJobMemoryUsed / MB
        if not state["limit_hit"]:
            return kernel_peak, f"peak_mb={kernel_peak:.1f}"
        held = max(state["held_at_refusal"] or 0.0, state["held_sampled"])
        held_s = f"{held:.1f}" if held > 0 else f"<={limit_mb:g}"
        return held, f"peak_mb={held_s} asked_mb={kernel_peak:.1f}"

    def closing(code, job=None, note=""):
        peak_s = "peak_mb=0.0"
        proc_peak = 0.0
        total = 0
        if job is not None:
            _, peak_s = held_peak_text(job)
            proc_peak = job.extended().PeakProcessMemoryUsed / MB
            total = job.accounting().TotalProcesses
        el = time.monotonic() - t0
        line = (f"run_capped END {peak_s} limit_mb={limit_mb:g} elapsed_s={el:.2f} "
                f"exit={fmt_code(code)} limit_hit={'yes' if state['limit_hit'] else 'no'} "
                f"processes={total} max_process_peak_mb={proc_peak:.1f}")
        extras = [k for k in ("procs_hit", "wall", "interrupted") if state[k]]
        if extras:
            line += " also=" + ",".join(extras)
        if note:
            line += " note=" + note.replace(" ", "_")
        say(line, log)

    exe = shutil.which(cmd[0]) or cmd[0]
    cmd = [exe] + cmd[1:]
    env = os.environ.copy()
    if a.threads:
        for v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                  "NUMEXPR_NUM_THREADS", "CAP_THREADS"):
            env[v] = str(a.threads)
    env["CAP_MEM_MB"] = f"{limit_mb:g}"

    try:
        job = Job(limit_mb * MB, a.max_procs)
    except OSError as e:
        say(f"run_capped: could not set up the memory limit, program NOT run: {e}", log)
        closing(None, None, "setup_failed")
        return EXIT_SETUP

    say(f"run_capped START limit_mb={limit_mb:g} threads={a.threads or 'unset'} "
        f"max_procs={a.max_procs or 'unset'} on_limit={a.on_limit} cmd={subprocess.list2cmdline(cmd)}", log)
    try:
        proc = subprocess.Popen(cmd, env=env, creationflags=CREATE_SUSPENDED)
    except OSError as e:
        say(f"run_capped: could not start the program: {e}", log)
        closing(None, job, "start_failed")
        job.close()
        return EXIT_SETUP
    try:
        job.assign(int(proc._handle))
    except OSError as e:
        proc.kill()
        proc.wait()
        say(f"run_capped: could not put the program in the job, program NOT run: {e}", log)
        closing(None, job, "assign_failed")
        job.close()
        return EXIT_SETUP
    st = ntdll.NtResumeProcess(int(proc._handle))
    if st != 0:
        proc.kill()
        proc.wait()
        say(f"run_capped: could not resume the program (NTSTATUS 0x{st & 0xFFFFFFFF:08X})", log)
        closing(None, job, "resume_failed")
        job.close()
        return EXIT_SETUP

    def handle(msg):
        mid, pid = msg
        if mid == JOB_OBJECT_MSG_JOB_MEMORY_LIMIT and not state["limit_hit"]:
            state["limit_hit"], state["limit_pid"] = True, pid
            state["held_at_refusal"] = job.current_mb()
            if a.on_limit == "stop":
                job.terminate(EXIT_MEMCAP)
        elif mid == JOB_OBJECT_MSG_ACTIVE_PROCESS_LIMIT:
            state["procs_hit"] = True

    try:
        while proc.poll() is None:
            m = job.next_message(200)
            if m:
                handle(m)
            cur = job.current_mb()
            if cur is not None and cur > state["held_sampled"]:
                state["held_sampled"] = cur
            if a.wall_sec and time.monotonic() - t0 > a.wall_sec and not state["wall"]:
                state["wall"] = True
                job.terminate(EXIT_WALL)
    except KeyboardInterrupt:
        state["interrupted"] = True
        job.terminate(0xC000013A)
    code = proc.wait()
    # Late messages (an allocation refused just before the program exited).
    while True:
        m = job.next_message(30)
        if m is None:
            break
        handle(m)
    # Second signal, from the kernel's own counter: the peak it records includes a refused request,
    # so a peak above the limit means at least one allocation was refused, even if the job message
    # (whose delivery Windows does not guarantee) was lost.
    state["seen_by"] = "job message" if state["limit_hit"] else None
    if not state["limit_hit"] and job.extended().PeakJobMemoryUsed > limit_mb * MB:
        state["limit_hit"], state["seen_by"] = True, "kernel peak above limit"
    note = ""
    left = job.accounting().ActiveProcesses
    if left:
        job.terminate(1)
        note = f"{left} leftover processes stopped"

    if state["limit_hit"]:
        held, _ = held_peak_text(job)
        asked = job.extended().PeakJobMemoryUsed / MB
        if state["seen_by"] != "job message":
            say(f"run_capped: MEMORY LIMIT HIT - an allocation past {limit_mb:g} MB was refused (seen from the "
                f"kernel peak {asked:.1f} MB, the job message was not received, so the job was not stopped "
                f"at that moment; the program ended itself).", log)
        elif a.on_limit == "stop":
            say(f"run_capped: STOPPED AT MEMORY LIMIT - process {state['limit_pid']} asked for memory past "
                f"the {limit_mb:g} MB limit (the job held {held:.1f} MB and asked to reach {asked:.1f} MB); "
                f"the request was refused and the whole job was stopped.", log)
        else:
            say(f"run_capped: MEMORY LIMIT HIT - an allocation past {limit_mb:g} MB was refused "
                f"(process {state['limit_pid']}, job held {held:.1f} MB, asked to reach {asked:.1f} MB); "
                f"the program carried on and ended itself.", log)
    if state["procs_hit"]:
        say(f"run_capped: PROCESS LIMIT HIT - the job tried to run more than {a.max_procs} processes at once.", log)
    if state["wall"]:
        say(f"run_capped: STOPPED AT TIME LIMIT ({a.wall_sec:g} s).", log)
    closing(code, job, note)
    job.close()
    if state["limit_hit"]:
        return EXIT_MEMCAP
    if state["wall"]:
        return EXIT_WALL
    return to_process_exit(code)


if __name__ == "__main__":
    sys.exit(main())
