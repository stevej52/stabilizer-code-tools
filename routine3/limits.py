"""Windows x64. One CPU thread in the numerical kernels. No elevated privileges."""
import ctypes as ct
import os
import sys
import time

START = time.perf_counter()
LIMIT = 2048 * 1024**2
if not __debug__:
    raise RuntimeError("Do not disable checks with -O")
if os.name != "nt" or ct.sizeof(ct.c_void_p) != 8 or sys.version_info < (3, 10):
    raise RuntimeError("Use a 64-bit Python 3.10 or later on Windows")
sys.dont_write_bytecode = True
for var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[var] = "1"

class Basic(ct.Structure):
    _fields_ = [(s, ct.c_uint64) for s in ("procTime", "jobTime")] + [
        ("flags", ct.c_uint32), ("minWs", ct.c_size_t), ("maxWs", ct.c_size_t),
        ("active", ct.c_uint32), ("affinity", ct.c_size_t),
        ("priority", ct.c_uint32), ("schedule", ct.c_uint32)]

class Extended(ct.Structure):
    _fields_ = [("basic", Basic), ("io", ct.c_uint64*6),
                ("processLimit", ct.c_size_t), ("jobLimit", ct.c_size_t),
                ("processPeak", ct.c_size_t), ("jobPeak", ct.c_size_t)]

def require(ok):
    if not ok:
        raise ct.WinError(ct.get_last_error())

assert ct.sizeof(Extended) == 144
kernel = ct.WinDLL("kernel32", use_last_error=True)
kernel.CreateJobObjectW.restype = ct.c_void_p
job = ct.c_void_p(kernel.CreateJobObjectW(None, None))
require(job)
current = ct.c_void_p(-1)
require(kernel.SetPriorityClass(current, 0x4000))
require(kernel.GetPriorityClass(current) == 0x4000)
settings = Extended()
settings.basic.flags = 0x200 | 0x2000  # JOB_MEMORY | KILL_ON_JOB_CLOSE
settings.jobLimit = LIMIT
require(kernel.SetInformationJobObject(job, 9, ct.byref(settings), ct.sizeof(settings)))
require(kernel.AssignProcessToJobObject(job, current))

def usage():
    ext = Extended()
    require(kernel.QueryInformationJobObject(job, 9, ct.byref(ext), ct.sizeof(ext), None))
    assert ext.jobLimit == LIMIT and (ext.basic.flags & 0x200)
    assert kernel.GetPriorityClass(current) == 0x4000
    return dict(elapsed_s=round(time.perf_counter()-START, 4),
                job_peak_MiB=round(ext.jobPeak / 2**20, 3), limit_MiB=LIMIT//2**20,
                priority="BelowNormal", cpu="single-threaded")

if __name__ == "__main__":
    print(usage())
