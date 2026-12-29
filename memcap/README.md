# memcap: run a program under a hard memory limit (Windows)

Why: on 28 December 2026 helper programs went over their stated memory limits three times (6.2 GB,
3.8 GB; a storage bug and a control run), because the limit was only written in their instructions.
The project's working rules were then changed to ask for hard limits inside programs. `run_capped.py` starts the program suspended, puts it in a new Windows Job Object
with a job-wide limit on committed memory, and only then lets it run. The program and everything it
starts (children, grandchildren) share that one limit, and all of them die if the launcher ends or is
killed. When an allocation would pass the limit, Windows refuses it and the launcher at once stops the
whole job and says so. Standard library only (ctypes); Windows only.

## Command

    python -I run_capped.py --mem-mb 2500 [--threads 4] [--max-procs N] [--wall-sec S]
                            [--on-limit stop|refuse] [--log FILE] -- <program> <args...>

- `--mem-mb`: the limit, in MB, for the program and all its children together.
- `--threads N`: sets OMP_NUM_THREADS, MKL_NUM_THREADS, OPENBLAS_NUM_THREADS, NUMEXPR_NUM_THREADS and
  CAP_THREADS to N. CAP_MEM_MB is always set to the limit, so a program can size its own buffers.
- `--max-procs N`: at most N processes alive at once in the job (note: a venv `python.exe` is 2).
- `--wall-sec S`: stop the whole job after S seconds.
- `--on-limit refuse`: only refuse the allocation and let the program handle it (default `stop`).
- `--log FILE`: append the start line, any STOPPED line and the closing line, with the time.
- The program's own output passes straight through; the launcher writes only to stderr.

Exit code of the launcher: the program's own exit code; 86 if the memory limit was hit; 124 if
`--wall-sec` ran out; 2 if the job could not be set up (the program is then not run at all).

## The closing line (always printed, on stderr)

    run_capped END peak_mb=409.7 limit_mb=800 elapsed_s=0.31 exit=7 limit_hit=no processes=2 max_process_peak_mb=408.9
    run_capped END peak_mb=459.5 asked_mb=509.6 limit_mb=500 elapsed_s=0.20 exit=86 limit_hit=yes processes=2 ...

- `peak_mb`: the most committed memory the whole job held. When nothing was refused this is the
  kernel's own peak counter (PeakJobMemoryUsed): exact, not sampled.
- `asked_mb` (only when the limit was hit): the kernel's peak counter also counts the refused request,
  so it can read far above the limit (one 3000 MB request under a 400 MB limit read 3014 MB) although
  that memory was never granted. `peak_mb` is then the commit held at the moment of the refusal (the
  job never holds more than the limit).
- `exit`: the program's exit code (86 when the launcher stopped it). `limit_hit`: yes or no.
- `processes`: how many processes ran in the job in all; `max_process_peak_mb`: the largest single one
  (shows the limit is on the sum, not per process).
- Before it, `run_capped: STOPPED AT MEMORY LIMIT - ...` when the job was stopped for memory.

## What it cannot catch

- It limits **committed** memory (private bytes), not RAM in use. Memory that is committed but never
  written still counts (400 MB of `np.zeros` counted as 400 MB), so give programs that commit ahead
  some headroom. Python and numpy themselves add about 10 to 50 MB.
- Not counted: the file cache (writing a 1 GB file under a 200 MB limit used 10 to 13 MB), files
  mapped into memory (`np.memmap`), GPU memory on the graphics card, kernel memory, and the
  launcher itself (it is outside the job).
- Not covered: work started outside the job by other means: Windows services, the Task Scheduler,
  WMI, programs that hand work to an already-running app (COM, Excel, a browser), WSL or Docker
  (they run in their own virtual machine), and anything run on another machine (for example over ssh).
  Programs cannot break away from the job on their own (breakaway is not allowed).
- Thread counts are only asked for through the variables above; a program can ignore them.
- Windows does not promise to deliver the limit message. If it were lost, the launcher still sees
  the hit afterwards (the kernel peak is then above the limit) and reports it, but the job would not
  have been stopped at that moment. In tests it arrived 20 times in 20.
- Shared memory backed by the page file, CUDA pinned memory and very small limits (under about
  20 MB) were not tested.

## Tests

    python -I tests\run_tests.py      (about 30 s; every case is itself capped at 900 MB or less)

Results of the last run are written to `tests\last_results.txt` (18 of 18 passed on 28 December 2026;
the run for this release is described in the main README). The test of the C# writer needs the .NET
Framework compiler `csc.exe` (part of Windows); without it that one test reports a failure.
Set `MEMCAP_VENV_PY` to an interpreter that has numpy: two tests allocate with numpy.
