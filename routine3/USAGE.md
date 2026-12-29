# ROUTINE3: the three routine tests for a candidate qubit code

Written by OpenAI's Codex on 28 December 2026 for the code search described in the main README. This copy is
the program source only. **It does not run from this repository as it stands**: it needs the parent catalog,
the vendored data files and the compiled helpers listed below, none of which are included (see the main README,
"Limits").

## What it does

Given a check matrix (one Pauli string of `I X Y Z` per line, exactly n letters; rank must be n - k) and the
claimed `n k d`, it asks whether a code with these parameters already follows from a known code, in this order,
and stops at the first hit:

1. **map**: the map of best-known values (a `MAP.csv` file; folder given by `--map` or the environment variable
   `ROUTINE3_MAP_DIR`), at (n, k) and the places one standard step away;
2. **cut**: shortening (Rains's puncture-code rule) of every longer parent in the catalog with D >= d and
   N - K <= n - k;
3. **add**: added checks, from same-length parents with one to three more logical qubits;
4. **x**: quantum Construction X: delete N - n + e sites of a parent and restore e = 1 or 2.

Each step answers **reached** (with the route and a child matrix), **proved absent** (within the stated catalog,
route and budget only; not a general impossibility proof) or **undecided** (a missing matrix, an incomplete
weight list, a failed trial or a time-out never counts as absence).

## Command

    set ROUTINE3_PYTHON=<path to a 64-bit Python 3.10 or later>
    routine3.cmd <matrix file> n k d [--step map|cut|add|x] [--all] [--recheck] [--seconds S] [--map MAP.csv] [--name RUN]

- `--all` keeps testing after a hit; `--recheck` recomputes stored quadratic halves and label exclusions.
- The default budget is 480 seconds per candidate (at most 540). The program puts itself in a Windows Job Object
  with a hard 2,048 MiB limit (`limits.py`) and runs at below-normal priority, one thread in the numerical kernels.
- Each run writes its own folder under `runs/`: `summary.json` (input digest, rank, each step, first hit, seconds,
  peak memory), `routes.csv` (one row per route considered) and, for a hit, the child matrix with a receipt.
- Exit code 0: a screen finished (read `summary.json` for the verdict, which may be "undecided"); 2: bad input or an
  evidence error; anything else: no clearance.

## What must be supplied before it runs

- `catalog.json`: the merged parent catalog (1,689 distinct check spaces in the run of 28 December 2026). It is
  built by `index_parents.py` from the parent lists of four earlier jobs (`vendor/MAP2-COVER2/PARENTS.csv` with its
  matrices, weight lists and distance files; `vendor/MAP2-ONECHECK`; `vendor/MAP2-CONX/parents.json`; the map
  engine's six rebuilt parents). Those lists hold matrices taken from public sources whose files carry no licence
  (above all the table of best-known codes at codetables.de), so they are not redistributed here. To rebuild:
  fetch each parent from its public source, write it as one Pauli string per line, list it in the CSV layout that
  `index_parents.py` reads (parent id, n, k, d, matrix file, SHA-256, rank, weight file, distance file), then run
  `python -I -B index_parents.py`.
- The compiled helpers (Microsoft C++ compiler, x64, `cl /LD /O2 /std:c++17`): `vendor/MAP2-COVER2/compute.cpp`,
  `radius.cpp`, `shortlow.cpp` (to `.dll`), `vendor/MAP2-ONECHECK/bounded_join.cpp` (`compile.cmd`), `join.cpp`,
  `labelcheck.cpp` (to `.exe`), `vendor/MAP2-CONX/cover6.cpp` (to `.exe`), and `point_count.cpp`, `gray_check.cpp`
  (`build_points.cmd`). Some proof-replay scripts in `vendor/` call further helpers whose sources were not in the
  program's folder (`minimum.exe`, `moments.exe`, `quartics.exe`, `derivative.exe`, `seven.exe`, `comm.exe`,
  `select.exe`, `states.dll`); those replays cannot be repeated from this repository.
- `MAP.csv`, edition 2 of the map (the map dataset is released separately as
  [qubit-stabilizer-code-map](https://github.com/stevej52/qubit-stabilizer-code-map)).

## How it was tested (on the desktop where it was written, 28 December 2026)

Eight controls, each run in a fresh process with all four steps (`controls.py`): Volokitin's [[164,144,5]] cut to
133/113/5 and one added check to 133/112/5 (1.34 s, 89.6 MiB); Crick's [[255,233,5]] cut to 173/151/5 (2.34 s);
the table's [[256,222,7]] to 221/185/7 by Construction X with one or two restored sites (35.04 s, 401.8 MiB); the
printed [[125,113,3]] plus one check to 125/112/4 (5.67 s); and the four held codes 118/58/12, 126/82/9, 75/43/8
and 218/176/8, each "proved absent" at the map step and on 91 of the 96 routes (all 28 shortening and all 56
Construction X routes; 7 of 12 added-check routes), with five added-check routes left undecided. The full suite
took 98.49 s with a peak of 416.85 MiB. `tests.py` passed 12 tests (exhaustive five-qubit comparisons, missing and
unclear evidence, time-out behaviour, a partial weight list, a stronger child and a negative added-check control);
`readback.py --distance` passed all 49 child files of the positive controls. These figures are from the author
program's own report; they were not rerun for this release.
