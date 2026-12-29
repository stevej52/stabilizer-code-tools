# Tools for checking and screening qubit stabilizer codes

**Publisher:** Steven Joseph Johnson  
**Version:** 1.0.0, 29 December 2026  
**Licence:** MIT ([LICENSE](LICENSE))

## What this is

The programs used from 24 to 29 December 2026 in a computer search for qubit stabilizer codes `[[n,k,d]]`: exact
distance programs, a screen that asks whether a candidate already follows from a known code by the routine steps,
an engine that lists the lengths a long code can be shortened to, an exact evaluation of a Gilbert-Varshamov-type
existence bound, a memory-capped launcher for Windows, and the programs that re-checked every matrix before
release. They are published so that others can re-run the checks behind the related releases, or reuse the
programs.

**Credit.** Steven Joseph Johnson publishes this and directed the work. The ideas, constructions, programs,
computations and writing were done almost entirely by AI systems: Anthropic's Claude, OpenAI's Codex and Google's
Gemini. Who wrote each tool, where the record shows it, is given in the table below. Earlier published work and the data
of others are listed under [Methods and data of others](#methods-and-data-of-others). This repository holds no
codes, so it has no `verify.py`; each code release carries its own checking program.

Related releases (same publisher): [new-qubit-stabilizer-codes](https://github.com/stevej52/new-qubit-stabilizer-codes),
[distance-four-stabilizer-codes](https://github.com/stevej52/distance-four-stabilizer-codes),
[possibly-new-qubit-stabilizer-codes](https://github.com/stevej52/possibly-new-qubit-stabilizer-codes),
[derived-qubit-stabilizer-codes](https://github.com/stevej52/derived-qubit-stabilizer-codes),
[qubit-stabilizer-code-map](https://github.com/stevej52/qubit-stabilizer-code-map),
[qubit-code-table-existence-bounds](https://github.com/stevej52/qubit-code-table-existence-bounds),
[stabilizer-code-search-open-problems](https://github.com/stevej52/stabilizer-code-search-open-problems).

## The tools

All matrix files use one check (stabilizer generator) per line, written with the letters `I`, `X`, `Y`, `Z`.

| Folder | What it does | Written by (as the record shows) | Runs from this repository? |
|---|---|---|---|
| [`distance/`](distance) | `check_code.py`: exact distance by two separate methods (matching halves of a logical operator by their syndromes, in `qdist.py`; and plain counting up to a budget), with an optional comparison against a table of bounds you supply. `far_distance.py` with `far_enum.cs`: proves "no logical operator of weight <= t" for long codes of high distance, where the first program runs out of memory, and lists the operators at the distance. | Anthropic's Claude, 24 to 26 December 2026 (model version not recorded in the files) | yes (Python 3.8+; `far_enum.cs` needs the .NET Framework C# compiler, part of Windows) |
| [`routine3/`](routine3) | ROUTINE3: for a candidate matrix and `n k d`, the map lookup and the three routine tests (shortening, added checks, Construction X with one or two restored sites) against a catalog of known parents. See [`routine3/USAGE.md`](routine3/USAGE.md). | OpenAI's Codex, 28 December 2026; the `vendor/` parts come from four earlier Codex jobs of the same day | **no**: needs the parent catalog, vendored data and compiled helpers, which are not included (Limits) |
| [`map-engine/`](map-engine) | The shortening engine of the map: for a long parent code, its puncture space (Rains), every length <= 256 it can be cut to and the true rank of each cut (`mapeng.cpp`, driver `maprun.py`); `parents.py` rebuilds public parents from their published recipes (cyclic GF(4) codes, Construction X); `families.py` lists standard BCH families; `gf4_linear.py` tests GF(4)-linearity. | a Claude helper, 28 December 2026 (model not recorded) | partly: the Python parts yes; `mapeng.cpp` needs a C++17 compiler (it was built and run on a Linux server) |
| [`gv-engine/`](gv-engine) | Exact finite evaluation of the improved Gilbert-Varshamov-type bound of Yuan and Zhu (arXiv:2611.16447, section 4) and of the plain quantum GV bound, for every cell of the qubit table up to n = 256 (`yz_bound.py`, `engine.py`, `table_raise.py`), with tests and controls; and the published finite bounds of Feng-Ma, Yuan-Zhu Theorem A.1, KKKS Lemma 30 and Jin-Xing, carried by CRSS Theorem 6 (`published.py`, `add_published.py`, `test_published.py`, added in this version by Claude Opus 5.5 helpers). The data it produced are in [qubit-code-table-existence-bounds](https://github.com/stevej52/qubit-code-table-existence-bounds). | a Claude Opus 5.5 helper, 28 December 2026; the "mode A" and "mode B" formulas follow an earlier reading of the paper by OpenAI's Codex | yes (Python 3.8+, standard library) |
| [`memcap/`](memcap) | `run_capped.py`: runs any program, with all its child processes, under one hard limit on committed memory (a Windows Job Object), and reports the exact peak. | a Claude Opus 5.5 helper, 28 December 2026 | yes (Windows, Python 3.8+, standard library) |
| [`verify-work/`](verify-work) | The pre-release re-check of every matrix: `prep.py` (tests a file and writes the tables), `mitm.c` and `mitmg.c` (meet-in-the-middle proof that no logical operator of weight <= a + b exists, two orders), `witcheck.py` (independent test of one claimed logical operator), `build.py` (builds derived matrices by the one-step rules), `gpu_all.py` with `gpu/gpu_weights.py` and `gpu/weights_kernel.cl` (exact distance from the full weight count of the stabilizer group, on a graphics card through OpenCL), `run_jobs.py` and `run_jobs2.py` (restartable job runners for a Linux server). | a Claude helper, 26 December (`gpu_weights.py`) and 28 to 29 December 2026 (the rest); model not recorded in the files | yes, except `mitm.c` and `mitmg.c`, which need a C compiler with OpenMP (they were run on a Linux server with gcc) |

## How to build the compiled parts

- `distance/far_enum.cs` (Windows): `C:\Windows\Microsoft.NET\Framework64\v4.0.30319\csc.exe /nologo /optimize+ /unsafe /platform:x64 far_enum.cs`
  in the `distance` folder; `far_distance.py` looks for `far_enum.exe` next to itself.
- `verify-work/mitm.c`, `mitmg.c` (Linux, gcc with OpenMP), for example `gcc -O3 -fopenmp -DW1=1 -o mitmg1 mitmg.c`.
  `W1` is the number of 64-bit words of the syndrome key, so it must be at least (number of checks)/64 rounded up:
  `-DW1=2` (`mitmg2`) for 65 to 128 checks, and so on. The exact compiler flags of the original runs were not
  recorded. The programs read the tables written by `prep.py`.
- `map-engine/mapeng.cpp`: `g++ -O3 -std=c++17 -o mapeng mapeng.cpp`; `maprun.py` expects `mapeng` next to itself.
- `verify-work/gpu/gpu_weights.py` needs Python with `numpy` and `pyopencl` (tested with numpy 2.5.5 and pyopencl
  2026.1.5) and an OpenCL driver for the graphics card.
- `routine3/`: see [`routine3/USAGE.md`](routine3/USAGE.md) (Microsoft C++ compiler, x64).

## Quick use

```
python -B -I distance/check_code.py mycode.txt                       # exact distance, two methods
python -B -I -u distance/far_distance.py mycode.txt --upto 7 --witness <weight-8 string>
python -I memcap/run_capped.py --mem-mb 2500 -- python -I -B distance/check_code.py mycode.txt
python -I -B verify-work/prep.py mycode.txt tables.bin && ./mitmg1 tables.bin 4 4 16   # no logical of weight <= 8
python -I -B verify-work/witcheck.py mycode.txt <string>             # is this string a logical operator?
```

Words used: a **logical operator** (the programs call it a "harmful string") is a Pauli string that commutes with
every check and is not a product of checks; the distance is the least weight of one. For `k = 0` the distance is the
least weight of a non-identity product of checks, and the logical-operator tests do not apply.

## How it was tested

**Before this release (from the project's records).**
- `distance/check_code.py`: on 24 December 2026, 400 random codes and 1,358 more against full enumeration, the 26
  codes printed on the codetables.de site, 23 codes from a public GitHub repository and 7 files of the search; no
  disagreement. Method 1 proves distance 7 at 100 qubits in about 4 seconds with up to half a gigabyte.
- `distance/far_distance.py`: on 26 December 2026, 1,207 runs on 14 small codes against a full count, 0
  mismatches; the counts at weight 6 of a 26-qubit code (1,696) and at weight 3 of the table's [[125,113,3]] (106);
  joined long codes with known answers; 11 codes against `check_code.py`. Laptop times: [[74,30,10]] 17 s,
  [[65,5,15]] 2 minutes, [[79,15,14]] 14 minutes.
- `routine3/`: eight controls, 12 unit tests and a read-back of 49 child files; see
  [`routine3/USAGE.md`](routine3/USAGE.md).
- `gv-engine/`: exhaustive counts on small cases (`test_small.py`), float against exact evaluation
  (`test_engine.py`), and controls against the table (no claimed code ever exceeded a table upper bound).
- `memcap/`: 18 of 18 tests passed on 28 December 2026.
- `verify-work/gpu/gpu_weights.py`: its own test suite (all parts passed, 26 December 2026; the suite reads
  project files and is not included).

**After cleaning, for this release** (29 December 2026, on the publisher's laptop, Windows, Python 3.12; every
command run through `memcap/run_capped.py --mem-mb 2500`, in a scratch copy of this repository; the five test
codes were the [[5,1,3]] code, Steane's [[7,1,3]] code and the [[31,10,7]], [[32,9,8]] and [[48,29,6]] files of
[new-qubit-stabilizer-codes](https://github.com/stevej52/new-qubit-stabilizer-codes)):

| Tool | Command | Result | Time, peak memory |
|---|---|---|---|
| memcap | `python -I -B tests/run_tests.py` | 18 of 18 passed | 18.5 s; see note 1 |
| distance | `check_code.py` on the five test codes | distances 3, 3, 7, 8, 6; the two methods agree on the two small codes and are consistent on the three larger ones (method 2 stops at its budget below the distance); 30 and 21 logical operators of weight 3 for [[5,1,3]] and [[7,1,3]] | 113 s, 241 MB |
| distance | `far_distance.py code_32_9_8.txt --upto 7 --witness <stored weight-8 witness>` (after building `far_enum.exe` with `csc`) | no logical operator of weight <= 7, witness of weight 8: distance exactly 8 | under 1 s, 40 MB |
| gv-engine | `test_small.py` | all small checks passed; output identical to the record's | 0.7 s, 9 MB |
| gv-engine | `test_engine.py` | output identical to the record's apart from one timing figure | 3.0 s, 10 MB |
| gv-engine | `test_published.py` (added in this version) | the two Feng-Ma programs agree at all 16,129 cells in range; KKKS Lemma 31 gives the nonexistent `[[3,1,2]]`; Theorem A.1 at `k = 0` equals the self-dual count; carrying checks pass | 0.6 s, 24 MB |
| gv-engine | `run_cases.py` (nine reference cases) | output identical to the record's apart from timing figures | 158 s, 99 MB |
| gv-engine | `controls.py 36 36 44 52 64` with `TABLE_CSV` set to the map's table copy | 4,814 claims checked, 0 above the table's upper bound, 0 above its lower bound | 16 s, 14 MB |
| map-engine | `parents.py pout qarena455 qarena342 bch255_231` | rebuilt [[455,431]], [[342,320]] and [[255,231]] check matrices, byte for byte the same (SHA-256) as the engine's stored files | under 1 s, 7 MB |
| map-engine | `families.py fam.csv`; `gf4_linear.py` on [[5,1,3]] and [[7,1,3]] | 50 family members listed; both codes reported GF(4)-linear | under 1 s each |
| verify-work | `prep.py code_32_9_8.txt`; `witcheck.py` on its weight-8 witness | n 32, rank 23, k 9, no anticommuting pair; the witness commutes with all checks, is not in their span: a logical operator of weight 8 | under 1 s each |
| verify-work | `gpu/gpu_weights.py code_32_9_8.txt` (laptop graphics card) | distance 8, 10,788 logical operators of weight 8 (the same count as in the release's `codes.csv`) | 2.8 s, 761 MB |

Note 1: the memcap suite asks, in one test, for a single 3,000 MB allocation. Inside the outer 2,500 MB cap that
request was refused by the outer job as well, so the outer launcher reported `limit_hit=yes` (peak held 488 MB);
the suite itself passed all 18 tests.

Not run for this release, and why: `routine3/` (catalog, vendored data and compiled helpers are not included, and
no Microsoft C++ compiler is installed on the laptop; an attempt stops at loading `compute.dll`); `mitm.c` and
`mitmg.c` and `mapeng.cpp` (no C or C++ compiler on the laptop; they ran on a Linux server during the work);
`table_raise.py`, `gv_all.py` and `live_check.py` (long runs or a network request; their outputs are published in
the existence-bounds release); `build.py` and `gpu_all.py` (drivers for the release inventory, which is not part
of this repository).

## Methods and data of others

The programs implement published methods and read public data. None of these is the work of this project.

- A. R. Calderbank, E. M. Rains, P. W. Shor and N. J. A. Sloane, *Quantum error correction via codes over GF(4)*,
  IEEE Trans. Inf. Theory 44 (1998), [arXiv:quant-ph/9608006](https://arxiv.org/abs/quant-ph/9608006): the GF(4)
  form of stabilizer codes, and Theorems 6 and 7 (the standard rules that give further codes from one or two known
  codes). Used by `routine3/`, `verify-work/build.py`, `map-engine/gf4_linear.py` and `map-engine/maprun.py`.
- E. M. Rains (1999): the puncture code, which decides the lengths a code can be shortened to (`map-engine/`,
  `routine3/`).
- Construction X for quantum codes: P. Lisonek and V. Singh, *Quantum codes from nearly self-orthogonal quaternary
  linear codes*, Des. Codes Cryptogr. 73 (2014), 417-424; and M. F. Ezerman et al.,
  [arXiv:2405.15057](https://arxiv.org/abs/2405.15057), Theorem III.4. Used by `routine3/` and
  `map-engine/parents.py`.
- The tables of best known qubit codes maintained by M. Grassl at [codetables.de](https://www.codetables.de/): the
  comparison values, and many of the public parent matrices from which ROUTINE3's catalog is rebuilt (not included).
- Marin Girard's snapshot of codetables.de taken 4 November 2026 (`comparison/codetables-2026-11-04.csv` in his
  repository [MarinAndreGirard/qubit-stabilizer-codes-2026](https://github.com/MarinAndreGirard/qubit-stabilizer-codes-2026),
  which accompanies [arXiv:2611.08744](https://arxiv.org/abs/2611.08744) and is MIT for code and CC BY 4.0 for his
  own codes and data; the snapshot itself is Markus Grassl's published data and is not covered by those licences):
  the table copy that
  `gv-engine/controls.py`, `table_raise.py` and `calib.py` read through `TABLE_CSV`, and `live_check.py` through
  `TABLE_COPY_CSV` (not included). Single cell values from it are quoted as cited facts.
- The QArena code-table submissions [#17](https://qarena.ai/b/codetable/s/17) (the cyclic `[[455,431,5]]` parent)
  and [#18](https://qarena.ai/b/codetable/s/18) (the Construction X `[[342,320,5]]` parent), whose recipes
  `map-engine/parents.py` rebuilds as `qarena455` and `qarena342`; its third parent, `bch255_231`, is the standard
  narrow-sense BCH code `[255,243,5]` over GF(4).
- The controls of ROUTINE3 (`routine3/USAGE.md`): Eugene Volokitin's `[[164,144,5]]`
  ([jeckside/qubit-stabilizer-code-records](https://github.com/jeckside/qubit-stabilizer-code-records)) and Keven
  Crick's `[[255,233,5]]` ([Keven-Crick/binary-qec-code-trio](https://github.com/Keven-Crick/binary-qec-code-trio)).
  Their files are not included.
- The existence bounds evaluated by `gv-engine/`. The first version evaluated the plain quantum GV union bound and
  the improved Gilbert-Varshamov-type bound of Yuan and Zhu, [arXiv:2611.16447](https://arxiv.org/abs/2611.16447),
  section 4. Added in this version (`published.py`, `add_published.py`, `test_published.py`, written by two
  independent Claude Opus 5.5 helpers and merged by Claude Opus 5.5), the published finite bounds:
  - K. Feng and Z. Ma, IEEE Trans. Inf. Theory 50 (2004), Theorem 1.4 (original not read, paywalled; used as restated
    by Galindo and Hernando, arXiv:1403.4060, by Yuan and Zhu, arXiv:2601.18590, Lemma 2.4, and by Aswanth and
    Kashyap, arXiv:2610.14192), and its `n` odd, `k = 1` case (one restatement only);
  - Yuan and Zhu, [arXiv:2601.18590](https://arxiv.org/abs/2601.18590), Theorem A.1;
  - Ketkar, Klappenecker, Kumar and Sarvepalli (2006, arXiv:quant-ph/0508070), Lemma 30. Their Lemma 31 is evaluated
    but not used: read with `k >= 1` it gives `[[3,1,2]]`, which does not exist;
  - Jin and Xing (ISIT 2011, arXiv:1308.3578), Corollary 4.3.

  Each is carried to neighbouring cells by CRSS 1998 Theorem 6. The results are in
  [qubit-code-table-existence-bounds](https://github.com/stevej52/qubit-code-table-existence-bounds).

## Limits

- **ROUTINE3 is published as source only.** Its parent catalog (`catalog.json`, 1,689 check spaces) and the data
  files of the vendored jobs hold matrices copied from public sources whose files carry no licence, above all the
  table of best-known codes at codetables.de; they are not redistributed. `routine3/USAGE.md` says how to rebuild
  them from the public sources. Its verdicts are only as complete as that catalog: "proved absent" is never a
  general impossibility proof. Some proof-replay scripts in `routine3/vendor/` call helpers whose sources were not
  in the program's folder and are not included.
- **Removed from the programs for this release:** hard-coded folder names of the authors' machines (replaced by
  command-line arguments, environment variables or paths relative to the program), and machine and user names in
  comments. Nothing else in the logic was changed. `check_code.py` no longer has a built-in table; pass `--site`
  and `--adjusted` to compare with one. The vendored proof-replay files keep the relative folder layout of the
  original jobs (for example `2026-12-26/quantum-wave` and `../CAND6/`) and will not run as is.
- **Platforms.** `memcap/` and `routine3/` are Windows-only (Job Objects). The distance programs were run on
  Windows and Linux. `far_enum.exe` and the compiled helpers are not shipped; build them yourself.
- **What a run proves.** `check_code.py` method 1, `far_distance.py`, `mitm.c`/`mitmg.c` and `gpu_weights.py` are
  exact, but a program can have a fault: for a result that matters, use two of them, or a second seed or plan.
  Counts of logical operators are counts of Pauli strings, not of classes.
- **No guarantee.** The software is provided "as is" (see the licence). Corrections are welcome through the
  repository's issues.

## Files

| File | What it is |
|---|---|
| `distance/`, `routine3/`, `map-engine/`, `gv-engine/`, `memcap/`, `verify-work/` | the tools (above) |
| `LICENSE` | MIT licence |
| `SHA256SUMS.txt` | SHA-256 of every file in this release except itself (`sha256sum -c SHA256SUMS.txt`) |
| `CITATION.cff` | how to cite |

## How to cite

Steven Joseph Johnson, *Tools for checking and screening qubit stabilizer codes*, version 1.0.0, 29 December 2026.
https://github.com/stevej52/stabilizer-code-tools (tag `v1.0.0`).
