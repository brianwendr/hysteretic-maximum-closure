# Replication Package (Online Resource 1)

## Article identification

- **Title:** *Hysteretic Maximum-Closure Dynamics with Switching Costs: Single-Envelope Paths, Canonical Selectors, and Exact Breakpoints*
- **Journal:** *Journal of Applied Mathematics and Computing*
- **Author:** Yen-Chun Wen
- **Affiliation:** Department of Finance & Cooperative Management, National Taipei University, New Taipei City, Taiwan
- **Email:** brianwen@mail.ntpu.edu.tw

## Purpose and contents

This package reproduces the article's computational study. The main experiment requires no third-party Python package; the independent PBFS audit uses the pinned upstream implementation described below.

- `optimal_closure_experiment.py` implements deterministic instance generation, exhaustive order and sampling-invariance checks, least/greatest residual-cut conventions, successive- and single-envelope paths, rational certificate generation, uniform-grid comparisons, public dependency-graph extraction, and scalability experiments.
- `optimal_closure_results.json` is the archived output used in the article's computational tables. Structural results and objective values are deterministic. Timing fields record the reported run and can vary with hardware and system load.
- `cpython_stdlib_import_dag.json` is the SCC-condensed prerequisite DAG used for the public-topology benchmark. It was derived by parsing import statements in the Python 3.12.13 standard-library Python sources, excluding tests and third-party packages. The underlying sources and documentation are released under the Python Software Foundation License Version 2; provenance and construction metadata are embedded in the JSON.
- `pbfs_crosscheck.py` maps the seeded fixed-incumbent envelopes to source--sink-monotone parametric-cut instances, obtains the official PBFS source at a pinned commit, compiles the shared C++ runner, and archives correctness and timing comparisons.
- `pbfs_runner.cpp` runs PBFS and contraction-based DS[IBFS] through the same upstream graph representation, compiler, flags, parameter interval, and tie implementation.
- `pbfs_crosscheck_results.json` contains the archived 42-leg PBFS/DS comparison used in Table 8.

## Requirements and reproduction

- Python 3.12 or later
- Python standard library only

Run from this directory:

```bash
python optimal_closure_experiment.py
```

The script prints the complete result object and rewrites `optimal_closure_results.json` in the same directory. Run it in a writable copy of this folder if the submission archive itself is being retained as the reference copy.

The independent PBFS audit additionally requires `git`, `g++` with C++23 support, and network access for the first retrieval of the MIT-licensed upstream repository. It pins commit `38645f4051a5c6967a139f34247eac7e7f47e1eb`. Run:

```bash
python pbfs_crosscheck.py --repetitions 5
```

The adapter performs one untimed warm-up and five timed repetitions per algorithm and leg. It writes `pbfs_crosscheck_results.json`. A finite prerequisite capacity of `10000000` is used instead of the upstream infinity sentinel; this exceeds the finite-cut bound of every generated instance and preserves the closure reduction while remaining compatible with parametric residual updates.

## Mapping to the article

- `optimal_closure_results.json` supplies the archived values and audit totals reported in Tables 3–7, together with the full exact-certificate and repair records retained in Online Resource 1.
- `pbfs_crosscheck_results.json` supplies the independent backend results reported in Table 8.
- `cpython_stdlib_import_dag.json` supplies the SCC-condensed public-source topology used in Section 5.5.

The main article cites this archive as Online Resource 1 and describes its contents in the Supplementary information, Data availability, and Code availability statements.

## Reported verification totals

- Universal-absorption characterization witness: strict triangle gap `1`; absorption failure verified.
- Exhaustive tests: 352,044 ordered-input comparisons, 17,752 sampling-invariance checks, 11,640 idempotence checks, and 11,640 extreme-cut checks; zero violations.
- Tie stress: 6,858 optimization cases, including 1,953 nonunique cases and 13,716 extreme-cut checks; zero violations.
- Breakpoint envelopes: 60 envelopes, 244 events, 548 minimum-cut calls, and 6,060 off-breakpoint comparisons; zero violations.
- Single-envelope equivalence: 120 complete event-sequence comparisons and 960 direct-versus-stepwise retained-pressure checks; zero violations.
- Exact rational audit: 10 six-component events plus 336 events from 20 seeded rational instances; zero violations.
- Event-path benchmark: 18 monotone legs across sizes 50, 100, and 250. All 866 events match the successive-envelope construction; the single-envelope method uses 89.5–97.9% fewer static cuts.
- Independent PBFS audit: 1,826 component breakpoints on the 18 validation legs agree with the recursive single-envelope results; maximum absolute error `5.99e-13`, with zero component or event-count mismatch.
- Common-C++ backend comparison: PBFS and DS[IBFS] agree on every component and event count over 42 legs through 10,000 nodes; maximum raw difference `1.36e-8`. PBFS is 3.65–4.23 times faster by median size.
- Public topology: 24 CPython dependency subgraphs with zero event-sequence mismatches.
- Static scalability: instances through 10,000 nodes.

## Deterministic seeds

- Exhaustive study: 910000–910039.
- Integer tie-stress study: 1210000–1210039.
- Breakpoint-envelope study: 1510000–1510029.
- Single-envelope equivalence: 1710000–1710029.
- Rational certificate family: 2110000–2110019.
- Event-path benchmark: for size `n` and replicate `g` in `{0,1,2}`, seed `1810000 + 1000*n + g`.
- PBFS validation uses the event-path seeds. Its larger performance family uses seed `2410000 + 1000*n + g` for `n` in `{1000,2500,5000,10000}`.
- Scalability study: for size `n` and replicate `g`, seed `730000 + 1000*n + g`; five replicates are used through 1,000 nodes and three thereafter.

Component masks in the JSON use zero-based bits: article component 1 is bit 0, component 2 is bit 1, and so on.

## SHA-256 checksums

- `optimal_closure_experiment.py`: `dc1135d17c671c0e203733c37d69116a7e78393edcd5569dc4568e9963e198e9`
- `optimal_closure_results.json`: `2963b24f755cdf3476a21a79b64e5ad8f77ca34cd8ae81ac1d34644e170b770f`
- `cpython_stdlib_import_dag.json`: `4e67a175a490bdb1d83d3e2a1cbd9a3a4c08d0dbaf7c4aff040d96939be6b88b`
- `pbfs_crosscheck.py`: `b2cf1c7be80c90d58a3815309abbf9debfd9aa15e8b00d6aac28f8e797b1b069`
- `pbfs_runner.cpp`: `4753f1d4b7c3975596326541bd83f7bc597d7b42c054692d03aa80f3261750a8`
- `pbfs_crosscheck_results.json`: `78dd8105eb92891fb59fc7b3cf1bb94ebecafe19dc01c8a4551047b0c1550a12`

## Provenance and licensing notes

The package does not redistribute the upstream PBFS source. `pbfs_crosscheck.py` retrieves the pinned MIT-licensed commit identified above and compiles it with the included adapter. The public dependency DAG is a derived topology from CPython 3.12.13 standard-library sources released under the Python Software Foundation License Version 2; the JSON records the source version and construction metadata. The remaining scripts and archived outputs are supplied by the author for verification of the article.
