## 9. An analysis the size of the 2017 paper (an estimate, not a measurement)

The 2017 paper estimated the burden of 168 conditions, in 10 imputed data sets, for two grade ranges: 3,360
analyses of all 5,522 survivors, each with its bootstrap. The diagnosis groups repeat this on parts of the same
cohort, which roughly doubles the work.

| | Per analysis, measured on the 21 SJLIFE test tasks (1,000 replicates) | 3,360 analyses | With the diagnosis groups (about twice) |
|---|---|---|---|
| R base case | 107 s | about 100 hours of CPU time | about 8 days of CPU time |
| Rust arm | 0.18 s | about 10 minutes | about 20 minutes |

What this rests on: the 21 test conditions (1 to 698 events each) stand for all 168; the times are those of
section 2 (four jobs at a time on this laptop); a cluster's processors differ. Conditions with more events cost
more in every arm. The header of the R file says the version before November 2026 was about half as fast as the
base case; that earlier file was not among the files supplied and was not timed.

## Reading these numbers

- **Repeated runs differ by about 15%.** The solo analysis total for the Rust arm was 0.277, 0.289, 0.321 and 0.319 s in four runs of the same tasks (683×, 675×, 590× and 585× the base case); the verifier's fresh timings agreed within that range. Treat ratios to two significant figures at most.
- **One computer.** Everything was timed on one laptop. The ratios between arms should carry over to a cluster
  better than the seconds do.
- **Jobs that run together slow each other here.** Sections 1 to 4 ran four jobs at a time. Section 6 repeats the
  comparison with one job at a time. Use section 6 for "how much faster is the method" and section 1 for "what
  would an array job cost".
- **The base case was not alone for all of its main run.** For about the first 30 of its 57 minutes, short tests
  of the other arms were run on the same computer. Section 6 was run with nothing else running.
- **What "analysis time" counts.** For every arm: the full-data curve, the subject draws, the replicates and the
  95% limits. For the base case, `MCC_boot_fast()` computes the full-data curve inside the replicates; the
  benchmark also called `MCC()` once more for its own log, and that repeat (3%) is not counted. The hybrids
  load the other language once per job (about 3 seconds for Python, 0.04 s for Rust); that is counted under
  start-up, not analysis. The fast arms skip checks the base case makes on its weighted intervals; none of
  the 372 tasks triggered one.
- **Start-up decides the cost of small jobs.** Once the analysis takes a fraction of a second, starting R or
  Python in every job costs more than the analysis (compare sections 1 and 4). With the fast arms, put many
  tasks in one job.
- **Time on the clock for an array job cannot go below its longest job** (section 5: one of the 16 tasks takes
  far longer than the others).
- **Not measured:** the St. Jude cluster itself; the original pre-revision R code; data sets larger than 5,522
  subjects; the papers' permutation tests and regression models, which are separate code.
