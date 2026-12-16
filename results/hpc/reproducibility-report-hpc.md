# Cumulative burden: reproducibility report

Made by `bench/report.py` on 2026-12-16. The per-task numbers are in `results/reproducibility/`.

## What is compared

The reference is the R base case, `r/MCCfunctions_Revised.R`, unchanged (fast engine, `grid = "original"`, seeds `b + 2016`). For every task, each arm's result is set against it:

- **Time points**: the times of the curve must be the same numbers, bit for bit.
- **Curve**: the full-data cumulative burden at every time point.
- **Replicates**: every bootstrap replicate curve at every time point. This can only agree if the arm drew the same subjects as R in every replicate.
- **95% limits**: the lower and upper limits at every time point.

Differences are absolute, in events per person. "Relative" divides the largest of the curve, replicate and limit differences by the largest value of the curve. Double-precision arithmetic carries about 16 significant digits, so differences near 1e-13 or smaller are rounding, from adding the same numbers in a different order.

- Computer: x86_64, 64 cores, Linux 4.18.0-553.144.1.el8_10.x86_64
- R version 4.5.3 (2026-03-11) ; mstate 0.3.3 ; survival 3.8.12 ; cmprsk 2.2.12 ; reticulate 1.47.0
- Python 3.12.16 ; NumPy 2.5.5 ; Numba 0.68.1
- rustc 1.100.1 (20ddd0171 2026-11-25)

## 1. Each arm against the R base case (estimator = "baseline")

| Arm | Workload | Tasks compared | Replicate values compared | Time points identical | Curve | Replicates | 95% limits | Relative |
|---|---|---|---|---|---|---|---|---|
| R, direct formula | Dummy data | 1 of 1 | 1,604,000 | all | 8.4e-15 | 4.9e-14 | 2.1e-14 | 3.7e-14 |
| R, direct formula | SJLIFE (2017 cohort files) | 21 of 21 | 1,612,000 | all | 5.0e-13 | 7.6e-13 | 3.8e-13 | 1.5e-12 |
| R, direct formula | Hodgkin lymphoma (2016 cohort files) | 350 of 350 | 14,556,000 | all | 2.6e-15 | 3.3e-14 | 1.0e-14 | 7.0e-14 |
| R + Python hybrid | Dummy data | 1 of 1 | 1,604,000 | all | 8.2e-15 | 4.8e-14 | 2.1e-14 | 3.7e-14 |
| R + Python hybrid | SJLIFE (2017 cohort files) | 21 of 21 | 1,612,000 | all | 5.0e-13 | 7.6e-13 | 3.8e-13 | 1.5e-12 |
| R + Python hybrid | Hodgkin lymphoma (2016 cohort files) | 350 of 350 | 14,556,000 | all | 2.4e-15 | 3.3e-14 | 1.0e-14 | 7.0e-14 |
| R + Rust hybrid | Dummy data | 1 of 1 | 1,604,000 | all | 8.2e-15 | 4.8e-14 | 2.1e-14 | 3.7e-14 |
| R + Rust hybrid | SJLIFE (2017 cohort files) | 21 of 21 | 1,612,000 | all | 5.0e-13 | 7.6e-13 | 3.8e-13 | 1.5e-12 |
| R + Rust hybrid | Hodgkin lymphoma (2016 cohort files) | 350 of 350 | 14,556,000 | all | 2.4e-15 | 3.3e-14 | 1.0e-14 | 7.0e-14 |
| Python (NumPy) | Dummy data | 1 of 1 | 1,604,000 | all | 8.2e-15 | 4.8e-14 | 2.1e-14 | 3.7e-14 |
| Python (NumPy) | SJLIFE (2017 cohort files) | 21 of 21 | 1,612,000 | all | 5.0e-13 | 7.6e-13 | 3.8e-13 | 1.5e-12 |
| Python (NumPy) | Hodgkin lymphoma (2016 cohort files) | 350 of 350 | 14,556,000 | all | 2.4e-15 | 3.3e-14 | 1.0e-14 | 7.0e-14 |
| Python (Numba, compiled) | Dummy data | 1 of 1 | 1,604,000 | all | 8.2e-15 | 4.8e-14 | 2.1e-14 | 3.7e-14 |
| Python (Numba, compiled) | SJLIFE (2017 cohort files) | 21 of 21 | 1,612,000 | all | 5.0e-13 | 7.6e-13 | 3.8e-13 | 1.5e-12 |
| Python (Numba, compiled) | Hodgkin lymphoma (2016 cohort files) | 350 of 350 | 14,556,000 | all | 2.4e-15 | 3.3e-14 | 1.0e-14 | 7.0e-14 |
| Rust | Dummy data | 1 of 1 | 1,604,000 | all | 8.2e-15 | 4.8e-14 | 2.1e-14 | 3.7e-14 |
| Rust | SJLIFE (2017 cohort files) | 21 of 21 | 1,612,000 | all | 5.0e-13 | 7.6e-13 | 3.8e-13 | 1.5e-12 |
| Rust | Hodgkin lymphoma (2016 cohort files) | 350 of 350 | 14,556,000 | all | 2.4e-15 | 3.3e-14 | 1.0e-14 | 7.0e-14 |
| R, direct formula | Edge cases | 9 of 9 | 66,600 | all | 8.9e-16 | 1.2e-14 | 8.9e-16 | 1.2e-14 |
| R + Python hybrid | Edge cases | 9 of 9 | 66,600 | all | 8.9e-16 | 1.1e-14 | 1.8e-15 | 1.2e-14 |
| R + Rust hybrid | Edge cases | 9 of 9 | 66,600 | all | 8.9e-16 | 1.1e-14 | 1.8e-15 | 1.2e-14 |
| Python (NumPy) | Edge cases | 9 of 9 | 66,600 | all | 8.9e-16 | 1.1e-14 | 1.8e-15 | 1.2e-14 |
| Python (Numba, compiled) | Edge cases | 9 of 9 | 66,600 | all | 8.9e-16 | 1.1e-14 | 1.8e-15 | 1.2e-14 |
| Rust | Edge cases | 9 of 9 | 66,600 | all | 8.9e-16 | 1.1e-14 | 1.8e-15 | 1.2e-14 |

## 2. The fast arms against each other

Each fast arm against the Rust arm. A difference of 0 means the two wrote the same numbers to the last bit.

| Arm | Workload | Tasks | Replicate values compared | Curve | Replicates | 95% limits |
|---|---|---|---|---|---|---|
| R, direct formula | dummy, SJLIFE, Hodgkin lymphoma | 372 | 17,772,000 | 1.1e-15 | 3.1e-15 | 2.1e-15 |
| R + Python hybrid | dummy, SJLIFE, Hodgkin lymphoma | 372 | 17,772,000 | 0 | 0 | 0 |
| R + Rust hybrid | dummy, SJLIFE, Hodgkin lymphoma | 372 | 17,772,000 | 0 | 0 | 0 |
| Python (NumPy) | dummy, SJLIFE, Hodgkin lymphoma | 372 | 17,772,000 | 0 | 0 | 0 |
| Python (Numba, compiled) | dummy, SJLIFE, Hodgkin lymphoma | 372 | 17,772,000 | 0 | 0 | 0 |
| R, direct formula | edge cases | 9 | 66,600 | 8.9e-16 | 3.6e-15 | 1.8e-15 |
| R + Python hybrid | edge cases | 9 | 66,600 | 0 | 0 | 0 |
| R + Rust hybrid | edge cases | 9 | 66,600 | 0 | 0 | 0 |
| Python (NumPy) | edge cases | 9 | 66,600 | 0 | 0 | 0 |
| Python (Numba, compiled) | edge cases | 9 | 66,600 | 0 | 0 | 0 |

## 3. The two estimators

`estimator = "baseline"` reproduces the R base case. `estimator = "aj"` is the Aalen-Johansen estimator with delayed entry. They differ where an event and a censoring fall at the same time: the base case still counts the subject with the event in the risk set of that censoring; Aalen-Johansen has already removed it. The table shows how far apart the two are on the test data. The difference is not bounded: it grows with the number of ties (0.15% in a made-up data set with half-year ages, 28% in a stress case built to be all ties).

| Workload | Tasks compared | Tasks where the curves differ | Largest difference, curve | Largest difference, 95% limits | Largest relative difference | As a percentage |
|---|---|---|---|---|---|---|
| Dummy data | 1 of 1 | 1 | 8.2e-05 | 7.6e-05 | 6.3e-05 | 0.0063% |
| SJLIFE (2017 cohort files) | 21 of 21 | 21 | 1.1e-04 | 1.2e-04 | 2.4e-04 | 0.0241% |
| Hodgkin lymphoma (2016 cohort files) | 350 of 350 | 324 | 1.7e-04 | 1.4e-03 | 3.6e-04 | 0.0358% |

### Near-tied times

With delayed entry the base case reads its times through `survival::survfit`, which treats two times as equal if they are closer than about 1.5e-8 times the mean of the times (at least 1.5e-8). The fast arms use the times as given, so the two can differ when times are close but not equal. Each fast arm counts pairs of distinct times within twice that tolerance and warns. This is a heuristic, not a proof: the base case applies the rule to shifted times and to every bootstrap resample, which can differ from the full data (the verification built inputs where the count was 0 and the results differed). In the 372 full tasks the count was above zero in 0: with ages computed from dates, two different dates are at least a day (0.0027 years) apart. Section 4 shows what happens on inputs that do contain near ties; `bench/spot_check.sh` runs the base case against a fast arm on a few tasks of any data set.
