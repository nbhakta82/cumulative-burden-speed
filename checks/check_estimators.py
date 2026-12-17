#!/usr/bin/env python3
"""The sum of cumulative incidences (what the cumulative burden code computes) against equation 3 of
Dong et al., Am J Epidemiol 2015;181:532-540 (the mean cumulative count), on the test tasks and on simulated data.

    python checks/check_estimators.py [workloads folder] > results/reproducibility/estimator_check.txt

Why: the paper's note added in proof says the two are identical only without censoring. The R base case and every
fast arm compute the sum of cumulative incidences (type = "SCI"). Equation 3 is the R file's MCC_eq(), which takes
no entry times. Here equation 3 is written with delayed entry:

    n(u)   = number with entry < u <= exit (subjects stay in it after an event)
    S(u-)  = product over death times d < u of 1 - deaths(d) / n(d)
    MCC(t) = sum over event times u <= t of S(u-) * events(u) / n(u)

That extension is this file's, not the paper's and not the R file's. It is checked here on the paper's five-subject
example only. The sum of cumulative incidences is cbkernel's (estimator "aj", and "baseline" for the tie rule).

Three parts:
  1. the paper's five-subject example (both must give 1.0);
  2. simulated data (constant event rate, death, independent censoring), where the true mean count is known:
     A. no delayed entry;  B. delayed entry, events before entry not counted;  C. delayed entry, events before
     entry placed at entry (the rule data/build_test_data.py uses for the hl and sjlife tasks);
  3. the test tasks, summed over conditions, at ages 30, 40 and 50, as built and with the at-entry events removed.
"""
import glob
import io
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from cbkernel import core  # noqa: E402

warnings.simplefilter("ignore")            # the near-tie warning concerns the R base case, not this comparison


def equation3(d):
    """Equation 3 with delayed entry. Returns the event times and the mean cumulative count at each."""
    d = d.copy()
    same = d.time == d.tstart
    d.loc[same, "time"] = d.tstart[same] + np.exp(-13)      # as the base case: an event at entry is just after it
    g = d.groupby("id", sort=False)
    entry = np.sort(g.tstart.first().values)
    exit_by_subject = g.time.max().values
    died = g.cause.max().values == 2
    exits = np.sort(exit_by_subject)

    def at_risk(t):                                          # entry < t <= exit
        return np.searchsorted(entry, t, side="left") - np.searchsorted(exits, t, side="left")

    death_times, deaths = np.unique(exit_by_subject[died], return_counts=True)
    survival = np.concatenate([[1.0], np.cumprod(1 - deaths / at_risk(death_times))])
    event_times, events = np.unique(d.time[d.cause == 1].values, return_counts=True)
    before = survival[np.searchsorted(death_times, event_times, side="left")]      # deaths strictly before
    return event_times, np.cumsum(before * events / at_risk(event_times))


def sum_of_cumulative_incidences(d, estimator="aj"):
    p, point = core.point_estimate(d.id.values, d.time.values, d.cause.values, d.tstart.values, estimator)
    return np.asarray(p.grid), np.asarray(point)


def value_at(times, values, ages):
    i = np.searchsorted(times, ages, side="right") - 1
    return np.where(i >= 0, np.asarray(values)[np.maximum(i, 0)], 0.0)


def simulate(delayed, at_entry, n=20000, seed=1, rate=1 / 25, mean_death=60.0):
    """Events at a constant rate from age 0 until death or censoring; entry uniform on 0 to 25 if delayed."""
    rng = np.random.default_rng(seed)
    death = rng.exponential(mean_death, n)
    censor = rng.uniform(20, 70, n)
    entry = rng.uniform(0, 25, n) if delayed else np.zeros(n)
    rows = []
    for i in range(n):
        end = min(death[i], censor[i])
        if end <= entry[i] + 1e-6:
            continue                                         # died or lost before entry: never in the study
        t = 0.0
        while True:
            t += rng.exponential(1 / rate)
            if t >= end:
                break
            if t > entry[i]:
                rows.append((i, t, 1, entry[i]))
            elif at_entry:
                rows.append((i, entry[i], 1, entry[i]))
        rows.append((i, end, 2 if death[i] < censor[i] else 0, entry[i]))
    return pd.DataFrame(rows, columns=["id", "time", "cause", "tstart"])


def fmt(a, digits=4):
    return "  ".join(f"{v:9.{digits}f}" for v in np.atleast_1d(a))


def main():
    root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1] / "data" / "workloads"

    print("1. The paper's five-subject example (Dong et al. 2015, tables 1 to 3): both must be 1.0")
    toy = pd.read_csv(io.StringIO(
        "id,time,cause,tstart\n1,8,0,0\n2,1,0,0\n3,5,2,0\n4,2,1,0\n4,6,1,0\n4,7,1,0\n4,8,0,0\n5,3,1,0\n5,3.0001,2,0\n"))
    print(f"   equation 3 {equation3(toy)[1][-1]:.6f}    sum of cumulative incidences "
          f"{sum_of_cumulative_incidences(toy)[1][-1]:.6f}\n")

    ages = np.array([30.0, 40.0, 50.0, 60.0])
    print("2. Simulated data: 20,000 subjects, one event per 25 years on average, death at a mean of 60 years,")
    print("   censoring uniform on 20 to 70, entry uniform on 0 to 25 when delayed. Mean number of events by age:")
    print(f"   {'age':46s}{fmt(ages, 0)}")
    print(f"   {'true value':46s}{fmt(60 / 25 * (1 - np.exp(-ages / 60)), 3)}")
    for label, delayed, at_entry in (("A. no delayed entry (censoring only)", False, False),
                                     ("B. delayed entry, earlier events not counted", True, False),
                                     ("C. delayed entry, earlier events placed at entry", True, True)):
        d = simulate(delayed, at_entry)
        print(f"   {label}")
        print(f"   {'      equation 3':46s}{fmt(value_at(*equation3(d), ages), 3)}")
        print(f"   {'      sum of cumulative incidences':46s}{fmt(value_at(*sum_of_cumulative_incidences(d), ages), 3)}")
    print()

    ages = np.array([30.0, 40.0, 50.0])
    sets = (("dummy data", [root / "dummy" / "inputs" / "dummy.csv"]),
            ("sjlife: 21 conditions, imputation 1", sorted(glob.glob(str(root / "sjlife" / "inputs" / "sj_i01_c*.csv")))),
            ("hl: grades 1-5, imputation 1, all conditions", sorted(glob.glob(str(root / "hl" / "inputs" / "hl_i01_g15_c*.csv")))))
    print("3. The test tasks, summed over conditions: events per person by age")
    for name, files in sets:
        for drop in (False, True):
            total = {"baseline": 0.0, "aj": 0.0, "eq3": 0.0}
            n_events = n_entry = 0
            for f in files:
                d = pd.read_csv(f)
                is_entry_event = (d.cause == 1) & (d.time == d.tstart)
                n_events += int((d.cause == 1).sum())
                n_entry += int(is_entry_event.sum())
                if drop:
                    d = d[~is_entry_event]
                if not (d.cause == 1).any():
                    continue
                for estimator in ("baseline", "aj"):
                    total[estimator] = total[estimator] + value_at(*sum_of_cumulative_incidences(d, estimator), ages)
                total["eq3"] = total["eq3"] + value_at(*equation3(d), ages)
            if drop and n_entry == 0:
                continue
            print(f"   {name}: {n_events} events, {n_entry} of them at entry"
                  + (" -- with the at-entry events removed" if drop else ""))
            print(f"   {'      age':46s}{fmt(ages, 0)}")
            print(f"   {'      sum of cumulative incidences, R rule':46s}{fmt(total['baseline'])}")
            print(f"   {'      sum of cumulative incidences, AJ':46s}{fmt(total['aj'])}")
            print(f"   {'      equation 3':46s}{fmt(total['eq3'])}")
            print(f"   {'      equation 3 against AJ, %':46s}{fmt(100 * (total['eq3'] / total['aj'] - 1), 2)}")
            print(f"   {'      AJ against R rule, %':46s}{fmt(100 * (total['aj'] / total['baseline'] - 1), 4)}", flush=True)
    print()


if __name__ == "__main__":
    main()
