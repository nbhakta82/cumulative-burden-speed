#!/usr/bin/env python3
"""Build the test workloads: one small CSV per task (id, time, cause, tstart), in the shape MCC() takes.

    python data/build_test_data.py [--dummy PATH] [--hl FOLDER] [--sjlife FOLDER]

Workloads (written to data/workloads/NAME/, with tasks.csv listing the tasks):

  dummy    the dummy data set supplied with the R code (test_data.csv), unchanged apart from column names
  edge     small made-up data sets that exercise ties, no delayed entry, no events, text ids
  robust   35 small inputs that break assumptions (near-tied times, a single subject, odd ids, negative times)
  hl       Hodgkin lymphoma survivors (the 2016 paper's cohort files): 670 survivors, each cardiovascular
           condition, grades 1-5 and 3-5, ten imputations
  sjlife   SJLIFE survivors (the 2017 paper's cohort file): 5,522 survivors, 21 conditions, imputation 1

hl and sjlife are assembled here from the source files by the rules below. They are realistic inputs for
timing and for comparing implementations. They are not the papers' analysis files, and nothing here
reproduces the papers' imputation.

Rules used for hl and sjlife
  time scale   age in years
  entry        age 18 or age at diagnosis + 10 years, whichever is later
  exit         age at last contact; cause 2 if dead, otherwise 0
  events       cause 1 at the age of onset; an event before entry is placed at entry; one after exit is dropped
  hl imputed   a survivor without a campus visit takes the event ages of the donor named in finalaN.sas7bdat
  ids          replaced by 1..N in the order of the cohort file
"""
import argparse
import csv
import shutil
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "workloads"
BOX = ROOT.parents[2]
DEC = 10                                    # decimals kept in ages: every reader then parses the same number


def EXACT(v):
    return repr(float(v))


# Small inputs that break assumptions. Each is checked by bench/test_robustness.py.
ROBUSTNESS_CASES = {
    'close_entry': ('an entry 1e-8 before an exit (near tie)',
        'id,time,cause,tstart\nearly,5,1,1\nnear,6,1,4.99999999\nlate,8,0,1\ndead,3,2,1\n'),
    'entry_censor': ('a censoring exactly at entry',
        'id,time,cause,tstart\na,2,0,2\nb,3,1,2\nc,4,2,2\nd,5,0,2\n'),
    'entry_event': ('an event exactly at entry',
        'id,time,cause,tstart\nb,1,1,1\na,4,1,1\nc,3,2,1\nd,5,0,1\n'),
    'entry_exit_cross': ('a subject whose entry is at the same time as the exit of other subjects',
        'id,time,cause,tstart\nprior,3,2,1\ncensor,5,0,1\ntied,5,1,1\nentry,7,1,5\nrisk,8,0,1\n'),
    'gaps_and_death': ('disjoint risk intervals',
        'id,time,cause,tstart\ndead,2,2,1\nlate,5,1,4\ncensor,6,0,4\nentry2,7,1,4\n'),
    'grid_collisions': ('event times that collapse onto one grid point',
        'id,time,cause,tstart\na,2,1,1\nb,4,1,3\nc,5,1,3\nb,6,1,3\nc,8,1,3\n'),
    'infinite_time': ('an infinite time',
        'id,time,cause,tstart\na,Inf,1,0\nb,4,1,0\nc,6,0,0\n'),
    'missing_time': ('a missing time',
        'id,time,cause,tstart\na,NaN,1,1\nb,4,1,1\nc,6,0,1\n'),
    'nodelay_negatives': ('negative times without delayed entry',
        'id,time,cause,tstart\na,-4,1,0\nb,-2,2,0\nc,3,1,0\nd,8,0,0\n'),
    'numeric_like_interleaved': ('ids that look like numbers, rows interleaved',
        'id,time,cause,tstart\n90,2,1,1\n2,6,1,2\n090,3,2,1\n2,7,0,2\n90,4,1,1\n0002,5,0,1\n'),
    'post_death_event': ("an event recorded after the subject's death",
        'id,time,cause,tstart\ndead,3,2,1\nlive,7,1,1\ndead,5,1,1\nlate,5,0,1\nother,4,1,1\n'),
    'pre_entry': ('records before entry',
        'id,time,cause,tstart\ninvalid,1,1,3\ninvalid,2,0,3\nother,5,1,1\nlater,8,0,1\n'),
    'quoted_id': ('a quoted id containing a comma',
        'id,time,cause,tstart\n"a,b",3,1,1\n007,2,2,1\n"a,b",6,0,1\nz,7,1,1\n'),
    'single_subject': ('one subject',
        'id,time,cause,tstart\n42,3,1,1\n42,5,0,1\n'),
    'split_exit': ('an exit 1e-8 after another exit (near tie)',
        'id,time,cause,tstart\nprior,3,2,1\ncensor,5.00000001,0,1\ntied,5,1,1\nlate,7,1,2\nrisk,8,0,1\n'),
    'tiny_interval': ('an interval of length 1e-8 (near tie)',
        'id,time,cause,tstart\nb,50.00000001,1,50\na,53,1,50\nc,52,2,50\nd,55,0,50\n'),
    'two_first_ids': ('two distinct numeric-looking text ids',
        'id,time,cause,tstart\n010,3,0,1\n10,2,1,1\n010,2,2,1\n10,4,0,1\n'),
    'two_tied_events': ('two events of one subject at the same time',
        'id,time,cause,tstart\nb,4,1,1\na,3,1,2\nb,4,1,1\nc,3,0,1\nd,5,0,1\n'),
    'whitespace_id': ('ids that differ only by spaces',
        'id,time,cause,tstart\n a ,3,1,1\na,2,2,1\n a ,6,0,1\nz,7,1,1\n'),
    'zero_entry_selected_order': ('delayed entry in the data but not in the order with the events',
        'id,time,cause,tstart\na,2,1,0\na,5,0,1\nb,3,1,0\nc,4,2,0\nd,6,0,0\n'),
    'bootstrap_only_tie': ('a pair of times that is a near tie only in some bootstrap resamples',
        'id,time,cause,tstart\ndeath,3,2,1\ncens,5.00000012,0,1\nevent,5,1,1\nlate,7,1,2\nlong,40,0,1\nfiller,2.1,0,1.1\n'),
    'shifted_reverse_pair': ("a pair of times that is a near tie only after survival's own time shifts",
        'id,time,cause,tstart\nearly,5,1,1\nnear,6,1,4.999999930461147\nlate,8,0,1\ndead,3,2,1\n'),
    'order_loses_delayed': ('an event order whose only subject with a non-zero entry is missing from some resamples',
        'id,time,cause,tstart\na,2,1,0\na,5,0,1\nb,3,1,0\nc,4,2,0\nd,6,0,0\nselected_delayed,8,0,1\n'),
    'undefined_tail': ('a later event whose weights are undefined',
        'id,time,cause,tstart\nearly,1.8,1,1\ndead,2,2,1\nlate,5,1,4\ncensor,6,0,4\nentry2,7,1,4\n'),
}


def read_sas(path):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return pd.read_sas(path, encoding="latin-1")


def years(later, earlier):
    return (later - earlier).dt.days / 365.25


def write_task(folder, name, cohort, events, label, rows):
    """cohort: id, entry, exit, dead. events: id, age."""
    ev = events.merge(cohort, on="id")
    ev = ev[ev.age <= ev.exit]
    ev = pd.DataFrame({"id": ev.id, "time": np.maximum(ev.age, ev.entry), "cause": 1, "tstart": ev.entry})
    end = pd.DataFrame({"id": cohort.id, "time": cohort.exit, "cause": np.where(cohort.dead == 1, 2, 0),
                        "tstart": cohort.entry})
    d = pd.concat([ev, end]).sort_values(["id", "time", "cause"], kind="stable")
    d["cause"] = d.cause.astype(int)
    d.to_csv(folder / "inputs" / f"{name}.csv", index=False, float_format=EXACT)
    rows.append({"task": name, "input": f"inputs/{name}.csv", "subjects": len(cohort), "rows": len(d),
                 "events": int((d.cause == 1).sum()), "label": label})


def start(name):
    folder = OUT / name
    if folder.exists():
        shutil.rmtree(folder)
    (folder / "inputs").mkdir(parents=True)
    return folder, []


def finish(folder, rows):
    pd.DataFrame(rows).to_csv(folder / "tasks.csv", index=False, quoting=csv.QUOTE_NONNUMERIC)
    print(f"{folder.name}: {len(rows)} tasks, {sum(r['rows'] for r in rows):,} rows")


def build_dummy(path):
    folder, rows = start("dummy")
    d = pd.read_csv(path, dtype=str).rename(columns={"timebirth": "time", "status15": "cause", "astart": "tstart"})
    d[["id", "time", "cause", "tstart"]].to_csv(folder / "inputs" / "dummy.csv", index=False)
    rows.append({"task": "dummy", "input": "inputs/dummy.csv", "subjects": d.id.nunique(), "rows": len(d),
                 "events": int((d.cause == "1").sum()), "label": "dummy data supplied with the R code"})
    finish(folder, rows)


def build_edge():
    folder, rows = start("edge")

    def add(name, label, ids, time, cause, tstart):
        d = pd.DataFrame({"id": ids, "time": np.round(np.asarray(time, dtype=float), DEC), "cause": cause,
                          "tstart": np.round(np.broadcast_to(np.asarray(tstart, dtype=float), len(ids)), DEC)})
        d.to_csv(folder / "inputs" / f"{name}.csv", index=False, float_format=EXACT)
        rows.append({"task": name, "input": f"inputs/{name}.csv", "subjects": d.id.nunique(), "rows": len(d),
                     "events": int((d.cause == 1).sum()), "label": label})

    add("e01_example", "the small example in 'Code to run Examples.R' (no delayed entry)",
        [1, 1] + list(range(2, 11)), [5, 10, 15, 7] + [16] * 7, [1, 1, 1] + [0] * 8, 0.0)
    add("e02_nodelay_ties", "no delayed entry, competing events, tied times",
        [1, 1, 2, 3, 3, 4, 5, 6, 7, 8], [2, 4, 3, 3, 6, 5, 5, 5, 7, 8], [1, 0, 2, 1, 2, 1, 0, 2, 1, 0], 0.0)

    def simulate(seed, n, step, max_events, p_dead, text_ids=False, p_event=0.5, entry_events=False):
        r = np.random.default_rng(seed)
        ids, time, cause, tstart = [], [], [], []
        for i in range(n):
            a = np.round(r.uniform(18, 30) / step) * step
            x = a + step * r.integers(1, int(30 / step) + 1)
            k = r.integers(0, max_events + 1) if r.random() < p_event else 0
            ev = np.sort(a + step * r.integers(0 if entry_events else 1, int((x - a) / step) + 1, size=k))
            name = f"S{i + 1:04d}" if text_ids else i + 1
            for t in ev:
                ids.append(name), time.append(t), cause.append(1), tstart.append(a)
            ids.append(name), time.append(x), cause.append(2 if r.random() < p_dead else 0), tstart.append(a)
        return ids, time, cause, tstart

    add("e03_ties_whole_years", "delayed entry, ages in whole years (many ties), events at entry, text ids",
        *simulate(11, 150, 1.0, 4, 0.3, text_ids=True, entry_events=True))
    add("e04_many_events", "delayed entry, up to 8 events per subject, half-year ages",
        *simulate(12, 300, 0.5, 8, 0.25, entry_events=True))
    add("e05_no_competing", "delayed entry, no competing events", *simulate(13, 200, 0.25, 3, 0.0))
    add("e06_all_die", "delayed entry, every subject ends with a competing event", *simulate(14, 200, 0.25, 3, 1.0))
    ids, time, cause, tstart = simulate(15, 120, 0.5, 0, 0.3)
    add("e07_no_events", "delayed entry, no events at all", ids, time, cause, tstart)
    k = len(ids) // 2
    add("e08_one_event", "delayed entry, a single event in the whole data set",
        ids[:k] + [ids[k]] + ids[k:], time[:k] + [(time[k] + tstart[k]) / 2] + time[k:],
        cause[:k] + [1] + cause[k:], tstart[:k] + [tstart[k]] + tstart[k:])
    add("e09_rare", "delayed entry, 1 subject in 20 has events", *simulate(16, 400, 0.01, 2, 0.2, p_event=0.05))
    finish(folder, rows)


# Inputs found by the independent verification, kept as files in data/synthetic (made-up numbers)
SYNTHETIC_CASES = {
    "days_shift_rounds_away": "ages in days: crprep's tie-breaking shift of 2e-13 is lost in floating point",
    "years_exact_ties": "exact ties on a years scale (the intended tie rule)",
    "chain_near": "three times in a chain of near ties",
    "days_event_at_entry_merge": "ages in days, an event at entry that the base case merges with the entry",
    "days_event_at_entry_conservative": "ages in days, one very large age: the guard warns although nothing is merged",
    "replicate_hazard": "1,249 subjects: weights near 1e307 overflow the base case's sums in one resample",
    "reciprocal_overflow": "1,034 subjects: a weight of 1e-310 makes a reciprocal overflow",
    "risk_sum_overflow": "1,030 subjects: the base case's risk sums overflow on the full data",
    "risk_sum_overflow2": "1,027 subjects: a similar entry pattern that does not overflow",
    "inactive_invalid_order": "a record whose entry is after its exit, in a later order that has no events",
    "sparse_origin_bins": "few subjects at risk at the late event times",
}


def build_robust():
    folder, rows = start("robust")
    for name, what in SYNTHETIC_CASES.items():
        text = (ROOT / "synthetic" / f"{name}.csv").read_text()
        (folder / "inputs" / f"{name}.csv").write_text(text)
        lines = text.strip().splitlines()[1:]
        rows.append({"task": name, "input": f"inputs/{name}.csv", "subjects": len({l.split(",")[0] for l in lines}),
                     "rows": len(lines), "events": sum(1 for l in lines if l.split(",")[-2] == "1"), "label": what})
    for name, (what, text) in ROBUSTNESS_CASES.items():
        (folder / "inputs" / f"{name}.csv").write_text(text)
        n = len(text.strip().splitlines()) - 1
        rows.append({"task": name, "input": f"inputs/{name}.csv", "subjects": len({l.split(",")[0] for l in text.strip().splitlines()[1:]}),
                     "rows": n, "events": sum(1 for l in text.strip().splitlines()[1:] if l.split(",")[-2] == "1"), "label": what})
    finish(folder, rows)


def build_hl(src):
    folder, rows = start("hl")
    q = Path(src)
    hl = read_sas(q / "hl.sas7bdat")
    hl["id"] = np.arange(1, len(hl) + 1)
    hl["entry"] = np.round(np.maximum(18.0, hl.agedx + 10.0), DEC)
    hl["exit"] = np.round(years(hl.lstcondt, hl.dob), DEC)
    cohort = hl[["id", "entry", "exit", "dead"]]
    conditions = None
    for grades, source in (("g15", "hlcard15.sas7bdat"), ("g35", "hlcard35.sas7bdat")):
        ev = read_sas(q / source).rename(columns={"MRN": "mrn"})
        ev = ev.merge(hl[["mrn", "id", "dob"]], on="mrn")
        ev["age"] = np.round(years(ev.STARTDT, ev.dob), DEC)
        ev["cond"] = ev.cond21.astype(int)
        if conditions is None:
            conditions = ev.drop_duplicates("cond").set_index("cond").condition.to_dict()
        own = ev[["id", "cond", "age"]]
        for m in range(1, 11):
            donors = read_sas(q / f"finala{m}.sas7bdat")[["mrn", "mrnI"]]
            donors = donors.merge(hl[["mrn", "id"]], on="mrn").merge(
                hl[["mrn", "id"]].rename(columns={"mrn": "mrnI", "id": "donor"}), on="mrnI")
            given = donors[["id", "donor"]].merge(own.rename(columns={"id": "donor"}), on="donor")
            both = pd.concat([own, given[["id", "cond", "age"]]])
            for cond, e in both.groupby("cond"):
                write_task(folder, f"hl_i{m:02d}_{grades}_c{cond:02d}", cohort, e[["id", "age"]],
                           f"imputation {m}; grades {grades[1]}-{grades[2]}; {conditions.get(cond, cond)}", rows)
    finish(folder, rows)


def build_sjlife(src):
    folder, rows = start("sjlife")
    p = Path(src)
    g = read_sas(p / "global_len.sas7bdat")
    ev = read_sas(p / "impute1.sas7bdat")
    g["id"] = np.arange(1, len(g) + 1)
    given = ev.drop_duplicates("sjlid").set_index("sjlid").agecohort
    g["entry"] = np.round(g.sjlid.map(given).fillna(np.maximum(18.0, g.agedx + 10.0)), DEC)
    g["exit"] = np.round(g.agecensor, DEC)
    cohort = g[["id", "entry", "exit", "dead"]]
    ev = ev.merge(g[["sjlid", "id"]], on="sjlid")
    ev["age"] = np.round(ev.ageevent, DEC)
    for number, (cond, e) in enumerate(sorted(ev.groupby("condition"), key=lambda z: z[0]), start=1):
        write_task(folder, f"sj_i01_c{number:02d}", cohort, e[["id", "age"]], f"imputation 1; {cond}", rows)
    finish(folder, rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dummy", default=str(Path.home() / "Downloads" / "test_data.csv"))
    ap.add_argument("--hl", default=str(BOX / "HL CV Impute" / "QALY"))
    ap.add_argument("--sjlife", default=str(BOX / "Phase 2 Cumulative Burden"))
    ap.add_argument("--only", nargs="*", choices=["dummy", "edge", "robust", "hl", "sjlife"])
    a = ap.parse_args()
    todo = a.only or ["dummy", "edge", "robust", "hl", "sjlife"]
    OUT.mkdir(exist_ok=True)
    if "dummy" in todo:
        build_dummy(a.dummy)
    if "edge" in todo:
        build_edge()
    if "robust" in todo:
        build_robust()
    if "hl" in todo:
        build_hl(a.hl)
    if "sjlife" in todo:
        build_sjlife(a.sjlife)


if __name__ == "__main__":
    main()
