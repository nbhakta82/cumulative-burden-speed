#!/usr/bin/env python3
"""Build the appendix and the Word and PDF versions of both reports.

    python bench/build_documents.py

Reads   results/efficiency-report.md, results/reproducibility-report.md, docs/verification/*.md (if any),
        docs/CB-optimization-summary.md, docs/known-limits.md and docs/findings-detail.md (written by hand),
        the source files listed in SOURCES.
Writes  docs/CB-optimization-appendix.md   the appendix: method, data, all tables, limits, the full source code
        docs/CB-optimization-code.txt      every source file in one plain-text file, with a header per file
        docs/*.docx, docs/*.pdf            Word and PDF versions of the summary and the appendix

The code listings are read from the files each time, so the appendix cannot differ from the code.
Needs pandoc (bench/setup_env.sh installs it) and, for the PDF, Google Chrome.
"""
import datetime
import re
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"          # generated reports (input)
DOCS = ROOT / "docs"                # hand-written and built documents

SOURCES = [
    ("r/MCCfunctions_Revised.R", "R", "The base case, as supplied (unchanged)"),
    ("r/cb_common.R", "R", "Shared by the three R arms: subjects, R's draws, result tables"),
    ("r/cb_direct.R", "R", "R arm: the direct formula in plain R"),
    ("r/cb_hybrid_rust.R", "R", "R + Rust arm: R interface, arithmetic in Rust"),
    ("r/cb_hybrid_python.R", "R", "R + Python arm: R interface, arithmetic in Python"),
    ("r/run_task.R", "R", "Runs any R arm on a list of tasks and writes results and a time log"),
    ("checks/check_aj.R", "R", "Checks estimator 'aj' against survival::survfit"),
    ("checks/check_tie_rule.R", "R", "Shows the tie-rule difference on one data set"),
    ("python/cbkernel/core.py", "python", "Python: the estimator (NumPy)"),
    ("python/cbkernel/numba_kernel.py", "python", "Python: the compiled bootstrap loop (Numba)"),
    ("python/cbkernel/rrandom.py", "python", "Python: R's set.seed() and sample(), reproduced"),
    ("python/cbkernel/api.py", "python", "Python: one call for a whole analysis"),
    ("python/run_task.py", "python", "Python: runs a list of tasks and writes results and a time log"),
    ("checks/check_estimators.py", "python", "Check: the sum of cumulative incidences against the paper's equation 3"),
    ("rust/Cargo.toml", "toml", "Rust: package file"),
    ("rust/src/kernel.rs", "rust", "Rust: the estimator and the bootstrap"),
    ("rust/src/rrandom.rs", "rust", "Rust: R's set.seed() and sample(), reproduced"),
    ("rust/src/lib.rs", "rust", "Rust: the function R calls"),
    ("rust/src/main.rs", "rust", "Rust: the command-line program"),
    ("bench/arms.py", "python", "Benchmark: the arms and their commands"),
    ("bench/make_jobs.py", "python", "Benchmark: writes an LSF array job for an arm and a set of tasks"),
    ("bench/run_job.py", "python", "Benchmark: runs one array job"),
    ("bench/mock_hpc.py", "python", "Benchmark: the stand-in LSF scheduler"),
    ("bench/compare.py", "python", "Benchmark: compares a run with a reference run"),
    ("tests/test_compare.py", "python", "Tests of the comparison tool: it must fail bad runs"),
    ("tests/test_robustness.py", "python", "Runs every arm on inputs that break assumptions"),
    ("bench/report.py", "python", "Benchmark: builds the two reports and the time logs"),
    ("bench/run_benchmarks.sh", "bash", "Benchmark: every step, in order"),
    ("bench/env.sh", "bash", "Environment variables"),
    ("bench/hpc/setup.lsf", "bash", "Cluster: builds the tools on a compute node"),
    ("bench/hpc/submit.sh", "bash", "Cluster: prepares a run and submits it to LSF"),
    ("bench/hpc/tests.lsf", "bash", "Cluster: runs the tests on a compute node"),
    ("bench/hpc/collect_acct.py", "python", "Cluster: LSF job summaries into acct.csv"),
    ("bench/make_repo.sh", "bash", "Makes a clean copy of the code for a Git repository"),
    ("bench/build_documents.py", "python", "Builds the appendix, the code file and the Word and PDF versions"),
    ("bench/setup_env.sh", "bash", "Installs R, Python and Rust locally and builds the Rust kernel"),
    ("data/build_test_data.py", "python", "Builds the test tasks from the dummy data and the cohort files"),
]


def read(path):
    p = (RESULTS if path.endswith("-report.md") else DOCS) / path
    return p.read_text() if p.exists() else ""


def demote(text, by=1):
    """Move every Markdown heading down by `by` levels (outside code blocks)."""
    out, fenced = [], False
    for line in text.splitlines():
        if line.startswith("```"):
            fenced = not fenced
        if not fenced and line.startswith("#"):
            line = "#" * by + line
        out.append(line)
    return "\n".join(out)


def method_text():
    src = (ROOT / "python/cbkernel/core.py").read_text()
    doc = re.match(r'"""(.*?)"""', src, re.S).group(1).strip()
    return doc


def build_appendix():
    today = datetime.date.today().isoformat()
    order = ["sol-verification.md", "sol-reverification.md", "sol-reverification-2.md", "builder-response.md"]
    files = [DOCS / "verification" / n for n in order if (DOCS / "verification" / n).exists()]
    verification = "\n\n".join(demote(p.read_text(), 1) for p in files)
    lines = [
        "---", 'title: "Cumulative burden: faster computation. Appendix"',
        f'date: "{today}"', "---", "",
        "This appendix supports the summary report. Part A states the method and the estimators. Part B describes "
        "the test data. Part C is the computational efficiency report and part D the reproducibility report, "
        "both as generated from the run logs on the laptop. Part E is the same two reports for the run on the "
        "St. Jude cluster. Part F is the independent verification. Part G lists the limits. Part H explains the "
        "findings in detail (what was moved out of the summary report). Part I is the complete source code. The same code is in one plain-text file, `CB-optimization-code.txt`.",
        "", "# A. Method", "", "## A.1 The estimators", "", "```text", method_text(), "```", "",
        "## A.2 The arms", "",
        "| Arm | What it is | Code |", "|---|---|---|",
        "| `r_baseline` | The R code as supplied, unchanged | `r/MCCfunctions_Revised.R` |",
        "| `r_direct` | Direct formula in plain R | `r/cb_direct.R`, `r/cb_common.R` |",
        "| `r_python` | R interface and R's random numbers; arithmetic in Python | `r/cb_hybrid_python.R`, `python/cbkernel/` |",
        "| `r_rust` | R interface and R's random numbers; arithmetic in Rust | `r/cb_hybrid_rust.R`, `rust/` |",
        "| `python_numpy`, `python_numba` | Python from scratch | `python/cbkernel/`, `python/run_task.py` |",
        "| `rust` | Rust from scratch (standard library only) | `rust/src/` |", "",
        "# B. Test data", "",
        "The test tasks are written by `data/build_test_data.py`, whose header states the rules. Subject "
        "identifiers are replaced by 1, 2, 3, ... in the task files. The task files are not part of the appendix "
        "or the code repository: they contain deidentified patient-level ages and stay on the computers they were "
        "made on.", "",
        "| Workload | Source | Tasks | Subjects per task |", "|---|---|---|---|",
        "| `dummy` | The dummy data supplied with the R code | 1 | 4,311 |",
        "| `edge` | Nine small made-up data sets: ties, no delayed entry, no events, one event, text ids | 9 | 8 to 400 |",
        "| `hl` | Hodgkin lymphoma survivors of the 2016 paper: 21 cardiovascular conditions, grades 1-5 and 3-5, "
        "ten imputations | 350 | 670 |",
        "| `sjlife` | SJLIFE survivors of the 2017 paper: 21 conditions, imputation 1 | 21 | 5,522 |", "",
        "# C. Computational efficiency report", "", demote(read("efficiency-report.md"), 1), "",
        "# D. Reproducibility report", "", demote(read("reproducibility-report.md"), 1), "",
    ]
    hpc = [RESULTS / "hpc" / n for n in ("efficiency-report-hpc.md", "reproducibility-report-hpc.md")]
    if all(f.exists() for f in hpc):
        lines += ["# E. Run on the St. Jude cluster", "",
                  "The same tasks, run as LSF jobs on the cluster (queue `short`, compute nodes with RHEL 8). The reports "
                  "are those of parts C and D, built from the cluster's run logs by the same code. The \"Computer\" line "
                  "names the node that built the report, not the nodes that ran the jobs. \"Time on the clock\" includes "
                  "the time jobs waited in the queue.", "",
                  demote(hpc[0].read_text(), 1), "", demote(hpc[1].read_text(), 1), ""]
    if verification:
        lines += ["# F. Independent verification", "", verification, ""]
    else:
        lines += ["# F. Independent verification", "", "Not yet run.", ""]
    lines += ["# G. Limits", "",
              "- Part C was timed on one laptop (Apple M3, 16 GB) and part E on the St. Jude cluster's `short` queue; the `standard` queue and full-size analyses were not tried.",
              "- The Hodgkin lymphoma and SJLIFE tasks were assembled from the cohort files by the rules in "
              "`data/build_test_data.py`; they are not the published analysis files.",
              "- `grid = \"union\"` and `type = \"MCC\"` of the R code are not implemented in the fast arms.",
              "- The estimate for an analysis the size of the 2017 paper is an extrapolation.",
              "- The R base case was timed with the file as supplied, with mstate 0.3.3 (the file's comments name 0.3.7).",
              "", demote(read("known-limits.md"), 1), "",
              "# H. Findings in detail", "", read("findings-detail.md"), "", "# I. Source code", "",
              "Every file is listed in full. The files are in the project folder under the paths shown.", ""]
    for path, lang, what in SOURCES:
        text = (ROOT / path).read_text()
        fence = "~~~~" if "```" in text else "```"
        lines += [f"## I.{SOURCES.index((path, lang, what)) + 1} `{path}`", "", what + f" ({len(text.splitlines())} lines).", "",
                  f"{fence}{lang}", text.rstrip("\n"), fence, ""]
    (DOCS / "CB-optimization-appendix.md").write_text("\n".join(lines))


def build_code_text():
    parts = [f"Cumulative burden: faster computation. All source code, {datetime.date.today().isoformat()}.\n"
             "One section per file; the line '===== FILE: path =====' starts each.\n"]
    for path, _, what in SOURCES:
        parts.append(f"\n===== FILE: {path} =====\n# {what}\n\n" + (ROOT / path).read_text().rstrip("\n") + "\n")
    (DOCS / "CB-optimization-code.txt").write_text("".join(parts))


CSS = """
body { font-family: -apple-system, Helvetica, Arial, sans-serif; max-width: 960px; margin: 2em auto; line-height: 1.45; font-size: 14px; }
table { border-collapse: collapse; margin: 1em 0; font-size: 12.5px; }
th, td { border: 1px solid #bbb; padding: 4px 8px; vertical-align: top; }
th { background: #eee; }
pre { background: #f5f5f5; padding: 8px; overflow-x: auto; font-size: 11px; page-break-inside: auto; }
code { font-size: 90%; }
h1 { border-bottom: 2px solid #333; padding-bottom: 4px; }
"""


def convert(md, toc):
    pandoc = shutil.which("pandoc")
    if not pandoc:
        print("pandoc not found: the Word and PDF versions were not made", file=sys.stderr)
        return
    base = md.with_suffix("")
    subprocess.run([pandoc, str(md), "-o", str(base.with_suffix(".docx"))] + (["--toc", "--toc-depth=2"] if toc else []),
                   check=True)
    css = DOCS / ".style.css"
    css.write_text(CSS)
    html = base.with_suffix(".html")
    subprocess.run([pandoc, str(md), "-s", "-c", str(css), "--embed-resources",
                    "--standalone", "-o", str(html)] + (["--toc", "--toc-depth=2"] if toc else []), check=True)
    chrome = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
    if Path(chrome).exists():
        subprocess.run([chrome, "--headless=new", "--disable-gpu", "--no-pdf-header-footer",
                        f"--print-to-pdf={base.with_suffix('.pdf')}", html.as_uri()],
                       check=True, capture_output=True, timeout=300)
    html.unlink()
    css.unlink()


def main():
    build_appendix()
    build_code_text()
    for name, toc in (("CB-optimization-summary.md", False), ("CB-optimization-appendix.md", True)):
        md = DOCS / name
        if md.exists():
            convert(md, toc)
    print("documents written to", DOCS)


if __name__ == "__main__":
    main()
