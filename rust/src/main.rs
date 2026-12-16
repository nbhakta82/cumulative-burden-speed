//! Run one or more cumulative burden tasks and write the results and a time log.
//!
//!     cbkernel --list FILE --nboot N [--estimator baseline|aj] [--threads T] [--seed-offset 2016]
//!
//! FILE has one task per line: name <tab> input csv (id,time,cause,tstart) <tab> output prefix.
//! Output per task as r/run_task.R: PREFIX.curve.csv, PREFIX.reps.f64, PREFIX.time.json.

use cbkernel::kernel::{self, Estimator};
use std::collections::HashMap;
use std::fs;
use std::io::Write;
use std::time::Instant;

struct Input {
    group: Vec<usize>,
    time: Vec<f64>,
    cause: Vec<u8>,
    tstart: Vec<f64>,
}

/// One CSV line as fields: commas inside double quotes belong to the field, "" is a quote. Nothing is trimmed.
fn split_csv(line: &str) -> Vec<String> {
    let (mut fields, mut cur, mut quoted) = (Vec::new(), String::new(), false);
    let mut chars = line.trim_end_matches(['\r', '\n']).chars().peekable();
    while let Some(c) = chars.next() {
        match (c, quoted) {
            ('"', true) if chars.peek() == Some(&'"') => {
                cur.push('"');
                chars.next();
            }
            ('"', _) => quoted = !quoted,
            (',', false) => fields.push(std::mem::take(&mut cur)),
            _ => cur.push(c),
        }
    }
    fields.push(cur);
    fields
}

fn read_input(path: &str) -> Result<Input, String> {
    let text = fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    let mut d = Input { group: vec![], time: vec![], cause: vec![], tstart: vec![] };
    let mut subjects: HashMap<String, usize> = HashMap::new();
    for (i, line) in text.lines().enumerate().skip(1) {
        if line.trim().is_empty() {
            continue;
        }
        let f = split_csv(line);
        if f.len() != 4 {
            return Err(format!("{path}, line {}: expected 4 fields (id,time,cause,tstart), found {}", i + 1, f.len()));
        }
        let bad = |what: &str| format!("{path}, line {}: {what} is not a number", i + 1);
        let next = subjects.len();
        d.group.push(*subjects.entry(f[0].clone()).or_insert(next));
        d.time.push(f[1].trim().parse().map_err(|_| bad("time"))?);
        d.cause.push(f[2].trim().parse().map_err(|_| bad("cause"))?);
        d.tstart.push(f[3].trim().parse().map_err(|_| bad("tstart"))?);
    }
    Ok(d)
}

/// CPU seconds used by this process so far (all threads).
fn cpu_seconds() -> f64 {
    extern "C" {
        fn clock() -> std::os::raw::c_long;
    }
    unsafe { clock() as f64 / 1e6 }
}

fn run() -> Result<(), String> {
    let start = Instant::now();
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut opt: HashMap<&str, &str> = HashMap::new();
    for pair in args.chunks(2) {
        if pair.len() != 2 || !pair[0].starts_with("--") {
            return Err("usage: cbkernel --list FILE --nboot N [--estimator baseline|aj] [--threads T]".into());
        }
        opt.insert(&pair[0][2..], &pair[1]);
    }
    let number = |key: &str, default: usize| -> Result<usize, String> {
        opt.get(key).map_or(Ok(default), |v| v.parse().map_err(|_| format!("--{key} must be a number")))
    };
    let nboot = number("nboot", 1000)?;
    let threads = number("threads", 1)?;
    let seed_offset = number("seed-offset", 2016)? as u32;
    let est_name = *opt.get("estimator").unwrap_or(&"baseline");
    let est = match est_name {
        "baseline" => Estimator::Baseline,
        "aj" => Estimator::Aj,
        _ => return Err("--estimator must be baseline or aj".into()),
    };
    let list = fs::read_to_string(opt.get("list").ok_or("--list is required")?).map_err(|e| e.to_string())?;
    let load = start.elapsed().as_secs_f64();

    for (j, line) in list.lines().filter(|l| !l.trim().is_empty()).enumerate() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() != 3 {
            return Err("each line of the list: name <tab> input <tab> output prefix".into());
        }
        let (task, source, prefix) = (f[0], f[1], f[2]);
        let cpu0 = cpu_seconds();
        let t = Instant::now();
        let d = read_input(source)?;
        let t_read = t.elapsed().as_secs_f64();

        let t = Instant::now();
        let p = kernel::prepare(&d.group, &d.time, &d.cause, &d.tstart, est)?;
        let point = kernel::point(&p, est)?;
        if p.near_ties > 0 {
            eprintln!("cbkernel: {task}: {} warnings about times (pairs of distinct times close enough for survival::aeqSurv to treat them as equal in some bootstrap resample, or ages so large that crprep's tie-breaking shift is lost): the R base case may then differ from this program", p.near_ties);
        }
        let t_point = t.elapsed().as_secs_f64();
        let g = p.grid.len();
        let t = Instant::now();
        let mut reps = vec![0.0f64; g * nboot];
        kernel::replicates(&p, est, nboot, seed_offset, None, threads, &mut reps);
        let t_boot = t.elapsed().as_secs_f64();
        let t = Instant::now();
        let (low, up, n_success) = kernel::interval(&reps, g)?;
        let t_interval = t.elapsed().as_secs_f64();

        let t = Instant::now();
        let mut csv = String::from("time,SumCIs,low,up\n");
        for i in 0..g {
            csv.push_str(&format!("{:?},{:?},{:?},{:?}\n", p.grid[i], point[i], low[i], up[i]));
        }
        fs::write(format!("{prefix}.curve.csv"), csv).map_err(|e| e.to_string())?;
        let mut bytes = Vec::with_capacity(reps.len() * 8);
        for v in &reps {
            bytes.extend_from_slice(&v.to_le_bytes());
        }
        fs::File::create(format!("{prefix}.reps.f64"))
            .and_then(|mut file| file.write_all(&bytes))
            .map_err(|e| e.to_string())?;
        let t_write = t.elapsed().as_secs_f64();
        let all = t_point + t_boot + t_interval;
        let task_json = task.replace('\\', "\\\\").replace('"', "\\\"");
        let log = format!(
            "{{\"arm\": \"rust\", \"task\": \"{task_json}\", \"estimator\": \"{est_name}\", \"nboot\": {nboot}, \
             \"threads\": {threads}, \"subjects\": {}, \"rows\": {}, \"grid\": {g}, \"n_success\": {n_success}, \"near_ties\": {}, \
             \"load\": {}, \"read\": {t_read}, \"stages\": {{\"point\": {t_point}, \"bootstrap\": {t_boot}, \
             \"interval\": {t_interval}, \"all\": {all}}}, \"write\": {t_write}, \"cpu\": {}}}\n",
            p.nsub,
            d.group.len(),
            p.near_ties,
            if j == 0 { load } else { 0.0 },
            cpu_seconds() - cpu0
        );
        fs::write(format!("{prefix}.time.json"), log).map_err(|e| e.to_string())?;
    }
    Ok(())
}

fn main() {
    if let Err(e) = run() {
        eprintln!("cbkernel: {e}");
        std::process::exit(1);
    }
}
