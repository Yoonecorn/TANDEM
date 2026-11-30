// SPDX-License-Identifier: (MIT OR Apache-2.0) AND BSD-3-Clause
// Copyright (c) 2026 TANDEM contributors; upstream notices retained.
//! Serial GEMINI experimental lane. Formula source: sellerslab/gemini
//! e4fea9e1d4151f1f3ce46a8e976d57af6e6a388c (BSD-3-Clause).
//! Copyright (c) 2019 Broad Institute, Inc.; full notice reference/gemini/LICENSE.
mod collation;
mod exports;
mod priors;
pub mod provenance;
use priors::{Prior, Resolved};
pub mod significance;
use serde_json::{Value, json};
use std::collections::{HashMap, HashSet};
/// Opt-in diagnostic timing on stderr. It does not enter scientific output.
pub fn profile<T>(name: &str, f: impl FnOnce() -> T) -> T {
    if std::env::var_os("TANDEM_GEMINI_PROFILE").is_none() {
        return f();
    }
    let start = std::time::Instant::now();
    let result = f();
    eprintln!(
        "GEMINI_PROFILE {}",
        json!({"stage":name,"elapsed_ns":start.elapsed().as_nanos()})
    );
    result
}

#[derive(Debug, Clone, PartialEq)]
pub struct Error {
    pub category: &'static str,
    pub detail: String,
}
type Result<T> = std::result::Result<T, Error>;
fn err(c: &'static str, d: impl Into<String>) -> Error {
    Error {
        category: c,
        detail: d.into(),
    }
}
impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}: {}", self.category, self.detail)
    }
}
impl std::error::Error for Error {}

#[derive(Debug, Clone)]
pub struct Config {
    control: Value,
    controls: Vec<String>,
    prior_profile: Option<String>,
    iterations: usize,
    threshold: f64,
    force: bool,
    normalize: bool,
    constant: f64,
    concordance: f64,
    prior_shape: Prior,
    mean_x: Prior,
    sd_x: Prior,
    mean_xx: Prior,
    sd_xx: Prior,
    mean_y: Prior,
    sd_y: Prior,
    mean_s: Prior,
    sd_s: Prior,
    window: Option<usize>,
    monotonize: bool,
    pc_gene: Vec<String>,
    pc_threshold: Option<f64>,
    pc_weight: f64,
    significance: Option<significance::Request>,
}
impl Config {
    pub fn from_json(v: &Value) -> Result<Self> {
        let o = v
            .as_object()
            .ok_or_else(|| err("Settings", "expected object"))?;
        for k in o.keys() {
            if ![
                "control",
                "iterations",
                "threshold",
                "force",
                "normalize",
                "constant",
                "concordance",
                "prior_shape",
                "prior_profile",
                "mean_x",
                "sd_x",
                "mean_xx",
                "sd_xx",
                "mean_y",
                "sd_y",
                "mean_s",
                "sd_s",
                "window",
                "monotonize",
                "pc_gene",
                "pc_threshold",
                "pc_weight",
                "nc_pairs",
                "significance_profile",
                "mixture_iterations",
            ]
            .contains(&k.as_str())
            {
                return Err(err("UnsupportedOption", k));
            }
        }
        let control = o
            .get("control")
            .ok_or_else(|| err("Settings", "control required"))?
            .clone();
        let controls = match &control {
            Value::String(x) if !x.is_empty() => vec![x.clone()],
            Value::Array(v) if !v.is_empty() => v
                .iter()
                .map(|v| {
                    let x = v
                        .as_str()
                        .filter(|s| !s.is_empty())
                        .ok_or_else(|| err("Settings", "control identities"))?;
                    Ok(x.into())
                })
                .collect::<Result<Vec<_>>>()?,
            _ => {
                return Err(err(
                    "Settings",
                    "control must be a label or nonempty label list",
                ));
            }
        };
        let iterations = match o.get("iterations") {
            None => 20,
            Some(x) => usize::try_from(x.as_u64().ok_or_else(|| err("Settings", "iterations"))?)
                .map_err(|_| err("Settings", "iterations overflow"))?,
        };
        if iterations > 10000 {
            return Err(err("Settings", "iteration limit 10000"));
        }
        let threshold = match o.get("threshold") {
            None => 0.001,
            Some(x) => x
                .as_f64()
                .filter(|x| x.is_finite() && *x >= 0.)
                .ok_or_else(|| err("Settings", "threshold"))?,
        };
        let boolean = |k: &str, default| match o.get(k) {
            None => Ok(default),
            Some(x) => x.as_bool().ok_or_else(|| err("Settings", k)),
        };
        let number = |k: &str, default: f64, positive: bool| match o.get(k) {
            None => Ok(default),
            Some(x) => x
                .as_f64()
                .filter(|x| x.is_finite() && (!positive || *x > 0.))
                .ok_or_else(|| err("Settings", k)),
        };
        let window = match o.get("window") {
            None | Some(Value::Null) => None,
            Some(x) => Some(
                usize::try_from(x.as_u64().ok_or_else(|| err("Settings", "window"))?)
                    .map_err(|_| err("Settings", "window"))?,
            ),
        };
        let pc_gene = match o.get("pc_gene") {
            None => Vec::new(),
            Some(Value::String(x)) if !x.is_empty() => vec![x.clone()],
            Some(Value::Array(x)) => x
                .iter()
                .map(|x| {
                    x.as_str()
                        .filter(|s| !s.is_empty())
                        .map(String::from)
                        .ok_or_else(|| err("Settings", "pc_gene"))
                })
                .collect::<Result<Vec<_>>>()?,
            _ => return Err(err("Settings", "pc_gene")),
        };
        let pc_threshold = match o.get("pc_threshold") {
            None | Some(Value::Null) => None,
            Some(x) => Some(
                x.as_f64()
                    .filter(|x| x.is_finite())
                    .ok_or_else(|| err("Settings", "pc_threshold"))?,
            ),
        };
        let config = Self {
            controls,
            prior_profile: match o.get("prior_profile") {
                None => None,
                Some(v) => Some(
                    v.as_str()
                        .filter(|s| *s == "pinned_r_vector_order_v1")
                        .ok_or_else(|| err("PriorProfile", "expected pinned_r_vector_order_v1"))?
                        .into(),
                ),
            },
            significance: significance::Request::parse(o)?,
            constant: number("constant", 32., true)?,
            concordance: number("concordance", 1., false)?,
            prior_shape: Prior::parse(o, "prior_shape", 0.5, true)?,
            mean_x: Prior::parse(o, "mean_x", 1., false)?,
            sd_x: Prior::parse(o, "sd_x", 1., true)?,
            mean_xx: Prior::parse(o, "mean_xx", 1., false)?,
            sd_xx: Prior::parse(o, "sd_xx", 1., true)?,
            mean_y: Prior::parse(o, "mean_y", 0., false)?,
            sd_y: Prior::parse(o, "sd_y", 10., true)?,
            mean_s: Prior::parse(o, "mean_s", 0., false)?,
            sd_s: Prior::parse(o, "sd_s", 10., true)?,
            window,
            monotonize: boolean("monotonize", false)?,
            pc_gene,
            pc_threshold,
            pc_weight: number("pc_weight", 0.5, false)?,
            control,
            iterations,
            threshold,
            force: boolean("force", false)?,
            normalize: boolean("normalize", true)?,
        };
        let vectors = [
            &config.prior_shape,
            &config.mean_x,
            &config.sd_x,
            &config.mean_xx,
            &config.sd_xx,
            &config.mean_y,
            &config.sd_y,
            &config.mean_s,
            &config.sd_s,
        ]
        .iter()
        .any(|x| x.is_vector());
        if vectors && config.prior_profile.is_none() {
            return Err(err(
                "PriorProfile",
                "vector priors require explicit pinned_r_vector_order_v1",
            ));
        }
        if !vectors && config.prior_profile.is_some() {
            return Err(err("PriorProfile", "profile requires a vector prior"));
        }
        Ok(config)
    }
}
#[derive(Debug, Clone)]
pub struct Sample {
    pub column: String,
    pub sample: String,
    pub early: bool,
}
#[derive(Debug, Clone)]
pub struct Construct {
    pub id: String,
    pub guides: [String; 2],
    pub targets: [String; 2],
    pub tokens: Vec<String>,
    pub counts: Vec<u64>,
    pub source_row: usize,
}
#[derive(Debug, Clone)]
pub struct Input {
    counts_sha256: String,
    sample_map_sha256: String,
    source_columns: Vec<String>,
    column_order: Vec<usize>,
    samples: Vec<Sample>,
    rows: Vec<Construct>,
    filtered: Vec<String>,
}
fn lines(s: &str) -> Result<Vec<Vec<&str>>> {
    let mut out = Vec::new();
    for l in s.lines() {
        let l = l.strip_suffix('\r').unwrap_or(l);
        if l.is_empty() {
            return Err(err("Input", "blank row"));
        }
        out.push(l.split('\t').collect());
    }
    if out.is_empty() {
        return Err(err("Input", "empty file"));
    }
    Ok(out)
}
impl Input {
    pub fn parse(counts: &str, sample_map: &str) -> Result<Self> {
        let c = lines(counts)?;
        let s = lines(sample_map)?;
        if c[0].len() < 7
            || c[0][..5] != ["construct", "guide_a", "guide_b", "target_a", "target_b"]
            || s[0] != ["column", "sample", "tp"]
        {
            return Err(err("Header", "GEMINI header"));
        }
        let ns = c[0].len() - 5;
        if s.len() != ns + 1 {
            return Err(err("Alignment", "sample row count"));
        }
        let mut samples = Vec::new();
        let mut columns = HashSet::new();
        for (j, r) in s[1..].iter().enumerate() {
            if r.len() != 3
                || r.iter().any(|x| x.is_empty())
                || r[0] != c[0][j + 5]
                || !columns.insert(r[0])
                || !["ETP", "LTP"].contains(&r[2])
            {
                return Err(err("Alignment", "ordered complete sample mapping required"));
            }
            samples.push(Sample {
                column: r[0].into(),
                sample: r[1].into(),
                early: r[2] == "ETP",
            });
        }
        let mut ids = HashSet::new();
        let mut guide_map = HashMap::new();
        let mut rows = Vec::new();
        let mut filtered = Vec::new();
        let mut totals = vec![0u64; ns];
        for (i, r) in c[1..].iter().enumerate() {
            if r.len() != ns + 5 || r.iter().any(|x| x.is_empty()) {
                return Err(err("Input", format!("row {} shape/empty field", i + 2)));
            }
            if !ids.insert(r[0])
                || r[0] != format!("{};{}", r[1], r[2])
                || r[1..5]
                    .iter()
                    .any(|x| x.contains(';') || x.chars().any(char::is_control))
            {
                return Err(err("Identity", format!("row {}", i + 2)));
            }
            for k in 0..2 {
                if let Some(old) = guide_map.insert(r[k + 1], r[k + 3])
                    && old != r[k + 3]
                {
                    return Err(err("Mapping", format!("conflicting guide {}", r[k + 1])));
                }
            }
            let mut vals = Vec::new();
            for (j, t) in r[5..].iter().enumerate() {
                if !t.bytes().all(|b| b.is_ascii_digit()) {
                    return Err(err(
                        "Count",
                        format!("invalid token at row {} column {}", i + 2, j + 6),
                    ));
                }
                let n = t
                    .parse::<u64>()
                    .map_err(|_| err("Count", "integer overflow"))?;
                // Validate every source token, including rows later removed by GEMINI.
                if n > 1u64 << 53 {
                    return Err(err("Count", "exact float range exceeded"));
                }
                vals.push(n);
            }
            if r[3] == r[4] {
                filtered.push(r[0].into());
                continue;
            }
            for (j, n) in vals.iter().enumerate() {
                totals[j] = totals[j]
                    .checked_add(*n)
                    .filter(|x| *x <= 1u64 << 53)
                    .ok_or_else(|| err("Count", "library total exceeds exact float range"))?;
            }
            rows.push(Construct {
                id: r[0].into(),
                guides: [r[1].into(), r[2].into()],
                targets: [r[3].into(), r[4].into()],
                tokens: r[5..].iter().map(|s| s.to_string()).collect(),
                counts: vals,
                source_row: i + 2,
            });
        }
        if rows.len() < 2 {
            return Err(err("Empty", "fewer than two rows after same-target filter"));
        }
        if totals.contains(&0) {
            return Err(err("Count", "zero library total"));
        }
        let early: Vec<_> = samples
            .iter()
            .filter(|s| s.early)
            .map(|s| s.sample.as_str())
            .collect();
        let late: Vec<_> = samples
            .iter()
            .filter(|s| !s.early)
            .map(|s| s.sample.as_str())
            .collect();
        if early.is_empty() || late.is_empty() {
            return Err(err("Samples", "ETP and LTP required"));
        }
        let overlap = late.iter().any(|x| early.contains(x));
        if (overlap && late.iter().any(|x| !early.contains(x)))
            || (!overlap && early.iter().any(|x| *x != early[0]))
        {
            return Err(err(
                "UnsupportedDesign",
                "mixed or multiple unmatched ETP sample labels",
            ));
        }
        let source_columns = samples.iter().map(|s| s.column.clone()).collect();
        let mut column_order: Vec<_> = (0..ns).collect();
        column_order.sort_by_key(|j| !samples[*j].early);
        samples = column_order.iter().map(|j| samples[*j].clone()).collect();
        for row in &mut rows {
            row.counts = column_order.iter().map(|j| row.counts[*j]).collect();
            row.tokens = column_order
                .iter()
                .map(|j| row.tokens[*j].clone())
                .collect();
        }
        Ok(Self {
            counts_sha256: provenance::digest(counts.as_bytes()),
            sample_map_sha256: provenance::digest(sample_map.as_bytes()),
            source_columns,
            column_order,
            samples,
            rows,
            filtered,
        })
    }
}
fn unique(v: impl IntoIterator<Item = String>) -> Vec<String> {
    let mut seen = HashSet::new();
    v.into_iter().filter(|s| seen.insert(s.clone())).collect()
}
fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(f64::total_cmp);
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        (v[n / 2 - 1] + v[n / 2]) / 2.
    }
}
// R sums use extended accumulation on this host. Compensated summation keeps
// reduction error bounded without changing operation order of scalar formulas.
fn sum(v: impl IntoIterator<Item = f64>) -> f64 {
    let (mut s, mut c) = (0., 0.);
    for x in v {
        let t = s + x;
        c += if s.abs() >= x.abs() {
            (s - t) + x
        } else {
            (x - t) + s
        };
        s = t;
    }
    s + c
}
fn avg(v: &[f64]) -> f64 {
    sum(v.iter().copied()) / v.len() as f64
}
fn matrix(rows: &[String], cols: &[String], v: &[Vec<f64>]) -> Value {
    json!({"rows":rows,"columns":cols,"values":v})
}
fn vector(names: Option<&[String]>, v: &[f64]) -> Value {
    json!({"names":names,"values":v})
}
#[derive(Clone)]
struct Model {
    capture: bool,
    cfg: Config,
    priors: Resolved,
    pub input: Input,
    pub samples: Vec<String>,
    pub genes: Vec<String>,
    pub guides: Vec<String>,
    pub pairs: Vec<String>,
    pub xx_names: Vec<String>,
    pub lfc: Vec<Vec<f64>>,
    pub normalized: Vec<Vec<f64>>,
    pub x: Vec<f64>,
    pub x2: Vec<f64>,
    pub xx: Vec<f64>,
    pub xx2: Vec<f64>,
    pub y: Vec<Vec<f64>>,
    pub y2: Vec<Vec<f64>>,
    pub s: Vec<Vec<f64>>,
    pub s2: Vec<Vec<f64>>,
    pub alpha: Vec<Vec<f64>>,
    pub beta: Vec<Vec<f64>>,
    pub beta_prior: Vec<Vec<f64>>,
    pub residuals: Vec<Vec<f64>>,
    pub mae: Vec<f64>,
    pair_g: Vec<[usize; 2]>,
    row_g: Vec<[Option<usize>; 2]>,
    row_i: Vec<[Option<usize>; 2]>,
    row_pair: Vec<Option<usize>>,
    row_xx: Vec<Option<usize>>,
    guide_rows: Vec<Vec<usize>>,
    guide_gene: Vec<usize>,
    pair_rows: Vec<Vec<usize>>,
    xx_rows: Vec<usize>,
    xx_index: HashMap<String, usize>,
}
impl Model {
    fn snapshot(&self, level: usize) -> Value {
        let ids: Vec<_> = self.input.rows.iter().map(|r| r.id.clone()).collect();
        let mut o = serde_json::Map::new();
        for (k, v) in [("x", &self.x), ("x2", &self.x2)] {
            o.insert(k.into(), vector(Some(&self.guides), v));
        }
        for (k, v) in [("xx", &self.xx), ("xx2", &self.xx2)] {
            o.insert(k.into(), vector(Some(&self.xx_names), v));
        }
        if level >= 2 {
            for (k, v) in [("y", &self.y), ("y2", &self.y2)] {
                o.insert(k.into(), matrix(&self.genes, &self.samples, v));
            }
        }
        if level >= 3 {
            for (k, v) in [("s", &self.s), ("s2", &self.s2)] {
                o.insert(k.into(), matrix(&self.pairs, &self.samples, v));
            }
        }
        if level >= 4 {
            for (k, v) in [
                ("alpha", &self.alpha),
                ("beta", &self.beta),
                ("beta_prior", &self.beta_prior),
            ] {
                o.insert(k.into(), matrix(&ids, &self.samples, v));
            }
            o.insert(
                "prior_shape".into(),
                vector(Some(&self.priors.shape_names), &self.priors.shape_update),
            );
        }
        if level >= 5 {
            o.insert(
                "residuals".into(),
                if self.row_g.iter().any(|g|g==&[None,None]){json!({"rows":ids,"columns":self.samples,"values":self.residuals.iter().enumerate().map(|(r,row)|row.iter().map(|v|if self.row_g[r]==[None,None]{json!("NA")}else{json!(v)}).collect::<Vec<_>>()).collect::<Vec<_>>()})}else{matrix(&ids, &self.samples, &self.residuals)},
            );
            o.insert("mae".into(), vector(None, &self.mae));
        }
        Value::Object(o)
    }
    fn check(&self) -> Result<()> {
        let arrays = [
            &self.y,
            &self.y2,
            &self.s,
            &self.s2,
            &self.alpha,
            &self.beta,
            &self.beta_prior,
            &self.lfc,
        ];
        if arrays
            .iter()
            .flat_map(|m| m.iter().flatten())
            .chain(self.x.iter())
            .chain(self.x2.iter())
            .chain(self.xx.iter())
            .chain(self.xx2.iter())
            .chain(self.mae.iter())
            .any(|x| !x.is_finite())
        {
            return Err(err("NonFinite", "model state"));
        }
        if self.beta.iter().flatten().any(|x| *x <= 0.) {
            return Err(err("Uncertainty", "nonpositive beta"));
        }
        Ok(())
    }
    fn push(&self, cps: &mut Vec<Value>, stage: &str, level: usize) {
        if !self.capture {
            return;
        }
        let snapshot = profile("checkpoint_capture", || self.snapshot(level));
        cps.push(json!({"stage":stage,"model":snapshot}));
    }
    fn new(input: Input, cfg: &Config) -> Result<Self> {
        let n = input.rows.len();
        if let Some(w) = cfg.window
            && w.checked_mul(2)
                .and_then(|x| x.checked_add(3))
                .is_none_or(|x| n < x)
        {
            return Err(err("Window", "at least 2*window+3 prepared rows required"));
        }
        let ns = input.samples.len();
        let samples = unique(
            input
                .samples
                .iter()
                .filter(|s| !s.early)
                .map(|s| s.sample.clone()),
        );
        let m = samples.len();
        let genes = unique(
            (0..2)
                .flat_map(|k| input.rows.iter().map(move |r| r.targets[k].clone()))
                .filter(|g| !cfg.controls.contains(g)),
        );
        if cfg.pc_gene.iter().any(|g| !genes.contains(g)) {
            return Err(err(
                "ScoreControl",
                "positive control is absent from noncontrol genes",
            ));
        }
        let guides = unique((0..2).flat_map(|k| {
            input
                .rows
                .iter()
                .filter(move |r| !cfg.controls.contains(&r.targets[k]))
                .map(move |r| r.guides[k].clone())
        }));
        let gm: HashMap<_, _> = genes
            .iter()
            .enumerate()
            .map(|(i, g)| (g.clone(), i))
            .collect();
        let im: HashMap<_, _> = guides
            .iter()
            .enumerate()
            .map(|(i, g)| (g.clone(), i))
            .collect();
        let collator = collation::Collator::new()?;
        let mut pair_g = Vec::new();
        let mut pairs = Vec::new();
        let mut row_pair = Vec::new();
        let mut row_xx = Vec::new();
        let mut xx_names = Vec::new();
        let mut xx_rows = Vec::new();
        let mut pair_rows: Vec<Vec<usize>> = Vec::new();
        let mut row_g = Vec::new();
        let mut row_i = Vec::new();
        let mut guide_rows = vec![Vec::new(); guides.len()];
        let mut guide_gene = vec![0; guides.len()];
        for (r, c) in input.rows.iter().enumerate() {
            let g = [
                gm.get(&c.targets[0]).copied(),
                gm.get(&c.targets[1]).copied(),
            ];
            let i = [im.get(&c.guides[0]).copied(), im.get(&c.guides[1]).copied()];
            for k in 0..2 {
                if let Some(ix) = i[k] {
                    guide_rows[ix].push(r);
                    guide_gene[ix] =
                        g[k].ok_or_else(|| err("Mapping", "guide/control mismatch"))?;
                }
            }
            if g[0].is_some() && g[1].is_some() {
                let (mut a, mut b) = (&c.targets[0], &c.targets[1]);
                let ord = collator.compare(a, b)?;
                if ord == std::cmp::Ordering::Equal && a != b {
                    return Err(err(
                        "UnsupportedOrdering",
                        "distinct labels collate equally",
                    ));
                }
                if ord == std::cmp::Ordering::Greater {
                    std::mem::swap(&mut a, &mut b);
                }
                let key = format!("{a};{b}");
                let p = match pairs.iter().position(|x| *x == key) {
                    Some(p) => p,
                    None => {
                        pairs.push(key);
                        pair_g.push([gm[a], gm[b]]);
                        pair_rows.push(Vec::new());
                        pairs.len() - 1
                    }
                };
                pair_rows[p].push(r);
                row_pair.push(Some(p));
                row_xx.push(Some(xx_names.len()));
                xx_names.push(c.id.clone());
                xx_rows.push(r);
            } else {
                row_pair.push(None);
                row_xx.push(None);
            }
            row_g.push(g);
            row_i.push(i);
        }
        if pairs.is_empty() {
            return Err(err("Empty", "no noncontrol pairs"));
        }
        let totals: Vec<f64> = (0..ns)
            .map(|j| input.rows.iter().map(|r| r.counts[j]).sum::<u64>() as f64)
            .collect();
        let scale = sum(totals.iter().copied()) / ns as f64;
        let mut norm = vec![vec![0.; ns]; n];
        let mut med = vec![vec![0.; ns]; n];
        for j in 0..ns {
            let mut logs = Vec::new();
            for (r, c) in input.rows.iter().enumerate() {
                norm[r][j] = c.counts[j] as f64 / totals[j] * scale + cfg.constant;
                let val = if cfg.normalize {
                    norm[r][j]
                } else {
                    c.counts[j] as f64
                };
                if val <= 0. {
                    return Err(err("NonFinite", "log2 nonpositive count"));
                }
                logs.push(val.log2());
            }
            let center = median(logs.clone());
            for r in 0..n {
                med[r][j] = logs[r] - center;
            }
        }
        let all_early: Vec<_> = input
            .samples
            .iter()
            .enumerate()
            .filter(|(_, s)| s.early)
            .map(|(j, _)| j)
            .collect();
        let shared = !input
            .samples
            .iter()
            .any(|s| s.early && samples.contains(&s.sample));
        let mut lfc = vec![vec![0.; m]; n];
        for (j, name) in samples.iter().enumerate() {
            let early: Vec<_> = if shared {
                all_early.clone()
            } else {
                input
                    .samples
                    .iter()
                    .enumerate()
                    .filter(|(_, s)| s.early && &s.sample == name)
                    .map(|(j, _)| j)
                    .collect()
            };
            let late: Vec<_> = input
                .samples
                .iter()
                .enumerate()
                .filter(|(_, s)| !s.early && &s.sample == name)
                .map(|(j, _)| j)
                .collect();
            for r in 0..n {
                lfc[r][j] = avg(&late.iter().map(|k| med[r][*k]).collect::<Vec<_>>())
                    - avg(&early.iter().map(|k| med[r][*k]).collect::<Vec<_>>());
            }
        }
        let xx_index = xx_names
            .iter()
            .enumerate()
            .map(|(i, id)| (id.clone(), i))
            .collect();
        let shape_initial = cfg.prior_shape.named(&samples, "prior_shape", true)?;
        let (shape_names, shape_update) = cfg.prior_shape.stored_shape(&samples);
        let priors = Resolved {
            shape_initial,
            shape_names,
            shape_update,
            mean_x: cfg.mean_x.named(&guides, "mean_x", false)?,
            sd_x: cfg.sd_x.named(&guides, "sd_x", false)?,
            mean_xx: cfg.mean_xx.named(&xx_names, "mean_xx", false)?,
            sd_xx: cfg.sd_xx.named(&xx_names, "sd_xx", false)?,
            mean_y: cfg.mean_y.positional(m, "mean_y")?,
            sd_y: cfg.sd_y.positional(m, "sd_y")?,
            mean_s: cfg.mean_s.positional(m, "mean_s")?,
            sd_s: cfg.sd_s.positional(m, "sd_s")?,
        };
        let alpha = vec![priors.shape_initial.clone(); n];
        let ni = guides.len();
        let nx = xx_names.len();
        let ng = genes.len();
        let np = pairs.len();
        Ok(Self {
            capture: true,
            cfg: cfg.clone(),
            priors,
            input,
            samples,
            genes,
            guides,
            pairs,
            xx_names,
            lfc,
            normalized: norm,
            x: vec![cfg.concordance; ni],
            x2: vec![cfg.concordance.powi(2); ni],
            xx: vec![cfg.concordance; nx],
            xx2: vec![cfg.concordance.powi(2); nx],
            y: vec![vec![0.; m]; ng],
            y2: vec![vec![0.; m]; ng],
            s: vec![vec![0.; m]; np],
            s2: vec![vec![0.; m]; np],
            alpha,
            beta: vec![vec![0.; m]; n],
            beta_prior: vec![],
            residuals: vec![],
            mae: vec![],
            pair_g,
            row_g,
            row_i,
            row_pair,
            row_xx,
            guide_rows,
            guide_gene,
            pair_rows,
            xx_rows,
            xx_index,
        })
    }
    fn initialize_y_s(&mut self, cps: &mut Vec<Value>) {
        let m = self.samples.len();
        for g in 0..self.genes.len() {
            let all: Vec<_> = (0..self.input.rows.len())
                .filter(|r| self.row_g[*r].contains(&Some(g)))
                .collect();
            let ctrl: Vec<_> = all
                .iter()
                .copied()
                .filter(|r| self.row_g[*r].contains(&None))
                .collect();
            let rows = if ctrl.is_empty() { all } else { ctrl };
            for j in 0..m {
                self.y[g][j] = median(rows.iter().map(|r| self.lfc[*r][j]).collect());
                self.y2[g][j] = self.y[g][j].powi(2);
            }
        }
        self.push(cps, "initialize_y", 2);
        for p in 0..self.pairs.len() {
            let [g, h] = self.pair_g[p];
            for j in 0..m {
                self.s[p][j] = median(self.pair_rows[p].iter().map(|r| self.lfc[*r][j]).collect())
                    - self.y[g][j]
                    - self.y[h][j];
                self.s2[p][j] = self.s[p][j].powi(2);
            }
        }
        self.push(cps, "initialize_s", 3);
    }
    fn initialize_tau(&mut self) -> Result<()> {
        let n = self.input.rows.len();
        let ns = self.input.samples.len();
        let names = unique(self.input.samples.iter().map(|s| s.sample.clone()));
        let shared = !self
            .input
            .samples
            .iter()
            .any(|s| s.early && self.samples.contains(&s.sample));
        // Tau always uses normalized counts, independent of LFC normalize flag.
        let mut logs = vec![vec![0.; ns]; n];
        for j in 0..ns {
            let v: Vec<_> = self.normalized.iter().map(|r| r[j].log2()).collect();
            let ctr = median(v.clone());
            for r in 0..n {
                logs[r][j] = v[r] - ctr;
            }
        }
        let groups: Vec<(String, bool)> = if shared {
            names.iter().map(|x| (x.clone(), false)).collect()
        } else {
            self.samples
                .iter()
                .map(|x| (x.clone(), false))
                .chain(
                    unique(
                        self.input
                            .samples
                            .iter()
                            .filter(|s| s.early)
                            .map(|s| s.sample.clone()),
                    )
                    .into_iter()
                    .map(|x| (x, true)),
                )
                .collect()
        };
        let mut means = vec![vec![0.; groups.len()]; n];
        let mut sds = vec![vec![f64::NAN; groups.len()]; n];
        for (j, (name, early)) in groups.iter().enumerate() {
            let inds: Vec<_> = self
                .input
                .samples
                .iter()
                .enumerate()
                .filter(|(_, s)| &s.sample == name && (shared || s.early == *early))
                .map(|(j, _)| j)
                .collect();
            for r in 0..n {
                means[r][j] = avg(&inds.iter().map(|k| logs[r][*k]).collect::<Vec<_>>());
            }
            if inds.len() > 1 {
                for r in 0..n {
                    let vals: Vec<_> = inds.iter().map(|k| logs[r][*k]).collect();
                    let mean = avg(&vals);
                    let mut d = avg(&vals.iter().map(|x| x - mean).collect::<Vec<_>>());
                    let mean = mean + d;
                    d = sum(vals.iter().map(|x| (x - mean).powi(2))) / (vals.len() - 1) as f64;
                    sds[r][j] = d.sqrt();
                }
            }
        }
        if let Some(w) = self.cfg.window {
            for j in 0..groups.len() {
                if sds.iter().all(|r| r[j].is_nan()) {
                    continue;
                }
                let mut order: Vec<_> = (0..n).collect();
                order.sort_by(|a, b| means[*a][j].total_cmp(&means[*b][j]));
                let vars: Vec<_> = order.iter().map(|r| sds[*r][j].powi(2)).collect();
                let mut smooth = vec![0.; n];
                smooth[..=w].fill(avg(&vars[..2 * w + 1]));
                smooth[n - w - 1..].fill(avg(&vars[n - 2 * w - 1..]));
                for k in w + 1..n - w - 1 {
                    smooth[k] =
                        smooth[k - 1] + (vars[k + w + 1] - vars[k - w]) / (2 * w + 1) as f64;
                }
                if self.cfg.monotonize {
                    for k in (0..n - 1).rev() {
                        if !smooth[k + 1].is_nan() {
                            smooth[k] = smooth[k + 1].max(smooth[k]);
                        }
                    }
                }
                for (k, r) in order.into_iter().enumerate() {
                    sds[r][j] = smooth[k].sqrt();
                }
            }
        }
        let available = sds.iter().flatten().any(|x| x.is_finite());
        if available {
            // Multi helper fills late columns first, then recomputes median for early.
            let cuts = if shared {
                vec![(0, groups.len())]
            } else {
                vec![(0, self.samples.len()), (self.samples.len(), groups.len())]
            };
            for (a, b) in cuts {
                let med = median(
                    sds.iter()
                        .flatten()
                        .filter(|x| x.is_finite())
                        .copied()
                        .collect(),
                );
                for j in a..b {
                    if sds.iter().all(|r| r[j].is_nan()) {
                        for r in &mut sds {
                            r[j] = med;
                        }
                    }
                }
            }
        }
        if available {
            for j in 0..groups.len() {
                let med = median(sds.iter().map(|r| r[j]).filter(|x| x.is_finite()).collect());
                for row in &mut sds {
                    if row[j].is_nan() {
                        row[j] = med;
                    }
                }
            }
        }
        for (j, name) in self.samples.iter().enumerate() {
            let late = groups.iter().position(|(x, e)| x == name && !*e).unwrap();
            let early = if shared {
                groups
                    .iter()
                    .position(|(x, _)| {
                        *x == self.input.samples.iter().find(|s| s.early).unwrap().sample
                    })
                    .unwrap()
            } else {
                groups
                    .iter()
                    .position(|(x, e)| x == name && *e)
                    .ok_or_else(|| err("Samples", "missing matched early"))?
            };
            for (r, row) in sds.iter().enumerate() {
                self.beta[r][j] = if !available {
                    0.2 * self.priors.shape_initial[j]
                } else if shared {
                    (row[late].powi(2) + row[early].powi(2) + 2. * 1e-2)
                        * self.priors.shape_initial[j]
                } else {
                    self.priors.shape_initial[j] * row[late].powi(2)
                        + row[early].powi(2)
                        + 2. * 1e-2
                };
            }
        }
        self.beta_prior = self.beta.clone();
        Ok(())
    }
    fn mae_update(&mut self) {
        let m = self.samples.len();
        self.residuals = vec![vec![0.; m]; self.input.rows.len()];
        for r in 0..self.input.rows.len() {
            for j in 0..m {
                let mut v = self.lfc[r][j];
                for k in 0..2 {
                    if let (Some(i), Some(g)) = (self.row_i[r][k], self.row_g[r][k]) {
                        v -= self.x[i] * self.y[g][j];
                    }
                }
                if let (Some(x), Some(p)) = (self.row_xx[r], self.row_pair[r]) {
                    v -= self.xx[x] * self.s[p][j];
                }
                self.residuals[r][j] = if self.row_g[r] == [None, None] { 0. } else { v };
            }
        }
        let observed = self.row_g.iter().filter(|g| **g != [None, None]).count();
        self.mae.push(
            sum((0..m).flat_map(|j| self.residuals.iter().map(move |r| r[j].abs())))
                / (observed * m) as f64,
        );
    }
    fn tau(&self, r: usize, j: usize) -> f64 {
        self.alpha[r][j] / self.beta[r][j]
    }
    fn x_update_one(&self, i: usize) -> (f64, f64) {
        let g = self.guide_gene[i];
        let m = self.samples.len();
        let mut per = Vec::new();
        let mut den = Vec::new();
        for j in 0..m {
            let mut nt = Vec::new();
            let mut ct = Vec::new();
            let mut ts = Vec::new();
            for &r in &self.guide_rows[i] {
                let k = if self.row_i[r][0] == Some(i) { 1 } else { 0 };
                let t = self.tau(r, j);
                ts.push(t);
                if let (Some(h), Some(hj), Some(x), Some(p)) = (
                    self.row_g[r][k],
                    self.row_i[r][k],
                    self.row_xx[r],
                    self.row_pair[r],
                ) {
                    nt.push(
                        t * (self.lfc[r][j]
                            - self.x[hj] * self.y[h][j]
                            - self.xx[x] * self.s[p][j]),
                    );
                } else {
                    ct.push(t * self.lfc[r][j]);
                }
            }
            per.push(self.y[g][j] * (sum(nt) + sum(ct)));
            den.push(sum(ts) * self.y2[g][j]);
        }
        let d = 1. / self.priors.sd_x[i].powi(2) + sum(den);
        let v = (self.priors.mean_x[i] / self.priors.sd_x[i].powi(2) + sum(per)) / d;
        (v, v * v + 1. / d)
    }
    fn update_x(&mut self) {
        let x_start = std::time::Instant::now();
        let m = self.samples.len();
        let mut groups = [Vec::new(), Vec::new(), Vec::new()];
        for i in 0..self.guides.len() {
            let a = self
                .input
                .rows
                .iter()
                .any(|r| r.guides[0] == self.guides[i]);
            let b = self
                .input
                .rows
                .iter()
                .any(|r| r.guides[1] == self.guides[i]);
            groups[if a && b {
                2
            } else if a {
                0
            } else {
                1
            }]
            .push(i);
        }
        for group in &groups[..2] {
            let vals: Vec<_> = group.iter().map(|i| self.x_update_one(*i)).collect();
            for (&i, (v, v2)) in group.iter().zip(vals) {
                self.x[i] = v;
                self.x2[i] = v2;
            }
        }
        for &i in &groups[2] {
            let (v, v2) = self.x_update_one(i);
            self.x[i] = v;
            self.x2[i] = v2;
        }
        if std::env::var_os("TANDEM_GEMINI_PROFILE").is_some() {
            eprintln!(
                "GEMINI_PROFILE {}",
                json!({"stage":"fit_x_guides","elapsed_ns":x_start.elapsed().as_nanos()})
            );
        }
        let xx_start = std::time::Instant::now();
        for (x, &r) in self.xx_rows.iter().enumerate() {
            let c = &self.input.rows[r];
            let reverse = format!("{};{}", c.guides[1], c.guides[0]);
            let mut rows = vec![r];
            if let Some(&rx) = self.xx_index.get(&reverse) {
                rows.push(self.xx_rows[rx]);
            }
            let mut num = Vec::new();
            let mut den = Vec::new();
            for j in 0..m {
                for &r in &rows {
                    let [g, h] = self.row_g[r].map(Option::unwrap);
                    let [i, k] = self.row_i[r].map(Option::unwrap);
                    let p = self.row_pair[r].unwrap();
                    num.push(
                        self.s[p][j]
                            * self.tau(r, j)
                            * (self.lfc[r][j]
                                - self.x[i] * self.y[g][j]
                                - self.x[k] * self.y[h][j]),
                    );
                    den.push(self.s2[p][j] * self.tau(r, j));
                }
            }
            let d = 1. / self.priors.sd_xx[x].powi(2) + sum(den);
            self.xx[x] = (self.priors.mean_xx[x] / self.priors.sd_xx[x].powi(2) + sum(num)) / d;
            self.xx2[x] = self.xx[x].powi(2) + 1. / d;
        }
        if std::env::var_os("TANDEM_GEMINI_PROFILE").is_some() {
            eprintln!(
                "GEMINI_PROFILE {}",
                json!({"stage":"fit_xx_pairs","elapsed_ns":xx_start.elapsed().as_nanos()})
            );
        }
    }
    // Preserve source operand order in serial guide accumulation.
    #[allow(clippy::assign_op_pattern)]
    fn update_y(&mut self) {
        let m = self.samples.len();
        for g in 0..self.genes.len() {
            for j in 0..m {
                let mut num = 0.;
                let mut den = 0.;
                for i in 0..self.guides.len() {
                    if self.guide_gene[i] != g {
                        continue;
                    }
                    let mut nt = Vec::new();
                    let mut ct = Vec::new();
                    let mut dd = Vec::new();
                    for &r in &self.guide_rows[i] {
                        let k = if self.row_i[r][0] == Some(i) { 1 } else { 0 };
                        let t = self.tau(r, j);
                        dd.push(self.x2[i] * t);
                        if let (Some(h), Some(hj), Some(x), Some(p)) = (
                            self.row_g[r][k],
                            self.row_i[r][k],
                            self.row_xx[r],
                            self.row_pair[r],
                        ) {
                            nt.push(
                                (self.x[i] * t)
                                    * (self.lfc[r][j]
                                        - self.x[hj] * self.y[h][j]
                                        - self.xx[x] * self.s[p][j]),
                            );
                        } else {
                            ct.push((self.x[i] * t) * self.lfc[r][j]);
                        }
                    }
                    num = (sum(nt) + sum(ct)) + num;
                    den += sum(dd);
                }
                let d = 1. / self.priors.sd_y[j].powi(2) + den;
                self.y[g][j] = (self.priors.mean_y[j] / self.priors.sd_y[j].powi(2) + num) / d;
                self.y2[g][j] = self.y[g][j].powi(2) + 1. / d;
            }
        }
    }
    fn update_s(&mut self) {
        let m = self.samples.len();
        for p in 0..self.pairs.len() {
            for j in 0..m {
                let mut num = Vec::new();
                let mut den = Vec::new();
                for &r in &self.pair_rows[p] {
                    let [g, h] = self.row_g[r].map(Option::unwrap);
                    let [i, k] = self.row_i[r].map(Option::unwrap);
                    let x = self.row_xx[r].unwrap();
                    let t = self.tau(r, j);
                    num.push(
                        (self.xx[x] * t)
                            * (self.lfc[r][j]
                                - self.x[i] * self.y[g][j]
                                - self.x[k] * self.y[h][j]),
                    );
                    den.push(self.xx2[x] * t);
                }
                let d = 1. / self.priors.sd_s[j].powi(2) + sum(den);
                self.s[p][j] = (self.priors.mean_s[j] / self.priors.sd_s[j].powi(2) + sum(num)) / d;
                self.s2[p][j] = self.s[p][j].powi(2) + 1. / d;
            }
        }
    }
    fn update_tau(&mut self) {
        for r in 0..self.input.rows.len() {
            for j in 0..self.samples.len() {
                let z = self.lfc[r][j];
                let mut v = z * z;
                if let (Some(g), Some(h), Some(i), Some(k), Some(x), Some(p)) = (
                    self.row_g[r][0],
                    self.row_g[r][1],
                    self.row_i[r][0],
                    self.row_i[r][1],
                    self.row_xx[r],
                    self.row_pair[r],
                ) {
                    let a = self.x[i] * self.y[g][j];
                    let b = self.x[k] * self.y[h][j];
                    let c = self.xx[x] * self.s[p][j];
                    v = v - 2. * z * (a + b + c)
                        + self.x2[i] * self.y2[g][j]
                        + 2. * self.x[i] * self.y[g][j] * (b + c)
                        + self.x2[k] * self.y2[h][j]
                        + self.xx2[x] * self.s2[p][j]
                        + 2. * self.x[k] * self.y[h][j] * self.xx[x] * self.s[p][j];
                } else {
                    for k in 0..2 {
                        if let (Some(g), Some(i)) = (self.row_g[r][k], self.row_i[r][k]) {
                            v = v + self.x2[i] * self.y2[g][j] - 2. * z * self.x[i] * self.y[g][j];
                        }
                    }
                }
                self.alpha[r][j] = self.priors.shape_update[j] + 0.5;
                self.beta[r][j] = self.beta_prior[r][j] + 0.5 * v;
            }
        }
    }
    fn scores(&self) -> Value {
        let mut strong = vec![vec![Some(0.); self.samples.len()]; self.pairs.len()];
        let mut leth = strong.clone();
        let mut recovery = strong.clone();
        for j in 0..self.samples.len() {
            let mut ys: Vec<_> = self.y.iter().map(|r| r[j]).collect();
            ys.sort_by(f64::total_cmp);
            let h = (ys.len() - 1) as f64 * 0.01;
            let lo = h.floor() as usize;
            let hi = h.ceil() as usize;
            let q = if lo == hi {
                ys[lo]
            } else {
                (1. - (h - lo as f64)) * ys[lo] + (h - lo as f64) * ys[hi]
            };
            let threshold = if !self.cfg.pc_gene.is_empty() {
                median(
                    self.cfg
                        .pc_gene
                        .iter()
                        .map(|g| self.y[self.genes.iter().position(|x| x == g).unwrap()][j])
                        .collect(),
                ) * self.cfg.pc_weight
            } else if let Some(t) = self.cfg.pc_threshold {
                t
            } else {
                q * self.cfg.pc_weight
            };
            for p in 0..self.pairs.len() {
                let [g, h] = self.pair_g[p];
                let (a, b, s) = (self.y[g][j], self.y[h][j], self.s[p][j]);
                strong[p][j] = Some(s.abs() - a.abs().max(b.abs()));
                leth[p][j] = if a < threshold || b < threshold {
                    None
                } else {
                    Some(((a.min(b) - s) - a) - b)
                };
                recovery[p][j] = if a > threshold && b > threshold {
                    None
                } else {
                    Some(((s + a) + b) - a.min(b))
                };
            }
        }
        let mut o = serde_json::Map::new();
        for (k, v) in [
            ("strong", strong),
            ("sensitive_lethality", leth),
            ("sensitive_recovery", recovery),
        ] {
            if v.iter().flatten().any(Option::is_some) {
                let values: Vec<Vec<Value>> = v
                    .iter()
                    .map(|r| {
                        r.iter()
                            .map(|x| match x {
                                Some(v) => json!(v),
                                None => json!("NA"),
                            })
                            .collect()
                    })
                    .collect();
                o.insert(
                    k.into(),
                    json!({"rows":self.pairs,"columns":self.samples,"values":values}),
                );
            }
        }
        Value::Object(o)
    }
}
/// Structured checkpoints are qualification infrastructure, not a release schema.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutputMode {
    Legacy,
    Qualification,
    Standard,
}
pub fn analyze(input: Input, cfg: &Config) -> Result<Value> {
    execute(input, cfg, OutputMode::Legacy)
}
pub fn analyze_with_mode(input: Input, cfg: &Config, mode: OutputMode) -> Result<Value> {
    execute(input, cfg, mode)
}
fn execute(input: Input, cfg: &Config, mode: OutputMode) -> Result<Value> {
    let mut m = profile("mapping_normalization_matrix_creation", || {
        Model::new(input, cfg)
    })?;
    m.capture = mode != OutputMode::Standard;
    let mut cps = Vec::new();
    m.push(&mut cps, "initialize_x", 1);
    profile("initialize_y_s_with_checkpoints", || {
        m.initialize_y_s(&mut cps)
    });
    profile("initialize_tau", || m.initialize_tau())?;
    m.check()?;
    m.push(&mut cps, "initialize_tau", 4);
    profile("residual_mae", || m.mae_update());
    m.push(&mut cps, "update_mae", 5);
    let mut terminal = "success";
    let mut message = String::new();
    for _ in 0..cfg.iterations {
        profile("fit_x_xx", || m.update_x());
        m.check()?;
        m.push(&mut cps, "update_x_pb", 5);
        profile("fit_y", || m.update_y());
        m.check()?;
        m.push(&mut cps, "update_y_pb", 5);
        profile("fit_s", || m.update_s());
        m.check()?;
        m.push(&mut cps, "update_s_pb", 5);
        profile("update_uncertainty", || m.update_tau());
        m.check()?;
        m.push(&mut cps, "update_tau_pb", 5);
        profile("residual_mae", || m.mae_update());
        m.check()?;
        m.push(&mut cps, "update_mae", 5);
        let n = m.mae.len();
        if (m.mae[n - 1] - m.mae[n - 2]).abs() < cfg.threshold {
            break;
        }
        if !cfg.force && m.mae[n - 1] > m.mae[n - 2] {
            terminal = "error";
            message = "Model not converging! Please adjust parameters and try again.".into();
            break;
        }
    }
    if mode == OutputMode::Standard {
        return profile("standard_output_assembly", || {
            exports::standard_result(&m, cfg, terminal, &message)
        });
    }
    let output_start = std::time::Instant::now();
    let ids: Vec<_> = m.input.rows.iter().map(|r| r.id.clone()).collect();
    let cols: Vec<_> = m.input.samples.iter().map(|s| s.column.clone()).collect();
    let counts: Vec<Vec<u64>> = m.input.rows.iter().map(|r| r.counts.clone()).collect();
    let mut preprocessing = json!({"LFC":matrix(&ids,&m.samples,&m.lfc)});
    if cfg.normalize {
        preprocessing["normalized_counts"] = matrix(&ids, &cols, &m.normalized);
    }
    let mut out = json!({"status":terminal,"preprocessing":preprocessing,"checkpoints":cps,"final":m.snapshot(5),"scores":m.scores(),"prepared":{"counts":{"rows":ids,"columns":cols,"values":counts},"guides":m.input.rows.iter().map(|r|json!({"rowname":r.id,"A":r.targets[0],"B":r.targets[1]})).collect::<Vec<_>>(),"samples":m.input.samples.iter().map(|s|json!({"colname":s.column,"samplename":s.sample,"TP":if s.early{"ETP"}else{"LTP"}})).collect::<Vec<_>>()},"metadata":{"schema":"tandem-gemini-experimental-1","method":"gemini","profile":"pinned_r_default_scalar_cavi","provider":"rust_f64_compensated_reductions","ordering_provider":crate::collation::PROVIDER,"reference":"e4fea9e1d4151f1f3ce46a8e976d57af6e6a388c","settings":{"control":cfg.control,"normalize":cfg.normalize,"iterations":cfg.iterations,"threshold":cfg.threshold,"force":cfg.force,"constant":cfg.constant,"concordance":cfg.concordance,"prior_shape":cfg.prior_shape.json(),"mean_x":cfg.mean_x.json(),"sd_x":cfg.sd_x.json(),"mean_xx":cfg.mean_xx.json(),"sd_xx":cfg.sd_xx.json(),"mean_y":cfg.mean_y.json(),"sd_y":cfg.sd_y.json(),"mean_s":cfg.mean_s.json(),"sd_s":cfg.sd_s.json(),"window":cfg.window,"monotonize":cfg.monotonize,"pc_gene":cfg.pc_gene,"pc_threshold":cfg.pc_threshold,"pc_weight":cfg.pc_weight},"source_columns":m.input.source_columns,"selected_column_indices":m.input.column_order,"source_rows":m.input.rows.iter().map(|r|json!({"construct":r.id,"source_row":r.source_row,"guides":r.guides,"targets":r.targets,"count_tokens":r.tokens})).collect::<Vec<_>>(),"iterations_completed":m.mae.len()-1,"filtered_same_target":m.input.filtered,"significance":"not_requested","qualified":false}});
    if mode == OutputMode::Qualification {
        out["metadata"]["schema"] = json!("tandem-gemini-qualification-2");
        out["metadata"]["counts_input_sha256"] = json!(m.input.counts_sha256);
        out["metadata"]["sample_map_input_sha256"] = json!(m.input.sample_map_sha256);
    }
    if let Some(profile) = &cfg.prior_profile {
        out["metadata"]["prior_profile"] = json!(profile);
        out["metadata"]["profile"] = json!("pinned_r_scalar_cavi_with_explicit_vector_priors");
    }
    if terminal == "success"
        && let Some(request) = &cfg.significance
    {
        let extra = profile("significance", || {
            significance::attach(&mut out["scores"], &m.pairs, &m.samples, request)
        })?;
        out["significance"] = extra;
        out["metadata"]["significance"] = json!("deterministic_two_normal_v1");
        out["metadata"]["settings"]["nc_pairs"] = json!(request.controls);
        out["metadata"]["settings"]["significance_profile"] = json!("deterministic_two_normal_v1");
        out["metadata"]["settings"]["mixture_iterations"] = json!(request.iterations);
    }
    if terminal == "error" {
        out["message"] = json!(message);
    }
    if std::env::var_os("TANDEM_GEMINI_PROFILE").is_some() {
        eprintln!(
            "GEMINI_PROFILE {}",
            json!({"stage":"output_assembly","elapsed_ns":output_start.elapsed().as_nanos()})
        );
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::{fs, path::PathBuf};
    fn root() -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .parent()
            .unwrap()
            .parent()
            .unwrap()
            .to_path_buf()
    }
    fn fixture(name: &str) -> (Input, Config) {
        let d = root().join("fixtures/gemini").join(name);
        (
            Input::parse(
                &fs::read_to_string(d.join("counts.tsv")).unwrap(),
                &fs::read_to_string(d.join("samples.tsv")).unwrap(),
            )
            .unwrap(),
            Config::from_json(
                &serde_json::from_str(&fs::read_to_string(d.join("settings.json")).unwrap())
                    .unwrap(),
            )
            .unwrap(),
        )
    }
    pub(super) fn compare(a: &Value, b: &Value, path: &str) {
        match b {
            Value::Number(n) => {
                let a = a
                    .as_f64()
                    .unwrap_or_else(|| panic!("{path}: nonnumeric {a}"));
                let b = n.as_f64().unwrap();
                assert!(
                    a.is_finite() && b.is_finite() && (a - b).abs() <= 1e-12 + 1e-12 * b.abs(),
                    "{path}: {a} vs {b}"
                );
            }
            Value::Array(v) => {
                let a = a.as_array().unwrap_or_else(|| panic!("{path}: {a}"));
                assert_eq!(a.len(), v.len(), "{path}");
                for (i, (a, b)) in a.iter().zip(v).enumerate() {
                    compare(a, b, &format!("{path}[{i}]"));
                }
            }
            Value::Object(v) => {
                let a = a.as_object().unwrap();
                assert_eq!(a.len(), v.len(), "{path}");
                for (k, b) in v {
                    compare(&a[k], b, &format!("{path}.{k}"));
                }
            }
            _ => assert_eq!(a, b, "{path}"),
        }
    }
    #[test]
    fn frozen_unmodified_r_checkpoint_corpus() {
        for name in [
            "ordinary",
            "one_iteration",
            "no_iterations",
            "force_20",
            "no_normalization",
            "row_reversed",
            "no_control",
            "one_replicate",
            "matched_etp",
            "single_sample",
            "ties",
            "zero_cells",
            "no_reciprocals",
            "large_exact",
            "large_retained",
            "columns_reordered",
            "icu_labels",
            "custom_priors",
            "custom_initialization",
            "window",
            "window_monotone",
            "window_matched",
            "positive_control",
            "score_threshold",
            "score_priority",
        ] {
            let (input, cfg) = fixture(name);
            let result = analyze(input.clone(), &cfg).unwrap();
            assert_eq!(result, analyze(input, &cfg).unwrap(), "{name} replay");
            let oracle: Value = serde_json::from_str(
                &fs::read_to_string(root().join(format!("fixtures/gemini/{name}/oracle.json")))
                    .unwrap(),
            )
            .unwrap();
            compare(&result["status"], &oracle["status"], name);
            compare(&result["prepared"], &oracle["prepared"], name);
            compare(&result["checkpoints"], &oracle["checkpoints"], name);
            if oracle["status"] == "success" {
                for k in ["preprocessing", "final", "scores"] {
                    compare(&result[k], &oracle[k], &format!("{name}.{k}"));
                }
            } else {
                compare(&result["message"], &oracle["message"], name);
            }
        }
    }
    #[test]
    fn strict_parser_acceptance_differences() {
        for name in [
            "negative",
            "fractional",
            "malformed",
            "missing",
            "above_exact",
            "all_homotypic",
            "only_controls",
            "conflicting_guide",
            "zero_library",
            "empty",
            "negative_retained",
            "fractional_retained",
            "malformed_retained",
            "missing_retained",
        ] {
            let d = root().join("fixtures/gemini").join(name);
            assert!(
                Input::parse(
                    &fs::read_to_string(d.join("counts.tsv")).unwrap(),
                    &fs::read_to_string(d.join("samples.tsv")).unwrap()
                )
                .is_err(),
                "{name}"
            );
        }
    }
    #[test]
    fn preserves_tokens_and_method_specific_homotypic_filter() {
        let (mut i, cfg) = fixture("ordinary");
        assert_eq!(i.filtered.len(), 13);
        assert_eq!(i.rows.len(), 36);
        let original = i.rows[0].counts[0];
        i.rows[0].tokens[0] = format!("000{original}");
        let result = analyze(i, &cfg).unwrap();
        assert_eq!(result["prepared"]["counts"]["values"][0][0], original);
        assert_eq!(
            result["metadata"]["source_rows"][0]["count_tokens"][0],
            format!("000{original}")
        );
    }
    #[test]
    fn malformed_settings_and_unqualified_options_reject() {
        for v in [
            json!({}),
            json!({"control":"NT","iterations":-1}),
            json!({"control":"NT","force":1}),
            json!({"control":"NT","threshold":-1}),
            json!({"control":"NT","nc_pairs":["A;B"]}),
            json!({"control":"NT","window":-2}),
        ] {
            assert!(Config::from_json(&v).is_err());
        }
    }
    #[test]
    fn explicit_modes_share_final_state_and_diagnose_failure() {
        let (input, cfg) = fixture("ordinary");
        let q = analyze_with_mode(input.clone(), &cfg, OutputMode::Qualification).unwrap();
        let s = analyze_with_mode(input, &cfg, OutputMode::Standard).unwrap();
        assert_eq!(s["samples"], q["final"]["y"]["columns"]);
        for (field, table) in [("genes", "y"), ("pairs", "s")] {
            let rows = s[field].as_array().unwrap();
            assert_eq!(
                rows.len(),
                q["final"][table]["rows"].as_array().unwrap().len()
            );
            for (i, row) in rows.iter().enumerate() {
                assert_eq!(row["effect_mean"], q["final"][table]["values"][i]);
            }
        }
        let (input, cfg) = fixture("no_reciprocals");
        let s = analyze_with_mode(input, &cfg, OutputMode::Standard).unwrap();
        assert_eq!(s["status"], "error");
        assert_eq!(s["error"]["category"], "NonConvergence");
        assert_eq!(s["convergence"]["stopping_status"], "mae_increase");
        assert!(s.get("pairs").is_none() && s.get("genes").is_none());
    }
    #[test]
    fn alignment_and_mapping_mutations_never_panic() {
        let d = root().join("fixtures/gemini/ordinary");
        let counts = fs::read_to_string(d.join("counts.tsv")).unwrap();
        let samples = fs::read_to_string(d.join("samples.tsv")).unwrap();
        for txt in [
            counts.replace("a1;b1", "bad-id"),
            counts.replace("s1a", "p1"),
            counts.replace("\tA\tB\t", "\tUNRESOLVED\tB\t"),
            counts.replace("\ta2\tA\tA", "\ta2\tX\tA"),
        ] {
            assert!(Input::parse(&txt, &samples).is_err());
        }
        for cols in [
            samples.replace("s1a\tS1", "p1\tS1"),
            samples.replace("ETP", "BAD"),
            samples.replace("pDNA", "S1"),
        ] {
            assert!(Input::parse(&counts, &cols).is_err());
        }
    }
}

#[cfg(test)]
mod vector_tests {
    use super::*;
    use std::{fs, path::PathBuf};
    #[test]
    fn frozen_pinned_r_vector_and_multicontrol_corpus() {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .parent()
            .unwrap()
            .parent()
            .unwrap()
            .to_path_buf();
        let inv: Value = serde_json::from_str(
            &fs::read_to_string(
                root.join("project-control/TANDEM-GEMINI-B2/PRIOR-ORACLE-INVENTORY.json"),
            )
            .unwrap(),
        )
        .unwrap();
        for case in inv["cases"].as_array().unwrap() {
            let name = case["case"].as_str().unwrap();
            let d = root.join("fixtures/gemini-b2-priors").join(name);
            let cfg = Config::from_json(
                &serde_json::from_str(&fs::read_to_string(d.join("settings.json")).unwrap())
                    .unwrap(),
            );
            let input = Input::parse(
                &fs::read_to_string(d.join("counts.tsv")).unwrap(),
                &fs::read_to_string(d.join("samples.tsv")).unwrap(),
            )
            .unwrap();
            let result = cfg.and_then(|cfg| analyze(input, &cfg));
            if case["safe_rejection"] == true {
                assert!(result.is_err(), "{name}: unsafe prior accepted");
                continue;
            }
            let a = result.unwrap();
            let b: Value =
                serde_json::from_str(&fs::read_to_string(d.join("oracle.json")).unwrap()).unwrap();
            assert_eq!(a["status"], b["status"], "{name}");
            for k in [
                "prepared",
                "preprocessing",
                "checkpoints",
                "final",
                "scores",
            ] {
                if !b[k].is_null() {
                    tests::compare(&a[k], &b[k], name);
                }
            }
        }
    }
}
