// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TANDEM contributors; upstream notices retained.
//! Independently derived two-normal EM and conditional upper tails.
//! Derivation and prospective gates: SIGNIFICANCE-CONTRACT.md (Lane B2).
//! No GPL implementation or RNG is used by this component.
use crate::{Result, err, sum};
use serde_json::{Value, json};

#[derive(Debug, Clone)]
pub struct Request {
    pub controls: Vec<String>,
    pub iterations: usize,
}
impl Request {
    pub fn parse(o: &serde_json::Map<String, Value>) -> Result<Option<Self>> {
        let controls = match o.get("nc_pairs") {
            None | Some(Value::Null) => Vec::new(),
            Some(Value::Array(a)) => a
                .iter()
                .map(|x| {
                    x.as_str()
                        .filter(|x| !x.is_empty())
                        .map(String::from)
                        .ok_or_else(|| {
                            err(
                                "SignificanceIdentity",
                                "nc_pairs requires nonempty string identities",
                            )
                        })
                })
                .collect::<Result<Vec<_>>>()?,
            _ => return Err(err("SignificanceIdentity", "nc_pairs must be string array")),
        };
        if controls.is_empty() {
            if o.contains_key("significance_profile") || o.contains_key("mixture_iterations") {
                return Err(err(
                    "SignificanceSettings",
                    "profile/settings require active nc_pairs",
                ));
            }
            return Ok(None);
        }
        if o.get("significance_profile").and_then(Value::as_str)
            != Some("deterministic_two_normal_v1")
        {
            return Err(err(
                "SignificanceProfile",
                "explicit deterministic_two_normal_v1 required; exact R RNG replay is oracle-only",
            ));
        }
        let iterations = match o.get("mixture_iterations") {
            None => 1024,
            Some(v) => v
                .as_u64()
                .filter(|n| *n > 0 && *n <= 16384)
                .ok_or_else(|| err("SignificanceSettings", "mixture_iterations1..16384"))?
                as usize,
        };
        Ok(Some(Self {
            controls,
            iterations,
        }))
    }
}
#[derive(Debug, Clone)]
struct Parameters {
    w: f64,
    means: [f64; 2],
    sd: [f64; 2],
}
impl Parameters {
    fn canonical(&self) -> Self {
        if self.means[0]
            .total_cmp(&self.means[1])
            .then(self.sd[0].total_cmp(&self.sd[1]))
            .then(self.w.total_cmp(&(1. - self.w)))
            .is_gt()
        {
            Self {
                w: 1. - self.w,
                means: [self.means[1], self.means[0]],
                sd: [self.sd[1], self.sd[0]],
            }
        } else {
            self.clone()
        }
    }
    fn json(&self) -> Value {
        json!({"weights":[self.w,1.-self.w],"means":self.means,"sd":self.sd})
    }
    fn state(&self, z: &[f64]) -> (Vec<f64>, f64) {
        // Analytic invariant: identical densities cancel exactly in Bayes' rule.
        // Preserve this stationary model rather than amplifying roundoff asymmetry.
        if self.means[0] == self.means[1] && self.sd[0] == self.sd[1] {
            let ll = sum(z.iter().map(|x| {
                -self.sd[0].ln()
                    - 0.5 * ((x - self.means[0]) / self.sd[0]).powi(2)
                    - 0.5 * (2. * std::f64::consts::PI).ln()
            }));
            return (vec![self.w; z.len()], ll);
        }
        let mut r = Vec::with_capacity(z.len());
        let mut ll = Vec::with_capacity(z.len());
        for &x in z {
            let a = self.w.ln()
                - self.sd[0].ln()
                - 0.5 * ((x - self.means[0]) / self.sd[0]).powi(2)
                - 0.5 * (2. * std::f64::consts::PI).ln();
            let b = (1. - self.w).ln()
                - self.sd[1].ln()
                - 0.5 * ((x - self.means[1]) / self.sd[1]).powi(2)
                - 0.5 * (2. * std::f64::consts::PI).ln();
            let m = a.max(b);
            let l = m + ((a - m).exp() + (b - m).exp()).ln();
            r.push((a - l).exp());
            ll.push(l);
        }
        (r, sum(ll))
    }
}
#[derive(Debug, Clone)]
pub struct Fit {
    center: f64,
    scale: f64,
    p: Parameters,
    pub loglik: f64,
    pub diagnostics: Value,
    pub responsibilities: Vec<f64>,
}
impl Fit {
    pub fn json(&self) -> Value {
        json!({"center":self.center,"scale":self.scale,"parameters":self.p.json(),"raw_means":[self.center+self.scale*self.p.means[0],self.center+self.scale*self.p.means[1]],"raw_sd":[self.scale*self.p.sd[0],self.scale*self.p.sd[1]],"loglik":self.loglik,"responsibilities_component0":self.responsibilities,"diagnostics":self.diagnostics})
    }
    pub fn tail(&self, t: f64) -> Result<f64> {
        if !t.is_finite() {
            return Err(err("ProbabilityNonFinite", "finite score required"));
        }
        let z = standardized_difference(t, self.center, self.scale);
        if z.is_infinite() {
            return Ok(if z.is_sign_positive() { 0. } else { 1. });
        }
        mixture_tail(z, [self.p.w, 1. - self.p.w], self.p.means, self.p.sd)
    }
}
fn validate_mixture(weights: [f64; 2], means: [f64; 2], sd: [f64; 2]) -> Result<()> {
    if weights.iter().any(|x| !x.is_finite() || *x < 0. || *x > 1.)
        || (weights[0] + weights[1] - 1.).abs() > 4. * f64::EPSILON
        || means.iter().any(|x| !x.is_finite())
        || sd.iter().any(|x| !x.is_finite() || *x <= 0.)
    {
        return Err(err(
            "MixtureParameters",
            "finite normalized weights and positive SD required",
        ));
    }
    Ok(())
}
fn standardized_difference(t: f64, mean: f64, sd: f64) -> f64 {
    let difference = t - mean;
    if difference.is_finite() {
        difference / sd
    } else {
        t / sd - mean / sd
    }
}
pub fn mixture_tail(t: f64, weights: [f64; 2], means: [f64; 2], sd: [f64; 2]) -> Result<f64> {
    validate_mixture(weights, means, sd)?;
    if !t.is_finite() {
        return Err(err("MixtureParameters", "finite score required"));
    }
    let v = weights[0]
        * (0.5
            * libm::erfc(standardized_difference(t, means[0], sd[0]) / std::f64::consts::SQRT_2))
        + weights[1]
            * (0.5
                * libm::erfc(
                    standardized_difference(t, means[1], sd[1]) / std::f64::consts::SQRT_2,
                ));
    if !v.is_finite() || !(0. ..=1.).contains(&v) {
        return Err(err("ProbabilityRange", "invalid mixture probability"));
    }
    Ok(v)
}
fn quantile(x: &[f64], p: f64) -> f64 {
    let h = (x.len() - 1) as f64 * p;
    let a = h.floor() as usize;
    let b = h.ceil() as usize;
    if a == b {
        x[a]
    } else {
        (1. - (h - a as f64)) * x[a] + (h - a as f64) * x[b]
    }
}
pub fn fit(values: &[f64], iterations: usize) -> Result<Fit> {
    if values.len() < 6 {
        return Err(err(
            "MixtureControls",
            "at least6usable null observations required",
        ));
    }
    if values.iter().any(|x| !x.is_finite()) {
        return Err(err("MixtureNonFinite", "nonfinite null value"));
    }
    if iterations == 0 || iterations > 16384 {
        return Err(err("SignificanceSettings", "iteration budget1..16384"));
    }
    let center = sum(values.iter().copied()) / values.len() as f64;
    let scale = (sum(values.iter().map(|x| (x - center).powi(2))) / values.len() as f64).sqrt();
    if !scale.is_finite() || scale <= 0. {
        return Err(err("MixtureDegenerate", "zero or invalid null variance"));
    }
    let z: Vec<_> = values.iter().map(|x| (x - center) / scale).collect();
    let mut sorted = z.clone();
    sorted.sort_by(f64::total_cmp);
    let distinct = sorted.windows(2).filter(|w| w[0] != w[1]).count() + 1;
    if distinct < 3 {
        return Err(err(
            "MixtureDegenerate",
            "at least3distinct null values required",
        ));
    }
    let mut starts = Vec::new();
    for (a, b) in [(0.1, 0.9), (0.25, 0.75), (0.4, 0.6)] {
        for sd in [0.5, 1.] {
            starts.push(Parameters {
                w: 0.5,
                means: [quantile(&sorted, a), quantile(&sorted, b)],
                sd: [sd, sd],
            });
        }
    }
    starts.push(Parameters {
        w: 0.5,
        means: [0., 0.],
        sd: [1., 1.],
    });
    let mut reports = Vec::new();
    let mut accepted: Vec<(usize, Parameters, f64, Vec<f64>)> = Vec::new();
    let mut unconverged = Vec::new();
    for (start, mut p) in starts.into_iter().enumerate() {
        let mut checkpoints = Vec::new();
        let mut last_change = f64::INFINITY;
        let mut reason = None;
        let (mut r, mut ll) = p.state(&z);
        for iteration in 1..=iterations {
            let n0 = sum(r.iter().copied());
            let n1 = values.len() as f64 - n0;
            if n0 < 2. || n1 < 2. {
                reason = Some("insufficient_effective_component_count");
                break;
            }
            let means = [
                sum(z.iter().zip(&r).map(|(x, r)| x * r)) / n0,
                sum(z.iter().zip(&r).map(|(x, r)| x * (1. - r))) / n1,
            ];
            let sd = [
                (sum(z.iter().zip(&r).map(|(x, r)| r * (x - means[0]).powi(2))) / n0).sqrt(),
                (sum(z
                    .iter()
                    .zip(&r)
                    .map(|(x, r)| (1. - r) * (x - means[1]).powi(2)))
                    / n1)
                    .sqrt(),
            ];
            if sd
                .iter()
                .any(|s| !s.is_finite() || *s < f64::EPSILON.sqrt())
                || means.iter().any(|x| !x.is_finite())
            {
                reason = Some("degenerate_component");
                break;
            }
            p = Parameters {
                w: n0 / values.len() as f64,
                means,
                sd,
            };
            let (nr, nll) = p.state(&z);
            last_change = nll - ll;
            if !nll.is_finite() || last_change < -64. * f64::EPSILON * (1. + ll.abs()) {
                reason = Some("likelihood_decrease_or_nonfinite");
                break;
            }
            r = nr;
            ll = nll;
            if [1, 2, 8, 64].contains(&iteration) || iteration == iterations {
                checkpoints.push(
                    json!({"iteration":iteration,"parameters":p.json(),"normalized_loglik":ll}),
                );
            }
        }
        if reason.is_none() {
            let cp = p.canonical();
            let (cr, _) = cp.state(&z);
            let mass = sum(cr.iter().copied());
            if !mass.is_finite() || mass < 2. || values.len() as f64 - mass < 2. {
                reason = Some("insufficient_final_effective_component_count");
            }
        }
        let converged = reason.is_none() && last_change.abs() <= 1e-10 * (1. + ll.abs());
        let status = reason.unwrap_or(if converged {
            "converged"
        } else {
            "iteration_limit"
        });
        reports.push(json!({"start":start,"status":status,"last_loglik_change":if last_change.is_finite(){Some(last_change)}else{None},"normalized_loglik":ll,"checkpoints":checkpoints}));
        if converged {
            accepted.push((start, p, ll, r));
        } else if reason.is_none() {
            unconverged.push(ll);
        }
    }
    let Some(mut best) = (!accepted.is_empty()).then_some(0) else {
        return Err(err(
            "MixtureNonConvergence",
            "no admissible deterministic start converged",
        ));
    };
    for i in 1..accepted.len() {
        let tolerance = 64. * f64::EPSILON * (1. + accepted[best].2.abs());
        if accepted[i].2 > accepted[best].2 + tolerance {
            best = i;
        }
    }
    let (start, p, ll, _) = accepted.swap_remove(best);
    if unconverged
        .iter()
        .any(|x| *x > ll + 1e-10 * (1. + ll.abs()))
    {
        return Err(err(
            "MixtureNonConvergence",
            "higher-likelihood admissible start remains unconverged",
        ));
    }
    let p = p.canonical();
    let (r, ll) = p.state(&z);
    let mass = sum(r.iter().copied());
    if mass < 2.
        || values.len() as f64 - mass < 2.
        || !ll.is_finite()
        || p.means.iter().any(|x| !(center + scale * x).is_finite())
        || p.sd.iter().any(|x| !(scale * x).is_finite())
    {
        return Err(err("MixtureDegenerate", "invalid final component state"));
    }
    let coincident = p.means[0] == p.means[1] && p.sd[0] == p.sd[1];
    Ok(Fit {
        center,
        scale,
        p,
        loglik: ll - values.len() as f64 * scale.ln(),
        responsibilities: r,
        diagnostics: json!({"profile":"deterministic_two_normal_v1","rng":"none","iterations":iterations,"selected_start":start,"coincident_components":coincident,"starts":reports,"minimum_component_effective_count":2.,"minimum_normalized_sd":f64::EPSILON.sqrt()}),
    })
}
pub fn bh(p: &[Option<f64>]) -> Result<Vec<Option<f64>>> {
    let mut order = Vec::new();
    for (i, x) in p.iter().enumerate() {
        if let Some(x) = x {
            if !x.is_finite() || !(0. ..=1.).contains(x) {
                return Err(err("ProbabilityRange", "BH input outside[0,1]"));
            }
            order.push(i);
        }
    }
    order.sort_by(|a, b| p[*a].unwrap().total_cmp(&p[*b].unwrap()).then(a.cmp(b)));
    let mut out = vec![None; p.len()];
    let mut next: f64 = 1.;
    for (k, &i) in order.iter().enumerate().rev() {
        next = next.min(p[i].unwrap() * order.len() as f64 / (k + 1) as f64);
        out[i] = Some(next);
    }
    Ok(out)
}
fn cell(x: &Value) -> Result<Option<f64>> {
    if x == "NA" || x.is_null() {
        return Ok(None);
    }
    x.as_f64()
        .filter(|x| x.is_finite())
        .map(Some)
        .ok_or_else(|| {
            err(
                "SignificanceNonFinite",
                "unexpected nonnumeric/nonfinite score",
            )
        })
}
fn pack(rows: &[String], cols: &[String], v: &[Vec<Option<f64>>]) -> Value {
    json!({"rows":rows,"columns":cols,"values":v.iter().map(|r|r.iter().map(|v|v.map_or(json!("NA"),|v|json!(v))).collect::<Vec<_>>()).collect::<Vec<_>>()})
}
pub fn attach(
    scores: &mut Value,
    pairs: &[String],
    samples: &[String],
    request: &Request,
) -> Result<Value> {
    let unique = |v: &[String]| {
        let mut seen = std::collections::HashSet::new();
        !v.is_empty() && v.iter().all(|x| !x.is_empty() && seen.insert(x))
    };
    if !unique(pairs) || !unique(samples) {
        return Err(err(
            "ScoreShape",
            "unique nonempty row/sample identities required",
        ));
    }
    for family in ["strong", "sensitive_lethality", "sensitive_recovery"] {
        if let Some(table) = scores.get(family) {
            if table["rows"] != json!(pairs) || table["columns"] != json!(samples) {
                return Err(err("ScoreShape", family));
            }
            let rows = table["values"]
                .as_array()
                .filter(|rows| rows.len() == pairs.len())
                .ok_or_else(|| err("ScoreShape", family))?;
            for row in rows {
                let row = row
                    .as_array()
                    .filter(|row| row.len() == samples.len())
                    .ok_or_else(|| err("ScoreShape", family))?;
                for value in row {
                    cell(value)?;
                }
            }
        }
    }
    let indices: Vec<_> = request
        .controls
        .iter()
        .map(|id| {
            pairs.iter().position(|s| s == id).ok_or_else(|| {
                err(
                    "SignificanceIdentity",
                    format!("unknown canonical pair {id}"),
                )
            })
        })
        .collect::<Result<_>>()?;
    let mut fits = Vec::new();
    let families = ["strong", "sensitive_lethality", "sensitive_recovery"];
    for family in families {
        let values = scores
            .get(family)
            .ok_or_else(|| {
                err(
                    "MixtureControls",
                    format!("entirely masked family {family}"),
                )
            })?
            .get("values")
            .and_then(Value::as_array)
            .ok_or_else(|| err("ScoreShape", family))?;
        if values.len() != pairs.len() {
            return Err(err("ScoreShape", family));
        }
        let mut data = Vec::new();
        for j in 0..samples.len() {
            for &i in &indices {
                let row = values[i]
                    .as_array()
                    .filter(|r| r.len() == samples.len())
                    .ok_or_else(|| err("ScoreShape", family))?;
                if let Some(v) = cell(&row[j])? {
                    data.push(v);
                }
            }
        }
        let model = fit(&data, request.iterations)
            .map_err(|e| err(e.category, format!("{family}: {}", e.detail)))?;
        fits.push((family, model, data));
    }
    let mut models = serde_json::Map::new();
    let mut updates = serde_json::Map::new();
    for (family, model, data) in fits {
        let values = &scores[family]["values"];
        let mut p = vec![vec![None; samples.len()]; pairs.len()];
        let mut q = p.clone();
        for j in 0..samples.len() {
            for i in 0..pairs.len() {
                p[i][j] = cell(&values[i][j])?.map(|x| model.tail(x)).transpose()?;
            }
            let adjusted = bh(&p.iter().map(|r| r[j]).collect::<Vec<_>>())?;
            for i in 0..pairs.len() {
                q[i][j] = adjusted[i];
            }
        }
        updates.insert(format!("pvalue_{family}"), pack(pairs, samples, &p));
        updates.insert(format!("fdr_{family}"), pack(pairs, samples, &q));
        models.insert(
            family.into(),
            json!({"null_values":data,"model":model.json()}),
        );
    }
    for (k, value) in updates {
        scores[k] = value;
    }
    Ok(
        json!({"profile":"deterministic_two_normal_v1","rng":"none","control_pairs":request.controls,"pool_order":"sample_then_control_input_order","hypothesis_family":"all_nonmissing_pairs_per_sample_per_score_family_including_controls","families":models}),
    )
}
pub fn probe(v: &Value) -> Result<Value> {
    match v.get("kind").and_then(Value::as_str) {
        Some("probability") => {
            let arr = |k: &str| -> Result<[f64; 2]> {
                let x = v[k]
                    .as_array()
                    .filter(|x| x.len() == 2)
                    .ok_or_else(|| err("MixtureParameters", k))?;
                Ok([
                    x[0].as_f64().ok_or_else(|| err("MixtureParameters", k))?,
                    x[1].as_f64().ok_or_else(|| err("MixtureParameters", k))?,
                ])
            };
            let weights = arr("weights")?;
            let means = arr("means")?;
            let sd = arr("sd")?;
            validate_mixture(weights, means, sd)?;
            let p = v["scores"]
                .as_array()
                .ok_or_else(|| err("ScoreShape", "scores"))?
                .iter()
                .map(|x| {
                    cell(x)?
                        .map(|x| mixture_tail(x, weights, means, sd))
                        .transpose()
                })
                .collect::<Result<Vec<_>>>()?;
            Ok(json!({"pvalues":p,"fdr":bh(&p)?}))
        }
        Some("scores") => {
            let strings = |k: &str| -> Result<Vec<String>> {
                v[k].as_array()
                    .ok_or_else(|| err("ScoreShape", k))?
                    .iter()
                    .map(|x| {
                        x.as_str()
                            .map(String::from)
                            .ok_or_else(|| err("ScoreShape", k))
                    })
                    .collect()
            };
            let pairs = strings("pairs")?;
            let samples = strings("samples")?;
            let request = Request::parse(v.as_object().unwrap())?;
            let mut scores = v["scores"].clone();
            let extra = if let Some(request) = request {
                Some(attach(&mut scores, &pairs, &samples, &request)?)
            } else {
                None
            };
            Ok(json!({"scores":scores,"significance":extra}))
        }
        Some("fit") => {
            let data = v["values"]
                .as_array()
                .ok_or_else(|| err("MixtureControls", "values"))?
                .iter()
                .map(|x| x.as_f64().ok_or_else(|| err("MixtureNonFinite", "values")))
                .collect::<Result<Vec<_>>>()?;
            let n = match v.get("iterations") {
                None => 1024,
                Some(v) => v
                    .as_u64()
                    .filter(|n| *n > 0 && *n <= 16384)
                    .ok_or_else(|| err("SignificanceSettings", "iterations1..16384"))?
                    as usize,
            };
            let m = fit(&data, n)?;
            let tails = data
                .iter()
                .map(|x| m.tail(*x))
                .collect::<Result<Vec<_>>>()?;
            Ok(
                json!({"fit":m.json(),"tails":tails,"fdr":bh(&tails.iter().copied().map(Some).collect::<Vec<_>>())?}),
            )
        }
        _ => Err(err("SignificanceSettings", "unknown probe kind")),
    }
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
            .to_owned()
    }
    fn compare(a: &Value, b: &Value, path: &str) {
        match b {
            Value::Number(n) => {
                let x = a.as_f64().unwrap();
                let y = n.as_f64().unwrap();
                assert!(
                    x.is_finite() && y.is_finite() && (x - y).abs() <= 1e-12 + 1e-12 * y.abs(),
                    "{path}: {x} vs {y}"
                );
            }
            Value::Array(v) => {
                let a = a.as_array().unwrap();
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
    fn frozen_probability_fit_and_score_corpus() {
        for e in fs::read_dir(root().join("fixtures/gemini-b2-significance")).unwrap() {
            let d = e.unwrap().path();
            let standard = d.join("standard-input.json");
            let input = if standard.exists() {
                standard
            } else {
                d.join("input.json")
            };
            let v: Value = serde_json::from_str(&fs::read_to_string(input).unwrap()).unwrap();
            let score = v["kind"] == "scores";
            let expected = d.join(if score {
                "standard-oracle.json"
            } else {
                "oracle.json"
            });
            let rejection = d.join(if score {
                "standard-oracle-error.json"
            } else {
                "oracle-error.json"
            });
            if expected.exists() {
                let b: Value =
                    serde_json::from_str(&fs::read_to_string(expected).unwrap()).unwrap();
                let a = probe(&v).unwrap();
                compare(&a, &b, &d.to_string_lossy());
                assert_eq!(a, probe(&v).unwrap());
            } else if rejection.exists() {
                let b: Value =
                    serde_json::from_str(&fs::read_to_string(rejection).unwrap()).unwrap();
                assert_eq!(
                    probe(&v).unwrap_err().category,
                    b["category"].as_str().unwrap(),
                    "{}",
                    d.display()
                );
            }
        }
    }
    #[test]
    fn bh_masks_ties_and_permutations() {
        let p = vec![Some(0.03), None, Some(0.01), Some(0.03)];
        let q = bh(&p).unwrap();
        assert_eq!(q, vec![Some(0.03), None, Some(0.03), Some(0.03)]);
        for (i, x) in p.iter().enumerate() {
            if let Some(x) = x {
                assert!(q[i].unwrap() >= *x && q[i].unwrap() <= 1.);
            }
        }
        assert!(bh(&[Some(-0.1)]).is_err());
        assert!(bh(&[Some(f64::NAN)]).is_err());
        for x in [-10., -1., 0., 2., 10.] {
            let a = mixture_tail(x, [0.3, 0.7], [-1., 2.], [0.5, 1.2]).unwrap();
            let b = mixture_tail(x, [0.7, 0.3], [2., -1.], [1.2, 0.5]).unwrap();
            assert!((a - b).abs() <= 1e-12);
        }
    }
    #[test]
    fn json_parser_keeps_decimal_input_precision() {
        let x = "0.9999997502294525";
        let v: Value = serde_json::from_str(x).unwrap();
        assert_eq!(
            v.as_f64().unwrap().to_bits(),
            x.parse::<f64>().unwrap().to_bits()
        );
    }
    #[test]
    fn failure_never_leaves_partial_significance() {
        let path =
            root().join("fixtures/gemini-b2-significance/scores_duplicates/standard-input.json");
        let v: Value = serde_json::from_str(&fs::read_to_string(path).unwrap()).unwrap();
        let strings = |key: &str| {
            v[key]
                .as_array()
                .unwrap()
                .iter()
                .map(|x| x.as_str().unwrap().to_owned())
                .collect::<Vec<_>>()
        };
        let pairs = strings("pairs");
        let samples = strings("samples");
        let request = Request::parse(v.as_object().unwrap()).unwrap().unwrap();
        let mut scores = v["scores"].clone();
        // The first family fits, but the second has no usable controls.
        for row in scores["sensitive_lethality"]["values"]
            .as_array_mut()
            .unwrap()
        {
            for x in row.as_array_mut().unwrap() {
                *x = json!("NA");
            }
        }
        let before = scores.clone();
        assert_eq!(
            attach(&mut scores, &pairs, &samples, &request)
                .unwrap_err()
                .category,
            "MixtureControls"
        );
        assert_eq!(scores, before);
        // An invalid cell outside the controls must also reject before publication.
        scores = v["scores"].clone();
        let last = pairs.len() - 1;
        scores["sensitive_recovery"]["values"][last][0] = json!("unexpected");
        let before = scores.clone();
        assert!(attach(&mut scores, &pairs, &samples, &request).is_err());
        assert_eq!(scores, before);
    }
}
