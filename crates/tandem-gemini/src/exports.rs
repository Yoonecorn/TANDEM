// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TANDEM contributors; upstream notices retained.
//! Explicit result schemas over the same fitted model; no numerical refit.
use super::{Config, Model, Result, err, profile, provenance, significance};
use serde_json::{Value, json};
fn settings(c: &Config) -> Value {
    let mut v = json!({"control":c.control,"normalize":c.normalize,"iterations":c.iterations,"threshold":c.threshold,"force":c.force,"constant":c.constant,"concordance":c.concordance,"prior_shape":c.prior_shape.json(),"mean_x":c.mean_x.json(),"sd_x":c.sd_x.json(),"mean_xx":c.mean_xx.json(),"sd_xx":c.sd_xx.json(),"mean_y":c.mean_y.json(),"sd_y":c.sd_y.json(),"mean_s":c.mean_s.json(),"sd_s":c.sd_s.json(),"window":c.window,"monotonize":c.monotonize,"pc_gene":c.pc_gene,"pc_threshold":c.pc_threshold,"pc_weight":c.pc_weight});
    if let Some(p) = &c.prior_profile {
        v["prior_profile"] = json!(p);
    }
    if let Some(r) = &c.significance {
        v["nc_pairs"] = json!(r.controls);
        v["significance_profile"] = json!("deterministic_two_normal_v1");
        v["mixture_iterations"] = json!(r.iterations);
    }
    v
}
fn sd(mean: f64, second: f64) -> Result<f64> {
    let v = second - mean.powi(2);
    if !v.is_finite() || v < 0. {
        return Err(err("PosteriorVariance", "invalid final second moment"));
    }
    Ok(v.sqrt())
}
fn summary(m: &Model, c: &Config) -> Value {
    let full = settings(c);
    let bytes = serde_json::to_vec(&full).expect("validated finite settings");
    let digest = provenance::digest(&bytes);
    let mut compact = full;
    for key in [
        "prior_shape",
        "mean_x",
        "sd_x",
        "mean_xx",
        "sd_xx",
        "mean_y",
        "sd_y",
        "mean_s",
        "sd_s",
    ] {
        if let Some(values) = compact[key].get("values").and_then(Value::as_array) {
            let n = values.len();
            let named = compact[key].get("names").is_some_and(|x| !x.is_null());
            compact[key] = json!({"kind":"vector","length":n,"named":named,"full_values_bound_by":"resolved_configuration_sha256"});
        }
    }
    json!({"schema":"tandem-gemini-standard-1","method":"gemini","reference":"e4fea9e1d4151f1f3ce46a8e976d57af6e6a388c","cavi_profile":"pinned_r_scalar_or_explicit_vector_order_v1","prior_profile":c.prior_profile,"numerical_provider":"rust_f64_compensated_reductions","ordering_provider":crate::collation::PROVIDER,"counts_input_sha256":m.input.counts_sha256,"sample_map_input_sha256":m.input.sample_map_sha256,"resolved_configuration_sha256":digest,"configuration_digest_format":"SHA256 of canonical serde_json Value JSON bytes; defaults expanded","settings":compact,"input_rows":m.input.rows.len()+m.input.filtered.len(),"prepared_rows":m.input.rows.len(),"same_target_filtered":m.input.filtered.len(),"source_columns":m.input.source_columns,"selected_column_indices":m.input.column_order,"mask_policy":"null is masked NA; no gene-pair result filtering","platform_scope":crate::collation::PLATFORM_SCOPE})
}
fn diagnostics(m: &Model, c: &Config, terminal: &str) -> Value {
    let n = m.mae.len() - 1;
    let delta = (m.mae.len() > 1).then(|| m.mae[n] - m.mae[n - 1]);
    let converged = delta.is_some_and(|d| d.abs() < c.threshold);
    json!({"iterations_completed":n,"max_iterations":c.iterations,"threshold":c.threshold,"mae":m.mae,"last_mae_change":delta,"stopping_status":if terminal!="success"{"mae_increase"}else if converged{"mae_threshold"}else if n==0{"not_iterated"}else{"iteration_limit"},"force_results":c.force})
}
fn array(table: &Value, family: &str, row: usize, n: usize) -> Result<Vec<Value>> {
    if table.get(family).is_none() {
        return Ok(vec![Value::Null; n]);
    }
    let v = table[family]["values"][row]
        .as_array()
        .filter(|v| v.len() == n)
        .ok_or_else(|| err("ScoreShape", family))?;
    v.iter()
        .map(|x| {
            if x == "NA" || x.is_null() {
                Ok(Value::Null)
            } else if x.as_f64().is_some_and(f64::is_finite) {
                Ok(x.clone())
            } else {
                Err(err("NonFinite", "standard score"))
            }
        })
        .collect()
}
fn fit_summary(v: &Value) -> Value {
    let mut f = serde_json::Map::new();
    for (key, value) in v["families"]
        .as_object()
        .expect("qualified significance families")
    {
        let model = &value["model"];
        let d = &model["diagnostics"];
        let starts=d["starts"].as_array().expect("fit diagnostics").iter().map(|s|json!({"start":s["start"],"status":s["status"],"last_loglik_change":s["last_loglik_change"],"normalized_loglik":s["normalized_loglik"]})).collect::<Vec<_>>();
        f.insert(key.clone(),json!({"null_observations":value["null_values"].as_array().unwrap().len(),"center":model["center"],"scale":model["scale"],"parameters":model["parameters"],"raw_means":model["raw_means"],"raw_sd":model["raw_sd"],"loglik":model["loglik"],"iterations":d["iterations"],"selected_start":d["selected_start"],"coincident_components":d["coincident_components"],"convergence":"converged","starts":starts}));
    }
    json!({"profile":v["profile"],"rng":v["rng"],"control_pairs":v["control_pairs"],"pool_order":v["pool_order"],"hypothesis_family":v["hypothesis_family"],"families":f})
}
pub(super) fn standard_result(
    m: &Model,
    c: &Config,
    terminal: &str,
    message: &str,
) -> Result<Value> {
    let metadata = summary(m, c);
    let convergence = diagnostics(m, c, terminal);
    if terminal != "success" {
        return Ok(
            json!({"status":"error","error":{"category":"NonConvergence","message":message},"metadata":metadata,"convergence":convergence}),
        );
    }
    let mut scores = profile("scoring", || m.scores());
    let significance = c
        .significance
        .as_ref()
        .map(|request| {
            profile("significance", || {
                significance::attach(&mut scores, &m.pairs, &m.samples, request)
            })
        })
        .transpose()?;
    let mut genes = Vec::new();
    for (i, gene) in m.genes.iter().enumerate() {
        let uncertainty = m.y[i]
            .iter()
            .zip(&m.y2[i])
            .map(|(a, b)| sd(*a, *b))
            .collect::<Result<Vec<_>>>()?;
        genes.push(json!({"gene":gene,"effect_mean":m.y[i],"effect_sd":uncertainty}));
    }
    let mut pairs = Vec::new();
    for (i, pair) in m.pairs.iter().enumerate() {
        let [g, h] = m.pair_g[i];
        let uncertainty = m.s[i]
            .iter()
            .zip(&m.s2[i])
            .map(|(a, b)| sd(*a, *b))
            .collect::<Result<Vec<_>>>()?;
        let mut score = serde_json::Map::new();
        let mut sig = serde_json::Map::new();
        for family in ["strong", "sensitive_lethality", "sensitive_recovery"] {
            score.insert(
                family.into(),
                json!(array(&scores, family, i, m.samples.len())?),
            );
            if significance.is_some() {
                for prefix in ["pvalue_", "fdr_"] {
                    let key = format!("{prefix}{family}");
                    sig.insert(
                        key.clone(),
                        json!(array(&scores, &key, i, m.samples.len())?),
                    );
                }
            }
        }
        let mut row = json!({"pair":pair,"genes":[m.genes[g],m.genes[h]],"effect_mean":m.s[i],"effect_sd":uncertainty,"scores":score});
        if significance.is_some() {
            row["significance"] = json!(sig);
        }
        pairs.push(row);
    }
    let mut out = json!({"status":"success","samples":m.samples,"genes":genes,"pairs":pairs,"convergence":convergence,"metadata":metadata});
    if let Some(s) = significance {
        out["significance"] = fit_summary(&s);
    }
    Ok(out)
}
