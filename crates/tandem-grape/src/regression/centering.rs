// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TANDEM contributors; upstream notices retained.
use super::{BehaviorPolicy, Centering, ErrorCategory, PipelineError, model::Frame};
use std::collections::BTreeSet;

#[derive(Debug, Clone, PartialEq)]
pub struct CenteringCheckpoint {
    pub labels: Vec<String>,
    pub input: Vec<f64>,
    pub centered: Vec<f64>,
    pub shift: f64,
    pub reference_rows: Vec<String>,
    pub bandwidth_factor: Option<f64>,
    pub covariance: Option<f64>,
    pub grid: Vec<f64>,
    pub density: Vec<f64>,
    pub mutates_source_input: bool,
}

pub(super) fn center(
    input: &Frame,
    config: &Centering,
    policy: BehaviorPolicy,
) -> Result<(Frame, CenteringCheckpoint), PipelineError> {
    let values = input.values();
    if values.is_empty() {
        return Err(PipelineError::new(ErrorCategory::EmptyDesign));
    }
    if values.iter().any(|v| !v.is_finite()) {
        return Err(PipelineError::new(ErrorCategory::NonFinite));
    }
    let mut out = CenteringCheckpoint {
        labels: input.labels(),
        input: values.clone(),
        centered: vec![],
        shift: 0.,
        reference_rows: vec![],
        bandwidth_factor: None,
        covariance: None,
        grid: vec![],
        density: vec![],
        mutates_source_input: false,
    };
    match config {
        Centering::ReferenceMedian(names) => {
            let refs: BTreeSet<_> = names.iter().collect();
            if names.is_empty() || names.iter().any(|s| s.is_empty()) {
                return Err(PipelineError::new(ErrorCategory::MissingReference));
            }
            if policy == BehaviorPolicy::Safe && refs.len() != names.len() {
                return Err(PipelineError::new(ErrorCategory::DuplicateReference));
            }
            if policy == BehaviorPolicy::Safe
                && refs
                    .iter()
                    .any(|s| !input.rows.iter().any(|r| r.label() == s.as_str()))
            {
                return Err(PipelineError::new(ErrorCategory::MissingReference));
            }
            let mut selected: Vec<_> = input
                .rows
                .iter()
                .filter(|r| refs.contains(&r.label().to_owned()))
                .map(|r| {
                    out.reference_rows.push(r.label().to_owned());
                    r.value
                })
                .collect();
            if selected.is_empty() {
                return Err(PipelineError::new(ErrorCategory::MissingReference));
            }
            selected.sort_by(f64::total_cmp);
            let n = selected.len();
            out.shift = if n % 2 == 1 {
                selected[n / 2]
            } else {
                selected[n / 2 - 1] / 2. + selected[n / 2] / 2.
            };
        }
        Centering::Kde => {
            let n = values.len();
            if n < 2 {
                return Err(PipelineError::new(ErrorCategory::DegenerateKde));
            }
            let mean = values.iter().sum::<f64>() / n as f64;
            let variance =
                values.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / (n - 1) as f64;
            let factor = (n as f64).powf(-0.2);
            let covariance = variance * factor * factor;
            if covariance <= 0. || !covariance.is_finite() {
                return Err(PipelineError::new(ErrorCategory::DegenerateKde));
            }
            out.bandwidth_factor = Some(factor);
            out.covariance = Some(covariance);
            out.mutates_source_input = true;
            let sigma = covariance.sqrt();
            let normalization = (2. * std::f64::consts::PI).sqrt() * sigma * n as f64;
            for i in 0..901 {
                // np.linspace performs multiply by the precomputed step, then add start.
                let point = if i == 900 {
                    4.
                } else {
                    -5. + i as f64 * (9. / 900.)
                };
                let density = values
                    .iter()
                    .map(|v| {
                        let z = (point - v) / sigma;
                        (-0.5 * z * z).exp()
                    })
                    .sum::<f64>()
                    / normalization;
                out.grid.push(point);
                out.density.push(density);
            }
            if out.density.iter().any(|v| !v.is_finite()) {
                return Err(PipelineError::new(ErrorCategory::NonFinite));
            }
            let mut best = 0;
            for i in 1..out.density.len() {
                if out.density[i] > out.density[best] {
                    best = i;
                }
            }
            let max = out.density[best];
            if out
                .density
                .iter()
                .enumerate()
                .any(|(i, d)| i != best && (max - d).abs() <= 32. * f64::EPSILON * max.abs())
            {
                return Err(PipelineError::new(ErrorCategory::AmbiguousKdeMode));
            }
            out.shift = out.grid[best];
        }
    }
    let mut result = input.clone();
    for r in &mut result.rows {
        r.value -= out.shift;
    }
    out.centered = result.values();
    if out.centered.iter().any(|v| !v.is_finite()) {
        return Err(PipelineError::new(ErrorCategory::NonFinite));
    }
    Ok((result, out))
}
