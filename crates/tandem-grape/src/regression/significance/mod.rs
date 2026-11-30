// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TANDEM contributors; upstream notices retained.
//! Qualified scalar variance/significance; all raw-row adapters remain private.
mod ordering;
use super::{PairCheckpoint, PipelineCheckpoint, PipelineConfig, PipelineError};
use std::{collections::BTreeSet, error::Error, fmt};

/// Explicit ordering convention; compatibility is bounded to the qualified pinned runtime.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TieOrderPolicy {
    StableSourceOrder,
    PinnedPythonCompatibility,
}
impl TieOrderPolicy {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::StableSourceOrder => "stable_source_order",
            Self::PinnedPythonCompatibility => "pinned_python_compatibility",
        }
    }
}
#[derive(Debug, Clone, PartialEq)]
pub struct TieGroupCheckpoint {
    pub value: f64,
    pub input_ids: Vec<String>,
    pub ordered_ids: Vec<String>,
}
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct VarianceConfig {
    pub half_window: f64,
    pub monotone: bool,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ErrorCategory {
    RegressionRejected,
    EmptyPairs,
    DuplicateIdentity,
    NonFiniteInput,
    InvalidHalfWindow,
    InsufficientGlobal,
    ZeroVariance,
    NonFiniteVariance,
    InsufficientWindows,
    InsufficientWindowObservations,
    UnqualifiedTieOrder,
    NearTieOrdering,
    NonFiniteZ,
    InvalidProbability,
}
#[derive(Debug, Clone, PartialEq)]
pub struct SignificanceError {
    pub category: ErrorCategory,
    pub stage: &'static str,
    pub windows: Vec<WindowCheckpoint>,
    pub regression: Option<Box<PipelineError>>,
}
impl SignificanceError {
    fn new(category: ErrorCategory, stage: &'static str) -> Self {
        Self {
            category,
            stage,
            windows: vec![],
            regression: None,
        }
    }
}
impl fmt::Display for SignificanceError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}: {:?}", self.stage, self.category)
    }
}
impl Error for SignificanceError {}
#[derive(Debug, Clone, PartialEq)]
pub struct SortCheckpoint {
    pub tied_groups: Vec<TieGroupCheckpoint>,
    pub phase: &'static str,
    pub input_ids: Vec<String>,
    pub ordered_ids: Vec<String>,
    pub original_indices: Vec<usize>,
    pub small_exact_ties: bool,
}
#[derive(Debug, Clone, PartialEq)]
pub struct WindowCheckpoint {
    pub center: usize,
    pub begin: usize,
    pub end: usize,
    pub stride: usize,
    pub assigned_begin: usize,
    pub assigned_end: usize,
    pub row_ids: Vec<String>,
    pub retained_ids: Vec<String>,
    pub excluded_ids: Vec<String>,
    pub q1: f64,
    pub q3: f64,
    pub lower: f64,
    pub upper: f64,
    pub sample_std: Option<f64>,
    pub previous_std: f64,
    pub assigned_std: Option<f64>,
}
#[derive(Debug, Clone, PartialEq)]
pub struct BhCheckpoint {
    pub family: &'static str,
    pub input_ids: Vec<String>,
    pub sorted_ids: Vec<String>,
    pub sorted_indices: Vec<usize>,
    pub sorted_probabilities: Vec<f64>,
    pub ecdf: Vec<f64>,
    pub unadjusted: Vec<f64>,
    pub reverse_minimum: Vec<f64>,
    pub adjusted_input_order: Vec<f64>,
}
#[derive(Debug, Clone, PartialEq)]
pub struct RowCheckpoint {
    pub id: String,
    pub local_std: f64,
    pub z: f64,
    pub p_synthetic: f64,
    pub p_suppressor: f64,
    pub q_synthetic: f64,
    pub q_suppressor: f64,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StopBoundary {
    PublicWorkflowExportNotImplemented,
}
#[derive(Debug, Clone, PartialEq)]
pub struct SignificanceCheckpoint {
    pub compatibility_environment: Option<&'static str>,
    pub tie_order_policy: TieOrderPolicy,
    pub input_ids: Vec<String>,
    pub global_mean: Option<f64>,
    pub global_sample_std: Option<f64>,
    pub global_population_std: Option<f64>,
    pub sorts: Vec<SortCheckpoint>,
    pub windows: Vec<WindowCheckpoint>,
    pub front_fill: Option<(usize, usize)>,
    pub rear_fill: Option<(usize, usize)>,
    pub rows_original_order: Vec<RowCheckpoint>,
    pub synthetic_bh: BhCheckpoint,
    pub suppressor_bh: BhCheckpoint,
    pub final_order: Vec<String>,
    pub boundary: StopBoundary,
}
#[derive(Debug, Clone, PartialEq)]
pub struct AnalysisCheckpoint {
    pub regression: PipelineCheckpoint,
    pub significance: SignificanceCheckpoint,
    pub boundary: StopBoundary,
}

/// Recompute the qualified G1B refit internally; never trust mutable public result rows.
pub fn run(
    design: &tandem_core::Design<'_>,
    regression: &PipelineConfig,
    variance: VarianceConfig,
) -> Result<AnalysisCheckpoint, SignificanceError> {
    run_with_tie_order(
        design,
        regression,
        variance,
        TieOrderPolicy::StableSourceOrder,
    )
}
/// Explicit opt-in legacy profile; never inferred from data or labels.
pub fn run_with_tie_order(
    design: &tandem_core::Design<'_>,
    regression: &PipelineConfig,
    variance: VarianceConfig,
    policy: TieOrderPolicy,
) -> Result<AnalysisCheckpoint, SignificanceError> {
    run_with_policies(
        design,
        regression,
        variance,
        policy,
        super::SolverPolicy::PureRustSvd,
    )
}
/// Independently explicit solver and ordering policies; no implicit profile coupling.
pub fn run_with_policies(
    design: &tandem_core::Design<'_>,
    regression: &PipelineConfig,
    variance: VarianceConfig,
    policy: TieOrderPolicy,
    solver: super::SolverPolicy,
) -> Result<AnalysisCheckpoint, SignificanceError> {
    let regression =
        super::run_with_solver(design, regression, solver).map_err(|e| SignificanceError {
            category: ErrorCategory::RegressionRejected,
            stage: "regression",
            windows: vec![],
            regression: Some(Box::new(e)),
        })?;
    let significance = calculate_with_tie_order(&regression.refit.pairs, variance, policy)?;
    Ok(AnalysisCheckpoint {
        regression,
        significance,
        boundary: StopBoundary::PublicWorkflowExportNotImplemented,
    })
}

fn ordered(
    ids: &[String],
    values: &[f64],
    input: &[usize],
    descending: bool,
    phase: &'static str,
    near_guard: bool,
    policy: TieOrderPolicy,
) -> Result<(Vec<usize>, SortCheckpoint), SignificanceError> {
    let indices = ordering::permutation(values, input, descending, phase != "bh_order", policy)?;
    let mut ties = false;
    for pair in indices.windows(2) {
        let a = values[pair[0]];
        let b = values[pair[1]];
        if a == b {
            ties = true;
        } else if near_guard && (a - b).abs() <= 64. * f64::EPSILON * (1. + a.abs().max(b.abs())) {
            return Err(SignificanceError::new(
                ErrorCategory::NearTieOrdering,
                phase,
            ));
        }
    }
    let mut position = vec![0; values.len()];
    for (j, &i) in input.iter().enumerate() {
        position[i] = j;
    }
    let mut tied_groups = vec![];
    let mut begin = 0;
    while begin < indices.len() {
        let mut end = begin + 1;
        while end < indices.len() && values[indices[end]] == values[indices[begin]] {
            end += 1;
        }
        if end - begin > 1 {
            let v = values[indices[begin]];
            let mut original = indices[begin..end].to_vec();
            original.sort_by_key(|&i| position[i]);
            tied_groups.push(TieGroupCheckpoint {
                value: v,
                input_ids: original.iter().map(|&i| ids[i].clone()).collect(),
                ordered_ids: indices[begin..end]
                    .iter()
                    .map(|&i| ids[i].clone())
                    .collect(),
            });
        }
        begin = end;
    }
    let cp = SortCheckpoint {
        tied_groups,
        phase,
        input_ids: input.iter().map(|&i| ids[i].clone()).collect(),
        ordered_ids: indices.iter().map(|&i| ids[i].clone()).collect(),
        original_indices: indices.clone(),
        small_exact_ties: ties,
    };
    Ok((indices, cp))
}

fn deviation(values: &[f64], ddof: usize) -> Result<f64, SignificanceError> {
    if values.len() <= ddof {
        return Err(SignificanceError::new(
            ErrorCategory::InsufficientWindowObservations,
            "standard_deviation",
        ));
    }
    let mean = values.iter().sum::<f64>() / values.len() as f64;
    let variance =
        values.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / (values.len() - ddof) as f64;
    if !variance.is_finite() {
        return Err(SignificanceError::new(
            ErrorCategory::NonFiniteVariance,
            "standard_deviation",
        ));
    }
    Ok(variance.sqrt())
}
fn quantile(sorted: &[f64], q: f64) -> f64 {
    let pos = (sorted.len() - 1) as f64 * q;
    let lo = pos.floor() as usize;
    let hi = pos.ceil() as usize;
    sorted[lo] + (sorted[hi] - sorted[lo]) * (pos - lo as f64)
}

#[derive(Clone, Copy)]
struct WindowSpec {
    h: usize,
    stride: usize,
    monotone: bool,
}

fn window(
    ids: &[String],
    scores: &[f64],
    order: &[usize],
    center: usize,
    previous: f64,
    spec: WindowSpec,
) -> Result<WindowCheckpoint, SignificanceError> {
    let WindowSpec {
        h,
        stride,
        monotone,
    } = spec;
    let slice = &order[center - h..center + h];
    let mut sorted: Vec<_> = slice.iter().map(|&i| scores[i]).collect();
    sorted.sort_by(f64::total_cmp);
    let q1 = quantile(&sorted, 0.25);
    let q3 = quantile(&sorted, 0.75);
    let iqr = q3 - q1;
    let lower = q1 - 1.5 * iqr;
    let upper = q3 + 1.5 * iqr;
    if [q1, q3, lower, upper].iter().any(|v| !v.is_finite()) {
        return Err(SignificanceError::new(
            ErrorCategory::NonFiniteVariance,
            "iqr",
        ));
    }
    let retained: Vec<_> = slice
        .iter()
        .copied()
        .filter(|&i| scores[i] >= lower && scores[i] <= upper)
        .collect();
    let values: Vec<_> = retained.iter().map(|&i| scores[i]).collect();
    let raw = deviation(&values, 1);
    let mut cp = WindowCheckpoint {
        center,
        begin: center - h,
        end: center + h,
        stride,
        assigned_begin: center,
        assigned_end: (center + stride).min(ids.len()),
        row_ids: slice.iter().map(|&i| ids[i].clone()).collect(),
        retained_ids: retained.iter().map(|&i| ids[i].clone()).collect(),
        excluded_ids: slice
            .iter()
            .filter(|i| !retained.contains(i))
            .map(|&i| ids[i].clone())
            .collect(),
        q1,
        q3,
        lower,
        upper,
        sample_std: raw.as_ref().ok().copied(),
        previous_std: previous,
        assigned_std: None,
    };
    let std = match raw {
        Ok(v) if v > 0. => v,
        Ok(_) => {
            let mut e = SignificanceError::new(ErrorCategory::ZeroVariance, "window");
            e.windows.push(cp);
            return Err(e);
        }
        Err(mut e) => {
            e.windows.push(cp);
            return Err(e);
        }
    };
    cp.assigned_std = Some(if monotone { std.max(previous) } else { std });
    Ok(cp)
}

fn tails(z: f64) -> Result<(f64, f64), SignificanceError> {
    if !z.is_finite() {
        return Err(SignificanceError::new(ErrorCategory::NonFiniteZ, "tails"));
    }
    let p = 0.5 * libm::erfc(-z / std::f64::consts::SQRT_2);
    let s = 0.5 * libm::erfc(z / std::f64::consts::SQRT_2);
    if [p, s].iter().any(|v| !v.is_finite() || *v < 0. || *v > 1.) {
        return Err(SignificanceError::new(
            ErrorCategory::InvalidProbability,
            "tails",
        ));
    }
    Ok((p, s))
}

#[cfg(test)]
fn bh(ids: &[String], p: &[f64], family: &'static str) -> Result<BhCheckpoint, SignificanceError> {
    bh_with_tie_order(ids, p, family, TieOrderPolicy::StableSourceOrder)
}
fn bh_with_tie_order(
    ids: &[String],
    p: &[f64],
    family: &'static str,
    policy: TieOrderPolicy,
) -> Result<BhCheckpoint, SignificanceError> {
    if p.is_empty() {
        return Err(SignificanceError::new(ErrorCategory::EmptyPairs, "bh"));
    }
    if ids.len() != p.len() || p.iter().any(|v| !v.is_finite() || *v < 0. || *v > 1.) {
        return Err(SignificanceError::new(
            ErrorCategory::InvalidProbability,
            "bh",
        ));
    }
    let input: Vec<_> = (0..p.len()).collect();
    let (order, _) = ordered(ids, p, &input, false, "bh_order", false, policy)?;
    let ecdf: Vec<_> = (1..=p.len()).map(|i| i as f64 / p.len() as f64).collect();
    let sorted_probabilities: Vec<_> = order.iter().map(|&i| p[i]).collect();
    let unadjusted: Vec<_> = sorted_probabilities
        .iter()
        .zip(&ecdf)
        .map(|(p, e)| p / e)
        .collect();
    let mut reverse_minimum = unadjusted.clone();
    for i in (0..reverse_minimum.len() - 1).rev() {
        reverse_minimum[i] = reverse_minimum[i].min(reverse_minimum[i + 1]);
    }
    let mut adjusted_input_order = vec![0.; p.len()];
    for (j, &i) in order.iter().enumerate() {
        adjusted_input_order[i] = reverse_minimum[j].min(1.);
    }
    if adjusted_input_order.iter().any(|v| !v.is_finite()) {
        return Err(SignificanceError::new(
            ErrorCategory::InvalidProbability,
            "bh",
        ));
    }
    Ok(BhCheckpoint {
        family,
        input_ids: ids.to_vec(),
        sorted_ids: order.iter().map(|&i| ids[i].clone()).collect(),
        sorted_indices: order,
        sorted_probabilities,
        ecdf,
        unadjusted,
        reverse_minimum,
        adjusted_input_order,
    })
}

#[cfg(test)]
fn calculate(
    pairs: &[PairCheckpoint],
    cfg: VarianceConfig,
) -> Result<SignificanceCheckpoint, SignificanceError> {
    calculate_with_tie_order(pairs, cfg, TieOrderPolicy::StableSourceOrder)
}
fn calculate_with_tie_order(
    pairs: &[PairCheckpoint],
    cfg: VarianceConfig,
    policy: TieOrderPolicy,
) -> Result<SignificanceCheckpoint, SignificanceError> {
    let n = pairs.len();
    if n == 0 {
        return Err(SignificanceError::new(ErrorCategory::EmptyPairs, "input"));
    }
    let mut seen = BTreeSet::new();
    for p in pairs {
        if p.label.is_empty() || !seen.insert(&p.label) {
            return Err(SignificanceError::new(
                ErrorCategory::DuplicateIdentity,
                "input",
            ));
        }
        if [
            p.observed,
            p.expected,
            p.raw_residual,
            p.dlfc,
            p.single_observed[0],
            p.single_observed[1],
        ]
        .iter()
        .any(|v| !v.is_finite())
        {
            return Err(SignificanceError::new(
                ErrorCategory::NonFiniteInput,
                "input",
            ));
        }
    }
    if !cfg.half_window.is_finite()
        || cfg.half_window < 0.
        || cfg.half_window.fract() != 0.
        || cfg.half_window > usize::MAX as f64
    {
        return Err(SignificanceError::new(
            ErrorCategory::InvalidHalfWindow,
            "configuration",
        ));
    }
    let h = cfg.half_window as usize;
    let ids: Vec<_> = pairs.iter().map(|p| p.label.clone()).collect();
    let expected: Vec<_> = pairs.iter().map(|p| p.expected).collect();
    let scores: Vec<_> = pairs.iter().map(|p| p.raw_residual).collect();
    let input: Vec<_> = (0..n).collect();
    let (order, expected_sort) = ordered(
        &ids,
        &expected,
        &input,
        true,
        "expected_order",
        true,
        policy,
    )?;
    let mut sorts = vec![expected_sort];
    let mut windows = vec![];
    let mut std_sorted = vec![0.; n];
    let mut z = vec![0.; n];
    let (mut mean, mut sample, mut population) = (None, None, None);
    let (mut front, mut rear) = (None, None);
    if h == 0 {
        if n < 2 {
            return Err(SignificanceError::new(
                ErrorCategory::InsufficientGlobal,
                "global",
            ));
        }
        let values: Vec<_> = order.iter().map(|&i| scores[i]).collect();
        let m = values.iter().sum::<f64>() / n as f64;
        let std = deviation(&values, 1)?;
        let pop = deviation(&values, 0)?;
        if std <= 0. || pop <= 0. {
            return Err(SignificanceError::new(
                ErrorCategory::ZeroVariance,
                "global",
            ));
        }
        mean = Some(m);
        sample = Some(std);
        population = Some(pop);
        std_sorted.fill(std);
        for &i in &order {
            z[i] = (scores[i] - m) / pop;
        }
    } else {
        if h.checked_mul(2).is_none() || h >= n || n <= 2 * h {
            return Err(SignificanceError::new(
                ErrorCategory::InsufficientWindows,
                "local",
            ));
        }
        let stride = h.div_ceil(5);
        for center in (h..n - h).step_by(stride) {
            let cp = match window(
                &ids,
                &scores,
                &order,
                center,
                std_sorted[center - 1],
                WindowSpec {
                    h,
                    stride,
                    monotone: cfg.monotone,
                },
            ) {
                Ok(cp) => cp,
                Err(mut e) => {
                    windows.append(&mut e.windows);
                    e.windows = windows;
                    return Err(e);
                }
            };
            std_sorted[cp.assigned_begin..cp.assigned_end].fill(cp.assigned_std.unwrap());
            windows.push(cp);
        }
        let first = std_sorted[h];
        let last = std_sorted[n - h - 1];
        std_sorted[..h].fill(first);
        std_sorted[n - h..].fill(last);
        front = Some((h, h));
        rear = Some((n - h, n - h - 1));
        for (j, &i) in order.iter().enumerate() {
            if !std_sorted[j].is_finite() || std_sorted[j] <= 0. {
                return Err(SignificanceError::new(
                    ErrorCategory::ZeroVariance,
                    "edge_fill",
                ));
            }
            z[i] = scores[i] / std_sorted[j];
        }
    }
    if z.iter().any(|v| !v.is_finite()) {
        return Err(SignificanceError::new(ErrorCategory::NonFiniteZ, "zscore"));
    }
    let mut std_original = vec![0.; n];
    for (j, &i) in order.iter().enumerate() {
        std_original[i] = std_sorted[j];
    }
    let (synthetic_order, cp) = ordered(&ids, &z, &order, false, "synthetic_order", true, policy)?;
    sorts.push(cp);
    let (suppressor_order, cp) = ordered(
        &ids,
        &z,
        &synthetic_order,
        true,
        "suppressor_order",
        true,
        policy,
    )?;
    sorts.push(cp);
    let (final_order, cp) = ordered(
        &ids,
        &z,
        &suppressor_order,
        false,
        "final_order",
        true,
        policy,
    )?;
    sorts.push(cp);
    let mut synthetic = vec![0.; n];
    let mut suppressor = vec![0.; n];
    for i in 0..n {
        (synthetic[i], suppressor[i]) = tails(z[i])?;
    }
    let synth_ids: Vec<_> = synthetic_order.iter().map(|&i| ids[i].clone()).collect();
    let synth_p: Vec<_> = synthetic_order.iter().map(|&i| synthetic[i]).collect();
    let supp_ids: Vec<_> = suppressor_order.iter().map(|&i| ids[i].clone()).collect();
    let supp_p: Vec<_> = suppressor_order.iter().map(|&i| suppressor[i]).collect();
    let synthetic_bh = bh_with_tie_order(&synth_ids, &synth_p, "synthetic", policy)?;
    let suppressor_bh = bh_with_tie_order(&supp_ids, &supp_p, "suppressor", policy)?;
    let mut qsyn = vec![0.; n];
    let mut qsup = vec![0.; n];
    for (j, &i) in synthetic_order.iter().enumerate() {
        qsyn[i] = synthetic_bh.adjusted_input_order[j];
    }
    for (j, &i) in suppressor_order.iter().enumerate() {
        qsup[i] = suppressor_bh.adjusted_input_order[j];
    }
    let rows_original_order = (0..n)
        .map(|i| RowCheckpoint {
            id: ids[i].clone(),
            local_std: std_original[i],
            z: z[i],
            p_synthetic: synthetic[i],
            p_suppressor: suppressor[i],
            q_synthetic: qsyn[i],
            q_suppressor: qsup[i],
        })
        .collect();
    Ok(SignificanceCheckpoint {
        compatibility_environment: if policy == TieOrderPolicy::PinnedPythonCompatibility {
            Some(
                "CPython3.11.16/pandas2.1.4/NumPy1.26.2/SciPy1.11.4/scikit-learn1.3.2/statsmodels0.14.1/macOS-arm64; fixture manifest binds exact runtime",
            )
        } else {
            None
        },
        tie_order_policy: policy,
        input_ids: ids.clone(),
        global_mean: mean,
        global_sample_std: sample,
        global_population_std: population,
        sorts,
        windows,
        front_fill: front,
        rear_fill: rear,
        rows_original_order,
        synthetic_bh,
        suppressor_bh,
        final_order: final_order.iter().map(|&i| ids[i].clone()).collect(),
        boundary: StopBoundary::PublicWorkflowExportNotImplemented,
    })
}
#[cfg(test)]
mod tests;
