// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TANDEM contributors; upstream notices retained.
//! G1B: qualified serial regression stages; never variance or significance.
mod centering;

mod model;
mod solver;

pub use centering::CenteringCheckpoint;
pub use model::{
    DelimiterOrigin, IdentityCheckpoint, NormalizationCheckpoint, Orientation, TargetCheckpoint,
};
use model::{Frame, from_counts};
pub use solver::{SolverCheckpoint, SolverMetadata, SolverPolicy, SolverStatus};
use std::{
    collections::{BTreeMap, BTreeSet},
    error::Error,
    fmt,
};
use tandem_core::Design;

/// Compatibility is a qualified finite subset of upstream behavior, not an
/// invitation to propagate upstream NaNs, silently drop homotypic rows or infer roles.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BehaviorPolicy {
    SourceCompatible,
    Safe,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Centering {
    ReferenceMedian(Vec<String>),
    Kde,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PipelineConfig {
    pub genes: Vec<String>,
    pub centering: Centering,
    pub policy: BehaviorPolicy,
    pub fit_intercept: bool,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ErrorCategory {
    EmptyDesign,
    MalformedTarget,
    Multitarget,
    Homotypic,
    DuplicateIdentity,
    InvalidGenes,
    UnqualifiedTarget,
    MissingSingle,
    MissingReference,
    DuplicateReference,
    NonFinite,
    DegenerateKde,
    AmbiguousKdeMode,
    Shape,
    SolverNonConvergence,
    SolverBackendUnavailable,
    UnstableRank,
    IllConditioned,
    NoPairs,
    UnstableFilterThreshold,
}
#[derive(Debug, Clone, PartialEq)]
pub struct PipelineError {
    pub category: ErrorCategory,
    pub stage: &'static str,
    pub solver: Option<Box<SolverCheckpoint>>,
}
impl PipelineError {
    fn new(category: ErrorCategory) -> Self {
        Self {
            category,
            stage: "validation",
            solver: None,
        }
    }
    fn at(mut self, stage: &'static str) -> Self {
        if self.category == ErrorCategory::SolverBackendUnavailable && self.stage != "validation" {
            return self;
        }
        self.stage = stage;
        self
    }
    fn diagnostic(category: ErrorCategory, solver: SolverCheckpoint) -> Self {
        Self {
            category,
            stage: "solver",
            solver: Some(Box::new(solver)),
        }
    }
}
impl fmt::Display for PipelineError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}: {:?}", self.stage, self.category)
    }
}
impl Error for PipelineError {}

#[derive(Debug, Clone, PartialEq)]
pub struct PredictorCheckpoint {
    pub rows: Vec<String>,
    pub columns: Vec<String>,
    pub matrix: Vec<Vec<f64>>,
    pub observed: Vec<f64>,
    pub excluded_rows: Vec<String>,
    pub excluded_columns: Vec<String>,
}
#[derive(Debug, Clone, PartialEq)]
pub struct PairCheckpoint {
    pub label: String,
    pub ordered_targets: [String; 2],
    pub observed: f64,
    pub expected: f64,
    pub raw_residual: f64,
    pub single_observed: [f64; 2],
    pub dlfc: f64,
}
#[derive(Debug, Clone, PartialEq)]
pub struct SingleCheckpoint {
    pub gene: String,
    pub observed: f64,
    pub expected: f64,
}
#[derive(Debug, Clone, PartialEq)]
pub struct FitCheckpoint {
    pub predictor: PredictorCheckpoint,
    pub solver: SolverCheckpoint,
    pub singles: Vec<SingleCheckpoint>,
    pub pairs: Vec<PairCheckpoint>,
}
#[derive(Debug, Clone, PartialEq)]
pub struct FilterCheckpoint {
    pub minimum_observed: f64,
    pub candidate_pairs: Vec<String>,
    pub removed_pairs: Vec<String>,
    pub retained_pairs: Vec<String>,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StopBoundary {
    VarianceAndSignificanceNotImplemented,
}
#[derive(Debug, Clone, PartialEq)]
pub struct PipelineCheckpoint {
    pub policy: BehaviorPolicy,
    pub identities: Vec<IdentityCheckpoint>,
    pub normalization: Option<NormalizationCheckpoint>,
    pub initial_centering: CenteringCheckpoint,
    pub initial_fit: FitCheckpoint,
    pub filter: FilterCheckpoint,
    pub refit_input_labels: Vec<String>,
    pub refit_input_values: Vec<f64>,
    pub refit_centering: CenteringCheckpoint,
    pub refit: FitCheckpoint,
    pub refit_count: usize,
    pub boundary: StopBoundary,
}

fn validate_genes(genes: &[String]) -> Result<(), PipelineError> {
    let set: BTreeSet<_> = genes.iter().collect();
    if genes.is_empty()
        || set.len() != genes.len()
        || genes.iter().any(|g| {
            g.is_empty()
                || !g
                    .bytes()
                    .all(|b| b.is_ascii_alphanumeric() || b"._-".contains(&b))
        })
    {
        return Err(PipelineError::new(ErrorCategory::InvalidGenes));
    }
    Ok(())
}

fn predictor(
    frame: &Frame,
    genes: &[String],
    policy: BehaviorPolicy,
) -> Result<PredictorCheckpoint, PipelineError> {
    validate_genes(genes)?;
    let mut rows = vec![];
    let mut observed = vec![];
    let mut matrix = vec![];
    let mut excluded_rows = vec![];
    for row in &frame.rows {
        let targets = row.targets();
        let included = targets.iter().all(|g| genes.iter().any(|x| x == g));
        if !included {
            if row.is_pair() && policy == BehaviorPolicy::Safe {
                return Err(PipelineError::new(ErrorCategory::UnqualifiedTarget));
            }
            excluded_rows.push(row.label().into());
            continue;
        }
        rows.push(row.label().into());
        observed.push(row.value);
        matrix.push(
            genes
                .iter()
                .map(|g| {
                    if targets.contains(&g.as_str()) {
                        1.
                    } else {
                        0.
                    }
                })
                .collect::<Vec<_>>(),
        );
    }
    if matrix.is_empty() {
        return Err(PipelineError::new(ErrorCategory::EmptyDesign));
    }
    let active: Vec<_> = (0..genes.len())
        .filter(|&j| matrix.iter().any(|r| r[j] != 0.))
        .collect();
    let excluded_columns: Vec<_> = (0..genes.len())
        .filter(|j| !active.contains(j))
        .map(|j| genes[j].clone())
        .collect();
    if policy == BehaviorPolicy::Safe && !excluded_columns.is_empty() {
        return Err(PipelineError::new(ErrorCategory::InvalidGenes));
    }
    let columns = active.iter().map(|&j| genes[j].clone()).collect();
    let matrix = matrix
        .iter()
        .map(|r| active.iter().map(|&j| r[j]).collect())
        .collect();
    Ok(PredictorCheckpoint {
        rows,
        columns,
        matrix,
        observed,
        excluded_rows,
        excluded_columns,
    })
}

#[cfg(test)]
fn fit(
    frame: &Frame,
    genes: &[String],
    policy: BehaviorPolicy,
    intercept: bool,
) -> Result<FitCheckpoint, PipelineError> {
    fit_with_backend(frame, genes, policy, intercept, SolverPolicy::PureRustSvd)
}
fn fit_with_backend(
    frame: &Frame,
    genes: &[String],
    policy: BehaviorPolicy,
    intercept: bool,
    backend: SolverPolicy,
) -> Result<FitCheckpoint, PipelineError> {
    let p = predictor(frame, genes, policy)?;
    let missing = p.columns.iter().any(|g| !p.rows.contains(g));
    if missing && policy == BehaviorPolicy::Safe {
        return Err(PipelineError::new(ErrorCategory::MissingSingle));
    }
    let solution = solver::solve_with_backend(&p.matrix, &p.observed, intercept, backend)?;
    // Source performs the solve before selecting required single observations.
    if missing {
        return Err(PipelineError::diagnostic(
            ErrorCategory::MissingSingle,
            solution,
        ));
    }
    match solution.status {
        SolverStatus::UnsupportedNearCutoff => {
            return Err(PipelineError::diagnostic(
                ErrorCategory::UnstableRank,
                solution,
            ));
        }
        SolverStatus::UnsupportedIllConditioned => {
            return Err(PipelineError::diagnostic(
                ErrorCategory::IllConditioned,
                solution,
            ));
        }
        _ => {}
    }
    let singles: Vec<_> = p
        .columns
        .iter()
        .map(|gene| {
            let i = p
                .rows
                .iter()
                .position(|r| r == gene)
                .expect("validated single");
            SingleCheckpoint {
                gene: gene.clone(),
                observed: p.observed[i],
                expected: solution.predictions[i],
            }
        })
        .collect();
    // Preserve exact source identity and first-match semantics without rescanning
    // the complete frame for every pair. Pair order still follows predictor rows.
    let mut source_by_label = BTreeMap::new();
    for row in &frame.rows {
        source_by_label.entry(row.label()).or_insert(row);
    }
    let mut pairs = vec![];
    for (i, label) in p.rows.iter().enumerate() {
        if p.columns.contains(label) {
            continue;
        }
        let source = source_by_label.get(label.as_str()).expect("retained row");
        let targets = source.targets();
        if targets.len() != 2 {
            return Err(PipelineError::new(ErrorCategory::MalformedTarget));
        }
        let first = singles
            .iter()
            .find(|s| s.gene == targets[0])
            .expect("validated first single")
            .observed;
        let second = singles
            .iter()
            .find(|s| s.gene == targets[1])
            .expect("validated second single")
            .observed;
        let dlfc = p.observed[i] - (first + second);
        if !dlfc.is_finite() {
            return Err(PipelineError::new(ErrorCategory::NonFinite));
        }
        pairs.push(PairCheckpoint {
            label: label.clone(),
            ordered_targets: [targets[0].into(), targets[1].into()],
            observed: p.observed[i],
            expected: solution.predictions[i],
            raw_residual: solution.residuals[i],
            single_observed: [first, second],
            dlfc,
        });
    }
    Ok(FitCheckpoint {
        predictor: p,
        solver: solution,
        singles,
        pairs,
    })
}

fn filter(
    pairs: &[PairCheckpoint],
    policy: BehaviorPolicy,
) -> Result<FilterCheckpoint, PipelineError> {
    if pairs.is_empty() {
        return Err(PipelineError::new(ErrorCategory::NoPairs));
    }
    if pairs
        .iter()
        .any(|p| [p.observed, p.expected].iter().any(|v| !v.is_finite()))
    {
        return Err(PipelineError::new(ErrorCategory::NonFinite));
    }
    let minimum_observed = pairs
        .iter()
        .map(|p| p.observed)
        .fold(f64::INFINITY, f64::min);
    if policy == BehaviorPolicy::Safe
        && pairs.iter().any(|p| {
            (p.expected - minimum_observed).abs()
                <= 64. * f64::EPSILON * (1. + p.expected.abs() + minimum_observed.abs())
        })
    {
        return Err(PipelineError::new(ErrorCategory::UnstableFilterThreshold));
    }
    let mut out = FilterCheckpoint {
        minimum_observed,
        candidate_pairs: pairs.iter().map(|p| p.label.clone()).collect(),
        removed_pairs: vec![],
        retained_pairs: vec![],
    };
    for p in pairs {
        if p.expected < minimum_observed {
            out.removed_pairs.push(p.label.clone());
        } else {
            out.retained_pairs.push(p.label.clone());
        }
    }
    Ok(out)
}

#[cfg(test)]
fn pipeline(frame: Frame, config: &PipelineConfig) -> Result<PipelineCheckpoint, PipelineError> {
    pipeline_with_backend(frame, config, SolverPolicy::PureRustSvd)
}
fn pipeline_with_backend(
    frame: Frame,
    config: &PipelineConfig,
    backend: SolverPolicy,
) -> Result<PipelineCheckpoint, PipelineError> {
    validate_genes(&config.genes)?;
    let identities = frame.rows.iter().map(|r| r.checkpoint()).collect();
    let (initial_centered, initial_centering) =
        centering::center(&frame, &config.centering, config.policy)
            .map_err(|e| e.at("initial_centering"))?;
    let initial_fit = fit_with_backend(
        &initial_centered,
        &config.genes,
        config.policy,
        config.fit_intercept,
        backend,
    )
    .map_err(|e| e.at("initial_regression"))?;
    let filter =
        filter(&initial_fit.pairs, config.policy).map_err(|e| e.at("dynamic_range_filter"))?;
    // Exactly source run.py aliasing: KDE fc is already centered; median fc is raw.
    let base = if matches!(config.centering, Centering::Kde) {
        &initial_centered
    } else {
        &frame
    };
    let subset = Frame::new(
        base.rows
            .iter()
            .filter(|r| !filter.removed_pairs.iter().any(|label| label == r.label()))
            .cloned()
            .collect(),
    )?;
    let refit_input_labels = subset.labels();
    let refit_input_values = subset.values();
    let (refit_centered, refit_centering) =
        centering::center(&subset, &config.centering, config.policy)
            .map_err(|e| e.at("refit_centering"))?;
    // Unconditional single refit, including when no pair was removed. No second filter.
    let refit = fit_with_backend(
        &refit_centered,
        &config.genes,
        config.policy,
        config.fit_intercept,
        backend,
    )
    .map_err(|e| e.at("refit_regression"))?;
    if refit.pairs.is_empty() {
        return Err(PipelineError::new(ErrorCategory::NoPairs).at("refit_regression"));
    }
    Ok(PipelineCheckpoint {
        policy: config.policy,
        identities,
        normalization: None,
        initial_centering,
        initial_fit,
        filter,
        refit_input_labels,
        refit_input_values,
        refit_centering,
        refit,
        refit_count: 1,
        boundary: StopBoundary::VarianceAndSignificanceNotImplemented,
    })
}

/// New bounded library entrypoint consuming the unchanged validated G0 count model.
/// No new file/CLI input format is introduced; private stages are tested against G1A.
pub fn run(
    design: &Design<'_>,
    config: &PipelineConfig,
) -> Result<PipelineCheckpoint, PipelineError> {
    run_with_solver(design, config, SolverPolicy::PureRustSvd)
}
/// Explicit compatibility selection. The default entrypoint remains pure Rust.
/// GELSD requires the opt-in feature, pinned provider, macOS ARM64 and one thread.
pub fn run_with_solver(
    design: &Design<'_>,
    config: &PipelineConfig,
    backend: SolverPolicy,
) -> Result<PipelineCheckpoint, PipelineError> {
    let (frame, normalization) = from_counts(design)?;
    let mut out = pipeline_with_backend(frame, config, backend)?;
    out.normalization = Some(normalization);
    Ok(out)
}

#[cfg(test)]
mod oracle_tests;

/// G1C serial variance and significance, ending before export.
pub mod significance;
