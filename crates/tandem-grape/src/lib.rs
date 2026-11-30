// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TANDEM contributors; upstream notices retained.
//! G0 preprocessing and restricted initial regression, before dynamic-range filtering.
use std::{
    collections::{BTreeMap, BTreeSet},
    error::Error,
    fmt,
};
use tandem_core::{Design, GeneId, Target};

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum GrapeError {
    InvalidReferenceSet,
    MissingReference(String),
    InvalidGenePair,
    MissingSingle(String),
    MissingPair,
    UnsupportedTarget(String),
    NonFinite,
}
impl fmt::Display for GrapeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self:?}")
    }
}
impl Error for GrapeError {}

#[derive(Debug, Clone, PartialEq)]
pub struct ConstructCheckpoint {
    pub id: String,
    pub target: String,
    pub pooled_control_count: u64,
    pub log2_fold_changes: Vec<f64>,
    pub replicate_mean: f64,
}
#[derive(Debug, Clone, PartialEq)]
pub struct GroupCheckpoint {
    pub target: String,
    pub guide_mean: f64,
    pub centered: f64,
}
#[derive(Debug, Clone, PartialEq)]
pub struct Prepared {
    constructs: Vec<ConstructCheckpoint>,
    groups: Vec<GroupCheckpoint>,
    reference_median: f64,
}
impl Prepared {
    pub fn constructs(&self) -> &[ConstructCheckpoint] {
        &self.constructs
    }
    pub fn groups(&self) -> &[GroupCheckpoint] {
        &self.groups
    }
    pub fn reference_median(&self) -> f64 {
        self.reference_median
    }
}

/// Fixed pseudocount 1, min_reads=0, explicit sample selections, reference median path only.
/// Matches upstream's executed formula, including raw library totals and pooled controls.
pub fn prepare(design: &Design<'_>, reference_labels: &[&str]) -> Result<Prepared, GrapeError> {
    let refs: BTreeSet<_> = reference_labels.iter().copied().collect();
    if refs.is_empty() || refs.len() != reference_labels.len() {
        return Err(GrapeError::InvalidReferenceSet);
    }
    let mut constructs = Vec::new();
    let mut grouped: BTreeMap<String, Vec<f64>> = BTreeMap::new();
    let matrix = design.matrix();
    for row in matrix.rows() {
        let pooled: u64 = design.controls().iter().map(|&i| row.counts()[i]).sum();
        let log2_fold_changes: Vec<f64> = design
            .targets()
            .iter()
            .map(|&i| {
                (((row.counts()[i] as f64 + 1.0) / matrix.totals()[i] as f64)
                    / ((pooled as f64 + 1.0) / design.pooled_control_total() as f64))
                    .log2()
            })
            .collect();
        let replicate_mean = log2_fold_changes.iter().sum::<f64>() / log2_fold_changes.len() as f64;
        if !replicate_mean.is_finite() || log2_fold_changes.iter().any(|v| !v.is_finite()) {
            return Err(GrapeError::NonFinite);
        }
        grouped
            .entry(row.target().label())
            .or_default()
            .push(replicate_mean);
        constructs.push(ConstructCheckpoint {
            id: row.id().into(),
            target: row.target().label(),
            pooled_control_count: pooled,
            log2_fold_changes,
            replicate_mean,
        });
    }
    let means: BTreeMap<_, _> = grouped
        .iter()
        .map(|(k, v)| (k.clone(), v.iter().sum::<f64>() / v.len() as f64))
        .collect();
    let mut reference_values = Vec::new();
    for label in refs {
        reference_values.push(
            *means
                .get(label)
                .ok_or_else(|| GrapeError::MissingReference(label.into()))?,
        );
    }
    reference_values.sort_by(f64::total_cmp);
    let n = reference_values.len();
    let reference_median = if n % 2 == 1 {
        reference_values[n / 2]
    } else {
        (reference_values[n / 2 - 1] + reference_values[n / 2]) / 2.0
    };
    let groups = means
        .into_iter()
        .map(|(target, guide_mean)| GroupCheckpoint {
            target,
            guide_mean,
            centered: guide_mean - reference_median,
        })
        .collect();
    Ok(Prepared {
        constructs,
        groups,
        reference_median,
    })
}

/// Only the initial two-gene, three-row, no-intercept fit is supported in G0.
/// Other single labels are controls, excluded from the regression as upstream does.
#[derive(Debug, Clone, PartialEq)]
pub struct InitialFit {
    pub genes: [String; 2],
    pub design: [[u8; 2]; 3],
    pub observed: [f64; 3],
    pub coefficients: [f64; 2],
    pub expected: [f64; 3],
    pub pair_residual: f64,
    pub pair_dlfc: f64,
    pub next: CalculationBoundary,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum CalculationBoundary {
    DynamicRangeFilterAndRefitNotImplemented,
}

pub fn initial_two_gene_fit(
    prepared: &Prepared,
    genes: [&str; 2],
) -> Result<InitialFit, GrapeError> {
    if genes[0] == genes[1] || genes.iter().any(|g| GeneId::parse(g).is_err()) {
        return Err(GrapeError::InvalidGenePair);
    }
    let pair = format!("{}_{}", genes[0], genes[1]);
    for group in &prepared.groups {
        if matches!(Target::parse(&group.target), Ok(Target::Pair(_, _))) && group.target != pair {
            return Err(GrapeError::UnsupportedTarget(group.target.clone()));
        }
    }
    let find = |label: &str| {
        prepared
            .groups
            .iter()
            .find(|g| g.target == label)
            .map(|g| g.centered)
    };
    let a = find(genes[0]).ok_or_else(|| GrapeError::MissingSingle(genes[0].into()))?;
    let b = find(genes[1]).ok_or_else(|| GrapeError::MissingSingle(genes[1].into()))?;
    let ab = find(&pair).ok_or(GrapeError::MissingPair)?;
    // Exact solution of X^T X beta = X^T y for X=[[1,0],[0,1],[1,1]].
    // This is a bounded OLS implementation, not an invented biological formula.
    let coefficients = [(2.0 * a - b + ab) / 3.0, (-a + 2.0 * b + ab) / 3.0];
    let expected = [
        coefficients[0],
        coefficients[1],
        coefficients[0] + coefficients[1],
    ];
    if expected.iter().any(|v| !v.is_finite()) {
        return Err(GrapeError::NonFinite);
    }
    Ok(InitialFit {
        genes: genes.map(str::to_owned),
        design: [[1, 0], [0, 1], [1, 1]],
        observed: [a, b, ab],
        coefficients,
        expected,
        pair_residual: ab - expected[2],
        pair_dlfc: ab - a - b,
        next: CalculationBoundary::DynamicRangeFilterAndRefitNotImplemented,
    })
}

/// Serial G1B stages ending before variance and significance.
pub mod regression;
