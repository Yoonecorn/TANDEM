// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TANDEM contributors; upstream notices retained.
use super::{ErrorCategory, PipelineError};
use nalgebra::{DMatrix, linalg::SVD};
use std::borrow::Cow;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum SolverPolicy {
    #[default]
    PureRustSvd,
    PinnedPythonGelsd,
}
impl SolverPolicy {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::PureRustSvd => "pure_rust_svd",
            Self::PinnedPythonGelsd => "pinned_python_gelsd",
        }
    }
}
#[derive(Debug, Clone, PartialEq)]
pub struct SolverMetadata {
    pub backend: SolverPolicy,
    pub provider: &'static str,
    pub version: &'static str,
    pub library_sha256: Option<&'static str>,
    pub rcond: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SolverStatus {
    FullRank,
    MinimumNorm,
    UnsupportedNearCutoff,
    UnsupportedIllConditioned,
}

#[derive(Debug, Clone, PartialEq)]
pub struct SolverCheckpoint {
    pub metadata: SolverMetadata,
    pub rows: usize,
    pub columns: usize,
    pub singular_values: Vec<f64>,
    pub effective_cutoff: f64,
    pub rank: usize,
    pub coefficients: Vec<f64>,
    pub intercept: Option<f64>,
    pub predictions: Vec<f64>,
    pub residuals: Vec<f64>,
    pub status: SolverStatus,
}

/// Direct SVD solve, never normal equations. Near-cutoff/ill-conditioned diagnostics
/// retain rank/singular data but deliberately expose no unsupported fit values.
#[cfg(test)]
pub(super) fn solve(
    x: &[Vec<f64>],
    y: &[f64],
    intercept: bool,
) -> Result<SolverCheckpoint, PipelineError> {
    solve_with_backend(x, y, intercept, SolverPolicy::PureRustSvd)
}
pub(super) fn solve_with_backend(
    x: &[Vec<f64>],
    y: &[f64],
    intercept: bool,
    backend: SolverPolicy,
) -> Result<SolverCheckpoint, PipelineError> {
    let m = x.len();
    let n = x.first().map_or(0, Vec::len);
    if m == 0 || n == 0 || m != y.len() || x.iter().any(|r| r.len() != n) {
        return Err(PipelineError::new(ErrorCategory::Shape));
    }
    if x.iter().flatten().chain(y).any(|v| !v.is_finite()) {
        return Err(PipelineError::new(ErrorCategory::NonFinite));
    }
    // No-intercept fits only read the predictor. Clone only for actual centering.
    let mut centered = Cow::Borrowed(x);
    let mut response = y.to_vec();
    let mut xm = vec![0.; n];
    let mut ym = 0.;
    if intercept {
        let centered = centered.to_mut();
        for j in 0..n {
            xm[j] = x.iter().map(|r| r[j]).sum::<f64>() / m as f64;
            for r in centered.iter_mut() {
                r[j] -= xm[j];
            }
        }
        ym = y.iter().sum::<f64>() / m as f64;
        for v in &mut response {
            *v -= ym;
        }
    }
    if centered
        .iter()
        .flatten()
        .chain(&response)
        .any(|v| !v.is_finite())
    {
        return Err(PipelineError::new(ErrorCategory::NonFinite));
    }
    let (svd, direct, singular_values, supplied_rank) = match backend {
        SolverPolicy::PureRustSvd => {
            let svd = SVD::try_new(
                DMatrix::from_fn(m, n, |i, j| centered[i][j]),
                true,
                true,
                f64::EPSILON,
                10000,
            )
            .ok_or_else(|| PipelineError::new(ErrorCategory::SolverNonConvergence))?;
            let singular_values = svd.singular_values.iter().copied().collect::<Vec<_>>();
            (Some(svd), None::<Vec<f64>>, singular_values, None::<usize>)
        }
        SolverPolicy::PinnedPythonGelsd => {
            return Err(PipelineError::new(ErrorCategory::SolverBackendUnavailable)
                .at("pinned_gelsd_feature_or_platform"));
        }
    };
    if singular_values.iter().any(|v| !v.is_finite()) {
        return Err(PipelineError::new(ErrorCategory::NonFinite));
    }
    let maximum = singular_values.iter().copied().fold(0., f64::max);
    let effective_cutoff = f64::EPSILON * maximum;
    let rank = singular_values
        .iter()
        .filter(|s| **s > effective_cutoff)
        .count();
    if supplied_rank.is_some_and(|r| r != rank) {
        return Err(PipelineError::new(ErrorCategory::UnstableRank).at("pinned_gelsd_rank"));
    }
    let near = effective_cutoff > 0.
        && singular_values
            .iter()
            .any(|s| *s >= 0.5 * effective_cutoff && *s <= 2. * effective_cutoff);
    let minimum = singular_values
        .iter()
        .copied()
        .filter(|s| *s > effective_cutoff)
        .fold(f64::INFINITY, f64::min);
    let status = if near {
        SolverStatus::UnsupportedNearCutoff
    } else if rank > 0 && maximum / minimum > 1. / f64::EPSILON.sqrt() {
        SolverStatus::UnsupportedIllConditioned
    } else if rank < n {
        SolverStatus::MinimumNorm
    } else {
        SolverStatus::FullRank
    };
    let metadata = match backend {
        SolverPolicy::PureRustSvd => SolverMetadata {
            backend,
            provider: "nalgebra scalar Rust SVD",
            version: "0.35.0",
            library_sha256: None,
            rcond: f64::EPSILON,
        },
        SolverPolicy::PinnedPythonGelsd => SolverMetadata {
            backend,
            provider: "SciPy bundled OpenBLAS DGELSD; LP64; macOS ARM64; armv8; one thread",
            version: "OpenBLAS 0.3.21.dev; LAPACK 3.11.0",
            library_sha256: Some(
                "d94150c9b3ba9ae3bd2988d4932c102873f68c6c080d33e6394d59984507ce84",
            ),
            rcond: f64::EPSILON,
        },
    };
    let mut out = SolverCheckpoint {
        metadata,
        rows: m,
        columns: n,
        singular_values,
        effective_cutoff,
        rank,
        coefficients: vec![],
        intercept: None,
        predictions: vec![],
        residuals: vec![],
        status,
    };
    if matches!(
        status,
        SolverStatus::UnsupportedNearCutoff | SolverStatus::UnsupportedIllConditioned
    ) {
        return Ok(out);
    }
    let beta = if let Some(beta) = direct {
        beta
    } else {
        let svd = svd.ok_or_else(|| PipelineError::new(ErrorCategory::SolverNonConvergence))?;
        let u = svd
            .u
            .ok_or_else(|| PipelineError::new(ErrorCategory::SolverNonConvergence))?;
        let vt = svd
            .v_t
            .ok_or_else(|| PipelineError::new(ErrorCategory::SolverNonConvergence))?;
        let mut beta = vec![0.; n];
        for k in 0..out.singular_values.len() {
            if out.singular_values[k] > effective_cutoff {
                let q =
                    (0..m).map(|i| u[(i, k)] * response[i]).sum::<f64>() / out.singular_values[k];
                for j in 0..n {
                    beta[j] += vt[(k, j)] * q;
                }
            }
        }
        beta
    };
    let intercept = ym - beta.iter().zip(xm).map(|(b, x)| b * x).sum::<f64>();
    out.predictions = x
        .iter()
        .map(|r| r.iter().zip(&beta).map(|(x, b)| x * b).sum::<f64>() + intercept)
        .collect();
    out.residuals = y.iter().zip(&out.predictions).map(|(y, p)| y - p).collect();
    if beta
        .iter()
        .chain(&out.predictions)
        .chain(&out.residuals)
        .chain(std::iter::once(&intercept))
        .any(|v| !v.is_finite())
    {
        return Err(PipelineError::new(ErrorCategory::NonFinite));
    }
    out.intercept = Some(intercept);
    out.coefficients = beta;
    Ok(out)
}
