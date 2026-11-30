// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TANDEM contributors; upstream notices retained.
use super::{ErrorCategory, PipelineError};
use std::collections::{BTreeMap, BTreeSet};
use tandem_core::Design;

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Orientation {
    Single,
    LexicalForward,
    LexicalReverse,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum DelimiterOrigin {
    G0Fixed,
    OracleStage,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TargetCheckpoint {
    pub gene: String,
    pub multiplicity: usize,
    pub role: Option<String>,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct IdentityCheckpoint {
    pub raw_target_label: String,
    pub construct_ids: Vec<String>,
    pub ordered_targets: Vec<TargetCheckpoint>,
    pub delimiter: String,
    pub delimiter_origin: DelimiterOrigin,
    pub orientation: Orientation,
}

// All design fields and constructors are private to the bounded engine module.
#[derive(Clone)]
pub(super) struct TargetEntry {
    gene: String,
    multiplicity: usize,
    role: Option<String>,
}
#[derive(Clone)]
pub(super) struct Observation {
    raw_target_label: String,
    construct_ids: Vec<String>,
    ordered: Vec<TargetEntry>,
    delimiter: String,
    origin: DelimiterOrigin,
    orientation: Orientation,
    pub value: f64,
}
impl Observation {
    pub fn parse(
        label: &str,
        value: f64,
        delimiter: &str,
        origin: DelimiterOrigin,
        ids: Vec<String>,
    ) -> Result<Self, PipelineError> {
        if !value.is_finite() {
            return Err(PipelineError::new(ErrorCategory::NonFinite));
        }
        if delimiter.len() != 1 || delimiter.as_bytes()[0].is_ascii_alphanumeric() {
            return Err(PipelineError::new(ErrorCategory::MalformedTarget));
        }
        let parts: Vec<_> = label.split(delimiter).collect();
        if parts.is_empty() || parts.len() > 2 {
            return Err(PipelineError::new(ErrorCategory::Multitarget));
        }
        if parts.iter().any(|s| {
            s.is_empty()
                || !s
                    .bytes()
                    .all(|b| b.is_ascii_alphanumeric() || b"._-".contains(&b))
        }) {
            return Err(PipelineError::new(ErrorCategory::MalformedTarget));
        }
        if parts.len() == 2 && parts[0] == parts[1] {
            return Err(PipelineError::new(ErrorCategory::Homotypic));
        }
        let orientation = if parts.len() == 1 {
            Orientation::Single
        } else if parts[0] < parts[1] {
            Orientation::LexicalForward
        } else {
            Orientation::LexicalReverse
        };
        Ok(Self {
            raw_target_label: label.into(),
            construct_ids: ids,
            ordered: parts
                .iter()
                .map(|g| TargetEntry {
                    gene: (*g).into(),
                    multiplicity: 1,
                    role: None,
                })
                .collect(),
            delimiter: delimiter.into(),
            origin,
            orientation,
            value,
        })
    }
    pub fn label(&self) -> &str {
        &self.raw_target_label
    }
    pub fn targets(&self) -> Vec<&str> {
        self.ordered.iter().map(|g| g.gene.as_str()).collect()
    }
    pub fn is_pair(&self) -> bool {
        self.ordered.len() == 2
    }
    pub fn checkpoint(&self) -> IdentityCheckpoint {
        IdentityCheckpoint {
            raw_target_label: self.raw_target_label.clone(),
            construct_ids: self.construct_ids.clone(),
            ordered_targets: self
                .ordered
                .iter()
                .map(|g| TargetCheckpoint {
                    gene: g.gene.clone(),
                    multiplicity: g.multiplicity,
                    role: g.role.clone(),
                })
                .collect(),
            delimiter: self.delimiter.clone(),
            delimiter_origin: self.origin.clone(),
            orientation: self.orientation.clone(),
        }
    }
}
#[derive(Clone)]
pub(super) struct Frame {
    pub rows: Vec<Observation>,
}
impl Frame {
    pub fn new(rows: Vec<Observation>) -> Result<Self, PipelineError> {
        if rows.is_empty() {
            return Err(PipelineError::new(ErrorCategory::EmptyDesign));
        }
        let mut seen = BTreeSet::new();
        for r in &rows {
            if !seen.insert(r.label()) {
                return Err(PipelineError::new(ErrorCategory::DuplicateIdentity));
            }
            if !r.value.is_finite() {
                return Err(PipelineError::new(ErrorCategory::NonFinite));
            }
        }
        Ok(Self { rows })
    }
    pub fn labels(&self) -> Vec<String> {
        self.rows.iter().map(|r| r.label().into()).collect()
    }
    pub fn values(&self) -> Vec<f64> {
        self.rows.iter().map(|r| r.value).collect()
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct NormalizationCheckpoint {
    pub selected_samples: Vec<String>,
    pub sample_totals: Vec<u64>,
    pub pooled_control_total: u64,
    pub constructs: Vec<crate::ConstructCheckpoint>,
    pub grouped_labels: Vec<String>,
    pub grouped_values: Vec<f64>,
}

pub(super) fn from_counts(
    design: &Design<'_>,
) -> Result<(Frame, NormalizationCheckpoint), PipelineError> {
    let rows: Vec<_> = design
        .matrix()
        .rows()
        .iter()
        .map(|r| (r.id().to_owned(), r.target().label(), r.counts().to_vec()))
        .collect();
    normalize(
        &rows,
        design.matrix().samples(),
        design.controls(),
        design.targets(),
        DelimiterOrigin::G0Fixed,
    )
}

/// Private fixture-capable stage, never a public parser. Production inputs come
/// exclusively from the unchanged validated G0 model.
pub(super) fn normalize(
    rows: &[(String, String, Vec<u64>)],
    samples: &[String],
    controls: &[usize],
    targets: &[usize],
    origin: DelimiterOrigin,
) -> Result<(Frame, NormalizationCheckpoint), PipelineError> {
    if rows.is_empty() || samples.is_empty() || controls.is_empty() || targets.is_empty() {
        return Err(PipelineError::new(ErrorCategory::EmptyDesign));
    }
    let mut seen = BTreeSet::new();
    let mut selection = BTreeSet::new();
    for &i in controls.iter().chain(targets) {
        if i >= samples.len() || !selection.insert(i) {
            return Err(PipelineError::new(ErrorCategory::Shape));
        }
    }
    let mut totals = vec![0_u64; samples.len()];
    for (id, _, counts) in rows {
        if id.is_empty() || id.trim() != id || !seen.insert(id) {
            return Err(PipelineError::new(ErrorCategory::DuplicateIdentity));
        }
        if counts.len() != samples.len() {
            return Err(PipelineError::new(ErrorCategory::Shape));
        }
        for (total, &count) in totals.iter_mut().zip(counts) {
            *total = total
                .checked_add(count)
                .filter(|n| *n <= tandem_core::MAX_EXACT_COUNT)
                .ok_or_else(|| PipelineError::new(ErrorCategory::NonFinite))?;
        }
    }
    if totals.contains(&0) {
        return Err(PipelineError::new(ErrorCategory::NonFinite));
    }
    let pooled_total = controls
        .iter()
        .try_fold(0_u64, |sum, &i| {
            sum.checked_add(totals[i])
                .filter(|n| *n <= tandem_core::MAX_EXACT_COUNT)
        })
        .ok_or_else(|| PipelineError::new(ErrorCategory::NonFinite))?;
    let mut group: BTreeMap<String, (Vec<f64>, Vec<String>)> = BTreeMap::new();
    let mut constructs = vec![];
    for (id, label, counts) in rows {
        let pooled: u64 = controls.iter().map(|&i| counts[i]).sum();
        let lfc: Vec<_> = targets
            .iter()
            .map(|&i| {
                (((counts[i] as f64 + 1.) / totals[i] as f64)
                    / ((pooled as f64 + 1.) / pooled_total as f64))
                    .log2()
            })
            .collect();
        let mean = lfc.iter().sum::<f64>() / lfc.len() as f64;
        if !mean.is_finite() {
            return Err(PipelineError::new(ErrorCategory::NonFinite));
        }
        let entry = group.entry(label.clone()).or_default();
        entry.0.push(mean);
        entry.1.push(id.clone());
        constructs.push(crate::ConstructCheckpoint {
            id: id.clone(),
            target: label.clone(),
            pooled_control_count: pooled,
            log2_fold_changes: lfc,
            replicate_mean: mean,
        });
    }
    let rows = group
        .into_iter()
        .map(|(label, (v, ids))| {
            Observation::parse(
                &label,
                v.iter().sum::<f64>() / v.len() as f64,
                "_",
                origin.clone(),
                ids,
            )
        })
        .collect::<Result<Vec<_>, _>>()?;
    let frame = Frame::new(rows)?;
    let checkpoint = NormalizationCheckpoint {
        selected_samples: targets.iter().map(|&i| samples[i].clone()).collect(),
        sample_totals: targets.iter().map(|&i| totals[i]).collect(),
        pooled_control_total: pooled_total,
        constructs,
        grouped_labels: frame.labels(),
        grouped_values: frame.values(),
    };
    Ok((frame, checkpoint))
}
