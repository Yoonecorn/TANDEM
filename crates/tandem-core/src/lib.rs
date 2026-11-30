// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TANDEM contributors; upstream notices retained.
//! Strict, ordered, raw integer count inputs. No scientific inference.
use std::{collections::BTreeSet, error::Error, fmt};

/// Integers and all accumulated library totals must be exactly representable in f64.
pub const MAX_EXACT_COUNT: u64 = 1 << 53;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct InputError(pub String);
impl fmt::Display for InputError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.0.fmt(f)
    }
}
impl Error for InputError {}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct GeneId(String);
impl GeneId {
    pub fn parse(value: &str) -> Result<Self, InputError> {
        if valid_id(value) {
            Ok(Self(value.into()))
        } else {
            Err(InputError(format!("invalid gene identifier: {value:?}")))
        }
    }
    pub fn as_str(&self) -> &str {
        &self.0
    }
}
fn valid_id(value: &str) -> bool {
    !value.is_empty()
        && value
            .bytes()
            .all(|c| c.is_ascii_alphanumeric() || b".-".contains(&c))
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Target {
    Single(GeneId),
    Pair(GeneId, GeneId),
}
impl Target {
    pub fn parse(value: &str) -> Result<Self, InputError> {
        let parts: Vec<_> = value.split('_').collect();
        match parts.as_slice() {
            [a] => Ok(Self::Single(GeneId::parse(a)?)),
            [a, b] if a != b => Ok(Self::Pair(GeneId::parse(a)?, GeneId::parse(b)?)),
            _ => Err(InputError(format!(
                "expected single gene or distinct ordered gene pair: {value:?}"
            ))),
        }
    }
    pub fn label(&self) -> String {
        match self {
            Self::Single(a) => a.0.clone(),
            Self::Pair(a, b) => format!("{}_{}", a.0, b.0),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CountRow {
    id: String,
    target: Target,
    counts: Vec<u64>,
}
impl CountRow {
    pub fn id(&self) -> &str {
        &self.id
    }
    pub fn target(&self) -> &Target {
        &self.target
    }
    pub fn counts(&self) -> &[u64] {
        &self.counts
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CountMatrix {
    samples: Vec<String>,
    rows: Vec<CountRow>,
    totals: Vec<u64>,
}
impl CountMatrix {
    /// Exact header: gRNA, GENE, then unique samples. TSV; unsigned decimal counts only.
    /// Blank rows, whitespace, missing values and silent coercions are rejected.
    pub fn from_tsv(input: &str) -> Result<Self, InputError> {
        let mut lines = input.lines();
        let header: Vec<_> = lines
            .next()
            .ok_or_else(|| InputError("empty input".into()))?
            .split('\t')
            .collect();
        if header.len() < 4 || header[..2] != ["gRNA", "GENE"] {
            return Err(InputError(
                "expected gRNA, GENE and at least two sample columns".into(),
            ));
        }
        let samples: Vec<String> = header[2..].iter().map(|s| s.to_string()).collect();
        let mut seen = BTreeSet::new();
        for sample in &samples {
            if sample.is_empty()
                || !sample
                    .bytes()
                    .all(|c| c.is_ascii_alphanumeric() || b"._-".contains(&c))
                || sample == "gRNA"
                || sample == "GENE"
                || !seen.insert(sample)
            {
                return Err(InputError(format!(
                    "invalid or duplicate sample: {sample:?}"
                )));
            }
        }
        let mut ids = BTreeSet::new();
        let mut rows = Vec::new();
        let mut totals = vec![0_u64; samples.len()];
        for (line, text) in lines.enumerate() {
            let fields: Vec<_> = text.split('\t').collect();
            if fields.len() != header.len() {
                return Err(InputError(format!(
                    "wrong field count at line {}",
                    line + 2
                )));
            }
            if !valid_id(fields[0]) || !ids.insert(fields[0].to_owned()) {
                return Err(InputError(format!(
                    "invalid or duplicate construct at line {}",
                    line + 2
                )));
            }
            let target = Target::parse(fields[1])?;
            let mut counts = Vec::new();
            for (col, field) in fields[2..].iter().enumerate() {
                if field.is_empty() || !field.bytes().all(|c| c.is_ascii_digit()) {
                    return Err(InputError(format!(
                        "invalid integer at line {}, sample {}",
                        line + 2,
                        samples[col]
                    )));
                }
                let count: u64 = field
                    .parse()
                    .map_err(|_| InputError("integer overflow".into()))?;
                totals[col] = totals[col]
                    .checked_add(count)
                    .filter(|n| *n <= MAX_EXACT_COUNT)
                    .ok_or_else(|| InputError("library total exceeds exact f64 range".into()))?;
                counts.push(count);
            }
            rows.push(CountRow {
                id: fields[0].into(),
                target,
                counts,
            });
        }
        if rows.is_empty() || totals.contains(&0) {
            return Err(InputError("empty matrix or zero library total".into()));
        }
        Ok(Self {
            samples,
            rows,
            totals,
        })
    }
    pub fn samples(&self) -> &[String] {
        &self.samples
    }
    pub fn rows(&self) -> &[CountRow] {
        &self.rows
    }
    pub fn totals(&self) -> &[u64] {
        &self.totals
    }
    pub fn select<'a>(
        &'a self,
        controls: &[&str],
        targets: &[&str],
    ) -> Result<Design<'a>, InputError> {
        if controls.is_empty() || targets.is_empty() {
            return Err(InputError(
                "control and target selections must be nonempty".into(),
            ));
        }
        let mut seen = BTreeSet::new();
        let mut resolve = |names: &[&str]| -> Result<Vec<usize>, InputError> {
            names
                .iter()
                .map(|name| {
                    if !seen.insert((*name).to_owned()) {
                        return Err(InputError(
                            "duplicate or overlapping sample selection".into(),
                        ));
                    }
                    self.samples
                        .iter()
                        .position(|s| s == name)
                        .ok_or_else(|| InputError(format!("unknown sample: {name}")))
                })
                .collect()
        };
        let controls = resolve(controls)?;
        let targets = resolve(targets)?;
        let total = controls
            .iter()
            .try_fold(0_u64, |sum, &i| {
                sum.checked_add(self.totals[i])
                    .filter(|n| *n <= MAX_EXACT_COUNT)
            })
            .ok_or_else(|| InputError("pooled control total exceeds exact f64 range".into()))?;
        Ok(Design {
            matrix: self,
            controls,
            targets,
            pooled_control_total: total,
        })
    }
}

/// Validated sample selections are tied to their owning immutable matrix.
pub struct Design<'a> {
    matrix: &'a CountMatrix,
    controls: Vec<usize>,
    targets: Vec<usize>,
    pooled_control_total: u64,
}
impl Design<'_> {
    pub fn matrix(&self) -> &CountMatrix {
        self.matrix
    }
    pub fn controls(&self) -> &[usize] {
        &self.controls
    }
    pub fn targets(&self) -> &[usize] {
        &self.targets
    }
    pub fn pooled_control_total(&self) -> u64 {
        self.pooled_control_total
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    const TINY: &str = include_str!("../../../fixtures/tiny-counts.tsv");
    #[test]
    fn preserves_order_and_totals() {
        let m = CountMatrix::from_tsv(TINY).unwrap();
        assert_eq!(m.totals(), &[500, 520, 370, 420]);
        assert_eq!(m.rows()[4].target().label(), "A_B");
        assert_eq!(
            m.select(&["T0_R1", "T0_R2"], &["T1_R1"])
                .unwrap()
                .pooled_control_total(),
            1020
        );
    }
    #[test]
    fn rejects_malformed_inputs() {
        let cases = [
            String::new(),
            TINY.replace("GENE", "gene"),
            TINY.replace("T1_R2", "T1_R1"),
            TINY.replace("nt1", "a1"),
            TINY.replace("A_B", "A_A"),
            TINY.replace("A_B", "A_B_C"),
            TINY.replace("180", "NaN"),
            TINY.replace("180", "-1"),
            TINY.replace("180", "1.5"),
            TINY.replace("180", "+1"),
            TINY.replace("180", " 1"),
            TINY.replace("180", ""),
            TINY.replace("180", "18446744073709551616"),
            TINY.replace("180", "9007199254740993"),
            TINY.replace("nt1\tNT", "nt1\t"),
            format!("{TINY}\n"),
            "gRNA\tGENE\ta\tb\nx\tA\t0\t1\n".into(),
            "gRNA\tGENE\ta\tb\n".into(),
            "gRNA\tGENE\ta\tb\nx\tA\t1\n".into(),
            "gRNA\tGENE\ta\tb\nx\tA\t9007199254740992\t1\ny\tB\t1\t1\n".into(),
        ];
        for case in cases {
            assert!(CountMatrix::from_tsv(&case).is_err(), "accepted {case:?}");
        }
    }
    #[test]
    fn rejects_bad_designs_and_pooled_overflow() {
        let m = CountMatrix::from_tsv(TINY).unwrap();
        for (c, t) in [
            (vec![], vec!["T1_R1"]),
            (vec!["T0_R1"], vec![]),
            (vec!["missing"], vec!["T1_R1"]),
            (vec!["T0_R1"], vec!["T0_R1"]),
            (vec!["T0_R1", "T0_R1"], vec!["T1_R1"]),
        ] {
            assert!(m.select(&c, &t).is_err());
        }
        let huge =
            CountMatrix::from_tsv("gRNA\tGENE\ta\tb\tc\nx\tA\t9007199254740992\t1\t1\n").unwrap();
        assert!(huge.select(&["a", "b"], &["c"]).is_err());
    }
}
