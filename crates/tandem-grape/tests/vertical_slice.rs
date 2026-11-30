// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TANDEM contributors; upstream notices retained.
use tandem_core::CountMatrix;
use tandem_grape::{CalculationBoundary, GrapeError, initial_two_gene_fit, prepare};
const TINY: &str = include_str!("../../../fixtures/tiny-counts.tsv");

#[test]
fn normal_equations_and_typed_boundary() {
    let matrix = CountMatrix::from_tsv(TINY).unwrap();
    let design = matrix
        .select(&["T0_R1", "T0_R2"], &["T1_R1", "T1_R2"])
        .unwrap();
    let p = prepare(&design, &["NT"]).unwrap();
    let fit = initial_two_gene_fit(&p, ["A", "B"]).unwrap();
    let residual: Vec<_> = fit
        .observed
        .iter()
        .zip(fit.expected)
        .map(|(a, b)| a - b)
        .collect();
    assert!((residual[0] + residual[2]).abs() < 1e-14);
    assert!((residual[1] + residual[2]).abs() < 1e-14);
    assert!((fit.pair_residual - fit.pair_dlfc / 3.0).abs() < 1e-14);
    assert_eq!(
        fit.next,
        CalculationBoundary::DynamicRangeFilterAndRefitNotImplemented
    );
    assert_eq!(p, prepare(&design, &["NT"]).unwrap());
    assert_eq!(fit, initial_two_gene_fit(&p, ["A", "B"]).unwrap());
}

#[test]
fn rejects_missing_or_unsupported_scientific_inputs() {
    let m = CountMatrix::from_tsv(TINY).unwrap();
    let d = m.select(&["T0_R1"], &["T1_R1"]).unwrap();
    assert_eq!(prepare(&d, &[]), Err(GrapeError::InvalidReferenceSet));
    assert_eq!(
        prepare(&d, &["NT", "NT"]),
        Err(GrapeError::InvalidReferenceSet)
    );
    assert_eq!(
        prepare(&d, &["absent"]),
        Err(GrapeError::MissingReference("absent".into()))
    );
    let p = prepare(&d, &["NT"]).unwrap();
    assert_eq!(
        initial_two_gene_fit(&p, ["A", "A"]),
        Err(GrapeError::InvalidGenePair)
    );
    assert!(initial_two_gene_fit(&p, ["A", "C"]).is_err());
    assert!(initial_two_gene_fit(&p, ["B", "A"]).is_err());
    let missing_single = CountMatrix::from_tsv(&TINY.replace("b1\tB", "b1\tNT")).unwrap();
    let d = missing_single.select(&["T0_R1"], &["T1_R1"]).unwrap();
    assert_eq!(
        initial_two_gene_fit(&prepare(&d, &["NT"]).unwrap(), ["A", "B"]),
        Err(GrapeError::MissingSingle("B".into()))
    );
    let missing_pair = CountMatrix::from_tsv(&TINY.replace("ab1\tA_B", "ab1\tNT")).unwrap();
    let d = missing_pair.select(&["T0_R1"], &["T1_R1"]).unwrap();
    assert_eq!(
        initial_two_gene_fit(&prepare(&d, &["NT"]).unwrap(), ["A", "B"]),
        Err(GrapeError::MissingPair)
    );
}

#[test]
fn zero_counts_are_finite_and_even_reference_median_is_group_weighted() {
    let matrix = CountMatrix::from_tsv("gRNA\tGENE\tc1\tc2\tt\nn1\tNT\t10\t20\t0\nn2\tNT\t10\t20\t0\na\tA\t20\t10\t10\nb\tB\t20\t10\t10\np\tA_B\t20\t10\t10\n").unwrap();
    let d = matrix.select(&["c1", "c2"], &["t"]).unwrap();
    let p = prepare(&d, &["NT", "A"]).unwrap();
    let means: Vec<_> = p
        .groups()
        .iter()
        .filter(|g| g.target == "NT" || g.target == "A")
        .map(|g| g.guide_mean)
        .collect();
    assert_eq!(p.reference_median(), (means[0] + means[1]) / 2.0);
    assert!(
        p.constructs()
            .iter()
            .all(|r| r.log2_fold_changes.iter().all(|v| v.is_finite()))
    );
    initial_two_gene_fit(&p, ["A", "B"]).unwrap();
}
