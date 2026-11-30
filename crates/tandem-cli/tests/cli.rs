// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TANDEM contributors; upstream notices retained.
use std::process::{Command, Output};
const ROOT: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../..");
fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_tandem"))
        .current_dir(ROOT)
        .args(args)
        .output()
        .unwrap()
}
const ARGS: [&str; 7] = [
    "grape-g0",
    "fixtures/tiny-counts.tsv",
    "T0_R1,T0_R2",
    "T1_R1,T1_R2",
    "NT",
    "A",
    "B",
];

#[test]
fn every_checkpoint_matches_executed_reference_and_repeats_exactly() {
    let result = run(&ARGS);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert!(result.stderr.is_empty());
    assert_eq!(result.stdout, run(&ARGS).stdout);
    let actual = String::from_utf8(result.stdout).unwrap();
    let frozen = include_str!("../../../fixtures/reference-checkpoints.tsv");
    let a: Vec<_> = actual.lines().collect();
    let e: Vec<_> = frozen.lines().collect();
    assert_eq!(a.len(), e.len());
    assert_eq!(a[0], e[0]);
    for (actual, expected) in a[1..].iter().zip(&e[1..]) {
        let a: Vec<_> = actual.split('\t').collect();
        let e: Vec<_> = expected.split('\t').collect();
        assert_eq!(&a[..3], &e[..3]);
        if e[2] == "design" || e[2] == "stopped_before" {
            assert_eq!(a[3], e[3]);
        } else {
            let x: f64 = a[3].parse().unwrap();
            let y: f64 = e[3].parse().unwrap();
            assert!(
                x.is_finite() && (x - y).abs() <= 1e-12 + 1e-12 * y.abs(),
                "{actual} versus {expected}"
            );
        }
    }
}

#[test]
fn errors_have_nonzero_status_and_no_partial_results() {
    for args in [
        vec![],
        vec!["--help"],
        vec!["grape-g0"],
        vec!["gemini"],
        vec![
            "grape-g0",
            "fixtures/tiny-counts.tsv",
            "T0_R1",
            "T0_R1",
            "NT",
            "A",
            "B",
        ],
        vec![
            "grape-g0",
            "fixtures/tiny-counts.tsv",
            "T0_R1",
            "T1_R1",
            "missing",
            "A",
            "B",
        ],
        vec![
            "grape-g0",
            "fixtures/tiny-counts.tsv",
            "T0_R1",
            "T1_R1",
            "NT",
            "A",
            "C",
        ],
    ] {
        let result = run(&args);
        assert_eq!(result.status.code(), Some(2));
        assert!(result.stdout.is_empty());
        assert!(!result.stderr.is_empty());
    }
}
