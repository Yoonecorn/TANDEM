// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TANDEM contributors; upstream notices retained.
use super::*;
use serde_json::{Value, json};
use std::{fs, path::PathBuf};
fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..")
}
fn load(name: &str) -> Value {
    serde_json::from_str(
        &fs::read_to_string(
            root().join(format!("fixtures/grape-significance-python311/{name}.json")),
        )
        .unwrap(),
    )
    .unwrap()
}
fn labels(v: &Value) -> Vec<String> {
    v.as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_str().unwrap().into())
        .collect()
}
fn nums(v: &Value) -> Vec<f64> {
    v.as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_f64().unwrap())
        .collect()
}
fn pairs(frame: &Value) -> Vec<PairCheckpoint> {
    let labels = labels(&frame["index"]);
    labels
        .iter()
        .zip(frame["data"].as_array().unwrap())
        .map(|(id, row)| {
            let v: Vec<_> = row
                .as_array()
                .unwrap()
                .iter()
                .map(|v| v.as_f64().unwrap_or(f64::NAN))
                .collect();
            PairCheckpoint {
                label: id.clone(),
                ordered_targets: ["stage-left".into(), "stage-right".into()],
                observed: v[0],
                expected: v[1],
                raw_residual: v[2],
                single_observed: [v[3], v[4]],
                dlfc: v[5],
            }
        })
        .collect()
}
#[derive(Default)]
struct Metrics {
    numeric: usize,
    structural: usize,
    max_abs: f64,
    max_relative: f64,
    zero: usize,
}
impl Metrics {
    fn number(&mut self, a: f64, b: f64, label: &str) {
        assert!(a.is_finite() && b.is_finite(), "{label}");
        let e = (a - b).abs();
        assert!(
            e <= 1e-12 + 1e-12 * b.abs(),
            "{label}: actual {a:0.17e}, ref {b:0.17e}, error {e:e}"
        );
        self.numeric += 1;
        self.max_abs = self.max_abs.max(e);
        if b != 0. {
            self.max_relative = self.max_relative.max(e / b.abs());
        } else {
            self.zero += 1;
        }
    }
    fn labels(&mut self, a: &[String], b: &[String]) {
        assert_eq!(a, b);
        self.structural += 1;
    }
}
fn source_phase<'a>(r: &'a Value, phase: &str) -> &'a Value {
    r["events"]
        .as_array()
        .unwrap()
        .iter()
        .find(|t| t["phase"] == phase)
        .unwrap()
}
fn compare_bh(out: &BhCheckpoint, source: &Value, m: &mut Metrics) {
    let loc = &source["locals"];
    let expected: Vec<_> = loc["pvals_sortind"]
        .as_array()
        .unwrap()
        .iter()
        .map(|i| i.as_u64().unwrap() as usize)
        .collect();
    assert_eq!(out.sorted_indices, expected);
    m.structural += 1;
    for (a, key) in [
        (&out.sorted_probabilities, "pvals_sorted"),
        (&out.ecdf, "ecdffactor"),
        (&out.unadjusted, "pvals_corrected_raw"),
        (&out.reverse_minimum, "reverse_minimum_before_clip"),
    ] {
        let b = nums(&loc[key]);
        assert_eq!(a.len(), b.len());
        for (&a, b) in a.iter().zip(b) {
            m.number(a, b, key);
        }
    }
    let b = nums(&source["returned"][1]);
    assert_eq!(out.adjusted_input_order.len(), b.len());
    m.structural += 1;
    for (&a, b) in out.adjusted_input_order.iter().zip(b) {
        m.number(a, b, "BH remapped");
    }
}
fn compare(out: &SignificanceCheckpoint, r: &Value, m: &mut Metrics) {
    m.labels(&out.input_ids, &labels(&r["spec"]["pairs"]["index"]));
    for cp in &out.sorts {
        if cp.phase == "final_order" {
            m.labels(&cp.ordered_ids, &labels(&r["output"]["index"]));
        } else {
            let t = source_phase(r, cp.phase);
            m.labels(&cp.ordered_ids, &labels(&t["locals"]["zscore_df"]["index"]));
        }
    }
    let windows: Vec<_> = r["events"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|e| e["phase"] == "after_iqr")
        .collect();
    assert_eq!(out.windows.len(), windows.len());
    m.structural += 1;
    for (w, t) in out.windows.iter().zip(windows) {
        let l = &t["locals"];
        assert_eq!(w.center, l["idx"].as_u64().unwrap() as usize);
        assert_eq!(w.stride, l["stepsize"].as_u64().unwrap() as usize);
        m.structural += 2;
        m.labels(&w.retained_ids, &labels(&l["bin_"]["index"]));
        let before = r["events"]
            .as_array()
            .unwrap()
            .iter()
            .find(|e| {
                e["phase"] == "before_iqr" && e["locals"]["idx"].as_u64() == Some(w.center as u64)
            })
            .unwrap();
        m.labels(&w.row_ids, &labels(&before["locals"]["bin_"]["index"]));
        let h = r["spec"]["half_window"].as_u64().unwrap();
        assert_eq!(w.end - w.begin, 2 * h as usize);
        assert_eq!(w.assigned_begin, w.center);
        assert_eq!(
            w.assigned_end,
            (w.center + w.stride).min(out.input_ids.len())
        );
        m.structural += 3;
        let before_table = &t["locals"]["zscore_df"];
        let std_column = labels(&before_table["columns"])
            .iter()
            .position(|s| s == "local_std")
            .unwrap();
        m.number(
            w.previous_std,
            before_table["data"][w.center - 1][std_column]
                .as_f64()
                .unwrap(),
            "previous window std",
        );
        let final_variance = &source_phase(r, "variance_before_z")["locals"]["zscore_df"];
        m.number(
            w.assigned_std.unwrap(),
            final_variance["data"][w.center][std_column]
                .as_f64()
                .unwrap(),
            "assigned window std",
        );
        for (a, key) in [
            (w.q1, "Q1"),
            (w.q3, "Q3"),
            (w.lower, "lower_bound"),
            (w.upper, "upper_bound"),
            (w.sample_std.unwrap(), "local_std"),
        ] {
            m.number(a, l[key].as_f64().unwrap(), key);
        }
    }
    let final_ids = labels(&r["output"]["index"]);
    let h = r["spec"]["half_window"].as_u64().unwrap() as usize;
    if h > 0 {
        assert_eq!(out.front_fill, Some((h, h)));
        assert_eq!(
            out.rear_fill,
            Some((out.input_ids.len() - h, out.input_ids.len() - h - 1))
        );
        m.structural += 2;
    }
    m.labels(&out.final_order, &final_ids);
    let cols = labels(&r["output"]["columns"]);
    for row in &out.rows_original_order {
        let i = final_ids.iter().position(|s| s == &row.id).unwrap();
        let values = &r["output"]["data"][i];
        for (a, key) in [
            (row.local_std, "local_std"),
            (row.z, "GI_Zscore"),
            (row.p_synthetic, "Pval_synth"),
            (row.p_suppressor, "Pval_supp"),
            (row.q_synthetic, "Padj_synth"),
            (row.q_suppressor, "Padj_supp"),
        ] {
            let j = cols.iter().position(|s| s == key).unwrap();
            m.number(a, values[j].as_f64().unwrap(), key);
        }
    }
    let bh: Vec<_> = r["events"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|e| e["phase"] == "bh")
        .collect();
    compare_bh(&out.synthetic_bh, bh[0], m);
    compare_bh(&out.suppressor_bh, bh[1], m);
    assert_eq!(
        out.boundary,
        StopBoundary::PublicWorkflowExportNotImplemented
    );
    assert_eq!(out.synthetic_bh.family, "synthetic");
    assert_eq!(out.suppressor_bh.family, "suppressor");
    m.structural += 3;
}
fn checkpoint(out: &SignificanceCheckpoint) -> Value {
    json!({"tie_order_policy":out.tie_order_policy.as_str(),"compatibility_environment":out.compatibility_environment,"ids":out.input_ids,"global_mean":out.global_mean,"global_sample_std":out.global_sample_std,"global_population_std":out.global_population_std,"sorts":out.sorts.iter().map(|s|json!({"ties":s.tied_groups.iter().map(|g|json!({"value":g.value,"input":g.input_ids,"ordered":g.ordered_ids})).collect::<Vec<_>>(),"phase":s.phase,"input":s.input_ids,"ordered":s.ordered_ids,"original_indices":s.original_indices,"small_exact_ties":s.small_exact_ties})).collect::<Vec<_>>(),"windows":out.windows.iter().map(|w|json!({"center":w.center,"begin":w.begin,"end":w.end,"stride":w.stride,"assignment":[w.assigned_begin,w.assigned_end],"ids":w.row_ids,"retained":w.retained_ids,"excluded":w.excluded_ids,"q1":w.q1,"q3":w.q3,"lower":w.lower,"upper":w.upper,"std":w.sample_std,"previous_std":w.previous_std,"assigned_std":w.assigned_std})).collect::<Vec<_>>(),"front_fill":out.front_fill,"rear_fill":out.rear_fill,"rows_original":out.rows_original_order.iter().map(|r|json!({"id":r.id,"std":r.local_std,"z":r.z,"p_synthetic":r.p_synthetic,"p_suppressor":r.p_suppressor,"q_synthetic":r.q_synthetic,"q_suppressor":r.q_suppressor})).collect::<Vec<_>>(),"bh": ([&out.synthetic_bh,&out.suppressor_bh].iter().map(|b|json!({"family":b.family,"input":b.input_ids,"sorted":b.sorted_ids,"indices":b.sorted_indices,"p":b.sorted_probabilities,"ecdf":b.ecdf,"raw":b.unadjusted,"reverse_min":b.reverse_minimum,"adjusted":b.adjusted_input_order})).collect::<Vec<_>>()),"final_order":out.final_order,"boundary":"PublicWorkflowExportNotImplemented"})
}
#[test]
fn supported_source_cases_and_safe_boundaries() {
    let q = load("qualification");
    let mut metrics = Metrics::default();
    let mut evidence = vec![];
    for entry in q["cases"].as_array().unwrap() {
        let name = entry["case"].as_str().unwrap();
        let r = load(name);
        let cfg = VarianceConfig {
            half_window: r["spec"]["half_window"].as_f64().unwrap(),
            monotone: r["spec"]["monotone"].as_bool().unwrap(),
        };
        let result = calculate(&pairs(&r["spec"]["pairs"]), cfg);
        if entry["safe_category"] == "Qualified" {
            let out = result.unwrap_or_else(|e| panic!("{name}: {e:?}"));
            compare(&out, &r, &mut metrics);
            assert_eq!(out, calculate(&pairs(&r["spec"]["pairs"]), cfg).unwrap());
            evidence.push(json!({"case":name,"status":"qualified","checkpoint":checkpoint(&out)}));
        } else if entry["safe_category"] == "UnqualifiedTieOrder" {
            // Historical fixtures remain immutable; the explicit new profile now qualifies ties.
            let out = calculate_with_tie_order(
                &pairs(&r["spec"]["pairs"]),
                cfg,
                TieOrderPolicy::PinnedPythonCompatibility,
            )
            .unwrap();
            compare(&out, &r, &mut metrics);
        } else {
            let err = result.expect_err(name);
            assert_eq!(
                format!("{:?}", err.category),
                entry["safe_category"].as_str().unwrap(),
                "{name}"
            );
            metrics.structural += 1;
            evidence.push(json!({"case":name,"status":"typed_rejection","category":format!("{:?}",err.category),"source_status":entry["source_status"],"source_exception":entry["source_exception"],"partial_windows":err.windows.iter().map(|w|json!({"center":w.center,"ids":w.row_ids,"retained":w.retained_ids,"excluded":w.excluded_ids,"q1":w.q1,"q3":w.q3,"lower":w.lower,"upper":w.upper,"std":w.sample_std})).collect::<Vec<_>>()}));
        }
    }
    let report = json!({"metrics":{"numeric":metrics.numeric,"structural":metrics.structural,"max_absolute_error":metrics.max_abs,"max_relative_error_nonzero":metrics.max_relative,"zero_references":metrics.zero,"atol":1e-12,"rtol":1e-12},"cases":evidence});
    let path = root().join("target/g1c-evidence/rust-significance.json");
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    fs::write(path, serde_json::to_string_pretty(&report).unwrap() + "\n").unwrap();
    println!("G1C {}", report["metrics"]);
}

#[test]
fn scalar_tails_and_separate_bh_properties() {
    let r = load("scalar-probes");
    let mut m = Metrics::default();
    let mut tail_comparisons = vec![];
    for (i, z) in nums(&r["tails"]["z"]).iter().enumerate() {
        let (a, b) = tails(*z).unwrap();
        tail_comparisons.push(json!({"z":z,"cdf":a,"sf":b,"source_cdf":r["tails"]["cdf"][i],"source_sf":r["tails"]["sf"][i]}));
        m.number(a, r["tails"]["cdf"][i].as_f64().unwrap(), "cdf");
        m.number(b, r["tails"]["sf"][i].as_f64().unwrap(), "sf");
        if *z < 0. {
            assert!(a <= b);
        } else {
            assert!(a >= b);
        }
    }
    for family in r["bh"].as_array().unwrap() {
        let p = nums(&family["p"]);
        let ids: Vec<_> = (0..p.len()).map(|i| format!("P{i}")).collect();
        let out = bh(&ids, &p, "synthetic").unwrap();
        let expected: Vec<_> = family["sort"]
            .as_array()
            .unwrap()
            .iter()
            .map(|i| i.as_u64().unwrap() as usize)
            .collect();
        assert_eq!(out.sorted_indices, expected);
        for (a, b) in out.adjusted_input_order.iter().zip(nums(&family["q"])) {
            m.number(*a, b, "BH scalar");
            assert!(*a >= 0. && *a <= 1.);
        }
        let sorted: Vec<_> = out
            .sorted_indices
            .iter()
            .map(|&i| out.adjusted_input_order[i])
            .collect();
        assert!(sorted.windows(2).all(|p| p[0] <= p[1]));
    }
    for p in [vec![f64::NAN], vec![f64::INFINITY], vec![-0.1], vec![1.1]] {
        assert_eq!(
            bh(&["bad".into()], &p, "synthetic").unwrap_err().category,
            ErrorCategory::InvalidProbability
        );
    }
    assert!(tails(f64::INFINITY).is_err());
    for f in r["invalid_bh"].as_array().unwrap() {
        assert_eq!(
            bh(&["invalid".into()], &nums(&f["p"]), "synthetic")
                .unwrap_err()
                .category,
            ErrorCategory::InvalidProbability
        );
    }
    let report = json!({"numeric":m.numeric,"structural":m.structural,"max_absolute_error":m.max_abs,"max_relative_error_nonzero":m.max_relative,"zero_references":m.zero,"source_probes":r,"tail_comparisons":tail_comparisons});
    // Each test can run first in a fresh isolated checkout.
    fs::create_dir_all(root().join("target/g1c-evidence")).unwrap();
    fs::write(
        root().join("target/g1c-evidence/rust-scalar.json"),
        serde_json::to_string_pretty(&report).unwrap() + "\n",
    )
    .unwrap();
}

#[test]
fn exact_window_fences_and_small_order_limits() {
    let r = load("local_iqr_exact_bounds");
    let p = pairs(&r["spec"]["pairs"]);
    let ids: Vec<_> = p.iter().map(|p| p.label.clone()).collect();
    let scores: Vec<_> = p.iter().map(|p| p.raw_residual).collect();
    let order: Vec<_> = (0..p.len()).collect();
    let cp = window(
        &ids,
        &scores,
        &order,
        4,
        0.,
        WindowSpec {
            h: 4,
            stride: 1,
            monotone: false,
        },
    )
    .unwrap();
    assert_eq!((cp.lower, cp.upper), (-1.5, 2.5));
    assert_eq!(cp.retained_ids.len(), 8);
    assert!(cp.retained_ids.contains(&"P0_Q0".into()));
    assert!(cp.retained_ids.contains(&"P7_Q7".into()));
    let r = load("local_iqr_outliers");
    let p = pairs(&r["spec"]["pairs"]);
    let scores: Vec<_> = p.iter().map(|p| p.raw_residual).collect();
    let ids: Vec<_> = p.iter().map(|p| p.label.clone()).collect();
    let order: Vec<_> = (0..p.len()).collect();
    let cp = window(
        &ids,
        &scores,
        &order,
        4,
        0.,
        WindowSpec {
            h: 4,
            stride: 1,
            monotone: false,
        },
    )
    .unwrap();
    assert_eq!(cp.excluded_ids, vec!["P7_Q7"]);
    for n in [6, 16] {
        let r = load(&format!("tie_sort_size_{n}"));
        let out = calculate(
            &pairs(&r["spec"]["pairs"]),
            VarianceConfig {
                half_window: 0.,
                monotone: false,
            },
        )
        .unwrap();
        assert_eq!(out.final_order, labels(&r["output"]["index"]));
    }
    let r = load("tie_sort_size_17");
    let standard = calculate(
        &pairs(&r["spec"]["pairs"]),
        VarianceConfig {
            half_window: 0.,
            monotone: false,
        },
    )
    .unwrap();
    assert_eq!(
        standard.sorts[0].ordered_ids,
        labels(&r["spec"]["pairs"]["index"])
    );
    let compat = calculate_with_tie_order(
        &pairs(&r["spec"]["pairs"]),
        VarianceConfig {
            half_window: 0.,
            monotone: false,
        },
        TieOrderPolicy::PinnedPythonCompatibility,
    )
    .unwrap();
    assert_eq!(compat.final_order, labels(&r["output"]["index"]));
}

#[test]
fn production_entrypoint_consumes_only_fresh_refits() {
    let mut metrics = Metrics::default();
    let mut reports = vec![];
    for name in [
        "counts_reference_global",
        "counts_reference_local",
        "counts_reference_monotone",
        "counts_kde_local",
        "counts_rows_columns_reordered",
        "filter_counts_reference_workflow",
        "filter_counts_kde_workflow",
    ] {
        let source: Value = serde_json::from_str(
            &fs::read_to_string(
                root().join(format!("fixtures/grape-oracle-python311/{name}.json")),
            )
            .unwrap(),
        )
        .unwrap();
        let c = &source["case"];
        let columns = labels(&c["counts"]["columns"]);
        let mut tsv = String::from("gRNA\t");
        tsv += &columns.join("\t");
        tsv.push('\n');
        // Explicitly named G0-valid test construct IDs; target-row identities/counts unchanged.
        for (i, row) in c["counts"]["data"].as_array().unwrap().iter().enumerate() {
            tsv += &format!("c{i}\t{}", row[0].as_str().unwrap());
            for v in &row.as_array().unwrap()[1..] {
                tsv += &format!("\t{}", v.as_u64().unwrap());
            }
            tsv.push('\n');
        }
        let matrix = tandem_core::CountMatrix::from_tsv(&tsv).unwrap();
        let controls = labels(&c["controls"]);
        let targets = labels(&c["targets"]);
        let control_refs: Vec<_> = controls.iter().map(String::as_str).collect();
        let target_refs: Vec<_> = targets.iter().map(String::as_str).collect();
        let design = matrix.select(&control_refs, &target_refs).unwrap();
        let cfg = PipelineConfig {
            genes: labels(&c["genes"]),
            centering: if c["centering"] == "kde" {
                super::super::Centering::Kde
            } else {
                super::super::Centering::ReferenceMedian(labels(&c["references"]))
            },
            policy: super::super::BehaviorPolicy::SourceCompatible,
            fit_intercept: false,
        };
        let var = VarianceConfig {
            half_window: c["half_window"].as_f64().unwrap(),
            monotone: c["monotone"].as_bool().unwrap_or(false),
        };
        let result = run(&design, &cfg, var).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert_eq!(
            result.significance.input_ids,
            result
                .regression
                .refit
                .pairs
                .iter()
                .map(|p| p.label.clone())
                .collect::<Vec<_>>()
        );
        assert_eq!(result.regression.refit_count, 1);
        assert_eq!(
            result.boundary,
            StopBoundary::PublicWorkflowExportNotImplemented
        );
        compare(&result.significance, &load(name), &mut metrics);
        reports.push(json!({"case":name,"construct_ids":"explicit c0,c1,... G0-valid test aliases; target identities/counts preserved","removed_pairs":result.regression.filter.removed_pairs,"retained_pairs":result.regression.filter.retained_pairs,"checkpoint":checkpoint(&result.significance)}));
    }
    let result = json!({"cases":reports,"metrics":{"numeric":metrics.numeric,"structural":metrics.structural,"max_absolute_error":metrics.max_abs,"max_relative_error_nonzero":metrics.max_relative,"zero_references":metrics.zero}});
    // Each test can run first in a fresh isolated checkout.
    fs::create_dir_all(root().join("target/g1c-evidence")).unwrap();
    fs::write(
        root().join("target/g1c-evidence/rust-integration.json"),
        serde_json::to_string_pretty(&result).unwrap() + "\n",
    )
    .unwrap();
}

#[test]
fn unique_order_remapping_and_typed_configuration_guards() {
    let r = load("local_basic");
    let p = pairs(&r["spec"]["pairs"]);
    let cfg = VarianceConfig {
        half_window: 2.,
        monotone: false,
    };
    let direct = calculate(&p, cfg).unwrap();
    let mut reverse = p.clone();
    reverse.reverse();
    let reordered = calculate(&reverse, cfg).unwrap();
    assert_eq!(direct.final_order, reordered.final_order);
    for row in &direct.rows_original_order {
        assert_eq!(
            row,
            reordered
                .rows_original_order
                .iter()
                .find(|r| r.id == row.id)
                .unwrap()
        );
    }
    assert!(
        direct
            .rows_original_order
            .iter()
            .any(|r| r.q_synthetic != r.q_suppressor)
    );
    for h in [f64::NAN, f64::INFINITY, -1., 0.5] {
        assert_eq!(
            calculate(
                &p,
                VarianceConfig {
                    half_window: h,
                    monotone: false
                }
            )
            .unwrap_err()
            .category,
            ErrorCategory::InvalidHalfWindow
        );
    }
    let mut bad = p.clone();
    bad[1].label = bad[0].label.clone();
    assert_eq!(
        calculate(&bad, cfg).unwrap_err().category,
        ErrorCategory::DuplicateIdentity
    );
    let tiny =
        tandem_core::CountMatrix::from_tsv(include_str!("../../../../../fixtures/tiny-counts.tsv"))
            .unwrap();
    let design = tiny
        .select(&["T0_R1", "T0_R2"], &["T1_R1", "T1_R2"])
        .unwrap();
    let cfg = PipelineConfig {
        genes: vec!["A".into(), "B".into()],
        centering: super::super::Centering::ReferenceMedian(vec!["NT".into()]),
        policy: super::super::BehaviorPolicy::Safe,
        fit_intercept: false,
    };
    assert_eq!(
        run(
            &design,
            &cfg,
            VarianceConfig {
                half_window: 0.,
                monotone: false
            }
        )
        .unwrap_err()
        .category,
        ErrorCategory::InsufficientGlobal
    );
}

#[test]
fn dual_profile_source_oracles_and_replay() {
    let path = root().join("fixtures/grape-tie-profiles/manifest.json");
    let manifest: Value = serde_json::from_str(&fs::read_to_string(path).unwrap()).unwrap();
    let mut m = Metrics::default();
    let mut evidence = vec![];
    for entry in manifest["records"].as_array().unwrap() {
        let r: Value = serde_json::from_str(
            &fs::read_to_string(root().join(entry["path"].as_str().unwrap())).unwrap(),
        )
        .unwrap();
        assert_eq!(r["environment_sha256"], manifest["environment_sha256"]);
        let policy = if entry["profile"] == "stable_source_order" {
            TieOrderPolicy::StableSourceOrder
        } else {
            TieOrderPolicy::PinnedPythonCompatibility
        };
        let ps = pairs(&r["spec"]["pairs"]);
        let cfg = VarianceConfig {
            half_window: r["spec"]["half_window"].as_f64().unwrap(),
            monotone: r["spec"]["monotone"].as_bool().unwrap(),
        };
        let result = calculate_with_tie_order(&ps, cfg, policy);
        if policy == TieOrderPolicy::StableSourceOrder
            && entry["id"].as_str().unwrap().starts_with("groups25_")
            && let Err(e) = &result
        {
            assert_eq!(e.category, ErrorCategory::NearTieOrdering);
            evidence.push(json!({"profile":policy.as_str(),"id":entry["id"],"qualified_boundary":"NearTieOrdering","stage":e.stage}));
            continue;
        }
        let out = result.unwrap_or_else(|e| panic!("{} {}: {e:?}", entry["profile"], entry["id"]));
        assert_eq!(out, calculate_with_tie_order(&ps, cfg, policy).unwrap());
        assert_eq!(out.tie_order_policy, policy);
        compare(&out, &r, &mut m);
        assert_eq!(
            out.sorts.iter().map(|s| s.phase).collect::<Vec<_>>(),
            vec![
                "expected_order",
                "synthetic_order",
                "suppressor_order",
                "final_order"
            ]
        );
        for sort in &out.sorts {
            let frame = if sort.phase == "expected_order" {
                &r["spec"]["pairs"]
            } else {
                &r["output"]
            };
            let source_ids = labels(&frame["index"]);
            let column = if sort.phase == "expected_order" {
                1
            } else {
                labels(&frame["columns"])
                    .iter()
                    .position(|s| s == "GI_Zscore")
                    .unwrap()
            };
            let value = |id: &String| {
                frame["data"][source_ids.iter().position(|s| s == id).unwrap()][column]
                    .as_f64()
                    .unwrap()
            };
            let mut groups = vec![];
            let mut begin = 0;
            while begin < sort.ordered_ids.len() {
                let mut end = begin + 1;
                let v = value(&sort.ordered_ids[begin]);
                while end < sort.ordered_ids.len() && value(&sort.ordered_ids[end]) == v {
                    end += 1;
                }
                if end - begin > 1 {
                    groups.push((
                        v,
                        sort.input_ids
                            .iter()
                            .filter(|id| value(id) == v)
                            .cloned()
                            .collect::<Vec<_>>(),
                        sort.ordered_ids[begin..end].to_vec(),
                    ));
                }
                begin = end;
            }
            assert_eq!(sort.tied_groups.len(), groups.len());
            m.structural += 1;
            for (g, (v, original, resolved)) in sort.tied_groups.iter().zip(groups) {
                m.labels(&g.input_ids, &original);
                m.labels(&g.ordered_ids, &resolved);
                m.number(g.value, v, "tie-group source value");
            }
            for group in &sort.tied_groups {
                assert!(group.input_ids.len() > 1);
                assert_eq!(group.input_ids.len(), group.ordered_ids.len());
                if policy == TieOrderPolicy::StableSourceOrder {
                    assert_eq!(group.input_ids, group.ordered_ids);
                }
            }
        }
        evidence.push(
            json!({"profile":policy.as_str(),"id":entry["id"],"checkpoint":checkpoint(&out)}),
        );
    }
    let report = json!({"metrics":{"numeric":m.numeric,"structural":m.structural,"max_absolute_error":m.max_abs,"max_relative_error_nonzero":m.max_relative},"cases":evidence});
    let dest = root().join("target/g1et2-focused.json");
    fs::write(dest, serde_json::to_string(&report).unwrap()).unwrap();
    println!("G1E-T2 {}", report["metrics"]);
}
