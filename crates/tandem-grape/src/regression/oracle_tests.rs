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
        &fs::read_to_string(root().join(format!("fixtures/grape-oracle/{name}.json"))).unwrap(),
    )
    .unwrap()
}
fn stage<'a>(r: &'a Value, name: &str) -> &'a Value {
    r["stages"]
        .as_array()
        .unwrap()
        .iter()
        .find(|s| s["name"] == name)
        .unwrap()
}
fn strings(v: &Value) -> Vec<String> {
    v.as_array()
        .unwrap()
        .iter()
        .map(|s| s.as_str().unwrap().to_owned())
        .collect()
}
fn floats(v: &Value) -> Vec<f64> {
    v.as_array()
        .unwrap()
        .iter()
        .map(|s| s.as_f64().unwrap())
        .collect()
}
fn table_values(v: &Value) -> Vec<f64> {
    v["data"]
        .as_array()
        .unwrap()
        .iter()
        .map(|r| r[0].as_f64().unwrap())
        .collect()
}
fn frame(v: &Value, delimiter: &str) -> Result<Frame, PipelineError> {
    let labels = strings(&v["index"]);
    let data = v["data"].as_array().unwrap();
    if v["columns"].as_array().unwrap().len() != 1 {
        return Err(PipelineError::new(ErrorCategory::Shape));
    }
    let rows = labels
        .iter()
        .zip(data)
        .map(|(label, row)| {
            let value = row[0].as_f64().unwrap_or(f64::NAN);
            model::Observation::parse(
                label,
                value,
                delimiter,
                DelimiterOrigin::OracleStage,
                vec![],
            )
        })
        .collect::<Result<Vec<_>, _>>()?;
    Frame::new(rows)
}
fn config(c: &Value) -> PipelineConfig {
    PipelineConfig {
        genes: strings(&c["genes"]),
        centering: if c["centering"] == "kde" {
            Centering::Kde
        } else {
            Centering::ReferenceMedian(strings(&c["references"]))
        },
        policy: BehaviorPolicy::SourceCompatible,
        fit_intercept: c["fit_intercept"].as_bool().unwrap_or(false),
    }
}
fn source_model(s: &Value) -> &Value {
    s["trace"]
        .as_array()
        .unwrap()
        .iter()
        .find_map(|t| t["locals"].get("linear_regression"))
        .unwrap()
}

#[derive(Default)]
struct Metrics {
    count: usize,
    structural: usize,
    max_abs: f64,
    max_relative: f64,
    zero_references: usize,
}
impl Metrics {
    fn number(&mut self, a: f64, b: f64, where_: &str) {
        assert!(a.is_finite() && b.is_finite(), "nonfinite {where_}");
        let d = (a - b).abs();
        assert!(
            d <= 1e-12 + 1e-12 * b.abs(),
            "{where_}: actual {a:.17e}, reference {b:.17e}, error {d:.17e}"
        );
        self.count += 1;
        self.max_abs = self.max_abs.max(d);
        if b == 0. {
            self.zero_references += 1;
        } else {
            self.max_relative = self.max_relative.max(d / b.abs());
        }
    }
    fn vector(&mut self, a: &[f64], b: &[f64], label: &str) {
        assert_eq!(a.len(), b.len(), "{label}");
        self.structural += 1;
        for (a, b) in a.iter().zip(b) {
            self.number(*a, *b, label);
        }
    }
    fn labels(&mut self, a: &[String], b: &[String]) {
        assert_eq!(a, b);
        self.structural += 1;
    }
    fn report(&self) -> Value {
        json!({"numeric_checks":self.count,"structural_checks":self.structural,"maximum_absolute_error":self.max_abs,"maximum_relative_error_nonzero_references":self.max_relative,"zero_reference_count":self.zero_references,"atol":1e-12,"rtol":1e-12})
    }
}
fn center_parity(out: &CenteringCheckpoint, s: &Value, m: &mut Metrics) {
    m.labels(&out.labels, &strings(&s["output"]["index"]));
    m.vector(
        &out.input,
        &table_values(&s["arguments"][0]),
        "centering input",
    );
    m.vector(&out.centered, &table_values(&s["output"]), "centered");
    if let Some(t) = s["trace"]
        .as_array()
        .unwrap()
        .iter()
        .find(|t| t["locals"].get("mode_x").is_some())
    {
        let loc = &t["locals"];
        m.number(out.shift, loc["mode_x"].as_f64().unwrap(), "KDE mode");
        let k = &loc["kde"];
        m.number(
            out.bandwidth_factor.unwrap(),
            k["factor"].as_f64().unwrap(),
            "bandwidth",
        );
        m.number(
            out.covariance.unwrap(),
            k["covariance"][0][0].as_f64().unwrap(),
            "covariance",
        );
        m.vector(&out.grid, &floats(&k["grid"]), "KDE grid");
        m.vector(
            &out.density,
            &floats(&k["density_observer_evaluation"]),
            "KDE density",
        );
    }
}
fn solver_parity(out: &SolverCheckpoint, s: &Value, m: &mut Metrics) {
    let src = source_model(s);
    assert_eq!(out.rank, src["rank_"].as_u64().unwrap() as usize);
    m.structural += 1;
    m.vector(
        &out.singular_values,
        &floats(&src["singular_"]),
        "singular values",
    );
    let max = src["singular_"][0].as_f64().unwrap();
    m.number(out.effective_cutoff, f64::EPSILON * max, "cutoff");
    if !matches!(
        out.status,
        SolverStatus::FullRank | SolverStatus::MinimumNorm
    ) {
        return;
    }
    m.vector(&out.coefficients, &floats(&src["coef_"][0]), "coefficients");
    let intercept = src["intercept_"]
        .as_f64()
        .unwrap_or_else(|| src["intercept_"][0].as_f64().unwrap());
    m.number(
        out.intercept.expect("supported intercept"),
        intercept,
        "intercept",
    );
    let pred = s["trace"]
        .as_array()
        .unwrap()
        .iter()
        .find_map(|t| t["locals"].get("pred_fc"))
        .unwrap();
    let predicted: Vec<_> = pred
        .as_array()
        .unwrap()
        .iter()
        .map(|r| r[0].as_f64().unwrap())
        .collect();
    m.vector(&out.predictions, &predicted, "predictions");
    let residual: Vec<_> = table_values(&s["arguments"][1])
        .iter()
        .zip(predicted)
        .map(|(y, p)| y - p)
        .collect();
    m.vector(&out.residuals, &residual, "residuals");
}
fn fit_parity(out: &FitCheckpoint, s: &Value, m: &mut Metrics) {
    let x = &s["arguments"][0];
    m.labels(&out.predictor.rows, &strings(&x["index"]));
    m.labels(&out.predictor.columns, &strings(&x["columns"]));
    for (row, reference) in out
        .predictor
        .matrix
        .iter()
        .zip(x["data"].as_array().unwrap())
    {
        m.vector(row, &floats(reference), "predictor");
    }
    m.vector(
        &out.predictor.observed,
        &table_values(&s["arguments"][1]),
        "observed",
    );
    solver_parity(&out.solver, s, m);
    let pairs = &s["output"][0];
    m.labels(
        &out.pairs
            .iter()
            .map(|p| p.label.clone())
            .collect::<Vec<_>>(),
        &strings(&pairs["index"]),
    );
    for (p, r) in out.pairs.iter().zip(pairs["data"].as_array().unwrap()) {
        m.vector(
            &[
                p.observed,
                p.expected,
                p.raw_residual,
                p.single_observed[0],
                p.single_observed[1],
                p.dlfc,
            ],
            &floats(r),
            "pair table",
        );
    }
    let singles = &s["output"][1];
    m.labels(
        &out.singles
            .iter()
            .map(|s| s.gene.clone())
            .collect::<Vec<_>>(),
        &strings(&singles["index"]),
    );
    for (a, b) in out.singles.iter().zip(singles["data"].as_array().unwrap()) {
        m.vector(&[a.observed, a.expected], &floats(b), "single table");
    }
}
fn fit_json(out: &FitCheckpoint) -> Value {
    json!({"row_ids":out.predictor.rows,"column_ids":out.predictor.columns,"matrix":out.predictor.matrix,"observed":out.predictor.observed,"excluded_rows":out.predictor.excluded_rows,"excluded_columns":out.predictor.excluded_columns,"rows":out.solver.rows,"columns":out.solver.columns,"singular_values":out.solver.singular_values,"cutoff":out.solver.effective_cutoff,"rank":out.solver.rank,"coefficients":out.solver.coefficients,"intercept":out.solver.intercept,"predictions":out.solver.predictions,"residuals":out.solver.residuals,"solver_status":format!("{:?}",out.solver.status),"pairs":out.pairs.iter().map(|p|json!({"label":p.label,"targets":p.ordered_targets,"observed":p.observed,"expected":p.expected,"raw_residual":p.raw_residual,"singles":p.single_observed,"dlfc":p.dlfc})).collect::<Vec<_>>()})
}
fn center_json(c: &CenteringCheckpoint) -> Value {
    json!({"labels":c.labels,"input":c.input,"centered":c.centered,"shift":c.shift,"reference_rows":c.reference_rows,"factor":c.bandwidth_factor,"covariance":c.covariance,"grid":c.grid,"density":c.density,"source_mutation":c.mutates_source_input})
}
fn count_frame(c: &Value) -> (Frame, NormalizationCheckpoint) {
    let counts = &c["counts"];
    let columns = strings(&counts["columns"]);
    let samples = columns[1..].to_vec();
    let ids = strings(&counts["index"]);
    let rows = ids
        .into_iter()
        .zip(counts["data"].as_array().unwrap())
        .map(|(id, r)| {
            (
                id,
                r[0].as_str().unwrap().into(),
                r.as_array().unwrap()[1..]
                    .iter()
                    .map(|v| v.as_u64().unwrap())
                    .collect(),
            )
        })
        .collect::<Vec<_>>();
    let select = |names: &Value| {
        strings(names)
            .iter()
            .map(|n| samples.iter().position(|s| s == n).unwrap())
            .collect::<Vec<_>>()
    };
    model::normalize(
        &rows,
        &samples,
        &select(&c["controls"]),
        &select(&c["targets"]),
        DelimiterOrigin::OracleStage,
    )
    .unwrap()
}

#[test]
fn frozen_stage_and_pipeline_parity() {
    let mut m = Metrics::default();
    let mut evidence = vec![];
    for name in [
        "regression_full_rank",
        "regression_reordered",
        "identifiers_gene_underscore_custom",
    ] {
        let r = load(name);
        let c = &r["case"];
        let f = frame(&c["values"], c["delimiter"].as_str().unwrap_or("_")).unwrap();
        let out = fit(
            &f,
            &strings(&c["genes"]),
            BehaviorPolicy::SourceCompatible,
            false,
        )
        .unwrap();
        fit_parity(&out, stage(&r, "regression"), &mut m);
        evidence.push(json!({"case":name,"classification":"supported coefficient parity","fit":fit_json(&out)}));
    }
    for name in [
        "reference_even",
        "reference_duplicate_requested",
        "kde_regular",
        "kde_outside_grid",
    ] {
        let r = load(name);
        let c = &r["case"];
        let f = frame(&c["values"], "_").unwrap();
        let centering = if c["centering"] == "kde" {
            Centering::Kde
        } else {
            Centering::ReferenceMedian(strings(&c["references"]))
        };
        let (_, out) = centering::center(&f, &centering, BehaviorPolicy::SourceCompatible).unwrap();
        center_parity(&out, stage(&r, "center"), &mut m);
        evidence.push(json!({"case":name,"centering":center_json(&out)}));
    }
    for name in [
        "counts_reference_global",
        "counts_reference_local",
        "counts_reference_monotone",
        "counts_kde_local",
        "counts_rows_columns_reordered",
        "workflow_fc_reference",
        "workflow_fc_kde",
        "filter_counts_reference_workflow",
        "filter_counts_kde_workflow",
    ] {
        let r = load(name);
        let c = &r["case"];
        let cfg = config(c);
        let (f, normalization) = if c["kind"] == "workflow" {
            let (f, n) = count_frame(c);
            (f, Some(n))
        } else {
            (frame(&c["values"], "_").unwrap(), None)
        };
        let safe = pipeline(
            f.clone(),
            &PipelineConfig {
                policy: BehaviorPolicy::Safe,
                ..cfg.clone()
            },
        )
        .unwrap();
        let mut out = pipeline(f, &cfg).unwrap();
        assert_eq!(safe.initial_fit, out.initial_fit);
        assert_eq!(safe.filter, out.filter);
        assert_eq!(safe.refit, out.refit);
        m.structural += 3;
        out.normalization = normalization;
        center_parity(&out.initial_centering, stage(&r, "center_initial"), &mut m);
        fit_parity(&out.initial_fit, stage(&r, "initial_regression"), &mut m);
        m.labels(
            &out.filter.removed_pairs,
            &strings(&stage(&r, "dynamic_range_filter")["output"]["index"]),
        );
        let source_pairs = strings(&stage(&r, "refit_regression")["output"][0]["index"]);
        m.labels(&out.filter.retained_pairs, &source_pairs);
        m.labels(
            &out.refit_input_labels,
            &strings(&r["filtered_input"]["index"]),
        );
        m.vector(
            &out.refit_input_values,
            &table_values(&r["filtered_input"]),
            "refit input",
        );
        center_parity(&out.refit_centering, stage(&r, "center_refit"), &mut m);
        fit_parity(&out.refit, stage(&r, "refit_regression"), &mut m);
        assert_eq!(out.refit_count, 1);
        assert_eq!(
            out.boundary,
            StopBoundary::VarianceAndSignificanceNotImplemented
        );
        m.structural += 2;
        let normalization=out.normalization.as_ref().map(|n|{
            let raw=stage(&r,"fold");let idx=strings(&raw["output"]["index"]);m.labels(&n.constructs.iter().map(|c|c.id.clone()).collect::<Vec<_>>(),&idx);
            let columns=strings(&raw["output"]["columns"]);
            for (i,construct) in n.constructs.iter().enumerate(){for (j,sample) in n.selected_samples.iter().enumerate(){let col=columns.iter().position(|x|x==sample).unwrap();m.number(construct.log2_fold_changes[j],raw["output"]["data"][i][col].as_f64().unwrap(),"normalized LFC");}}
            let mean=&stage(&r,"mean")["output"];m.labels(&n.grouped_labels,&strings(&mean["index"]));m.vector(&n.grouped_values,&table_values(mean),"grouped means");
            json!({"construct_ids":n.constructs.iter().map(|r|&r.id).collect::<Vec<_>>(),"grouped_labels":n.grouped_labels,"grouped_values":n.grouped_values,"pooled_control_total":n.pooled_control_total,"selected_samples":n.selected_samples,"sample_totals":n.sample_totals,"lfc":n.constructs.iter().map(|c|&c.log2_fold_changes).collect::<Vec<_>>()})
        });
        if let (Some(a), Some(b)) = (
            out.identities.iter().find(|r| r.raw_target_label == "A_B"),
            out.identities.iter().find(|r| r.raw_target_label == "B_A"),
        ) {
            assert_eq!(a.orientation, Orientation::LexicalForward);
            assert_eq!(b.orientation, Orientation::LexicalReverse);
            assert_eq!(a.ordered_targets[0].gene, b.ordered_targets[1].gene);
            if out.normalization.is_some() {
                assert!(!a.construct_ids.is_empty() && !b.construct_ids.is_empty());
                assert_ne!(a.construct_ids, b.construct_ids);
            }
            m.structural += 4;
        }
        let ids:Vec<_>=out.identities.iter().map(|id|json!({"raw_label":id.raw_target_label,"construct_ids":id.construct_ids,"targets":id.ordered_targets.iter().map(|t|json!({"gene":t.gene,"multiplicity":t.multiplicity,"role":t.role})).collect::<Vec<_>>(),"orientation":format!("{:?}",id.orientation),"delimiter":id.delimiter,"origin":format!("{:?}",id.delimiter_origin)})).collect();
        evidence.push(json!({"case":name,"classification":"supported coefficient parity","normalization":normalization,"identities":ids,"initial_centering":center_json(&out.initial_centering),"initial_fit":fit_json(&out.initial_fit),"removed_pairs":out.filter.removed_pairs,"retained_pairs":out.filter.retained_pairs,"filter_minimum":out.filter.minimum_observed,"refit_input_labels":out.refit_input_labels,"refit_input_values":out.refit_input_values,"refit_centering":center_json(&out.refit_centering),"refit":fit_json(&out.refit),"refit_count":out.refit_count,"stop":"before variance and significance"}));
    }
    for name in [
        "dense_rank_deficient",
        "dense_near_rank_cutoff_low",
        "dense_near_rank_cutoff_high",
        "rank_epsilon_below",
        "rank_epsilon_at",
        "rank_epsilon_above",
        "singles_only_intercept_true",
        "singles_only_intercept_false",
        "regression_rank_deficient_missing_singles",
    ] {
        let r = load(name);
        let s = stage(&r, "regression");
        let x: Vec<_> = s["arguments"][0]["data"]
            .as_array()
            .unwrap()
            .iter()
            .map(floats)
            .collect();
        let y = table_values(&s["arguments"][1]);
        let out = solver::solve(&x, &y, s["arguments"][2].as_bool().unwrap()).unwrap();
        solver_parity(&out, s, &mut m);
        let status = if name.contains("rank_epsilon") {
            assert_eq!(out.status, SolverStatus::UnsupportedNearCutoff);
            "explicitly unsupported near cutoff"
        } else if name == "dense_near_rank_cutoff_high" {
            assert_eq!(out.status, SolverStatus::UnsupportedIllConditioned);
            "explicitly unsupported ill conditioned"
        } else {
            let expected = if name == "singles_only_intercept_false" {
                SolverStatus::FullRank
            } else {
                SolverStatus::MinimumNorm
            };
            assert_eq!(out.status, expected, "{name}");
            "supported coefficient parity, diagnostic only"
        };
        if matches!(
            out.status,
            SolverStatus::UnsupportedNearCutoff | SolverStatus::UnsupportedIllConditioned
        ) {
            assert!(
                out.coefficients.is_empty()
                    && out.predictions.is_empty()
                    && out.residuals.is_empty()
            );
            assert!(out.intercept.is_none());
        }
        evidence.push(json!({"case":name,"classification":status,"rank":out.rank,"singular_values":out.singular_values,"cutoff":out.effective_cutoff,"coefficients":out.coefficients,"predictions":out.predictions,"residuals":out.residuals,"intercept":out.intercept,"solver_status":format!("{:?}",out.status)}));
    }
    let output = json!({"metrics":m.report(),"cases":evidence});
    let path = root().join("target/g1b-evidence/rust-parity.json");
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    fs::write(path, serde_json::to_string_pretty(&output).unwrap() + "\n").unwrap();
    println!("G1B parity {}", m.report());
}

#[test]
fn rejects_unqualified_states_without_mimicking_source_defects() {
    for (name, category) in [
        ("identifiers_homotypic", ErrorCategory::Homotypic),
        ("identifiers_triple_target", ErrorCategory::Multitarget),
        ("identifiers_empty_observations", ErrorCategory::EmptyDesign),
        ("regression_nonfinite", ErrorCategory::NonFinite),
        (
            "regression_duplicate_rows",
            ErrorCategory::DuplicateIdentity,
        ),
    ] {
        let r = load(name);
        assert_eq!(
            frame(&r["case"]["values"], "_").err().unwrap().category,
            category,
            "{name}"
        );
    }
    for label in ["", "A_", "_B", "A B", "A__B"] {
        assert!(
            model::Observation::parse(label, 1., "_", DelimiterOrigin::OracleStage, vec![])
                .is_err(),
            "{label}"
        );
    }
    for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(
            model::Observation::parse("A", value, "_", DelimiterOrigin::OracleStage, vec![])
                .err()
                .unwrap()
                .category,
            ErrorCategory::NonFinite
        );
    }
    let r = load("regression_rank_deficient_missing_singles");
    let f = frame(&r["case"]["values"], "_").unwrap();
    let compatible = fit(
        &f,
        &strings(&r["case"]["genes"]),
        BehaviorPolicy::SourceCompatible,
        false,
    )
    .unwrap_err();
    assert_eq!(compatible.category, ErrorCategory::MissingSingle);
    assert_eq!(compatible.solver.unwrap().rank, 1);
    let safe = fit(
        &f,
        &strings(&r["case"]["genes"]),
        BehaviorPolicy::Safe,
        false,
    )
    .unwrap_err();
    assert_eq!(safe.category, ErrorCategory::MissingSingle);
    assert!(safe.solver.is_none());
}

#[test]
fn policy_differences_and_strict_filter_are_explicit() {
    let r = load("reference_duplicate_requested");
    let f = frame(&r["case"]["values"], "_").unwrap();
    let c = Centering::ReferenceMedian(strings(&r["case"]["references"]));
    assert_eq!(
        centering::center(&f, &c, BehaviorPolicy::Safe)
            .err()
            .unwrap()
            .category,
        ErrorCategory::DuplicateReference
    );
    for (name, category) in [
        ("kde_constant", ErrorCategory::DegenerateKde),
        ("kde_single", ErrorCategory::DegenerateKde),
        ("kde_empty", ErrorCategory::EmptyDesign),
        ("kde_nonfinite", ErrorCategory::NonFinite),
        ("reference_missing", ErrorCategory::MissingReference),
    ] {
        let r = load(name);
        let result = frame(&r["case"]["values"], "_").and_then(|f| {
            centering::center(
                &f,
                &if r["case"]["centering"] == "kde" {
                    Centering::Kde
                } else {
                    Centering::ReferenceMedian(strings(&r["case"]["references"]))
                },
                BehaviorPolicy::Safe,
            )
        });
        assert_eq!(result.err().unwrap().category, category, "{name}");
    }
    let r = load("filter_strict_equal");
    let pairs = r["case"]["pairs"]["data"]
        .as_array()
        .unwrap()
        .iter()
        .enumerate()
        .map(|(i, r)| PairCheckpoint {
            label: format!("P{i}_Q{i}"),
            ordered_targets: [format!("P{i}"), format!("Q{i}")],
            observed: r[0].as_f64().unwrap(),
            expected: r[1].as_f64().unwrap(),
            raw_residual: 0.,
            single_observed: [0., 0.],
            dlfc: 0.,
        })
        .collect::<Vec<_>>();
    let out = filter(&pairs, BehaviorPolicy::SourceCompatible).unwrap();
    assert_eq!(out.removed_pairs, vec!["P1_Q1"]);
    assert!(out.retained_pairs.contains(&"P0_Q0".into()));
    assert_eq!(
        filter(&pairs, BehaviorPolicy::Safe).unwrap_err().category,
        ErrorCategory::UnstableFilterThreshold
    );
}

#[test]
fn unchanged_g0_public_input_and_new_entrypoint() {
    let m =
        tandem_core::CountMatrix::from_tsv(include_str!("../../../../fixtures/tiny-counts.tsv"))
            .unwrap();
    let d = m.select(&["T0_R1", "T0_R2"], &["T1_R1", "T1_R2"]).unwrap();
    let c = PipelineConfig {
        genes: vec!["A".into(), "B".into()],
        centering: Centering::ReferenceMedian(vec!["NT".into()]),
        policy: BehaviorPolicy::Safe,
        fit_intercept: false,
    };
    let out = run(&d, &c).unwrap();
    assert_eq!(out.refit_count, 1);
    assert_eq!(
        out.boundary,
        StopBoundary::VarianceAndSignificanceNotImplemented
    );
    assert!(
        out.identities
            .iter()
            .flat_map(|g| &g.ordered_targets)
            .all(|t| t.multiplicity == 1 && t.role.is_none())
    );
    assert_eq!(out.identities[0].construct_ids, vec!["a1", "a2"]);
    assert!(
        tandem_core::CountMatrix::from_tsv(
            &include_str!("../../../../fixtures/tiny-counts.tsv").replace("nt1", "NT_1")
        )
        .is_err()
    );
}

#[test]
fn unstable_kde_and_unqualified_dimensions_are_typed_boundaries() {
    let r = load("kde_symmetric_ties");
    let f = frame(&r["case"]["values"], "_").unwrap();
    for policy in [BehaviorPolicy::Safe, BehaviorPolicy::SourceCompatible] {
        assert_eq!(
            centering::center(&f, &Centering::Kde, policy)
                .err()
                .unwrap()
                .category,
            ErrorCategory::AmbiguousKdeMode
        );
    }
    let r = load("kde_last_column_only");
    assert_eq!(
        frame(&r["case"]["values"], "_").err().unwrap().category,
        ErrorCategory::Shape
    );
    for (x, y, category) in [
        (vec![], vec![], ErrorCategory::Shape),
        (vec![vec![1.]], vec![], ErrorCategory::Shape),
        (vec![vec![f64::NAN]], vec![1.], ErrorCategory::NonFinite),
        (
            vec![vec![1.]],
            vec![f64::INFINITY],
            ErrorCategory::NonFinite,
        ),
    ] {
        assert_eq!(solver::solve(&x, &y, false).unwrap_err().category, category);
    }
}

#[test]
fn identity_provenance_and_safe_exclusion_differences() {
    let r = load("regression_full_rank");
    let f = frame(&r["case"]["values"], "_").unwrap();
    let direct = f
        .rows
        .iter()
        .find(|r| r.label() == "A_B")
        .unwrap()
        .checkpoint();
    let reverse = f
        .rows
        .iter()
        .find(|r| r.label() == "B_A")
        .unwrap()
        .checkpoint();
    assert_eq!(direct.orientation, Orientation::LexicalForward);
    assert_eq!(reverse.orientation, Orientation::LexicalReverse);
    assert_eq!(
        direct.ordered_targets[0].gene,
        reverse.ordered_targets[1].gene
    );
    assert!(direct.construct_ids.is_empty());
    assert_eq!(direct.delimiter_origin, DelimiterOrigin::OracleStage);
    let genes = vec!["A".into(), "B".into(), "C".into(), "UNUSED".into()];
    assert_eq!(
        predictor(&f, &genes, BehaviorPolicy::SourceCompatible)
            .unwrap()
            .excluded_columns,
        vec!["UNUSED"]
    );
    assert_eq!(
        predictor(&f, &genes, BehaviorPolicy::Safe)
            .unwrap_err()
            .category,
        ErrorCategory::InvalidGenes
    );
    let r = load("identifiers_unknown_pair");
    let f = frame(&r["case"]["values"], "_").unwrap();
    let genes = strings(&r["case"]["genes"]);
    assert_eq!(
        predictor(&f, &genes, BehaviorPolicy::SourceCompatible)
            .unwrap()
            .excluded_rows,
        vec!["A_X"]
    );
    assert_eq!(
        predictor(&f, &genes, BehaviorPolicy::Safe)
            .unwrap_err()
            .category,
        ErrorCategory::UnqualifiedTarget
    );
}

#[test]
fn frozen_error_category_inventory() {
    let mut entries = vec![];
    let tests = [
        ("identifiers_homotypic", None, ErrorCategory::Homotypic),
        (
            "identifiers_triple_target",
            Some("ValueError"),
            ErrorCategory::Multitarget,
        ),
        (
            "identifiers_empty_observations",
            Some("ValueError"),
            ErrorCategory::EmptyDesign,
        ),
        (
            "regression_nonfinite",
            Some("ValueError"),
            ErrorCategory::NonFinite,
        ),
        (
            "regression_duplicate_rows",
            Some("ValueError"),
            ErrorCategory::DuplicateIdentity,
        ),
        (
            "identifiers_gene_underscore_default",
            None,
            ErrorCategory::Multitarget,
        ),
        (
            "regression_rank_deficient_missing_singles",
            Some("KeyError"),
            ErrorCategory::MissingSingle,
        ),
        (
            "kde_constant",
            Some("LinAlgError"),
            ErrorCategory::DegenerateKde,
        ),
        (
            "kde_single",
            Some("ValueError"),
            ErrorCategory::DegenerateKde,
        ),
        ("kde_empty", Some("ValueError"), ErrorCategory::EmptyDesign),
        (
            "kde_nonfinite",
            Some("ValueError"),
            ErrorCategory::NonFinite,
        ),
        ("reference_missing", None, ErrorCategory::MissingReference),
        ("reference_empty", None, ErrorCategory::EmptyDesign),
        (
            "reference_duplicate_rows",
            None,
            ErrorCategory::DuplicateIdentity,
        ),
        (
            "reference_duplicate_requested",
            None,
            ErrorCategory::DuplicateReference,
        ),
        ("kde_symmetric_ties", None, ErrorCategory::AmbiguousKdeMode),
        ("kde_last_column_only", None, ErrorCategory::Shape),
        (
            "identifiers_unknown_pair",
            None,
            ErrorCategory::UnqualifiedTarget,
        ),
        ("predictor_unused_gene", None, ErrorCategory::InvalidGenes),
    ];
    for (name, source_exception, expected) in tests {
        let r = load(name);
        let c = &r["case"];
        let last = r["stages"].as_array().unwrap().last().unwrap();
        assert_eq!(
            last["exception"]["type"].as_str(),
            source_exception,
            "{name}"
        );
        assert_eq!(
            r["status"].as_str().unwrap(),
            if source_exception.is_some() {
                "exception"
            } else {
                "ok"
            }
        );
        let result = frame(&c["values"], c["delimiter"].as_str().unwrap_or("_")).and_then(|f| {
            if c["kind"] == "center" {
                let center = if c["centering"] == "kde" {
                    Centering::Kde
                } else {
                    Centering::ReferenceMedian(strings(&c["references"]))
                };
                centering::center(&f, &center, BehaviorPolicy::Safe).map(|_| ())
            } else {
                fit(&f, &strings(&c["genes"]), BehaviorPolicy::Safe, false).map(|_| ())
            }
        });
        let err = result.unwrap_err();
        assert_eq!(err.category, expected, "{name}");
        entries.push(json!({"case":name,"source_status":r["status"],"source_exception":source_exception,"safe_category":format!("{:?}",err.category),"comparison":"exact mapped category; intentional safety rejection, no corrected source result"}));
    }
    let path = root().join("target/g1b-evidence/rejection-parity.json");
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    fs::write(path, serde_json::to_string_pretty(&entries).unwrap() + "\n").unwrap();
}

#[test]
fn empty_pair_boundaries_stop_before_undefined_downstream_calculations() {
    let cfg = PipelineConfig {
        genes: vec!["A".into(), "B".into()],
        centering: Centering::ReferenceMedian(vec!["NT".into()]),
        policy: BehaviorPolicy::Safe,
        fit_intercept: false,
    };
    let make = |pairs: bool| {
        let mut rows = vec![
            model::Observation::parse("A", -2., "_", DelimiterOrigin::OracleStage, vec![]).unwrap(),
            model::Observation::parse("B", -2., "_", DelimiterOrigin::OracleStage, vec![]).unwrap(),
            model::Observation::parse("NT", 0., "_", DelimiterOrigin::OracleStage, vec![]).unwrap(),
        ];
        if pairs {
            rows.push(
                model::Observation::parse("A_B", -1., "_", DelimiterOrigin::OracleStage, vec![])
                    .unwrap(),
            );
        }
        Frame::new(rows).unwrap()
    };
    let before = pipeline(make(false), &cfg).unwrap_err();
    assert_eq!(before.category, ErrorCategory::NoPairs);
    assert_eq!(before.stage, "dynamic_range_filter");
    let after = pipeline(make(true), &cfg).unwrap_err();
    assert_eq!(after.category, ErrorCategory::NoPairs);
    assert_eq!(after.stage, "refit_regression");
}

#[test]
fn standard_solver_is_explicit_default() {
    assert_eq!(SolverPolicy::default(), SolverPolicy::PureRustSvd);
    let x = vec![vec![1., 0.], vec![0., 1.], vec![1., 1.]];
    let y = vec![-1., -2., -4.];
    let s = solver::solve(&x, &y, false).unwrap();
    assert_eq!(s.metadata.backend, SolverPolicy::PureRustSvd);
    assert_eq!(s.metadata.library_sha256, None);
    #[cfg(not(feature = "pinned-python-gelsd"))]
    assert_eq!(
        solver::solve_with_backend(&x, &y, false, SolverPolicy::PinnedPythonGelsd)
            .unwrap_err()
            .category,
        ErrorCategory::SolverBackendUnavailable
    );
}

#[cfg(all(
    feature = "pinned-python-gelsd",
    target_os = "macos",
    target_arch = "aarch64"
))]
#[test]
fn pinned_gelsd_frozen_oracle_and_safety_gates() {
    let mut m = Metrics::default();
    for name in [
        "counts_reference_global",
        "counts_reference_local",
        "counts_reference_monotone",
        "counts_kde_local",
        "counts_rows_columns_reordered",
        "filter_counts_reference_workflow",
        "filter_counts_kde_workflow",
        "workflow_fc_reference",
        "workflow_fc_kde",
    ] {
        let r = load(name);
        let c = &r["case"];
        let cfg = config(c);
        let f = if c["kind"] == "workflow" {
            count_frame(c).0
        } else {
            frame(&c["values"], "_").unwrap()
        };
        let out = pipeline_with_backend(f.clone(), &cfg, SolverPolicy::PinnedPythonGelsd).unwrap();
        let replay = pipeline_with_backend(f, &cfg, SolverPolicy::PinnedPythonGelsd).unwrap();
        assert_eq!(out, replay);
        fit_parity(&out.initial_fit, stage(&r, "initial_regression"), &mut m);
        fit_parity(&out.refit, stage(&r, "refit_regression"), &mut m);
        assert_eq!(
            out.initial_fit.solver.metadata.backend,
            SolverPolicy::PinnedPythonGelsd
        );
        assert_eq!(out.initial_fit.solver.metadata.rcond, f64::EPSILON);
        m.labels(
            &out.filter.removed_pairs,
            &strings(&stage(&r, "dynamic_range_filter")["output"]["index"]),
        );
    }
    for (value, status) in [
        (f64::EPSILON, SolverStatus::UnsupportedNearCutoff),
        (1e-14, SolverStatus::UnsupportedIllConditioned),
    ] {
        let s = solver::solve_with_backend(
            &[vec![1., 0.], vec![0., value]],
            &[1., 1.],
            false,
            SolverPolicy::PinnedPythonGelsd,
        )
        .unwrap();
        assert_eq!(s.status, status);
        assert!(s.coefficients.is_empty() && s.predictions.is_empty());
    }
    for (x, y, category) in [
        (vec![], vec![], ErrorCategory::Shape),
        (vec![vec![f64::NAN]], vec![1.], ErrorCategory::NonFinite),
    ] {
        assert_eq!(
            solver::solve_with_backend(&x, &y, false, SolverPolicy::PinnedPythonGelsd)
                .unwrap_err()
                .category,
            category
        );
    }
    eprintln!("G1EL_GELSD_ORACLE {}", m.report());
}

/// Campaign-only integration gate over retained complete inputs, never an ordinary test dependency.
#[cfg(all(
    feature = "pinned-python-gelsd",
    target_os = "macos",
    target_arch = "aarch64"
))]
#[test]
#[ignore = "requires retained G1E-L full inputs and explicit campaign authorization"]
fn g1el_saved_complete_regression() {
    let data = root().join("target/TANDEM-G1E-N-data");
    let binary = fs::read(data.join("full-predictor.u8")).unwrap();
    let x: Vec<Vec<f64>> = binary
        .as_chunks::<472>()
        .0
        .iter()
        .map(|r| r.iter().map(|v| *v as f64).collect())
        .collect();
    assert_eq!(binary.len(), 222784 * 472);
    let bytes = fs::read(data.join("Rust-response.f64le")).unwrap();
    let y: Vec<f64> = bytes
        .as_chunks::<8>()
        .0
        .iter()
        .map(|b| f64::from_le_bytes(*b))
        .collect();
    assert_eq!(bytes.len(), 222784 * 8);
    let s = solver::solve_with_backend(&x, &y, false, SolverPolicy::PinnedPythonGelsd).unwrap();
    assert_eq!(s.rank, 472);
    assert_eq!(s.status, SolverStatus::FullRank);
    let out = json!({"rank":s.rank,"singular_values":s.singular_values,"coefficients":s.coefficients,"predictions":s.predictions,"residuals":s.residuals,"rcond":s.metadata.rcond,"backend":s.metadata.backend.as_str(),"provider":s.metadata.provider,"version":s.metadata.version,"library_sha256":s.metadata.library_sha256});
    let path = root().join("target/TANDEM-G1E-L-data/production-saved-regression.json");
    let f = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)
        .unwrap();
    serde_json::to_writer(f, &out).unwrap();
}
