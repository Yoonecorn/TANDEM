// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TANDEM contributors; upstream notices retained.
use super::*;

#[test]
fn metadata_buffer_propagates_write_and_flush_errors_without_drop_retry() {
    struct FailingWriter {
        fail_write: bool,
        writes: usize,
        flushes: usize,
    }
    impl Write for FailingWriter {
        fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
            self.writes += 1;
            if self.fail_write {
                Err(io::Error::other("injected underlying write"))
            } else {
                Ok(bytes.len())
            }
        }
        fn flush(&mut self) -> io::Result<()> {
            self.flushes += 1;
            Err(io::Error::other("injected underlying flush"))
        }
    }
    for fail_write in [true, false] {
        let mut writer = FailingWriter {
            fail_write,
            writes: 0,
            flushes: 0,
        };
        let error = write_metadata(&mut writer, &json!({"value": 1}), &mut |_| Ok(())).unwrap_err();
        assert!(error.to_string().contains(if fail_write {
            "injected underlying write"
        } else {
            "injected underlying flush"
        }));
        assert_eq!(writer.writes, 1);
        assert_eq!(writer.flushes, usize::from(!fail_write));
    }
}

#[test]
fn metadata_buffer_preserves_bytes_and_logical_serialization_hooks() {
    let metadata = json!({"payload": "x".repeat(150_000), "values": [0.1, -0.0, 1e-300]});
    let mut original = Vec::new();
    let mut original_hooks = 0;
    serde_json::to_writer_pretty(
        HookedWriter {
            file: &mut original,
            hook: &mut |_| {
                original_hooks += 1;
                Ok(())
            },
            stage: Stage::MetadataSerialization,
        },
        &metadata,
    )
    .unwrap();
    original.push(b'\n');
    let mut buffered = Vec::new();
    let mut buffered_hooks = 0;
    write_metadata(&mut buffered, &metadata, &mut |_| {
        buffered_hooks += 1;
        Ok(())
    })
    .unwrap();
    assert_eq!(buffered, original);
    assert_eq!(buffered_hooks, original_hooks);
    assert!(buffered_hooks > 1);
}

fn workspace() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..")
}
fn fixture(dir: &Path) -> Vec<String> {
    let source: Value = serde_json::from_slice(
        &fs::read(workspace().join("fixtures/grape-oracle-python311/counts_reference_global.json"))
            .unwrap(),
    )
    .unwrap();
    let c = &source["case"];
    let cols: Vec<_> = c["counts"]["columns"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_str().unwrap())
        .collect();
    let mut tsv = format!("gRNA\t{}\n", cols.join("\t"));
    for (i, row) in c["counts"]["data"].as_array().unwrap().iter().enumerate() {
        tsv += &format!("c{i}\t{}", row[0].as_str().unwrap());
        for v in &row.as_array().unwrap()[1..] {
            tsv += &format!("\t{v}");
        }
        tsv.push('\n');
    }
    fs::write(dir.join("counts.tsv"), tsv).unwrap();
    fs::write(dir.join("refs.txt"), "NT1\nNT2\n").unwrap();
    vec![
        "--method".into(),
        "grape".into(),
        "--input".into(),
        dir.join("counts.tsv").display().to_string(),
        "--controls".into(),
        "T0_R1,T0_R2".into(),
        "--treatments".into(),
        "T1_R1,T1_R2".into(),
        "--output".into(),
        dir.join("out").display().to_string(),
        "--reference-genes".into(),
        dir.join("refs.txt").display().to_string(),
    ]
}
fn directory(name: &str) -> PathBuf {
    let p = workspace().join(format!("target/g1d-unit/{name}"));
    if p.exists() {
        fs::remove_dir_all(&p).unwrap();
    }
    fs::create_dir_all(&p).unwrap();
    p
}
fn only_inputs(dir: &Path) {
    let mut names: Vec<_> = fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().to_string())
        .collect();
    names.sort();
    assert_eq!(names, ["counts.tsv", "refs.txt"]);
}
#[test]
fn entire_workflow_failure_injection_and_cleanup() {
    let mut evidence = vec![];
    for stage in [
        Stage::ResultSerialization,
        Stage::MetadataSerialization,
        Stage::ResultFlush,
        Stage::MetadataFlush,
        Stage::ResultPublication,
        Stage::MetadataPublication,
    ] {
        let dir = directory(&format!("{stage:?}"));
        let args = fixture(&dir);
        let mut reached = false;
        let error = execute(&args, &mut |s| {
            if s == stage {
                reached = true;
                Err(io::Error::other("injected I/O failure"))
            } else {
                Ok(())
            }
        })
        .unwrap_err();
        assert!(reached);
        assert!(error.to_string().contains("injected"));
        only_inputs(&dir);
        evidence.push(json!({"stage":format!("{stage:?}"),"reached":reached,"error":error.to_string(),"owned_temps_remaining":0,"owned_finals_remaining":0}));
    }
    fs::write(
        workspace().join("target/g1d-unit/failure-injection.json"),
        serde_json::to_string_pretty(&evidence).unwrap(),
    )
    .unwrap();
}
#[test]
fn real_publication_collision_rolls_back_only_owned_paths() {
    let dir = directory("publication-collision");
    let args = fixture(&dir);
    let foreign = dir.join("out.metadata.json");
    execute(&args, &mut |stage| {
        if stage == Stage::MetadataPublication {
            fs::write(&foreign, b"foreign bytes")?;
        }
        Ok(())
    })
    .unwrap_err();
    assert_eq!(fs::read(&foreign).unwrap(), b"foreign bytes");
    assert!(!dir.join("out.results.tsv").exists());
    assert!(
        !fs::read_dir(&dir).unwrap().any(|e| e
            .unwrap()
            .file_name()
            .to_string_lossy()
            .ends_with(".tmp"))
    );
}
#[test]
fn preexisting_and_exclusive_temp_collision() {
    let dir = directory("exclusive");
    let args = fixture(&dir);
    let temp = dir.join(".out.results.tsv.tandem-g1d-000.tmp");
    fs::write(&temp, b"foreign temp").unwrap();
    execute(&args, &mut |_| Ok(())).unwrap();
    assert_eq!(fs::read(&temp).unwrap(), b"foreign temp");
    let before = fs::read(dir.join("out.results.tsv")).unwrap();
    assert!(execute(&args, &mut |_| panic!("must reject before serialization")).is_err());
    assert_eq!(before, fs::read(dir.join("out.results.tsv")).unwrap());
    assert_eq!(fs::read_dir(&dir).unwrap().count(), 5);
}
#[test]
fn analysis_failure_creates_no_outputs() {
    let dir = directory("analysis-failure");
    let mut args = fixture(&dir);
    args.extend(["--variance".into(), "local".into()]);
    let e = execute(&args, &mut |_| panic!("analysis must fail before I/O")).unwrap_err();
    assert!(e.to_string().contains("InsufficientWindows"));
    only_inputs(&dir);
}
#[test]
fn exported_floats_round_trip_exactly_to_fresh_engine_values() {
    let dir = directory("precision");
    let args = fixture(&dir);
    execute(&args, &mut |_| Ok(())).unwrap();
    let text = fs::read_to_string(dir.join("counts.tsv")).unwrap();
    let matrix = CountMatrix::from_tsv(&text).unwrap();
    let design = matrix
        .select(&["T0_R1", "T0_R2"], &["T1_R1", "T1_R2"])
        .unwrap();
    let config = PipelineConfig {
        genes: ["A", "B", "C", "D", "E", "F"].map(String::from).to_vec(),
        centering: Centering::ReferenceMedian(vec!["NT1".into(), "NT2".into()]),
        policy: BehaviorPolicy::Safe,
        fit_intercept: false,
    };
    let a = significance::run(
        &design,
        &config,
        VarianceConfig {
            half_window: 0.,
            monotone: false,
        },
    )
    .unwrap();
    let table = fs::read_to_string(dir.join("out.results.tsv")).unwrap();
    for (line, id) in table.lines().skip(1).zip(&a.significance.final_order) {
        let cells: Vec<_> = line.split('\t').collect();
        assert_eq!(cells[0], id);
        let p = a
            .regression
            .refit
            .pairs
            .iter()
            .find(|p| &p.label == id)
            .unwrap();
        let initial = a
            .regression
            .initial_fit
            .pairs
            .iter()
            .find(|p| &p.label == id)
            .unwrap();
        let s = a
            .significance
            .rows_original_order
            .iter()
            .find(|r| &r.id == id)
            .unwrap();
        let expected = [
            p.observed,
            p.expected,
            initial.raw_residual,
            p.raw_residual,
            p.dlfc,
            s.local_std,
            s.z,
            s.p_synthetic,
            s.q_synthetic,
            s.p_suppressor,
            s.q_suppressor,
        ];
        for (cell, value) in cells[3..].iter().zip(expected) {
            assert!(value.is_finite());
            assert_eq!(cell.parse::<f64>().unwrap().to_bits(), value.to_bits());
        }
    }
}
#[test]
fn second_temporary_creation_failure_cleans_first_and_preserves_foreign_files() {
    let dir = directory("temp-exhaustion");
    let args = fixture(&dir);
    for slot in 0..1000 {
        fs::write(
            dir.join(format!(".out.metadata.json.tandem-g1d-{slot:03}.tmp")),
            b"foreign temp",
        )
        .unwrap();
    }
    let e = execute(&args, &mut |_| panic!("must fail before writing")).unwrap_err();
    assert!(e.to_string().contains("namespace exhausted"));
    assert!(!dir.join(".out.results.tsv.tandem-g1d-000.tmp").exists());
    assert!(!dir.join("out.results.tsv").exists());
    assert!(!dir.join("out.metadata.json").exists());
    assert_eq!(fs::read_dir(&dir).unwrap().count(), 1002);
    for slot in 0..1000 {
        assert_eq!(
            fs::read(dir.join(format!(".out.metadata.json.tandem-g1d-{slot:03}.tmp"))).unwrap(),
            b"foreign temp"
        );
    }
}
