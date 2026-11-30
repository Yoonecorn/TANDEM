// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TANDEM contributors; upstream notices retained.
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet},
    error::Error,
    fs::{self, OpenOptions},
    io::{self, BufWriter, Write},
    path::{Path, PathBuf},
};
use tandem_core::{CountMatrix, Target};
use tandem_grape::regression::{
    BehaviorPolicy, Centering, PipelineConfig,
    significance::{self, VarianceConfig},
};
type Result<T> = std::result::Result<T, Box<dyn Error>>;
const HEADER: &str = "pair_id\tfirst_target\tsecond_target\tfc_obs\tfc_exp\tinitial_GI_raw\tGI_raw\tdLFC\tstd\tGI_Zscore\tPval_synth\tPadj_synth\tPval_supp\tPadj_supp\n";
const USAGE: &str = "usage: tandem analyze --method grape --input COUNTS.tsv --controls C1,C2 --treatments T1,T2 --output PREFIX [--centering reference|kde] [--reference-genes GENES.txt] [--variance global|local] [--half-window N] [--monotone false|true] [--behavior safe|source-compatible]";
fn options(args: &[String]) -> Result<BTreeMap<String, String>> {
    let mut opts = BTreeMap::new();
    for pair in args.chunks(2) {
        if pair.len() != 2
            || ![
                "--method",
                "--input",
                "--controls",
                "--treatments",
                "--output",
                "--centering",
                "--reference-genes",
                "--variance",
                "--half-window",
                "--monotone",
                "--behavior",
            ]
            .contains(&pair[0].as_str())
            || opts.insert(pair[0].clone(), pair[1].clone()).is_some()
        {
            return Err(USAGE.into());
        }
    }
    for name in [
        "--method",
        "--input",
        "--controls",
        "--treatments",
        "--output",
    ] {
        if opts.get(name).is_none_or(|v| v.is_empty()) {
            return Err(USAGE.into());
        }
    }
    for (key, value) in [
        ("--centering", "reference"),
        ("--variance", "global"),
        ("--monotone", "false"),
        ("--behavior", "safe"),
    ] {
        opts.entry(key.into()).or_insert(value.into());
    }
    if opts["--method"] != "grape" {
        return Err("only --method grape is supported".into());
    }
    Ok(opts)
}
fn destination(prefix: &str, suffix: &str) -> PathBuf {
    PathBuf::from(format!("{prefix}.{suffix}"))
}
fn absent(path: &Path) -> Result<()> {
    match fs::symlink_metadata(path) {
        Err(e) if e.kind() == io::ErrorKind::NotFound => Ok(()),
        Err(e) => Err(e.into()),
        Ok(_) => Err(format!("pre-existing output: {}", path.display()).into()),
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Stage {
    ResultSerialization,
    MetadataSerialization,
    ResultFlush,
    MetadataFlush,
    ResultPublication,
    MetadataPublication,
}

struct HookedWriter<'a, W, F> {
    file: &'a mut W,
    hook: &'a mut F,
    stage: Stage,
}
impl<W: Write, F: FnMut(Stage) -> io::Result<()>> Write for HookedWriter<'_, W, F> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        let n = self.file.write(bytes)?;
        (self.hook)(self.stage)?;
        Ok(n)
    }
    fn flush(&mut self) -> io::Result<()> {
        self.file.flush()
    }
}

fn write_metadata(
    writer: &mut impl Write,
    metadata: &Value,
    hook: &mut impl FnMut(Stage) -> io::Result<()>,
) -> Result<()> {
    let mut buffered = BufWriter::with_capacity(64 * 1024, writer);
    let operation = (|| -> Result<()> {
        serde_json::to_writer_pretty(
            HookedWriter {
                file: &mut buffered,
                hook,
                stage: Stage::MetadataSerialization,
            },
            metadata,
        )?;
        buffered.write_all(b"\n")?;
        buffered.flush()?;
        Ok(())
    })();
    // All successful writes are flushed above. On error, discard pending bytes
    // rather than let Drop retry unchecked I/O before the caller removes its temp.
    let _ = buffered.into_parts();
    operation
}

// Every owned path is recorded immediately after exclusive creation/linking.
// Cleanup is explicit so errors cannot silently disappear in Drop.
fn publish(
    prefix: &str,
    result: &str,
    metadata: &Value,
    hook: &mut impl FnMut(Stage) -> io::Result<()>,
) -> Result<()> {
    let finals = [
        destination(prefix, "results.tsv"),
        destination(prefix, "metadata.json"),
    ];
    for path in &finals {
        absent(path)?;
    }
    let mut temps: Vec<PathBuf> = vec![];
    let mut published: Vec<PathBuf> = vec![];
    let operation = (|| -> Result<()> {
        let mut files = Vec::new();
        for final_path in &finals {
            let parent = final_path
                .parent()
                .filter(|p| !p.as_os_str().is_empty())
                .unwrap_or(Path::new("."));
            let name = final_path
                .file_name()
                .ok_or("output prefix needs a filename")?
                .to_str()
                .ok_or("output filename must be UTF-8")?;
            let mut created = None;
            for slot in 0..1000 {
                let path = parent.join(format!(".{name}.tandem-g1d-{slot:03}.tmp"));
                match OpenOptions::new().write(true).create_new(true).open(&path) {
                    Ok(f) => {
                        temps.push(path);
                        created = Some(f);
                        break;
                    }
                    Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
                    Err(e) => return Err(e.into()),
                }
            }
            files.push(created.ok_or("temporary namespace exhausted")?);
        }
        HookedWriter {
            file: &mut files[0],
            hook,
            stage: Stage::ResultSerialization,
        }
        .write_all(result.as_bytes())?;
        write_metadata(&mut files[1], metadata, hook)?;
        for (i, file) in files.iter_mut().enumerate() {
            file.flush()?;
            file.sync_all()?;
            hook(if i == 0 {
                Stage::ResultFlush
            } else {
                Stage::MetadataFlush
            })?;
        }
        // Close both file handles before the first publication.
        drop(files);
        for i in 0..2 {
            hook(if i == 0 {
                Stage::ResultPublication
            } else {
                Stage::MetadataPublication
            })?;
            // Hard links provide exclusive, no-replace publication of a complete inode.
            fs::hard_link(&temps[i], &finals[i])?;
            published.push(finals[i].clone());
        }
        Ok(())
    })();
    let mut cleanup_errors = vec![];
    if operation.is_err() {
        for path in published.iter().rev() {
            if let Err(e) = fs::remove_file(path) {
                cleanup_errors.push(format!("{}: {e}", path.display()));
            }
        }
    }
    for path in &temps {
        if let Err(e) = fs::remove_file(path) {
            cleanup_errors.push(format!("{}: {e}", path.display()));
        }
    }
    if !cleanup_errors.is_empty() {
        if operation.is_ok() {
            for path in published.iter().rev() {
                if let Err(e) = fs::remove_file(path) {
                    cleanup_errors.push(format!("{}: {e}", path.display()));
                }
            }
        }
        return Err(format!(
            "operation: {operation:?}; cleanup failed: {}",
            cleanup_errors.join("; ")
        )
        .into());
    }
    operation
}
fn solver(s: &tandem_grape::regression::SolverCheckpoint) -> Value {
    json!({"solver_backend":s.metadata.backend.as_str(),"solver_provider":s.metadata.provider,"solver_version":s.metadata.version,"solver_library_sha256":s.metadata.library_sha256,"rcond":s.metadata.rcond,"singular_value_count":s.singular_values.len(),"rows":s.rows,"columns":s.columns,"rank":s.rank,"singular_values":s.singular_values,"effective_cutoff":s.effective_cutoff,"status":format!("{:?}",s.status)})
}
pub fn run(args: &[String]) -> Result<()> {
    execute(args, &mut |_| Ok(()))
}
fn execute(args: &[String], hook: &mut impl FnMut(Stage) -> io::Result<()>) -> Result<()> {
    let opts = options(args)?;
    let prefix = &opts["--output"];
    for suffix in ["results.tsv", "metadata.json"] {
        absent(&destination(prefix, suffix))?;
    }
    let parent = destination(prefix, "results.tsv");
    let parent = parent
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    if !fs::metadata(parent)?.is_dir() {
        return Err("output parent must be an existing directory".into());
    }
    let policy = match opts["--behavior"].as_str() {
        "safe" => BehaviorPolicy::Safe,
        "source-compatible" => BehaviorPolicy::SourceCompatible,
        _ => return Err("--behavior must be safe or source-compatible".into()),
    };
    let monotone = match opts["--monotone"].as_str() {
        "false" => false,
        "true" => true,
        _ => return Err("--monotone must be false or true".into()),
    };
    let variance = &opts["--variance"];
    let h = match variance.as_str() {
        "global" => {
            if opts.contains_key("--half-window") {
                return Err("--half-window is only valid with local variance".into());
            }
            0
        }
        "local" => {
            if opts
                .get("--half-window")
                .is_some_and(|s| s.is_empty() || !s.bytes().all(|b| b.is_ascii_digit()))
            {
                return Err("local half-window must contain decimal digits only".into());
            }
            let h = opts
                .get("--half-window")
                .map_or(Ok(500usize), |s| s.parse::<usize>())?;
            if h == 0 || h > (1usize << 53) {
                return Err("local half-window must be a positive integer <= 2^53".into());
            }
            h
        }
        _ => return Err("--variance must be global or local".into()),
    };
    let centering = match opts["--centering"].as_str() {
        "reference" => {
            let path = opts
                .get("--reference-genes")
                .ok_or("reference centering requires --reference-genes")?;
            let text = fs::read_to_string(path)?;
            let refs: Vec<String> = text.lines().map(String::from).collect();
            let set: BTreeSet<_> = refs.iter().collect();
            if refs.is_empty()
                || refs.iter().any(|r| {
                    r.is_empty()
                        || !r
                            .bytes()
                            .all(|b| b.is_ascii_alphanumeric() || b".-".contains(&b))
                })
                || set.len() != refs.len()
            {
                return Err(
                    "reference genes must be unique nonempty single gene labels, one per line"
                        .into(),
                );
            }
            Centering::ReferenceMedian(refs)
        }
        "kde" => {
            if opts.contains_key("--reference-genes") {
                return Err("--reference-genes is only valid with reference centering".into());
            }
            Centering::Kde
        }
        _ => return Err("--centering must be reference or kde".into()),
    };
    let bytes = fs::read(&opts["--input"])?;
    let text = std::str::from_utf8(&bytes)?;
    let matrix = CountMatrix::from_tsv(text)?;
    let controls: Vec<_> = opts["--controls"].split(',').collect();
    let treatments: Vec<_> = opts["--treatments"].split(',').collect();
    let design = matrix.select(&controls, &treatments)?;
    // Canonical lexicographic union of genes actually occurring in ordered pairs.
    let mut genes = BTreeSet::new();
    for row in matrix.rows() {
        if let Target::Pair(a, b) = row.target() {
            genes.insert(a.as_str().to_string());
            genes.insert(b.as_str().to_string());
        }
    }
    let config = PipelineConfig {
        genes: genes.into_iter().collect(),
        centering,
        policy,
        fit_intercept: false,
    };
    let a = significance::run(
        &design,
        &config,
        VarianceConfig {
            half_window: h as f64,
            monotone,
        },
    )
    .map_err(|e| format!("analysis {} (regression: {:?})", e, e.regression))?;
    let r = &a.regression;
    let s = &a.significance;
    // These indexes only retrieve exact identities. Output still follows final_order.
    // Keep the first match, as the previous linear searches did.
    let mut refit_by_id = BTreeMap::new();
    for pair in &r.refit.pairs {
        refit_by_id.entry(pair.label.as_str()).or_insert(pair);
    }
    let mut initial_by_id = BTreeMap::new();
    for pair in &r.initial_fit.pairs {
        initial_by_id.entry(pair.label.as_str()).or_insert(pair);
    }
    let mut score_by_id = BTreeMap::new();
    for score in &s.rows_original_order {
        score_by_id.entry(score.id.as_str()).or_insert(score);
    }
    let mut table = String::from(HEADER);
    for id in &s.final_order {
        let pair = refit_by_id
            .get(id.as_str())
            .ok_or("missing refit identity")?;
        let initial = initial_by_id
            .get(id.as_str())
            .ok_or("missing initial identity")?;
        let score = score_by_id
            .get(id.as_str())
            .ok_or("missing score identity")?;
        let values = [
            pair.observed,
            pair.expected,
            initial.raw_residual,
            pair.raw_residual,
            pair.dlfc,
            score.local_std,
            score.z,
            score.p_synthetic,
            score.q_synthetic,
            score.p_suppressor,
            score.q_suppressor,
        ];
        if values.iter().any(|v| !v.is_finite()) {
            return Err("nonfinite export rejected".into());
        }
        table += &format!(
            "{}\t{}\t{}",
            id, pair.ordered_targets[0], pair.ordered_targets[1]
        );
        for v in values {
            table += &format!("\t{v}");
        }
        table.push('\n');
    }
    let identities:Vec<_>=r.identities.iter().map(|i|json!({"pair_or_single_id":i.raw_target_label,"construct_ids":i.construct_ids,"ordered_targets":i.ordered_targets.iter().map(|t|&t.gene).collect::<Vec<_>>()})).collect();
    let references = match &config.centering {
        Centering::ReferenceMedian(v) => v.clone(),
        Centering::Kde => vec![],
    };
    let metadata = json!({
        "output_schema_version":"tandem-grape-1", "tie_order_policy":s.tie_order_policy.as_str(), "input":{"path":opts["--input"],"sha256":crate::sha256::digest(&bytes),"bytes":bytes.len()},
        "control_samples":controls,"treatment_samples":treatments,"centering_mode":opts["--centering"],"reference_genes":references,
        "variance_mode":variance,"half_window":h,"monotone":monotone,"behavior":opts["--behavior"],
        "grape_reference_commit":"b9ae7f3e1e598d8e625c6f1bab4e7ddad7fb27f9","tandem_commit":env!("TANDEM_COMMIT"),
        "build_identity_policy":"compile-time Git HEAD; uncommitted changes are not represented by the commit ID",
        "initial_centering_value":r.initial_centering.shift,"dynamic_range_threshold":r.filter.minimum_observed,
        "removed_pair_ids":r.filter.removed_pairs,"removed_pair_count":r.filter.removed_pairs.len(),"retained_pair_ids":r.filter.retained_pairs,
        "post_filter_centering_value":r.refit_centering.shift,"initial_regression":solver(&r.initial_fit.solver),"final_regression":solver(&r.refit.solver),"refit_count":r.refit_count,
        "genes":config.genes,"fit_intercept":false,"final_row_count":s.final_order.len(),"result_order":s.final_order,
        "significance_families":{"synthetic":{"tail":"normal_cdf","correction":"BH","size":s.final_order.len()},"suppressor":{"tail":"normal_sf","correction":"BH","size":s.final_order.len()}},
        "row_provenance":identities,"result_sha256":crate::sha256::digest(table.as_bytes()),
        "stage_policy":"initial centering and fit; one strict dynamic-range filter; source alias-aware recentering; exactly one refit; significance on final GI_raw",
        "publication":"exclusive sibling temporary files; flush/sync/close both; no-replace hard links; rollback on returned errors; no pairwise or crash atomicity"
    });
    publish(prefix, &table, &metadata, hook)
}
#[cfg(test)]
mod tests;
