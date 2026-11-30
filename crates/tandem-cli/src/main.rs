// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TANDEM contributors; upstream notices retained.
mod analyze;
mod dispatch;
mod sha256;
use std::{
    env,
    error::Error,
    io::{self, Write},
};
use tandem_core::CountMatrix;
use tandem_grape::{initial_two_gene_fit, prepare};

fn run(args: &[String]) -> Result<(), Box<dyn Error>> {
    if args.get(1).is_some_and(|a| a == "analyze") {
        return analyze::run(&args[2..]);
    }
    if args.len() != 8 || args[1] != "grape-g0" {
        return Err("usage: tandem grape-g0 COUNTS.tsv CONTROL1,CONTROL2 TARGET1,TARGET2 REFERENCE1,REFERENCE2 GENE_A GENE_B".into());
    }
    let text = std::fs::read_to_string(&args[2])?;
    let matrix = CountMatrix::from_tsv(&text)?;
    let controls: Vec<_> = args[3].split(',').collect();
    let targets: Vec<_> = args[4].split(',').collect();
    let refs: Vec<_> = args[5].split(',').collect();
    let design = matrix.select(&controls, &targets)?;
    let prepared = prepare(&design, &refs)?;
    let fit = initial_two_gene_fit(&prepared, [&args[6], &args[7]])?;
    // Buffer until validation and the bounded calculation have both succeeded.
    let mut output = String::from("kind\tid\tfield\tvalue\n");
    output += &format!(
        "library\tcontrols\ttotal\t{}\n",
        design.pooled_control_total()
    );
    for &i in design.targets() {
        output += &format!(
            "library\t{}\ttotal\t{}\n",
            matrix.samples()[i],
            matrix.totals()[i]
        );
    }
    for row in prepared.constructs() {
        output += &format!(
            "construct\t{}\tpooled_control_count\t{}\n",
            row.id, row.pooled_control_count
        );
        for (&i, value) in design.targets().iter().zip(&row.log2_fold_changes) {
            output += &format!(
                "construct\t{}\tlfc:{}\t{value:.17}\n",
                row.id,
                matrix.samples()[i]
            );
        }
        output += &format!(
            "construct\t{}\treplicate_mean\t{:.17}\n",
            row.id, row.replicate_mean
        );
    }
    output += &format!(
        "centering\treferences\tmedian\t{:.17}\n",
        prepared.reference_median()
    );
    for group in prepared.groups() {
        output += &format!(
            "group\t{}\tguide_mean\t{:.17}\n",
            group.target, group.guide_mean
        );
        output += &format!(
            "group\t{}\tcentered\t{:.17}\n",
            group.target, group.centered
        );
    }
    for i in 0..2 {
        output += &format!(
            "fit\t{}\tcoefficient\t{:.17}\n",
            fit.genes[i], fit.coefficients[i]
        );
    }
    let pair = format!("{}_{}", fit.genes[0], fit.genes[1]);
    for (i, label) in [fit.genes[0].as_str(), fit.genes[1].as_str(), pair.as_str()]
        .iter()
        .enumerate()
    {
        output += &format!(
            "fit\t{label}\tdesign\t{},{}\n",
            fit.design[i][0], fit.design[i][1]
        );
        output += &format!("fit\t{label}\tobserved\t{:.17}\n", fit.observed[i]);
        output += &format!("fit\t{label}\texpected\t{:.17}\n", fit.expected[i]);
    }
    output += &format!(
        "fit\t{pair}\tinitial_raw_residual\t{:.17}\n",
        fit.pair_residual
    );
    output += &format!("fit\t{pair}\tdLFC\t{:.17}\n", fit.pair_dlfc);
    output += "boundary\tgrape-g0\tstopped_before\tdynamic_range_filter_and_refit\n";
    io::stdout().lock().write_all(output.as_bytes())?;
    Ok(())
}
fn main() {
    let args: Vec<_> = env::args().collect();
    match dispatch::run(&args) {
        Ok(Some(code)) => std::process::exit(code),
        Ok(None) => {}
        Err(error) => {
            eprintln!("tandem: {error}");
            std::process::exit(2);
        }
    }
    if let Err(error) = run(&env::args().collect::<Vec<_>>()) {
        eprintln!("tandem: {error}");
        std::process::exit(2);
    }
}
