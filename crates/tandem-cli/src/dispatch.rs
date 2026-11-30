// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TANDEM contributors; upstream notices retained.
use std::{error::Error, process::Command};

// Resolve only beside this executable. No PATH lookup or provider fallback.
fn sibling(name: &str, args: &[String]) -> Result<i32, Box<dyn Error>> {
    let executable = std::env::current_exe()?.with_file_name(name);
    if !executable.is_file() {
        return Err(format!(
            "MissingMethodBinary: {} (build with cargo build --workspace)",
            executable.display()
        )
        .into());
    }
    let status = Command::new(executable).args(args).status()?;
    Ok(status.code().unwrap_or(2))
}

pub fn run(args: &[String]) -> Result<Option<i32>, Box<dyn Error>> {
    match args.get(1).map(String::as_str) {
        Some("help") => {
            println!(
                "TANDEM qualified local methods\n  tandem grape GRAPE_OPTIONS\n  tandem gemini COUNTS SAMPLES SETTINGS OUTPUT [--output-mode standard|qualification]\nNew gemini command defaults to standard; analyze --method gemini retains accepted legacy output.\nMethod commands require sibling binaries built by cargo build --workspace.\nLegacy GRAPE analyze --method grape and grape-g0 remain available.\nGEMINI significance requires explicit deterministic_two_normal_v1 in SETTINGS.\nTemporal inference and the GRAPE-GEMINI ensemble are not implemented."
            );
            Ok(Some(0))
        }
        Some("grape") => {
            let mut forwarded = vec!["--method".into(), "grape".into()];
            forwarded.extend_from_slice(&args[2..]);
            super::analyze::run(&forwarded)?;
            Ok(Some(0))
        }
        Some("gemini") => {
            let mut forwarded = vec!["analyze".into(), "--method".into(), "gemini".into()];
            forwarded.extend_from_slice(&args[2..]);
            if !args[2..].iter().any(|a| a == "--output-mode") {
                forwarded.extend(["--output-mode".into(), "standard".into()]);
            }
            Ok(Some(sibling("tandem-gemini", &forwarded)?))
        }
        Some("analyze")
            if args.get(2).is_some_and(|x| x == "--method")
                && args.get(3).is_some_and(|x| x == "gemini") =>
        {
            Ok(Some(sibling("tandem-gemini", &args[1..])?))
        }
        _ => Ok(None),
    }
}
