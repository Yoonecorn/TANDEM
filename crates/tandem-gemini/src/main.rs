// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TANDEM contributors; upstream notices retained.
#[cfg(feature = "allocation-profile")]
mod allocations;
use std::{
    fs,
    io::{self, Write},
    path::Path,
};
use tandem_gemini::{Config, Input, OutputMode, analyze, analyze_with_mode, profile};
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let mut args: Vec<_> = std::env::args().skip(1).collect();
    let mode = if args.len() >= 2 && args[args.len() - 2] == "--output-mode" {
        let mode = match args.last().unwrap().as_str() {
            "standard" => OutputMode::Standard,
            "qualification" => OutputMode::Qualification,
            _ => return Err("unknown output mode".into()),
        };
        args.truncate(args.len() - 2);
        mode
    } else {
        OutputMode::Legacy
    };
    if args.len() == 2 && args[0] == "significance-probe" {
        if mode != OutputMode::Legacy {
            return Err("significance-probe has its own qualification schema".into());
        }
        let input = serde_json::from_str(&fs::read_to_string(&args[1])?)?;
        let result = tandem_gemini::significance::probe(&input)?;
        serde_json::to_writer(io::stdout().lock(), &result)?;
        println!();
        return Ok(());
    }
    let(probe,paths)=match args.as_slice(){[cmd,rest @ ..]if cmd=="gemini-probe"&&rest.len()==3=>(true,rest),[cmd,method,value,rest @ ..]if cmd=="analyze"&&method=="--method"&&value=="gemini"&&rest.len()==4=>(false,rest),_=>return Err("usage: tandem gemini-probe COUNTS SAMPLES SETTINGS | tandem analyze --method gemini COUNTS SAMPLES SETTINGS OUTPUT (isolated experimental interface)".into())};
    let (counts, samples) = profile("read_input_files", || -> io::Result<_> {
        Ok((
            fs::read_to_string(&paths[0])?,
            fs::read_to_string(&paths[1])?,
        ))
    })?;
    let input = profile("parse_validate", || Input::parse(&counts, &samples))?;
    if probe && mode != OutputMode::Legacy {
        return Err("gemini-probe retains the immutable legacy qualification interface".into());
    }
    let settings_text = fs::read_to_string(&paths[2])?;
    let cfg = Config::from_json(&serde_json::from_str(&settings_text)?)?;
    let mut result = if mode == OutputMode::Legacy {
        analyze(input, &cfg)?
    } else {
        analyze_with_mode(input, &cfg, mode)?
    };
    if mode != OutputMode::Legacy {
        result["metadata"]["configuration_file_sha256"] =
            serde_json::json!(tandem_gemini::provenance::digest(settings_text.as_bytes()));
    }
    if !probe && result["status"] != "success" {
        let message = result.get("message").unwrap_or(&result["error"]["message"]);
        return Err(format!("NonConvergence: {message}").into());
    }
    let mut bytes = profile("serialization", || serde_json::to_vec(&result))?;
    bytes.push(b'\n');
    if probe {
        profile("stdout_publication", || {
            io::stdout().lock().write_all(&bytes)
        })?;
    } else {
        profile("file_publication", || publish(Path::new(&paths[3]), &bytes))?;
    }
    Ok(())
}
fn publish(path: &Path, bytes: &[u8]) -> io::Result<()> {
    if path.exists() {
        return Err(io::Error::new(
            io::ErrorKind::AlreadyExists,
            "output exists",
        ));
    }
    let mut tmp = path.as_os_str().to_os_string();
    tmp.push(format!(".gemini-{}.tmp", std::process::id()));
    let tmp = std::path::PathBuf::from(tmp);
    let mut f = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&tmp)?;
    let result = (|| {
        f.write_all(bytes)?;
        f.sync_all()?;
        drop(f);
        fs::hard_link(&tmp, path)
    })();
    let cleanup = fs::remove_file(&tmp);
    result.and(cleanup)
}
fn main() {
    let result = run();
    #[cfg(feature = "allocation-profile")]
    allocations::report();
    if let Err(e) = result {
        eprintln!("{e}");
        std::process::exit(2)
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn refuses_replace_and_cleans_temporary() {
        let d = std::env::temp_dir().join(format!("tandem-gemini-publish-{}", std::process::id()));
        fs::create_dir_all(&d).unwrap();
        let p = d.join("out.json");
        publish(&p, b"first").unwrap();
        assert!(publish(&p, b"second").is_err());
        assert_eq!(fs::read(&p).unwrap(), b"first");
        assert_eq!(fs::read_dir(&d).unwrap().count(), 1);
        fs::remove_file(p).unwrap();
        fs::remove_dir(d).unwrap();
    }
}
