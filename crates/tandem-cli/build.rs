// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TANDEM contributors; upstream notices retained.
use std::process::Command;
fn main() {
    for path in [
        "../../.git/HEAD",
        "../../.git/refs/heads/main",
        "../../.git/index",
    ] {
        println!("cargo:rerun-if-changed={path}");
    }
    let output = Command::new("git")
        .args(["rev-parse", "HEAD"])
        .output()
        .expect("git build identity");
    assert!(output.status.success());
    println!(
        "cargo:rustc-env=TANDEM_COMMIT={}",
        String::from_utf8(output.stdout).unwrap().trim()
    );
}
