// SPDX-License-Identifier: MIT OR Apache-2.0
use std::{env, path::PathBuf};

fn main() {
    println!("cargo:rerun-if-env-changed=TANDEM_ICU_LIB_DIR");
    let path = PathBuf::from(
        env::var_os("TANDEM_ICU_LIB_DIR")
            .expect("TANDEM_ICU_LIB_DIR is unset. Run ./install.sh to build the pinned provider."),
    );
    assert!(path.is_absolute(), "TANDEM_ICU_LIB_DIR must be absolute");
    for lib in ["icui18n", "icuuc", "icudata"] {
        let archive = path.join(format!("lib{lib}.a"));
        assert!(
            archive.is_file(),
            "Missing {}. Run ./install.sh.",
            archive.display()
        );
        println!("cargo:rerun-if-changed={}", archive.display());
        println!("cargo:rustc-link-lib=static={lib}");
    }
    println!("cargo:rustc-link-search=native={}", path.display());
    match env::var("CARGO_CFG_TARGET_OS").as_deref() {
        Ok("macos") => println!("cargo:rustc-link-lib=dylib=c++"),
        _ => panic!("E10 supports building this provider on macOS"),
    }
}
