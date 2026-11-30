// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TANDEM contributors; upstream notices retained.
//! Private, versioned ICU4C root collation. Numerical routines are independent.
use crate::{Result, err};
use std::cmp::Ordering;
use std::ffi::{CString, c_char, c_void};
use std::sync::OnceLock;

pub const PROVIDER: &str = "bundled_ICU4C_78.1_root";
pub const PLATFORM_SCOPE: &str = "private ICU4C 78.1 root data; see external validation record";

unsafe extern "C" {
    #[link_name = "udata_setFileAccess_78"]
    fn udata_set_file_access(access: i32, status: *mut i32);
    #[link_name = "u_getVersion_78"]
    fn u_getVersion(version: *mut u8);
    #[link_name = "ucol_open_78"]
    fn ucol_open(locale: *const c_char, status: *mut i32) -> *mut c_void;
    #[link_name = "ucol_close_78"]
    fn ucol_close(collator: *mut c_void);
    #[link_name = "ucol_getAttribute_78"]
    fn ucol_getAttribute(collator: *const c_void, attribute: i32, status: *mut i32) -> i32;
    #[link_name = "ucol_strcollUTF8_78"]
    fn ucol_strcollUTF8(
        collator: *const c_void,
        a: *const c_char,
        alen: i32,
        b: *const c_char,
        blen: i32,
        status: *mut i32,
    ) -> i32;
}
pub struct Collator(*mut c_void);
impl Collator {
    pub fn new() -> Result<Self> {
        static DATA_STATUS: OnceLock<i32> = OnceLock::new();
        let data_status = *DATA_STATUS.get_or_init(|| {
            let mut status = 0;
            // SAFETY: this is the private ICU library's first data call.
            // UDATA_NO_FILES binds collation to the statically linked data.
            unsafe { udata_set_file_access(3, &mut status) };
            status
        });
        if data_status > 0 {
            return Err(err(
                "OrderingProvider",
                format!("ICU data status {data_status}"),
            ));
        }
        let mut version = [0u8; 4];
        // SAFETY: ICU writes exactly four bytes into a live four-byte array.
        unsafe {
            u_getVersion(version.as_mut_ptr());
        }
        if version != [78, 1, 0, 0] {
            return Err(err(
                "OrderingProvider",
                format!("expected ICU78.1, got {version:?}"),
            ));
        }
        let mut status = 0;
        // SAFETY: literal is NUL terminated, status pointer is live.
        let ptr = unsafe { ucol_open(c"root".as_ptr(), &mut status) };
        if status > 0 || ptr.is_null() {
            if !ptr.is_null() {
                unsafe {
                    ucol_close(ptr);
                }
            }
            return Err(err("OrderingProvider", format!("ICU root status {status}")));
        }
        let collator = Self(ptr);
        for (attribute, expected) in [16, 21, 16, 16, 16, 2, 16, 16].into_iter().enumerate() {
            // SAFETY: live immutable collator, enum range0..7, live status.
            let actual = unsafe { ucol_getAttribute(collator.0, attribute as i32, &mut status) };
            if status > 0 || actual != expected {
                return Err(err(
                    "OrderingProvider",
                    format!(
                        "ICU root attribute {attribute}: expected {expected}, got {actual}, status {status}"
                    ),
                ));
            }
        }
        Ok(collator)
    }
    pub fn compare(&self, a: &str, b: &str) -> Result<Ordering> {
        let a = CString::new(a).map_err(|_| err("Identity", "NUL in label"))?;
        let b = CString::new(b).map_err(|_| err("Identity", "NUL in label"))?;
        let na =
            i32::try_from(a.as_bytes().len()).map_err(|_| err("Identity", "label too long"))?;
        let nb =
            i32::try_from(b.as_bytes().len()).map_err(|_| err("Identity", "label too long"))?;
        let mut status = 0;
        // SAFETY: owned UTF8 buffers are valid for exact lengths; collator is live
        // and immutable during comparison. No pointer escapes this module.
        let value =
            unsafe { ucol_strcollUTF8(self.0, a.as_ptr(), na, b.as_ptr(), nb, &mut status) };
        if status > 0 {
            return Err(err(
                "OrderingProvider",
                format!("comparison status {status}"),
            ));
        }
        Ok(value.cmp(&0))
    }
}
impl Drop for Collator {
    fn drop(&mut self) {
        unsafe {
            ucol_close(self.0);
        }
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn pinned_root_cases() {
        let c = Collator::new().unwrap();
        for (a, b) in [
            ("a", "A"),
            ("á", "Z"),
            ("BCL-2", "BCL2"),
            ("HPRT intron", "MAP2K1"),
        ] {
            assert_eq!(c.compare(a, b).unwrap(), Ordering::Less);
        }
    }
}
