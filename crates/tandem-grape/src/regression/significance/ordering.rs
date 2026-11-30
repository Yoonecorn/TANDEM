// SPDX-License-Identifier: (MIT OR Apache-2.0) AND BSD-3-Clause
// Copyright (c) 2026 TANDEM contributors; upstream notices retained.
//! Finite scalar translation of NumPy 1.26.2 aquicksort_ (BSD-3-Clause).
//! See project-control/TANDEM-G1E-T2/sources for source and provenance.
//! Heap fallback is deliberately unqualified and returns a typed boundary.
use super::{ErrorCategory, SignificanceError, TieOrderPolicy};
pub(super) fn permutation(
    values: &[f64],
    input: &[usize],
    descending: bool,
    pandas: bool,
    policy: TieOrderPolicy,
) -> Result<Vec<usize>, SignificanceError> {
    if policy == TieOrderPolicy::PinnedPythonCompatibility
        && !cfg!(all(target_arch = "aarch64", target_os = "macos"))
    {
        return Err(SignificanceError::new(
            ErrorCategory::UnqualifiedTieOrder,
            "pinned_platform",
        ));
    }
    let mut a = input.to_vec();
    if policy == TieOrderPolicy::StableSourceOrder {
        a.sort_by(|&i, &j| {
            if descending {
                values[j].partial_cmp(&values[i]).unwrap()
            } else {
                values[i].partial_cmp(&values[j]).unwrap()
            }
        });
        return Ok(a);
    }
    if pandas && descending {
        a.reverse();
    }
    if a.len() > 1 {
        let mut stack = vec![(
            0usize,
            a.len() - 1,
            2 * (usize::BITS - 1 - a.len().leading_zeros()) as i32,
        )];
        while let Some((mut lo, mut hi, mut depth)) = stack.pop() {
            if depth < 0 {
                return Err(SignificanceError::new(
                    ErrorCategory::UnqualifiedTieOrder,
                    "numpy_heap_fallback",
                ));
            }
            while hi - lo > 15 {
                let mid = lo + ((hi - lo) >> 1);
                if values[a[mid]] < values[a[lo]] {
                    a.swap(mid, lo);
                }
                if values[a[hi]] < values[a[mid]] {
                    a.swap(hi, mid);
                }
                if values[a[mid]] < values[a[lo]] {
                    a.swap(mid, lo);
                }
                let pivot = values[a[mid]];
                let mut i = lo;
                let mut j = hi - 1;
                a.swap(mid, j);
                loop {
                    i += 1;
                    while values[a[i]] < pivot {
                        i += 1;
                    }
                    j -= 1;
                    while pivot < values[a[j]] {
                        j -= 1;
                    }
                    if i >= j {
                        break;
                    }
                    a.swap(i, j);
                }
                a.swap(i, hi - 1);
                depth -= 1;
                if i - lo < hi - i {
                    stack.push((i + 1, hi, depth));
                    hi = i - 1;
                } else {
                    stack.push((lo, i - 1, depth));
                    lo = i + 1;
                }
            }
            for i in lo + 1..=hi {
                let item = a[i];
                let mut j = i;
                while j > lo && values[item] < values[a[j - 1]] {
                    a[j] = a[j - 1];
                    j -= 1;
                }
                a[j] = item;
            }
        }
    }
    if pandas && descending {
        a.reverse();
    }
    Ok(a)
}
