// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TANDEM contributors; upstream notices retained.
//! Optional requested-allocation accounting; use a separate measurement pass.
use std::alloc::{GlobalAlloc, Layout, System};
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
static LIVE: AtomicU64 = AtomicU64::new(0);
static PEAK: AtomicU64 = AtomicU64::new(0);
static REQUESTED: AtomicU64 = AtomicU64::new(0);
static CALLS: AtomicU64 = AtomicU64::new(0);
static REALLOCS: AtomicU64 = AtomicU64::new(0);
struct Counting;
fn add(n: usize) {
    let live = LIVE.fetch_add(n as u64, Relaxed) + n as u64;
    PEAK.fetch_max(live, Relaxed);
    REQUESTED.fetch_add(n as u64, Relaxed);
    CALLS.fetch_add(1, Relaxed);
}
// SAFETY: every operation forwards exactly the supplied pointer/layout to System.
// Accounting uses nonallocating atomics; it never changes allocation contents.
unsafe impl GlobalAlloc for Counting {
    unsafe fn alloc(&self, l: Layout) -> *mut u8 {
        let p = unsafe { System.alloc(l) };
        if !p.is_null() {
            add(l.size());
        }
        p
    }
    unsafe fn alloc_zeroed(&self, l: Layout) -> *mut u8 {
        let p = unsafe { System.alloc_zeroed(l) };
        if !p.is_null() {
            add(l.size());
        }
        p
    }
    unsafe fn dealloc(&self, p: *mut u8, l: Layout) {
        LIVE.fetch_sub(l.size() as u64, Relaxed);
        unsafe {
            System.dealloc(p, l);
        }
    }
    unsafe fn realloc(&self, p: *mut u8, l: Layout, n: usize) -> *mut u8 {
        let out = unsafe { System.realloc(p, l, n) };
        if !out.is_null() {
            LIVE.fetch_sub(l.size() as u64, Relaxed);
            add(n);
            REALLOCS.fetch_add(1, Relaxed);
        }
        out
    }
}
#[global_allocator]
static ALLOCATOR: Counting = Counting;
pub fn report() {
    eprintln!(
        "GEMINI_ALLOCATIONS {{\"successful_requests\":{},\"reallocations\":{},\"requested_bytes\":{},\"peak_live_requested_bytes\":{},\"live_at_workflow_return\":{}}}",
        CALLS.load(Relaxed),
        REALLOCS.load(Relaxed),
        REQUESTED.load(Relaxed),
        PEAK.load(Relaxed),
        LIVE.load(Relaxed)
    );
}
