// PASA alignment coordinates are signed genomic integers in native-endian Perl pack("q2") pairs.
#![no_std]
use core::slice;

/// `pairs` points to `count` packed pairs for the duration of this call.
/// Perl byte strings need not have i64 alignment.
#[no_mangle]
pub unsafe extern "C" fn pasa_exon_overlaps(
    pairs: *const u8,
    count: usize,
    exon_start: i64,
    exon_end: i64,
) -> i32 {
    let left = exon_start.min(exon_end);
    let right = exon_start.max(exon_end);
    let segments = slice::from_raw_parts(pairs.cast::<[[u8; 8]; 2]>(), count);
    for &[first, second] in segments {
        let start = i64::from_ne_bytes(first);
        let end = i64::from_ne_bytes(second);
        if start.min(end) <= right && start.max(end) >= left {
            return 1;
        }
    }
    0
}
