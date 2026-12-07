//! WebAssembly runtime: allocator with a hard memory cap and peak tracking, and the
//! panic handler. Only compiled for wasm32.
//!
//! Allocator: power-of-two size classes 16 B .. 64 KiB with intrusive free lists, and a
//! best-fit list (with splitting) for larger blocks. Rust passes the layout to
//! `dealloc`, so blocks need no headers. Memory grows with `memory.grow`; growth past
//! the cap fails the allocation. The kernel checks `used()` against the cap at
//! operation boundaries to return `OutOfMemory` errors before this hard stop.

use core::alloc::{GlobalAlloc, Layout};
use core::arch::wasm32;

const PAGE: usize = 65536;
const NCLS: usize = 13; // 16 << 12 = 64 KiB

static mut TOP: usize = 0;
static mut END: usize = 0;
static mut BASE: usize = 0;
static mut FREE: [usize; NCLS] = [0; NCLS];
/// large free blocks: singly linked, each block stores [next, size]
static mut LARGE: usize = 0;
static mut USED: usize = 0;
static mut PEAK: usize = 0;
static mut CAP: usize = 256 << 20;

extern "C" {
    static __heap_base: u8;
}

#[inline]
fn class(sz: usize) -> usize {
    let s = if sz < 16 { 16 } else { sz };
    (usize::BITS - (s - 1).leading_zeros()) as usize - 4
}

unsafe fn init() {
    if BASE == 0 {
        BASE = (&raw const __heap_base) as usize;
        BASE = (BASE + 15) & !15;
        TOP = BASE;
        END = wasm32::memory_size(0) * PAGE;
    }
}

unsafe fn bump(sz: usize, align: usize) -> *mut u8 {
    init();
    let a = (TOP + align - 1) & !(align - 1);
    let need = a + sz;
    if need > END {
        if need - BASE > CAP {
            return core::ptr::null_mut();
        }
        let pages = (need - END + PAGE - 1) / PAGE;
        if wasm32::memory_grow(0, pages) == usize::MAX {
            return core::ptr::null_mut();
        }
        END += pages * PAGE;
    }
    TOP = need;
    a as *mut u8
}

#[inline]
fn round_large(sz: usize) -> usize {
    (sz + 4095) & !4095
}

unsafe fn note(delta: isize) {
    USED = (USED as isize + delta) as usize;
    if USED > PEAK {
        PEAK = USED;
    }
}

/// A freed large block: merged with free neighbours; given back to the bump region when
/// it ends at the top, else kept in the best-fit list (so a growing array's old blocks
/// combine into room for the next size instead of fragmenting memory).
unsafe fn free_large(p: usize, bs: usize) {
    let (mut p, mut bs) = (p, bs);
    loop {
        let (mut prev, mut cur, mut hit) = (0usize, LARGE, 0usize);
        while cur != 0 {
            let csz = *((cur + 4) as *const usize);
            if cur + csz == p || p + bs == cur {
                hit = cur;
                break;
            }
            prev = cur;
            cur = *(cur as *const usize);
        }
        if hit == 0 {
            break;
        }
        let next = *(hit as *const usize);
        if prev == 0 { LARGE = next } else { *(prev as *mut usize) = next }
        let hsz = *((hit + 4) as *const usize);
        if hit < p {
            p = hit;
        }
        bs += hsz;
    }
    if p + bs == TOP {
        TOP = p;
    } else {
        *(p as *mut usize) = LARGE;
        *((p + 4) as *mut usize) = bs;
        LARGE = p;
    }
}

pub struct Alloc;

unsafe impl GlobalAlloc for Alloc {
    unsafe fn alloc(&self, l: Layout) -> *mut u8 {
        let sz = l.size();
        if l.align() > 16 {
            // never used by the kernel; served from the bump region and not recycled
            let p = bump(sz, l.align());
            if !p.is_null() {
                note(sz as isize);
            }
            return p;
        }
        if sz <= PAGE {
            let c = class(sz);
            let bs = 16usize << c;
            let head = FREE[c];
            let p = if head != 0 {
                FREE[c] = *(head as *const usize);
                head as *mut u8
            } else {
                bump(bs, 16)
            };
            if !p.is_null() {
                note(bs as isize);
            }
            return p;
        }
        let bs = round_large(sz);
        // best fit
        let (mut best, mut best_prev, mut best_sz) = (0usize, 0usize, usize::MAX);
        let (mut prev, mut cur) = (0usize, LARGE);
        while cur != 0 {
            let csz = *((cur + 4) as *const usize);
            if csz >= bs && csz < best_sz {
                best = cur;
                best_prev = prev;
                best_sz = csz;
            }
            prev = cur;
            cur = *(cur as *const usize);
        }
        let p = if best != 0 {
            let next = *(best as *const usize);
            if best_sz - bs >= PAGE {
                // split: the tail stays in the list in place of `best`
                let tail = best + bs;
                *(tail as *mut usize) = next;
                *((tail + 4) as *mut usize) = best_sz - bs;
                if best_prev == 0 { LARGE = tail } else { *(best_prev as *mut usize) = tail }
            } else {
                // the whole block is used; its true size is lost, which only wastes the
                // remainder (< 64 KiB) until reuse
                if best_prev == 0 { LARGE = next } else { *(best_prev as *mut usize) = next }
            }
            best as *mut u8
        } else {
            bump(bs, 16)
        };
        if !p.is_null() {
            note(bs as isize);
        }
        p
    }

    unsafe fn dealloc(&self, p: *mut u8, l: Layout) {
        let sz = l.size();
        if l.align() > 16 {
            note(-(sz as isize));
            return;
        }
        if sz <= PAGE {
            let c = class(sz);
            *(p as *mut usize) = FREE[c];
            FREE[c] = p as usize;
            note(-((16usize << c) as isize));
            return;
        }
        let bs = round_large(sz);
        note(-(bs as isize));
        free_large(p as usize, bs);
    }

    unsafe fn realloc(&self, p: *mut u8, l: Layout, new: usize) -> *mut u8 {
        let old = l.size();
        if l.align() <= 16 && old <= PAGE && new <= PAGE && class(old) == class(new) {
            return p;
        }
        if l.align() <= 16 && old > PAGE && new > PAGE && round_large(old) == round_large(new) {
            return p;
        }
        // the topmost large block grows in place (a growing array is often the last one)
        if l.align() <= 16 && old > PAGE && new > old && p as usize + round_large(old) == TOP {
            let (ob, nb) = (round_large(old), round_large(new));
            let need = p as usize + nb;
            if need > END {
                if need - BASE > CAP {
                    return core::ptr::null_mut();
                }
                let pages = (need - END + PAGE - 1) / PAGE;
                if wasm32::memory_grow(0, pages) == usize::MAX {
                    return core::ptr::null_mut();
                }
                END += pages * PAGE;
            }
            TOP = need;
            note((nb - ob) as isize);
            return p;
        }
        let q = self.alloc(Layout::from_size_align_unchecked(new, l.align()));
        if !q.is_null() {
            core::ptr::copy_nonoverlapping(p, q, if old < new { old } else { new });
            self.dealloc(p, l);
        }
        q
    }
}

#[global_allocator]
static GA: Alloc = Alloc;

/// Bytes currently allocated (block sizes).
pub fn used() -> usize {
    unsafe { USED }
}
pub fn peak() -> usize {
    unsafe { PEAK }
}
pub fn reset_peak() {
    unsafe { PEAK = USED }
}
/// Linear memory reserved from the host.
pub fn footprint() -> usize {
    unsafe { END }
}
pub fn cap() -> usize {
    unsafe { CAP }
}
pub fn set_cap(b: usize) {
    unsafe { CAP = b }
}

#[panic_handler]
fn panic(_: &core::panic::PanicInfo) -> ! {
    wasm32::unreachable()
}
