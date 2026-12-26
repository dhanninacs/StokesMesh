//! The same work for many items, on as many threads as the user allows.

use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
use std::sync::Mutex;

static THREADS: AtomicUsize = AtomicUsize::new(0);

/// Zero for as many as the computer has.
pub fn use_threads(n: usize) {
    THREADS.store(n, Relaxed);
}

pub fn threads() -> usize {
    match THREADS.load(Relaxed) {
        0 => std::thread::available_parallelism().map_or(1, |n| n.get()),
        n => n,
    }
}

/// `f` over the ranges that make up 0..n, the results in the order of the ranges.
pub fn ranges<T: Send>(n: usize, smallest: usize, f: impl Fn(std::ops::Range<usize>) -> T + Sync) -> Vec<T> {
    let workers = threads();
    let size = n.div_ceil(workers * 8).max(smallest).max(1);
    let count = n.div_ceil(size);
    if workers < 2 || count < 2 {
        return (0..count).map(|i| f(i * size..((i + 1) * size).min(n))).collect();
    }
    let next = AtomicUsize::new(0);
    let done: Mutex<Vec<(usize, T)>> = Mutex::new(Vec::with_capacity(count));
    std::thread::scope(|s| {
        for _ in 0..workers.min(count) {
            s.spawn(|| loop {
                let i = next.fetch_add(1, Relaxed);
                if i >= count {
                    break;
                }
                let made = f(i * size..((i + 1) * size).min(n));
                done.lock().unwrap().push((i, made));
            });
        }
    });
    let mut done = done.into_inner().unwrap();
    done.sort_by_key(|x| x.0);
    done.into_iter().map(|x| x.1).collect()
}

/// One result for every item.
pub fn map<T: Send>(n: usize, f: impl Fn(usize) -> T + Sync) -> Vec<T> {
    let mut out = Vec::with_capacity(n);
    for part in ranges(n, 256, |r| r.map(&f).collect::<Vec<T>>()) {
        out.extend(part);
    }
    out
}

/// The same for work that takes long for every single item.
pub fn map_each<T: Send>(n: usize, f: impl Fn(usize) -> T + Sync) -> Vec<T> {
    ranges(n, 1, |r| r.map(&f).collect::<Vec<T>>()).into_iter().flatten().collect()
}
