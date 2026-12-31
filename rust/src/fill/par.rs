//! The same work for many items, on as many threads as the user allows.

use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
use std::sync::{Condvar, Mutex};

static THREADS: AtomicUsize = AtomicUsize::new(0);

/// Zero for as many as the computer has.
pub fn use_threads(n: usize) {
    THREADS.store(n, Relaxed);
}

thread_local!(static ALONE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) });

/// `f` without threads of its own: for many small things, each of which is one item of a longer list.
pub fn alone<T>(f: impl FnOnce() -> T) -> T {
    let before = ALONE.replace(true);
    let made = f();
    ALONE.set(before);
    made
}

pub fn threads() -> usize {
    if ALONE.get() {
        return 1;
    }
    match THREADS.load(Relaxed) {
        0 => std::thread::available_parallelism().map_or(1, |n| n.get()),
        n => n,
    }
}

/// How many are at work: the one that began and those it has helping it. Several long jobs at the same time share the threads
/// there are, so that one can go on where another has work for a single one.
static BUSY: Mutex<isize> = Mutex::new(1);
static FREE: Condvar = Condvar::new();

/// Wait for a thread's place, or until there is nothing to do any more.
fn begin(over: impl Fn() -> bool) -> bool {
    let most = threads() as isize;
    let mut busy = FREE.wait_while(BUSY.lock().unwrap(), |b| *b >= most && !over()).unwrap();
    if over() {
        return false;
    }
    *busy += 1;
    true
}

fn end() {
    *BUSY.lock().unwrap() -= 1;
    FREE.notify_all();
}

/// Ends its turn also when the work panics, or the others would wait for ever.
struct Place;

impl Drop for Place {
    fn drop(&mut self) {
        end();
    }
}

/// While others work for this one it leaves its own place to them.
fn away<T>(f: impl FnOnce() -> T) -> T {
    end();
    let made = f();
    begin(|| false);
    made
}

/// Long jobs side by side, each of them with threads of its own as long as there are any left.
pub fn abreast<T: Send>(n: usize, f: impl Fn(usize) -> T + Sync) -> Vec<T> {
    if threads() < 2 || n < 2 {
        return (0..n).map(f).collect();
    }
    away(|| {
        std::thread::scope(|s| {
            let f = &f;
            let all: Vec<_> = (0..n)
                .map(|i| {
                    s.spawn(move || {
                        begin(|| false);
                        let _place = Place;
                        f(i)
                    })
                })
                .collect();
            all.into_iter().map(|t| t.join().unwrap()).collect()
        })
    })
}

/// `f` over the ranges that make up 0..n, the results in the order of the ranges.
pub fn ranges<T: Send>(n: usize, smallest: usize, f: impl Fn(std::ops::Range<usize>) -> T + Sync) -> Vec<T> {
    pieces(n, n.div_ceil(threads() * 8).max(smallest).max(1), f)
}

/// The same for ranges of this size.
fn pieces<T: Send>(n: usize, size: usize, f: impl Fn(std::ops::Range<usize>) -> T + Sync) -> Vec<T> {
    let workers = threads();
    let count = n.div_ceil(size);
    if workers < 2 || count < 2 {
        return (0..count).map(|i| f(i * size..((i + 1) * size).min(n))).collect();
    }
    let next = AtomicUsize::new(0);
    let done: Mutex<Vec<(usize, T)>> = Mutex::new(Vec::with_capacity(count));
    // Whether there was still one to do
    let one = || {
        let i = next.fetch_add(1, Relaxed);
        if i < count {
            let made = f(i * size..((i + 1) * size).min(n));
            done.lock().unwrap().push((i, made));
        }
        i + 1 < count
    };
    away(|| {
        std::thread::scope(|s| {
            for _ in 0..workers.min(count) {
                s.spawn(|| {
                    while begin(|| next.load(Relaxed) >= count) {
                        let _place = Place;
                        if !one() {
                            break;
                        }
                    }
                });
            }
        });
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

/// The same for work that takes long for every single item, and longer for some than for others.
pub fn map_each<T: Send>(n: usize, f: impl Fn(usize) -> T + Sync) -> Vec<T> {
    pieces(n, 1, |r| f(r.start))
}

/// For things that are used up, such as parts of a list to be filled.
pub fn each<J: Send, T: Send>(jobs: Vec<J>, f: impl Fn(J) -> T + Sync) -> Vec<T> {
    let jobs: Vec<Mutex<Option<J>>> = jobs.into_iter().map(|j| Mutex::new(Some(j))).collect();
    map_each(jobs.len(), |i| f(jobs[i].lock().unwrap().take().unwrap()))
}

/// Two things at the same time.
pub fn both<A: Send, B: Send>(a: impl FnOnce() -> A + Send, b: impl FnOnce() -> B) -> (A, B) {
    std::thread::scope(|s| {
        let a = s.spawn(a);
        let b = b();
        (a.join().unwrap(), b)
    })
}

/// Sorted by sharing out into heaps that follow each other, each of which is then sorted by itself.
pub fn sort<T: Ord + Copy + Send + Sync>(list: &mut [T]) {
    let heaps = 4 * threads();
    if threads() < 2 || list.len() < 1 << 14 {
        return list.sort_unstable();
    }
    let mut some: Vec<T> = list.iter().step_by((list.len() / (32 * heaps)).max(1)).copied().collect();
    some.sort_unstable();
    let ends: Vec<T> = (1..heaps).map(|h| some[h * some.len() / heaps]).collect();
    let shared = ranges(list.len(), 1024, |r| {
        let mut out = vec![vec![]; heaps];
        for x in &list[r] {
            out[ends.partition_point(|e| e <= x)].push(*x);
        }
        out
    });
    let mut jobs = vec![];
    let mut rest = list;
    for h in 0..heaps {
        let (mine, others) = rest.split_at_mut(shared.iter().map(|s| s[h].len()).sum());
        jobs.push((h, mine));
        rest = others;
    }
    each(jobs, |(h, mine)| {
        let mut at = 0;
        for s in &shared {
            mine[at..at + s[h].len()].copy_from_slice(&s[h]);
            at += s[h].len();
        }
        mine.sort_unstable();
    });
}
