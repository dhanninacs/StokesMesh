//! Work on long lists shared out over the processor's cores.
//!
//! Lists are cut into pieces of a fixed length, so that a sum comes out the same on any number of cores.

use std::ops::Range;
use std::sync::atomic::{AtomicU32, AtomicUsize, Ordering::Relaxed};
use std::sync::Mutex;
use std::time::Instant;

pub const PIECE: usize = 1 << 15;

static CORES: AtomicUsize = AtomicUsize::new(0);
static CLOCK: Mutex<Option<Instant>> = Mutex::new(None);

/// From now on, say how long each stage takes.
pub fn time_stages() {
    *CLOCK.lock().unwrap() = Some(Instant::now());
}

/// The end of a stage.
pub fn lap(what: &str) {
    if let Some(start) = CLOCK.lock().unwrap().as_mut() {
        eprintln!("{:9.3} s  {what}", start.elapsed().as_secs_f64());
        *start = Instant::now();
    }
}

/// Use this many cores; 0 is all of them.
pub fn set(n: usize) {
    CORES.store(n, Relaxed);
}

pub fn count() -> usize {
    match CORES.load(Relaxed) {
        0 => std::thread::available_parallelism().map_or(1, |n| n.get()),
        n => n,
    }
}

/// What `each` makes of every number below n, in order. A core that is done takes the next number.
pub fn each<T: Send>(n: usize, each: impl Fn(usize) -> T + Sync) -> Vec<T> {
    let next = AtomicUsize::new(0);
    let work = || {
        let mut mine = vec![];
        loop {
            let i = next.fetch_add(1, Relaxed);
            if i >= n {
                return mine;
            }
            mine.push((i, each(i)));
        }
    };
    let mut all: Vec<(usize, T)> = std::thread::scope(|scope| {
        let helpers: Vec<_> = (1..count().min(n)).map(|_| scope.spawn(work)).collect();
        let mut all = work();
        for h in helpers {
            all.extend(h.join().expect("a thread stopped"));
        }
        all
    });
    all.sort_unstable_by_key(|x| x.0);
    all.into_iter().map(|x| x.1).collect()
}

/// The same for things that each may be used once, such as parts of a list to be filled.
pub fn work<J: Send, T: Send>(jobs: Vec<J>, act: impl Fn(J) -> T + Sync) -> Vec<T> {
    let jobs: Vec<Mutex<Option<J>>> = jobs.into_iter().map(|j| Mutex::new(Some(j))).collect();
    each(jobs.len(), |i| act(jobs[i].lock().unwrap().take().expect("a job of its own")))
}

/// What `make` makes of every piece of 0..n, in order.
pub fn pieces<T: Send>(n: usize, make: impl Fn(Range<usize>) -> T + Sync) -> Vec<T> {
    each(n.div_ceil(PIECE), |i| make(i * PIECE..((i + 1) * PIECE).min(n)))
}

/// Sort what belongs together next to each other. `make` gives things out for a piece of 0..n, each with a number that is the
/// same for all that belong together, and `act` gets some of them, sorted: those of any one number are all in there.
pub fn gather<T: Copy + Ord + Send + Sync, R: Send>(
    n: usize,
    make: impl Fn(Range<usize>, &mut dyn FnMut(u32, T)) + Sync,
    act: impl Fn(&[T]) -> R + Sync,
) -> Vec<R> {
    let shares = if n <= PIECE { 1 } else { 64 };
    let given = pieces(n, |r| {
        let mut out: Vec<Vec<T>> = vec![vec![]; shares];
        make(r, &mut |number, x| out[(number.wrapping_mul(0x9e37_79b1) >> 26) as usize % shares].push(x));
        out
    });
    each(shares, |s| {
        let mut all: Vec<T> = Vec::with_capacity(given.iter().map(|g| g[s].len()).sum());
        given.iter().for_each(|g| all.extend_from_slice(&g[s]));
        all.sort_unstable();
        act(&all)
    })
}

/// A list handed out in pieces of this size to be filled, each with the number it starts at.
pub fn chunks<T: Send, R: Send>(out: &mut [T], size: usize, fill: impl Fn(usize, &mut [T]) -> R + Sync) -> Vec<R> {
    work(out.chunks_mut(size).enumerate().collect(), |(i, part)| fill(i * size, part))
}

/// A list of n things, each made from its number.
pub fn list<T: Send + Clone + Default>(n: usize, each: impl Fn(usize) -> T + Sync) -> Vec<T> {
    let mut out = vec![T::default(); n];
    chunks(&mut out, PIECE, |from, part| part.iter_mut().enumerate().for_each(|(i, x)| *x = each(from + i)));
    out
}

/// Lists one after the other.
pub fn join<T: Copy + Default + Send + Sync>(parts: Vec<Vec<T>>) -> Vec<T> {
    let mut out = vec![T::default(); parts.iter().map(Vec::len).sum()];
    let (mut rest, mut jobs) = (&mut out[..], vec![]);
    for p in parts {
        let (mine, others) = rest.split_at_mut(p.len());
        jobs.push((mine, p));
        rest = others;
    }
    work(jobs, |(to, from)| to.copy_from_slice(&from));
    out
}

/// Counters that start at 0. The memory comes empty from the system, and is first touched by the cores that use it.
pub fn counters(n: usize) -> Vec<AtomicU32> {
    let mut v = std::mem::ManuallyDrop::new(vec![0u32; n]);
    // SAFETY: an AtomicU32 is laid out as a u32 is, and the list it came from is not used or freed again
    unsafe { Vec::from_raw_parts(v.as_mut_ptr().cast(), v.len(), v.capacity()) }
}
