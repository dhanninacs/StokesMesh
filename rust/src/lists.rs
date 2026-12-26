//! The long lists of a mesh, read from disk by all cores at once.
//!
//! Every core reads and converts parts of the file of its own, so the file is never in memory as a whole. A list this
//! cannot take apart gives None, and is then read from front to back by `mesh`, which also says what is wrong with it.

use crate::cores;
use crate::gz;
use crate::mesh::{find, Cursor, Faces, Text};
use crate::vec3::V3;
use std::cell::RefCell;
use std::fs::File;
use std::path::{Path, PathBuf};

/// Bytes a core takes at a time, and how far it may look beyond them for the end of what it is reading.
const PART: usize = 1 << 22;
const BEYOND: usize = 1 << 16;

enum From {
    File(PathBuf),
    /// What was in a compressed one.
    Memory(Vec<u8>),
}

pub struct List {
    from: From,
    size: usize,
    /// Where the list starts, and how long it is.
    at: usize,
    n: usize,
    head: Text,
}

#[cfg(unix)]
fn read_some(file: &File, to: &mut [u8], at: u64) -> std::io::Result<usize> {
    std::os::unix::fs::FileExt::read_at(file, to, at)
}
#[cfg(windows)]
fn read_some(file: &File, to: &mut [u8], at: u64) -> std::io::Result<usize> {
    std::os::windows::fs::FileExt::seek_read(file, to, at)
}

fn read_all(file: &File, mut to: &mut [u8], mut at: usize) -> Option<()> {
    while !to.is_empty() {
        match read_some(file, to, at as u64) {
            Ok(0) => return None,
            Ok(n) => {
                to = &mut to[n..];
                at += n;
            }
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
            Err(_) => return None,
        }
    }
    Some(())
}

fn label(b: &[u8]) -> u32 {
    u32::from_le_bytes([b[0], b[1], b[2], b[3]])
}

impl List {
    pub fn open(dir: &Path, name: &str) -> Option<List> {
        let path = dir.join(name);
        let (from, size, start) = if path.exists() {
            let file = File::open(&path).ok()?;
            let size = file.metadata().ok()?.len() as usize;
            let mut start = vec![0; size.min(BEYOND)];
            read_all(&file, &mut start, 0)?;
            (From::File(path), size, start)
        } else {
            let all = gz::read(dir, name).ok()?;
            let start = all[..all.len().min(BEYOND)].to_vec();
            let size = all.len();
            (From::Memory(all), size, start)
        };
        let whole = start.len();
        let mut head = Text::new(name, start).ok()?;
        let (n, at) = head.list_at(0).ok()?;
        let at = whole - head.bytes.len() + at;
        head.bytes.clear();
        Some(List { from, size, at, n, head })
    }

    /// Give `act` some of the file's bytes, in memory that the core uses again and again.
    fn with<T>(&self, at: usize, size: usize, act: impl FnOnce(&[u8]) -> Option<T>) -> Option<T> {
        let path = match &self.from {
            From::File(path) => path,
            From::Memory(all) => return act(all.get(at..at + size)?),
        };
        thread_local!(static MEMORY: RefCell<Vec<u8>> = const { RefCell::new(vec![]) });
        MEMORY.with_borrow_mut(|b| {
            if b.len() < size {
                b.resize(size, 0);
            }
            // Opened anew for every part: Windows lets only one core at a time read through the same opening
            read_all(&File::open(path).ok()?, &mut b[..size], at)?;
            act(&b[..size])
        })
    }

    /// Text: what `one` adds to a T, over and over, for each part of the list. Parts end after `end`.
    fn text<T: Send + Default>(&self, end: &[u8], one: impl Fn(&mut Cursor, &mut T) -> Option<()> + Sync) -> Option<Vec<T>> {
        let many = (self.size - self.at).div_ceil(PART);
        cores::each(many, |i| {
            let from = self.at + i * PART;
            let size = (PART + BEYOND).min(self.size - from);
            self.with(from, size, |b| {
                let cut = |at: usize| match find(&b[at.min(size)..], end) {
                    Some(x) => Some(at + x + end.len()),
                    None => (from + size == self.size).then_some(size),
                };
                let start = if i == 0 { 0 } else { cut(0)? };
                let stop = if i + 1 == many { size } else { cut(PART)? };
                let mut c = Cursor { b: &b[..stop], i: start.min(stop) };
                let mut out = T::default();
                // What follows the list is no number
                while one(&mut c, &mut out).is_some() {}
                Some(out)
            })
        })
        .into_iter()
        .collect()
    }

    /// Bytes: n things of the same size, from this place in the file.
    fn bytes<T: Send + Clone + Default>(&self, at: usize, n: usize, size: usize, one: impl Fn(&[u8]) -> T + Sync) -> Option<Vec<T>> {
        // Not even room for them: do not set memory aside for what a damaged file asks for
        if at.checked_add(n.checked_mul(size)?)? > self.size {
            return None;
        }
        let mut out = vec![T::default(); n];
        let done = cores::chunks(&mut out, PART / size, |from, part| {
            self.with(at + from * size, part.len() * size, |b| {
                for (x, b) in part.iter_mut().zip(b.chunks_exact(size)) {
                    *x = one(b);
                }
                Some(())
            })
        });
        done.into_iter().collect::<Option<Vec<_>>>().map(|_| out)
    }

    pub fn labels(&self) -> Option<Vec<u32>> {
        if self.head.binary {
            return self.bytes(self.at, self.n, self.head.label, label);
        }
        let parts = self.text(b"\n", |c, out: &mut Vec<u32>| c.integer().map(|x| out.push(x as u32)))?;
        Some(cores::join(parts)).filter(|all| all.len() == self.n)
    }

    pub fn vectors(&self) -> Option<Vec<V3>> {
        if self.head.binary {
            return match self.head.scalar {
                4 => self.bytes(self.at, self.n, 12, |b| [0, 4, 8].map(|i| f32::from_le_bytes(b[i..i + 4].try_into().unwrap()) as f64)),
                _ => self.bytes(self.at, self.n, 24, |b| [0, 8, 16].map(|i| f64::from_le_bytes(b[i..i + 8].try_into().unwrap()))),
            };
        }
        let parts = self.text(b")\n", |c, out: &mut Vec<V3>| {
            out.push([c.number()?, c.number()?, c.number()?]);
            Some(())
        })?;
        Some(cores::join(parts)).filter(|all| all.len() == self.n)
    }

    pub fn faces(&self) -> Option<Faces> {
        if self.head.binary && !self.head.apart {
            // Where each face starts in one list of points, which comes after
            let offset = self.bytes(self.at, self.n, self.head.label, |b| label(b) as usize)?;
            let next = self.at + self.n * self.head.label + 1;
            let (many, at) = self.with(next, BEYOND.min(self.size.checked_sub(next)?), |b| {
                let mut c = Cursor { b, i: 0 };
                let many = c.integer()? as usize;
                c.blank();
                (b.get(c.i) == Some(&b'(')).then_some((many, next + c.i + 1))
            })?;
            let points = self.bytes(at, many, self.head.label, label)?;
            let sound = offset.first() == Some(&0) && offset.last() == Some(&many) && offset.windows(2).all(|w| w[0] <= w[1]);
            return sound.then_some(Faces { offset, points });
        }
        let parts = if self.head.binary { self.faces_apart()? } else {
            self.text(b")\n", |c, out: &mut (Vec<usize>, Vec<u32>)| {
                for _ in 0..c.integer()? {
                    out.1.push(c.integer()? as u32);
                }
                out.0.push(out.1.len());
                Some(())
            })?
        };
        if parts.iter().map(|p| p.0.len()).sum::<usize>() != self.n {
            return None;
        }
        // The ends count from the start of their own part
        let mut offset = vec![0; self.n + 1];
        let (mut rest, mut before, mut jobs) = (&mut offset[1..], 0, vec![]);
        for (ends, points) in &parts {
            let (mine, others) = rest.split_at_mut(ends.len());
            jobs.push((mine, ends, before));
            rest = others;
            before += points.len();
        }
        cores::work(jobs, |(to, ends, before)| to.iter_mut().zip(ends).for_each(|(x, e)| *x = before + e));
        Some(Faces { offset, points: cores::join(parts.into_iter().map(|p| p.1).collect()) })
    }

    /// Binary faces, each a list of its own. Where one starts cannot be seen for certain from the middle of the file:
    /// a run of faces that fit is taken for right, and has to begin where the part before it ends.
    fn faces_apart(&self) -> Option<Vec<(Vec<usize>, Vec<u32>)>> {
        const RUN: usize = 24;
        let width = self.head.label;
        // From one face to the next: where its points are, how many, and where the next one starts
        let step = |b: &[u8], at: usize| -> Option<(usize, usize, usize)> {
            let mut c = Cursor { b, i: at };
            let digits = b[at.min(b.len())..].iter().take(6).take_while(|x| x.is_ascii_digit()).count();
            let k: usize = std::str::from_utf8(&b[at..at + digits]).ok()?.parse().ok()?;
            c.i += digits;
            c.blank();
            let points = (b.get(c.i) == Some(&b'(')).then_some(c.i + 1)?;
            c.i = points + k * width;
            (b.get(c.i) == Some(&b')')).then_some(())?;
            c.i += 1;
            c.blank();
            Some((points, k, c.i))
        };
        let many = (self.size - self.at).div_ceil(PART);
        let parts = cores::each(many, |i| {
            let from = self.at + i * PART;
            let size = (PART + BEYOND).min(self.size - from);
            self.with(from, size, |b| {
                let runs = |start: usize| {
                    let mut at = start;
                    (0..RUN).all(|k| match step(b, at) {
                        Some(x) => {
                            at = x.2;
                            true
                        }
                        // The list may end here
                        None => k > 0 && b.get(at) == Some(&b')') && from + size == self.size,
                    })
                };
                let first = if i == 0 {
                    let mut c = Cursor { b, i: 0 };
                    c.blank();
                    Some(c.i)
                } else {
                    // One may start right here. Were this the middle of its number, what follows would not fit
                    (0..size).find(|at| b[*at].is_ascii_digit() && (*at == 0 || !b[*at - 1].is_ascii_digit()) && runs(*at))
                };
                let mut out = (vec![], vec![]);
                let Some(first) = first else {
                    // Nothing but the end of the file, or something else than faces
                    return (from + size == self.size).then_some((out, None));
                };
                let mut at = first;
                while at < PART {
                    let Some((points, k, next)) = step(b, at) else { break };
                    out.1.extend(b[points..points + k * width].chunks_exact(width).map(label));
                    out.0.push(out.1.len());
                    at = next;
                }
                Some((out, Some((from + first, from + at))))
            })
        })
        .into_iter()
        .collect::<Option<Vec<_>>>()?;
        let ends: Vec<(usize, usize)> = parts.iter().filter_map(|p| p.1).collect();
        ends.windows(2).all(|w| w[0].1 == w[1].0).then(|| parts.into_iter().map(|p| p.0).collect())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh::Mesh;
    use crate::tests::block;

    /// Long enough for several parts, and no two points alike.
    fn long() -> Mesh {
        let mut m = block(70);
        for (i, p) in m.points.iter_mut().enumerate() {
            p[0] += 1e-3 * (i as f64).cos();
        }
        m
    }

    fn folder(name: &str) -> std::path::PathBuf {
        let dir = std::env::temp_dir().join(format!("stokesmesh-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        dir
    }

    fn same(dir: &Path, m: &Mesh) {
        let get = |name| List::open(dir, name).unwrap();
        assert!(get("points").vectors().unwrap() == m.points, "points");
        let f = get("faces").faces().unwrap();
        assert!(f.offset == m.faces.offset && f.points == m.faces.points, "faces");
        assert!(get("owner").labels().unwrap() == m.owner && get("neighbour").labels().unwrap() == m.neighbour, "cells");
    }

    #[test]
    fn text_in_parts() {
        let (m, dir) = (long(), folder("text"));
        m.write_to(&dir).unwrap();
        assert!(std::fs::metadata(dir.join("faces")).unwrap().len() > 3 * PART as u64);
        same(&dir, &m);
        // A list that is short of one is not taken
        let text = std::fs::read_to_string(dir.join("owner")).unwrap();
        std::fs::write(dir.join("owner"), text.replacen(&m.owner.len().to_string(), &(m.owner.len() + 1).to_string(), 2)).unwrap();
        assert!(List::open(&dir, "owner").unwrap().labels().is_none() && Mesh::read_from(&dir).is_err());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn bytes_in_parts() {
        let (m, dir) = (long(), folder("bytes"));
        let save = |name: &str, class: &str, lists: &[(usize, Vec<u8>)]| {
            let mut b = format!("FoamFile\n{{\n format binary;\n class {class};\n arch \"LSB;label=32;scalar=64\";\n object {name};\n}}\n\n").into_bytes();
            for (n, x) in lists {
                b.extend(format!("{n}\n(").bytes());
                b.extend(x);
                b.extend(b")\n");
            }
            b.extend(b"\n// end //\n");
            std::fs::write(dir.join(name), b).unwrap();
        };
        let raw = |v: &[u32]| v.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>();
        save("points", "vectorField", &[(m.points.len(), m.points.iter().flatten().flat_map(|x| x.to_le_bytes()).collect())]);
        save("owner", "labelList", &[(m.owner.len(), raw(&m.owner))]);
        save("neighbour", "labelList", &[(m.neighbour.len(), raw(&m.neighbour))]);
        let offset: Vec<u32> = m.faces.offset.iter().map(|x| *x as u32).collect();
        save("faces", "faceCompactList", &[(offset.len(), raw(&offset)), (m.faces.points.len(), raw(&m.faces.points))]);
        same(&dir, &m);
        // Each face a list of its own, as cfMesh writes them
        let mut each = vec![];
        for f in m.faces.iter() {
            each.extend(format!("\n{}\n(", f.len()).bytes());
            each.extend(raw(f));
            each.extend(b")\n");
        }
        save("faces", "faceList", &[(m.faces.len(), each.clone())]);
        same(&dir, &m);
        // With a face right where a part starts: one takes 22 bytes, so with some room before the first there is one
        for room in 0..24 {
            let head = format!("FoamFile\n{{\n format binary;\n class faceList;\n object faces;\n}}\n{}\n({}", m.faces.len(), " ".repeat(room));
            std::fs::write(dir.join("faces"), [head.as_bytes(), &each, b")\n"].concat()).unwrap();
            assert!(List::open(&dir, "faces").unwrap().faces().is_some_and(|f| f.points == m.faces.points), "{room}");
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
