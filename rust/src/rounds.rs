//! What to do with a mesh that is done: keep it, or try again to get its worst cells better, as often as it helps.

use crate::improve::{self, whole, Limits};
use crate::mesh::{Mesh, Patch, Result};
use crate::quality::{self, Target};
use std::io::{BufRead, IsTerminal, Write};
use std::sync::mpsc::{channel, Receiver};
use std::time::{Duration, Instant};

/// Who decides whether to go on.
pub enum Until {
    /// The person at the terminal.
    Asked,
    /// Nobody: at most so many rounds.
    Tries(usize),
}

/// Nobody may be there: the mesh is kept then, so that a script goes on.
const PATIENCE: Duration = Duration::from_secs(60);

/// Whether there is a person to ask. Programs, logs and `STOKESMESH_ASK=no` never see a question.
pub fn someone_there() -> bool {
    std::env::var("STOKESMESH_ASK").map_or(true, |v| v != "no") && std::io::stdin().is_terminal() && std::io::stdout().is_terminal()
}

pub fn missed(targets: &[Target]) -> usize {
    targets.iter().map(|t| t.missed).sum()
}

/// What checkMesh fails first, then all that misses a target.
fn standing(targets: &[Target]) -> (usize, usize) {
    let skewed = targets.iter().filter(|t| t.name == "skewness").map(|t| t.missed).sum::<usize>();
    let turned = targets.iter().any(|t| t.least && t.worst <= 0.0) as usize;
    (skewed + turned, missed(targets))
}

#[derive(Clone, Copy, PartialEq, Debug)]
enum Answer {
    Keep,
    Improve,
    Back,
    Where,
}

fn understood(line: &str) -> Option<Answer> {
    match line.trim().to_lowercase().as_str() {
        "" | "k" | "keep" | "y" | "yes" => Some(Answer::Keep),
        "i" | "improve" => Some(Answer::Improve),
        "b" | "back" => Some(Answer::Back),
        "w" | "where" => Some(Answer::Where),
        _ => None,
    }
}

pub struct Person {
    lines: Receiver<String>,
}

impl Person {
    pub fn new() -> Person {
        let (send, lines) = channel();
        std::thread::spawn(move || {
            for line in std::io::stdin().lock().lines().map_while(|l| l.ok()) {
                if send.send(line).is_err() {
                    break;
                }
            }
        });
        Person { lines }
    }

    fn answer(&self, back: bool) -> Answer {
        loop {
            print!("\nKeep this mesh? [Enter] keep it, [i] improve it, [w] where the worst places are{}: ", if back { ", [b] back to the mesh before" } else { "" });
            let _ = std::io::stdout().flush();
            let Ok(line) = self.lines.recv_timeout(PATIENCE) else {
                println!("\nNo answer: the mesh is kept as it is");
                return Answer::Keep;
            };
            match understood(&line) {
                Some(Answer::Back) if !back => {}
                Some(a) => return a,
                None => {}
            }
        }
    }

    /// The first question, before anything is read. False: keep the mesh.
    pub fn wants_more(&self, tell: impl Fn() -> Result<String>) -> Result<bool> {
        loop {
            match self.answer(false) {
                Answer::Where => print!("{}", tell()?),
                a => return Ok(a == Answer::Improve),
            }
        }
    }
}

/// The ways to better a mesh, the quickest first.
const WAYS: [&str; 3] = ["the worst places", "the whole mesh", "the smallest cells"];

/// `free`: cells may go into a neighbour. Named sets of cells or faces would not fit the new cells.
fn attempt(way: usize, mesh: &Mesh, limits: Limits, held: &(impl Fn(&Patch) -> bool + Sync), free: bool) -> Option<Mesh> {
    let mend = |m: &Mesh| if free { improve::repair(m, limits, 20, held).mesh } else { improve::improve(m, limits, 20, held).mesh };
    match way {
        0 => Some(mend(mesh)),
        1 => {
            let weights = whole::Weights { angle: 1.0, skewness: 1.0, bent: 1.0, ratio: 1.0 };
            Some(mend(&whole::settle(mesh, &whole::Wish { weights, limits, rounds: 3, walls_too: false }).0))
        }
        // Edges on a held patch would go as well
        _ if !free || mesh.patches.iter().any(held) => None,
        _ => improve::small::take_out(mesh, 0.1, limits, false).ok().map(|x| mend(&x.0)),
    }
}

/// The better mesh, if there is one. The mesh only ever changes for a better one.
pub fn go_on(first: &Mesh, limits: Limits, held: impl Fn(&Patch) -> bool + Sync, until: Until, person: Option<&Person>, round_time: Duration) -> Option<Mesh> {
    let free = first.cell_zones.is_empty() && first.face_zones.is_empty();
    let mut best: Option<(Mesh, Vec<Target>)> = None;
    let mut now = quality::asked(first);
    let mut way = 0;
    let mut round = 0;
    while missed(&now) > 0 {
        let start = Instant::now();
        let from = best.as_ref().map_or(first, |b| &b.0);
        let (mut found, mut stopped) = (None, false);
        while way < WAYS.len() && found.is_none() {
            println!("Improving {} ...", WAYS[way]);
            let _ = std::io::stdout().flush();
            improve::stop_after(Some(round_time));
            found = attempt(way, from, limits, &held, free).map(|m| (quality::asked(&m), m)).filter(|x| standing(&x.0) < standing(&now));
            stopped = improve::late();
            improve::stop_after(None);
            if found.is_none() {
                way += 1;
            }
        }
        let Some((targets, mesh)) = found else {
            println!("Moving points does not get it better than this. What helps now is in: stokesmesh advise");
            break;
        };
        let why = if stopped { ", stopped by --minutes: there may be more to gain" } else { "" };
        println!("{} cells, {:.0} s{why}", mesh.n_cells(), start.elapsed().as_secs_f64());
        print!("{}", quality::against(&targets));
        now = targets.clone();
        let before = best.replace((mesh, targets));
        round += 1;
        match (&until, person) {
            (Until::Asked, Some(person)) => loop {
                if missed(&now) == 0 {
                    println!("Nothing misses a target any more");
                    break;
                }
                match person.answer(true) {
                    Answer::Keep => return best.map(|b| b.0),
                    Answer::Improve => break,
                    Answer::Where => print!("{}", crate::guide::advise(&best.as_ref().unwrap().0, false)),
                    Answer::Back => {
                        println!("Back to the mesh before");
                        return before.map(|b| b.0);
                    }
                }
            },
            (Until::Tries(most), _) if round >= *most => break,
            _ => {}
        }
    }
    best.map(|b| b.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn answers() {
        assert_eq!(understood("\r\n"), Some(Answer::Keep));
        assert_eq!(understood(" I "), Some(Answer::Improve));
        assert_eq!(understood("back"), Some(Answer::Back));
        assert_eq!(understood("what"), None);
    }
}
