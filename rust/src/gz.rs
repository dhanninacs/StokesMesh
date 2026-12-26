//! Files as gzip leaves them, which OpenFOAM writes with `writeCompression on`. RFC 1951 and 1952.

use std::path::Path;

/// A file's bytes, from the file itself or else from the compressed one beside it.
pub fn read(dir: &Path, name: &str) -> Result<Vec<u8>, String> {
    let path = dir.join(name);
    let packed = dir.join(format!("{name}.gz"));
    if !path.exists() && packed.exists() {
        let bytes = std::fs::read(&packed).map_err(|e| format!("Cannot read {}: {e}", packed.display()))?;
        return unpack(&bytes).ok_or_else(|| format!("{} is damaged", packed.display()));
    }
    std::fs::read(&path).map_err(|e| format!("Cannot read {}: {e}", path.display()))
}

pub fn exists(dir: &Path, name: &str) -> bool {
    dir.join(name).exists() || dir.join(format!("{name}.gz")).exists()
}

/// Everything that is in there. None when it is not gzip, ends too early or does not match its own checksum.
pub fn unpack(mut b: &[u8]) -> Option<Vec<u8>> {
    let mut out = vec![];
    // One file may hold several parts, one after the other
    while !b.is_empty() {
        if b.get(..3)? != [0x1f, 0x8b, 8] {
            return None;
        }
        let flags = *b.get(3)?;
        let mut at = 10;
        if flags & 4 != 0 {
            at += 2 + u16::from_le_bytes(b.get(at..at + 2)?.try_into().ok()?) as usize;
        }
        for flag in [8, 16] {
            if flags & flag != 0 {
                at += b.get(at..)?.iter().position(|x| *x == 0)? + 1;
            }
        }
        at += (flags & 2) as usize;
        let mut bits = Bits { b: b.get(at..)?, at: 0, held: 0, n: 0 };
        let from = out.len();
        // The length is that of the last part, without what does not fit in 32 bits. More than 1032 times is not possible
        let size = u32::from_le_bytes(b[b.len() - 4..].try_into().ok()?) as usize;
        out.reserve(size.min(b.len().saturating_mul(1032)));
        while !block(&mut bits, &mut out, from)? {}
        let end = at + bits.at - bits.n as usize / 8;
        let tail = b.get(end..end + 8)?;
        let word = |i: usize| u32::from_le_bytes([tail[i], tail[i + 1], tail[i + 2], tail[i + 3]]);
        if word(4) != (out.len() - from) as u32 || word(0) != checksum(&out[from..]) {
            return None;
        }
        b = &b[end + 8..];
    }
    Some(out)
}

struct Bits<'a> {
    b: &'a [u8],
    at: usize,
    held: u64,
    n: u32,
}

impl Bits<'_> {
    /// Hold as many bits as fit: 56 or more, unless the end is near.
    fn fill(&mut self) {
        if let Some(b) = self.b.get(self.at..self.at + 8) {
            self.held |= u64::from_le_bytes(b.try_into().unwrap()) << self.n;
            let more = (63 - self.n) / 8;
            self.at += more as usize;
            self.n += more * 8;
        } else {
            while self.n <= 56 && self.at < self.b.len() {
                self.held |= (self.b[self.at] as u64) << self.n;
                self.at += 1;
                self.n += 8;
            }
        }
        // What was looked at but not counted
        self.held &= u64::MAX >> (64 - self.n.max(1));
    }

    /// The next bits, which have to be held already.
    fn held(&mut self, n: u32) -> Option<usize> {
        let x = self.held & ((1 << n) - 1);
        self.n = self.n.checked_sub(n)?;
        self.held >>= n;
        Some(x as usize)
    }

    fn take(&mut self, n: u32) -> Option<usize> {
        self.fill();
        self.held(n)
    }
}

const QUICK: u32 = 11;

/// A code of up to 15 bits: the short ones from a table, the rare long ones bit by bit.
struct Codes {
    quick: Vec<u16>,
    count: [u16; 16],
    symbols: Vec<u16>,
}

impl Codes {
    fn new(lengths: &[u8]) -> Option<Codes> {
        let mut count = [0u16; 16];
        lengths.iter().for_each(|l| count[*l as usize] += 1);
        count[0] = 0;
        let (mut first, mut place) = ([0u32; 16], [0u16; 16]);
        for l in 1..16 {
            first[l] = (first[l - 1] + count[l - 1] as u32) << 1;
            place[l] = place[l - 1] + count[l - 1];
            // More codes than there is room for
            if first[l] + count[l] as u32 > 1 << l {
                return None;
            }
        }
        let mut symbols = vec![0; lengths.len()];
        let mut quick = vec![0; 1 << QUICK];
        for (s, l) in lengths.iter().enumerate().filter(|x| *x.1 > 0) {
            let l = *l as usize;
            symbols[place[l] as usize] = s as u16;
            place[l] += 1;
            if l as u32 <= QUICK {
                let code = (first[l] << (32 - l)).reverse_bits() as usize;
                (code..1 << QUICK).step_by(1 << l).for_each(|i| quick[i] = (s as u16) << 4 | l as u16);
            }
            first[l] += 1;
        }
        Some(Codes { quick, count, symbols })
    }

    fn next(&self, bits: &mut Bits) -> Option<usize> {
        let x = self.quick[(bits.held & ((1 << QUICK) - 1)) as usize];
        if x != 0 {
            bits.held(x as u32 & 15)?;
            return Some((x >> 4) as usize);
        }
        let (mut code, mut first, mut place) = (0i32, 0i32, 0i32);
        for l in 1..16 {
            code |= bits.held(1)? as i32;
            let count = self.count[l] as i32;
            if code - count < first {
                return Some(self.symbols[(place + code - first) as usize] as usize);
            }
            place += count;
            first = (first + count) << 1;
            code <<= 1;
        }
        None
    }
}

const LENGTH: [(u16, u8); 29] = [
    (3, 0), (4, 0), (5, 0), (6, 0), (7, 0), (8, 0), (9, 0), (10, 0), (11, 1), (13, 1), (15, 1), (17, 1), (19, 2), (23, 2), (27, 2),
    (31, 2), (35, 3), (43, 3), (51, 3), (59, 3), (67, 4), (83, 4), (99, 4), (115, 4), (131, 5), (163, 5), (195, 5), (227, 5), (258, 0),
];
const BACK: [(u16, u8); 30] = [
    (1, 0), (2, 0), (3, 0), (4, 0), (5, 1), (7, 1), (9, 2), (13, 2), (17, 3), (25, 3), (33, 4), (49, 4), (65, 5), (97, 5), (129, 6),
    (193, 6), (257, 7), (385, 7), (513, 8), (769, 8), (1025, 9), (1537, 9), (2049, 10), (3073, 10), (4097, 11), (6145, 11),
    (8193, 12), (12289, 12), (16385, 13), (24577, 13),
];

/// One block; true when it was the last. `from` is where this part of the file starts, before which nothing may be copied.
fn block(bits: &mut Bits, out: &mut Vec<u8>, from: usize) -> Option<bool> {
    let last = bits.take(1)? == 1;
    let (lengths, backs) = match bits.take(2)? {
        0 => {
            bits.held(bits.n % 8)?;
            let (n, not) = (bits.take(16)?, bits.take(16)?);
            if n != !not & 0xffff {
                return None;
            }
            let start = bits.at - bits.n as usize / 8;
            out.extend(bits.b.get(start..start + n)?);
            (bits.at, bits.held, bits.n) = (start + n, 0, 0);
            return Some(last);
        }
        1 => {
            let mut l = [8; 288];
            l[144..256].fill(9);
            l[256..280].fill(7);
            (Codes::new(&l)?, Codes::new(&[5; 30])?)
        }
        2 => {
            let (n, m, k) = (bits.take(5)? + 257, bits.take(5)? + 1, bits.take(4)? + 4);
            let mut l = [0; 19];
            for i in [16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15].into_iter().take(k) {
                l[i] = bits.take(3)? as u8;
            }
            let codes = Codes::new(&l)?;
            let mut l: Vec<u8> = Vec::with_capacity(320);
            while l.len() < n + m {
                bits.fill();
                let (value, times) = match codes.next(bits)? {
                    16 => (*l.last()?, 3 + bits.held(2)?),
                    17 => (0, 3 + bits.held(3)?),
                    18 => (0, 11 + bits.held(7)?),
                    x => (x as u8, 1),
                };
                l.extend(std::iter::repeat_n(value, times));
            }
            if l.len() > n + m {
                return None;
            }
            (Codes::new(&l[..n])?, Codes::new(&l[n..])?)
        }
        _ => return None,
    };
    loop {
        // Enough for a length and a distance with all that belongs to them: 15 + 5 + 15 + 13 bits
        bits.fill();
        match lengths.next(bits)? {
            x @ 0..256 => out.push(x as u8),
            256 => return Some(last),
            x => {
                let (n, more) = *LENGTH.get(x - 257)?;
                let n = n as usize + bits.held(more as u32)?;
                let (d, more) = *BACK.get(backs.next(bits)?)?;
                let d = d as usize + bits.held(more as u32)?;
                let start = (out.len() - from).checked_sub(d)? + from;
                if d >= n {
                    out.extend_from_within(start..start + n);
                } else {
                    (start..start + n).for_each(|i| out.push(out[i]));
                }
            }
        }
    }
}

/// CRC-32, eight bytes at a time.
fn checksum(b: &[u8]) -> u32 {
    let mut t = [[0u32; 256]; 8];
    for i in 0..256 {
        t[0][i] = (0..8).fold(i as u32, |c, _| c >> 1 ^ if c & 1 == 1 { 0xedb8_8320 } else { 0 });
    }
    for k in 1..8 {
        for i in 0..256 {
            t[k][i] = t[k - 1][i] >> 8 ^ t[0][t[k - 1][i] as usize & 255];
        }
    }
    let mut c = !0u32;
    let mut eights = b.chunks_exact(8);
    for e in &mut eights {
        let x = u64::from_le_bytes(e.try_into().unwrap()) ^ c as u64;
        c = (0..8).fold(0, |s, k| s ^ t[7 - k][(x >> (8 * k)) as usize & 255]);
    }
    !eights.remainder().iter().fold(c, |c, x| c >> 8 ^ t[0][(c as u8 ^ x) as usize])
}

#[cfg(test)]
mod tests {
    use super::*;

    fn stored(text: &[u8]) -> Vec<u8> {
        let mut b = vec![0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 3];
        for (i, part) in text.chunks(65535).enumerate() {
            b.push(((i + 1) * 65535 >= text.len()) as u8);
            b.extend((part.len() as u16).to_le_bytes());
            b.extend((!(part.len() as u16)).to_le_bytes());
            b.extend(part);
        }
        b.extend(checksum(text).to_le_bytes());
        b.extend((text.len() as u32).to_le_bytes());
        b
    }

    #[test]
    fn the_checksum_is_the_known_one() {
        assert_eq!(checksum(b"123456789"), 0xcbf4_3926);
    }

    /// Made with Python's gzip: a short text, with the codes everyone knows, and a longer one with codes of its own.
    #[test]
    #[rustfmt::skip]
    fn codes() {
        let known = [
        31, 139, 8, 0, 0, 0, 0, 0, 2, 255, 43, 46, 201, 207, 78, 45, 206, 77, 45, 206, 80, 40, 38, 196, 4, 0, 208, 233,
        132, 25, 44, 0, 0, 0,
        ];
        assert!(unpack(&known).unwrap() == b"stokesmesh ".repeat(4));
        let own = [
        31, 139, 8, 0, 0, 0, 0, 0, 2, 255, 29, 146, 75, 14, 3, 49, 8, 67, 247, 61, 133, 151, 237, 46, 252, 66, 184, 255,
        197, 106, 163, 106, 36, 166, 153, 224, 135, 205, 247, 128, 191, 223, 231, 59, 54, 48, 24, 171, 23, 15, 9, 103, 213,
        213, 24, 4, 171, 219, 23, 118, 145, 44, 107, 10, 94, 40, 149, 150, 136, 139, 203, 50, 35, 144, 131, 102, 25, 229,
        184, 137, 199, 210, 219, 240, 12, 195, 210, 230, 192, 142, 30, 189, 28, 138, 57, 229, 164, 231, 15, 150, 201, 119,
        81, 100, 83, 135, 135, 18, 125, 151, 162, 195, 71, 178, 253, 40, 75, 93, 147, 112, 31, 2, 150, 144, 196, 230, 1,
        127, 188, 35, 241, 74, 71, 56, 187, 73, 62, 175, 145, 143, 50, 2, 136, 119, 144, 4, 112, 1, 248, 12, 50, 13, 190,
        0, 198, 129, 31, 59, 138, 192, 162, 81, 62, 112, 17, 80, 162, 56, 185, 11, 96, 186, 112, 93, 179, 11, 109, 18, 242,
        196, 5, 240, 44, 208, 186, 34, 128, 14, 71, 171, 153, 0, 110, 113, 126, 201, 8, 160, 250, 96, 8, 16, 2, 72, 2, 143,
        240, 4, 144, 135, 0, 77, 110, 97, 58, 29, 48, 14, 33, 125, 79, 206, 216, 140, 64, 0, 118, 41, 158, 15, 177, 0, 116,
        158, 137, 133, 244, 3, 49, 188, 32, 245, 113, 71, 94, 182, 122, 251, 141, 161, 232, 108, 72, 189, 239, 129, 156,
        202, 179, 113, 50, 42, 122, 152, 182, 129, 62, 18, 55, 210, 55, 210, 198, 107, 54, 137, 13, 245, 98, 74, 78, 109,
        172, 5, 198, 153, 181, 185, 210, 225, 43, 169, 77, 150, 254, 243, 48, 5, 176, 232, 69, 167, 5, 16, 252, 156, 115,
        165, 244, 135, 127, 22, 199, 169, 179, 201, 14, 87, 132, 70, 219, 38, 75, 125, 157, 238, 202, 29, 234, 179, 89,
        237, 214, 57, 245, 41, 83, 187, 119, 89, 160, 235, 85, 27, 44, 13, 62, 252, 106, 199, 127, 52, 128, 17, 214, 46,
        223, 17, 123, 160, 118, 253, 184, 98, 165, 206, 243, 251, 252, 1, 66, 199, 234, 119, 233, 2, 0, 0,
        ];
        let text: String = (0..60).map(|i| format!("({} {} {i})\n", i * 7919 % 1000, i * i % 977)).collect();
        assert!(unpack(&own).unwrap() == text.as_bytes());
        // Damage may not stop the program, wherever it is
        for i in 0..own.len() {
            let mut bad = own;
            bad[i] ^= 0x55;
            let _ = unpack(&bad);
            assert!(unpack(&own[..i]).is_none() || i == 0);
        }
    }

    #[test]
    fn parts_and_damage() {
        let text: Vec<u8> = (0..200_000u32).map(|i| (i * i >> 7) as u8).collect();
        let one = stored(&text);
        assert!(unpack(&one).unwrap() == text);
        let both = unpack(&[one.clone(), stored(b"more")].concat()).unwrap();
        assert!(both.len() == text.len() + 4 && both.ends_with(b"more"));
        assert!(unpack(&one[..one.len() - 9]).is_none() && unpack(b"FoamFile").is_none());
        let mut bad = one;
        bad[5000] ^= 1;
        assert!(unpack(&bad).is_none());
    }
}
