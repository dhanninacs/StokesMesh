//! Just enough of the HDF5 file format to write a tree of small groups and plain arrays, which is what a CGNS file is.
//! Written from the published HDF5 File Format Specification, version 1.

pub enum Data {
    None,
    Text(String),
    I32(Vec<i32>, Vec<usize>),
    F32(Vec<f32>),
    F64(Vec<f64>),
}

/// A CGNS node: a group with a name, a label, perhaps an array, and children.
pub struct Node {
    pub name: String,
    pub label: &'static str,
    pub data: Data,
    pub children: Vec<Node>,
}

impl Node {
    pub fn new(name: impl Into<String>, label: &'static str, data: Data) -> Node {
        Node { name: name.into(), label, data, children: vec![] }
    }
    pub fn with(mut self, children: Vec<Node>) -> Node {
        self.children = children;
        self
    }
}

/// Entries that fit in one group: twice this number.
const LEAF: usize = 512;

fn pad(v: &mut Vec<u8>) {
    v.resize(v.len().div_ceil(8) * 8, 0);
}

fn string_type(n: usize) -> Vec<u8> {
    let mut t = vec![0x13, 0, 0, 0];
    t.extend((n as u32).to_le_bytes());
    t
}
fn int_type(size: u32) -> Vec<u8> {
    let mut t = vec![0x10, 8, 0, 0];
    t.extend(size.to_le_bytes());
    t.extend([0, 0]);
    t.extend((size as u16 * 8).to_le_bytes());
    t
}
fn float_type(size: u32) -> Vec<u8> {
    let (sign, exponent_at, exponent, mantissa, bias) = if size == 8 { (63, 52, 11, 52, 1023u32) } else { (31, 23, 8, 23, 127) };
    let mut t = vec![0x11, 0x20, sign, 0];
    t.extend(size.to_le_bytes());
    t.extend([0, 0]);
    t.extend((size as u16 * 8).to_le_bytes());
    t.extend([exponent_at, exponent, 0, mantissa]);
    t.extend(bias.to_le_bytes());
    t
}
fn space(dims: &[usize]) -> Vec<u8> {
    let mut s = vec![1, dims.len() as u8, 0, 0, 0, 0, 0, 0];
    for d in dims {
        s.extend((*d as u64).to_le_bytes());
    }
    s
}
fn attribute(name: &str, kind: Vec<u8>, shape: Vec<u8>, data: &[u8]) -> (u16, Vec<u8>) {
    let mut a = vec![1, 0];
    for n in [name.len() + 1, kind.len(), shape.len()] {
        a.extend((n as u16).to_le_bytes());
    }
    for part in [[name.as_bytes(), &[0]].concat(), kind, shape] {
        a.extend(part);
        pad(&mut a);
    }
    a.extend(data);
    pad(&mut a);
    (0x000c, a)
}
fn fixed(text: &str, n: usize) -> Vec<u8> {
    let mut b = text.as_bytes()[..text.len().min(n - 1)].to_vec();
    b.resize(n, 0);
    b
}

struct File {
    b: Vec<u8>,
}

impl File {
    fn put(&mut self, bytes: &[u8]) -> u64 {
        pad(&mut self.b);
        let at = self.b.len() as u64;
        self.b.extend(bytes);
        at
    }

    fn header(&mut self, messages: Vec<(u16, Vec<u8>)>) -> u64 {
        let mut body = vec![];
        for (kind, data) in &messages {
            body.extend(kind.to_le_bytes());
            body.extend((data.len() as u16).to_le_bytes());
            body.extend([0; 4]);
            body.extend(data);
        }
        let mut h = vec![1, 0];
        h.extend((messages.len() as u16).to_le_bytes());
        h.extend(1u32.to_le_bytes());
        h.extend((body.len() as u32).to_le_bytes());
        h.extend([0; 4]);
        h.extend(body);
        self.put(&h)
    }

    fn array(&mut self, kind: Vec<u8>, dims: &[usize], data: &[u8]) -> u64 {
        let at = self.put(data);
        let mut kind = kind;
        pad(&mut kind);
        let mut layout = vec![3, 1];
        layout.extend(at.to_le_bytes());
        layout.extend((data.len() as u64).to_le_bytes());
        pad(&mut layout);
        self.header(vec![(1, space(dims)), (3, kind), (5, vec![2, 2, 2, 0, 0, 0, 0, 0]), (8, layout)])
    }

    /// A group with links to these objects. Returns its header and what its own links are kept in.
    fn group(&mut self, mut links: Vec<(String, u64)>, attributes: Vec<(u16, Vec<u8>)>) -> Result<(u64, u64, u64), String> {
        if links.len() > 2 * LEAF {
            return Err(format!("More than {} entries in one CGNS group", 2 * LEAF));
        }
        links.sort();
        let mut names = vec![0; 8];
        let mut entries = vec![];
        for (name, at) in &links {
            entries.extend((names.len() as u64).to_le_bytes());
            entries.extend(at.to_le_bytes());
            entries.extend([0; 24]);
            names.extend(name.as_bytes());
            names.push(0);
            pad(&mut names);
        }
        let last = entries.len().checked_sub(40).map_or(0, |i| u64::from_le_bytes(entries[i..i + 8].try_into().unwrap()));
        let segment = self.put(&names);
        let mut heap = b"HEAP\0\0\0\0".to_vec();
        for x in [names.len() as u64, 1, segment] {
            heap.extend(x.to_le_bytes());
        }
        let heap = self.put(&heap);
        let mut leaf = b"SNOD\x01\0".to_vec();
        leaf.extend((links.len() as u16).to_le_bytes());
        leaf.extend(entries);
        leaf.resize(8 + 2 * LEAF * 40, 0);
        let leaf = self.put(&leaf);
        let mut tree = b"TREE\0\0".to_vec();
        tree.extend(u16::from(!links.is_empty()).to_le_bytes());
        tree.extend([0xff; 16]);
        tree.extend(0u64.to_le_bytes());
        tree.extend(leaf.to_le_bytes());
        tree.extend(last.to_le_bytes());
        tree.resize(24 + 8 + 32 * 16, 0);
        let tree = self.put(&tree);
        let mut table = tree.to_le_bytes().to_vec();
        table.extend(heap.to_le_bytes());
        let mut messages = vec![(0x11, table)];
        messages.extend(attributes);
        Ok((self.header(messages), tree, heap))
    }

    fn node(&mut self, n: &Node) -> Result<u64, String> {
        let mut links = vec![];
        for c in &n.children {
            links.push((c.name.clone(), self.node(c)?));
        }
        fn bytes<const N: usize>(v: impl Iterator<Item = [u8; N]>) -> Vec<u8> {
            v.flatten().collect()
        }
        let (kind, data) = match &n.data {
            Data::None => ("MT", None),
            Data::Text(t) => ("C1", Some(self.array(int_type(1), &[t.len()], t.as_bytes()))),
            Data::I32(v, dims) => {
                ("I4", Some(self.array(int_type(4), dims, &bytes(v.iter().map(|x| x.to_le_bytes())))))
            }
            Data::F32(v) => ("R4", Some(self.array(float_type(4), &[v.len()], &bytes(v.iter().map(|x| x.to_le_bytes()))))),
            Data::F64(v) => ("R8", Some(self.array(float_type(8), &[v.len()], &bytes(v.iter().map(|x| x.to_le_bytes()))))),
        };
        links.extend(data.map(|d| (" data".to_string(), d)));
        Ok(self.group(links, attributes(&n.name, n.label, kind))?.0)
    }
}

fn attributes(name: &str, label: &str, kind: &str) -> Vec<(u16, Vec<u8>)> {
    let text = |key: &str, value: &str, n: usize| attribute(key, string_type(n), space(&[]), &fixed(value, n));
    vec![
        text("name", name, 33),
        text("label", label, 33),
        text("type", kind, 3),
        attribute("flags", int_type(4), space(&[1]), &1i32.to_le_bytes()),
    ]
}

/// The bytes of a CGNS file with these nodes at its top.
pub fn cgns(top: &[Node]) -> Result<Vec<u8>, String> {
    let mut f = File { b: vec![0; 96] };
    let mut links = vec![];
    for n in top {
        links.push((n.name.clone(), f.node(n)?));
    }
    links.push((" format".into(), f.array(int_type(1), &[15], &fixed("IEEE_LITTLE_32", 15))));
    links.push((" version".into(), f.array(int_type(1), &[33], &fixed("HDF5 Version 1.8.0", 33))));
    let mut own = attributes("HDF5 MotherNode", "Root Node of HDF5 File", "MT");
    own.pop();
    let (header, tree, heap) = f.group(links, own)?;
    let mut s = b"\x89HDF\r\n\x1a\n".to_vec();
    s.extend([0, 0, 0, 0, 0, 8, 8, 0]);
    s.extend((LEAF as u16).to_le_bytes());
    s.extend(16u16.to_le_bytes());
    s.extend(0u32.to_le_bytes());
    pad(&mut f.b);
    for x in [0, u64::MAX, f.b.len() as u64, u64::MAX, 0, header] {
        s.extend(x.to_le_bytes());
    }
    s.extend(1u32.to_le_bytes());
    s.extend(0u32.to_le_bytes());
    s.extend(tree.to_le_bytes());
    s.extend(heap.to_le_bytes());
    f.b[..s.len()].copy_from_slice(&s);
    Ok(f.b)
}
