//! Three numbers and what is done with them.

pub type V3 = [f64; 3];

pub fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
pub fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
pub fn mul(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
pub fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
pub fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
pub fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}
pub fn unit(a: V3) -> V3 {
    mul(a, 1.0 / norm(a).max(1e-300))
}
pub fn dist(a: V3, b: V3) -> f64 {
    norm(sub(a, b))
}
pub fn mean(points: impl IntoIterator<Item = V3>) -> V3 {
    let (mut s, mut n) = ([0.0; 3], 0.0);
    for p in points {
        s = add(s, p);
        n += 1.0;
    }
    mul(s, 1.0 / f64::max(n, 1.0))
}
/// Turn a point about an axis through the origin, in radians.
pub fn turn(p: V3, axis: V3, angle: f64) -> V3 {
    let (k, (s, c)) = (unit(axis), angle.sin_cos());
    add(add(mul(p, c), mul(cross(k, p), s)), mul(k, dot(k, p) * (1.0 - c)))
}
