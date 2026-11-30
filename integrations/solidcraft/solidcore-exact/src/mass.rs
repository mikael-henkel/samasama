//! Exact mass properties of a body whose faces are planes and whose edges are straight: the
//! volume, centroid and centroidal moments of the polyhedron through its vertices, each computed
//! as an exact rational and rounded once to the nearest `f64`; the boundary area to within its
//! last bit, and correctly rounded where that can be told (almost always).
//!
//! Every `f64` is a dyadic rational `m·2^e`, so after one common scale `2^E` every vertex is an
//! integer point. Each face is fanned from its first vertex; each fan triangle `(a, b, c)` and the
//! origin bound a tetrahedron whose volume and moments are polynomials in the coordinates with
//! the denominators 6, 24 and 120 (the divergence theorem), so the sums over the body are exact
//! integers over known powers of two. The fan triangles close into one surface (each spoke is
//! crossed both ways), so the result does not depend on the origin, and where every face's
//! vertices are coplanar it is the polyhedron's own volume, whatever the kernel's integrator would
//! estimate ([`ExactMass::planar`] says so, exactly).
//!
//! What it measures is the polyhedron the record's vertices span. A face whose rounded vertices
//! are not exactly coplanar (a rotated body: its corners rounded apart by an ulp) has no one
//! polyhedron through them; such a face is closed by its fan from its first vertex in the
//! record's canonical order, which is deterministic, and another closing would differ from it
//! by the volume between the two, of the order of the vertices' own rounding.
// Point pools are indexed by indices this module made; coordinate loops run over 0..3.
#![allow(clippy::indexing_slicing, clippy::needless_range_loop)]

use solidcore_record::brep::{Brep, Curve, Loop, Shell, Surface};

use crate::int::{Int, Nat, ratio_to_f64};
use crate::wide::Wide;

/// Mass properties at unit density, each rounded once from its exact value.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ExactMass {
    /// The material's volume, correctly rounded.
    pub volume: f64,
    /// The area of the faces between material and void, within one unit in the last place.
    pub area: f64,
    /// Whether `area` is the correctly rounded area too (it was told apart from the halfway
    /// points around it).
    pub area_correctly_rounded: bool,
    /// The centre of mass, each coordinate correctly rounded.
    pub centroid: [f64; 3],
    /// Ixx, Iyy, Izz about axes through the centroid parallel to the world axes, correctly
    /// rounded: ∫(y²+z²), ∫(z²+x²), ∫(x²+y²) dV.
    pub moments: [f64; 3],
    /// ∫yz, ∫zx, ∫xy dV about the centroid, correctly rounded.
    pub products: [f64; 3],
    /// Whether every face's vertices are exactly coplanar: then the numbers are those of the
    /// polyhedron itself; otherwise of its closing by fans (module docs).
    pub planar: bool,
    /// The integer width the exact sums took, in bits.
    pub width_bits: u32,
}

impl ExactMass {
    /// The inertia tensor about the centroid (row-major): the moments on the diagonal, the
    /// negated products off it, as the kernel gives it.
    #[must_use]
    pub fn inertia_tensor(&self) -> [[f64; 3]; 3] {
        let (i, p) = (self.moments, self.products);
        [
            [i[0], -p[2], -p[1]],
            [-p[2], i[1], -p[0]],
            [-p[1], -p[0], i[2]],
        ]
    }
}

/// Why a body is not measured exactly here.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Refusal {
    /// A face whose surface is not a plane.
    NotPlanar {
        /// The face's index.
        face: usize,
    },
    /// An edge whose curve is not a line or polyline.
    NotStraight {
        /// The edge's index.
        edge: usize,
    },
    /// A shell that is not the boundary between one material region and void: a sheet, a
    /// partition between two materials, a wire or a point.
    Topology(&'static str),
    /// An index the record does not hold.
    BadIndex,
    /// Coordinates too far apart in scale for the integer widths here (a non-finite one too).
    Range,
    /// The exact volume is not positive.
    NotPositive,
}

/// A scaled point: the exact vertex times `2^E`, less the translation, as integers.
type P = [i128; 3];

/// The faces of the measured shells, each as its loops of point indices with the sign of its
/// outward orientation.
struct Faces {
    /// `(sign, loops)`: `sign` is +1 where the loops run counter-clockwise about the outward
    /// normal.
    faces: Vec<(bool, Vec<Vec<u32>>)>,
}

/// The exact mass properties of `b` ([`ExactMass`]).
///
/// # Errors
///
/// [`Refusal`]: a face that is not planar, an edge that is not straight, a shell that is not
/// the boundary between one material region and void, coordinates out of range, a volume that
/// is not positive.
pub fn exact_mass_properties(b: &Brep) -> Result<ExactMass, Refusal> {
    let (points, faces) = collect(b)?;
    let scaled = Scaled::new(&points)?;
    let tri = triangles(&faces);
    let lt = u64::from(64 - (tri.len() as u64 + 1).leading_zeros());
    let need = (5 * scaled.bits + 12 + lt).max(4 * scaled.bits + 12 + 2 * lt) + 2;
    macro_rules! dispatch {
        ($($n:literal),*) => {
            $(if need <= 64 * $n { return integrate::<$n>(&scaled, &faces, &tri); })*
        };
    }
    dispatch!(3, 4, 5, 6, 8, 10, 12, 16, 20, 24, 32);
    Err(Refusal::Range)
}

/// The vertex coordinates and the loops of the faces bounding material.
fn collect(b: &Brep) -> Result<(Vec<[f64; 3]>, Faces), Refusal> {
    let mut points: Vec<[f64; 3]> = b.vertices.iter().map(|v| v.point).collect();
    // Interior points of polyline edges, by edge: indices into `points`, in increasing t.
    let mut interior: Vec<Vec<u32>> = vec![Vec::new(); b.edges.len()];
    for (i, e) in b.edges.iter().enumerate() {
        if e.uses.is_empty() {
            continue;
        }
        match (&e.curve, &e.nurbs) {
            (Curve::Line { .. }, None) => {}
            (Curve::Polyline { points: pts }, None) => {
                for (t, p) in pts.iter().enumerate() {
                    let t = t as f64;
                    if t > e.interval[0] && t < e.interval[1] {
                        interior[i].push(points.len() as u32);
                        points.push(*p);
                    }
                }
            }
            _ => return Err(Refusal::NotStraight { edge: i }),
        }
    }
    let mut faces = Vec::new();
    for (si, shell) in b.shells.iter().enumerate() {
        let Shell::Faces { faces: used, .. } = shell else {
            continue;
        };
        let mut material = 0;
        let mut other = 0;
        for (ri, r) in b.regions.iter().enumerate() {
            if r.shells.contains(&(si as u32)) {
                if ri > 0 && !r.void {
                    material += 1;
                } else {
                    other += 1;
                }
            }
        }
        match (material, other) {
            (1, 1) => {}
            (2, 0) => return Err(Refusal::Topology("a partition between two materials")),
            _ => return Err(Refusal::Topology("a sheet or open shell")),
        }
        for of in used {
            let fi = of.face as usize;
            let f = b.faces.get(fi).ok_or(Refusal::BadIndex)?;
            match (&f.surface, &f.nurbs) {
                (Surface::Plane { .. } | Surface::PlaneThrough { .. }, None) => {}
                _ => return Err(Refusal::NotPlanar { face: fi }),
            }
            let mut loops = Vec::new();
            for l in &f.loops {
                let Loop::Edges { edges } = l else { continue };
                let mut seq = Vec::new();
                for oe in edges {
                    let ei = oe.edge as usize;
                    let e = b.edges.get(ei).ok_or(Refusal::BadIndex)?;
                    let [v0, v1] = e.vertices;
                    if v0 as usize >= b.vertices.len() || v1 as usize >= b.vertices.len() {
                        return Err(Refusal::BadIndex);
                    }
                    if oe.forward {
                        seq.push(v0);
                        seq.extend(interior[ei].iter().copied());
                    } else {
                        seq.push(v1);
                        seq.extend(interior[ei].iter().rev().copied());
                    }
                }
                loops.push(seq);
            }
            faces.push((of.forward, loops));
        }
    }
    if faces.is_empty() {
        return Err(Refusal::Topology("no shell bounds material"));
    }
    Ok((points, Faces { faces }))
}

/// `x = m·2^e` with `m` odd (`None` for zero; `Err` for a value that is not finite).
fn dyadic(x: f64) -> Result<Option<(bool, u64, i64)>, Refusal> {
    if !x.is_finite() {
        return Err(Refusal::Range);
    }
    if x == 0.0 {
        return Ok(None);
    }
    let bits = x.to_bits();
    let exp = ((bits >> 52) & 0x7ff) as i64;
    let frac = bits & ((1u64 << 52) - 1);
    let (m, e) = if exp == 0 {
        (frac, -1074)
    } else {
        (frac | (1u64 << 52), exp - 1075)
    };
    let tz = m.trailing_zeros();
    Ok(Some((x < 0.0, m >> tz, e + i64::from(tz))))
}

/// Every point times `2^scale`, less `shift`, as integers of at most `bits` bits.
struct Scaled {
    points: Vec<P>,
    scale: i64,
    shift: P,
    bits: u64,
}

impl Scaled {
    fn new(points: &[[f64; 3]]) -> Result<Scaled, Refusal> {
        let mut scale = i64::MIN;
        for p in points {
            for &x in p {
                if let Some((_, _, e)) = dyadic(x)? {
                    scale = scale.max(-e);
                }
            }
        }
        if scale == i64::MIN {
            return Err(Refusal::NotPositive);
        }
        let mut raw = Vec::with_capacity(points.len());
        for p in points {
            let mut q = [0i128; 3];
            for (k, &x) in p.iter().enumerate() {
                if let Some((neg, m, e)) = dyadic(x)? {
                    let sh = e + scale;
                    if sh > 74 {
                        return Err(Refusal::Range);
                    }
                    let v = i128::from(m) << sh;
                    q[k] = if neg { -v } else { v };
                }
            }
            raw.push(q);
        }
        let mut shift = [0i128; 3];
        for (k, s) in shift.iter_mut().enumerate() {
            let lo = raw.iter().map(|q| q[k]).min().unwrap_or(0);
            let hi = raw.iter().map(|q| q[k]).max().unwrap_or(0);
            *s = lo / 2 + hi / 2;
        }
        let mut bits = 0;
        for q in &mut raw {
            for (x, s) in q.iter_mut().zip(shift) {
                *x -= s;
                bits = bits.max(128 - u64::from(x.unsigned_abs().leading_zeros()));
            }
        }
        if bits > 125 {
            return Err(Refusal::Range);
        }
        Ok(Scaled {
            points: raw,
            scale,
            shift,
            bits,
        })
    }
}

/// The fan triangles of every face, with the face's orientation.
fn triangles(faces: &Faces) -> Vec<(u32, u32, u32, bool)> {
    let mut out = Vec::new();
    for (forward, loops) in &faces.faces {
        let Some(&p0) = loops.first().and_then(|l| l.first()) else {
            continue;
        };
        for l in loops {
            for (i, &a) in l.iter().enumerate() {
                let b = l[(i + 1) % l.len()];
                if a != p0 && b != p0 && a != b {
                    out.push((p0, a, b, *forward));
                }
            }
        }
    }
    out
}

/// The coordinate pairs of the second moments: xx, yy, zz, then yz, zx, xy.
const PAIRS: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (1, 2), (2, 0), (0, 1)];

fn w<const N: usize>(v: i128) -> Wide<N> {
    Wide::from_i128(v)
}

/// The exact sums at width `N`, then each property's one rounding.
fn integrate<const N: usize>(
    s: &Scaled,
    faces: &Faces,
    tri: &[(u32, u32, u32, bool)],
) -> Result<ExactMass, Refusal> {
    let pts = &s.points;
    let mut v6 = Wide::<N>::ZERO;
    let mut a = [Wide::<N>::ZERO; 3];
    let mut q = [Wide::<N>::ZERO; 6];
    for &(i0, i1, i2, forward) in tri {
        let (p, r, t) = (pts[i0 as usize], pts[i1 as usize], pts[i2 as usize]);
        // det(p, r, t) = p · (r × t); each 2x2 minor fits an i128 product of two
        // 125-bit values only as a Wide.
        let minor =
            |i: usize, j: usize| w::<N>(r[i]).mul(&w(t[j])).sub(&w::<N>(r[j]).mul(&w(t[i])));
        let mut d = w::<N>(p[0])
            .mul(&minor(1, 2))
            .add(&w::<N>(p[1]).mul(&minor(2, 0)))
            .add(&w::<N>(p[2]).mul(&minor(0, 1)));
        if !forward {
            d = d.neg();
        }
        v6 = v6.add(&d);
        let sum = [p[0] + r[0] + t[0], p[1] + r[1] + t[1], p[2] + r[2] + t[2]];
        for k in 0..3 {
            a[k] = a[k].add(&d.mul(&w(sum[k])));
        }
        for (k, &(i, j)) in PAIRS.iter().enumerate() {
            let quad = w::<N>(p[i])
                .mul(&w(p[j]))
                .add(&w::<N>(r[i]).mul(&w(r[j])))
                .add(&w::<N>(t[i]).mul(&w(t[j])))
                .add(&w::<N>(sum[i]).mul(&w(sum[j])));
            q[k] = q[k].add(&d.mul(&quad));
        }
    }
    let v6 = v6.to_int();
    if v6.is_zero() || v6.negative {
        return Err(Refusal::NotPositive);
    }
    let a: Vec<Int> = a.iter().map(Wide::to_int).collect();
    let q: Vec<Int> = q.iter().map(Wide::to_int).collect();
    let e = s.scale;
    let rnd =
        |num: &Int, den: &Nat, scale: i64| ratio_to_f64(num, den, scale).ok_or(Refusal::Range);
    let zero_ok = |num: &Int, den: &Nat, scale: i64| {
        if num.is_zero() {
            Ok(0.0)
        } else {
            rnd(num, den, scale)
        }
    };

    // V = v6 / (6·2^{3E})
    let volume = rnd(&v6, &Nat::from_limbs(&[6]), 3 * e)?;
    // c = shift/2^E + a / (4·v6·2^E) = (a + 4·shift·v6) / (4·v6·2^E)
    let v6n = v6.magnitude.clone();
    let den_c = v6n.mul_small(4);
    let mut centroid = [0.0; 3];
    for k in 0..3 {
        let num = a[k].add(&Int::from_i128(s.shift[k]).mul(&v6).mul_small(4));
        centroid[k] = zero_ok(&num, &den_c, e)?;
    }
    // Centroidal second moments: (4·q·v6 − 5·a_i·a_j) / (480·v6·2^{5E}).
    let den_m = v6n.mul_small(480);
    let central: Vec<Int> = PAIRS
        .iter()
        .enumerate()
        .map(|(k, &(i, j))| {
            q[k].mul(&v6)
                .mul_small(4)
                .sub(&a[i].mul(&a[j]).mul_small(5))
        })
        .collect();
    let mut moments = [0.0; 3];
    for (k, m) in moments.iter_mut().enumerate() {
        let num = central[(k + 1) % 3].add(&central[(k + 2) % 3]);
        *m = zero_ok(&num, &den_m, 5 * e)?;
    }
    let mut products = [0.0; 3];
    for (k, p) in products.iter_mut().enumerate() {
        *p = zero_ok(&central[3 + k], &den_m, 5 * e)?;
    }
    let (area, area_correctly_rounded, planar) = area::<N>(pts, faces, e)?;
    Ok(ExactMass {
        volume,
        area,
        area_correctly_rounded,
        centroid,
        moments,
        products,
        planar,
        width_bits: 64 * N as u32,
    })
}

/// `floor(sqrt(m))`.
fn isqrt_u128(m: u128) -> u128 {
    if m == 0 {
        return 0;
    }
    let mut r = ((m as f64).sqrt() as u128).max(1);
    for _ in 0..3 {
        r = (r + m / r) / 2;
    }
    while r.checked_mul(r).is_none_or(|x| x > m) {
        r -= 1;
    }
    while (r + 1).checked_mul(r + 1).is_some_and(|x| x <= m) {
        r += 1;
    }
    r
}

/// The boundary area `Σ |A_f| / 2^{2E+1}`, `A_f` a face's exact vector area: bounds on each
/// square root to 62 bits, summed exactly, rounded both ways; where those differ, again at 256
/// bits; the lower bound's rounding is within one unit in the last place in any case. With it,
/// whether every face is planar: each vertex square to its face's vector area.
fn area<const N: usize>(pts: &[P], faces: &Faces, e: i64) -> Result<(f64, bool, bool), Refusal> {
    let mut norms = Vec::with_capacity(faces.faces.len());
    let mut planar = true;
    for (_, loops) in &faces.faces {
        let Some(&p0) = loops.first().and_then(|l| l.first()) else {
            continue;
        };
        let o = pts[p0 as usize];
        let mut v = [Wide::<N>::ZERO; 3];
        for l in loops {
            for (i, &ia) in l.iter().enumerate() {
                let ib = l[(i + 1) % l.len()];
                let (pa, pb) = (pts[ia as usize], pts[ib as usize]);
                let r = [pa[0] - o[0], pa[1] - o[1], pa[2] - o[2]];
                let t = [pb[0] - o[0], pb[1] - o[1], pb[2] - o[2]];
                for k in 0..3 {
                    let (i, j) = ((k + 1) % 3, (k + 2) % 3);
                    v[k] = v[k].add(&w::<N>(r[i]).mul(&w(t[j])).sub(&w::<N>(r[j]).mul(&w(t[i]))));
                }
            }
        }
        let n = v[0].mul(&v[0]).add(&v[1].mul(&v[1])).add(&v[2].mul(&v[2]));
        if planar {
            planar = loops.iter().flatten().all(|&i| {
                let p = pts[i as usize];
                let r = [p[0] - o[0], p[1] - o[1], p[2] - o[2]];
                v[0].mul(&w(r[0]))
                    .add(&v[1].mul(&w(r[1])))
                    .add(&v[2].mul(&w(r[2])))
                    == Wide::ZERO
            });
        }
        norms.push(n.to_int().magnitude);
    }
    let bound = |extra: u64| -> Result<(f64, f64), Refusal> {
        // sqrt(n) in [s·2^k, (s + exact?0:1)·2^k], over a common power of two.
        let mut terms = Vec::with_capacity(norms.len());
        for n in &norms {
            if n.is_zero() {
                continue;
            }
            let k = (n.bits() as i64 - 2 * extra as i64).div_euclid(2);
            let (m, dropped) = if k >= 0 {
                (n.shr(2 * k as u64), n.any_below(2 * k as u64))
            } else {
                (n.shl((-2 * k) as u64), false)
            };
            let s = if m.bits() <= 127 {
                Nat::from_u128(isqrt_u128(m.low_u128()))
            } else {
                m.isqrt()
            };
            let exact = !dropped && s.mul(&s) == m;
            terms.push((s, k, exact));
        }
        let kmin = terms.iter().map(|t| t.1).min().unwrap_or(0);
        let (mut lo, mut hi) = (Nat::zero(), Nat::zero());
        for (s, k, exact) in &terms {
            let sh = (k - kmin) as u64;
            lo = lo.add(&s.shl(sh));
            let up = if *exact {
                s.clone()
            } else {
                s.add(&Nat::from_limbs(&[1]))
            };
            hi = hi.add(&up.shl(sh));
        }
        let one = Nat::from_limbs(&[1]);
        let scale = 2 * e + 1 - kmin;
        let l = ratio_to_f64(&Int::new(false, lo), &one, scale).ok_or(Refusal::Range)?;
        let h = ratio_to_f64(&Int::new(false, hi), &one, scale).ok_or(Refusal::Range)?;
        Ok((l, h))
    };
    let (l, h) = bound(62)?;
    if l == h {
        return Ok((l, true, planar));
    }
    let (l, h) = bound(256)?;
    Ok((l, l == h, planar))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn isqrt_u128_is_floor() {
        for m in [
            1u128,
            2,
            3,
            99,
            100,
            101,
            (1 << 126) - 1,
            1 << 126,
            u128::MAX >> 1,
        ] {
            let r = isqrt_u128(m);
            assert!(r * r <= m && (r + 1) * (r + 1) > m, "{m}");
        }
    }

    #[test]
    fn dyadic_splits() {
        assert_eq!(dyadic(0.75).unwrap(), Some((false, 3, -2)));
        assert_eq!(dyadic(-8.0).unwrap(), Some((true, 1, 3)));
        assert_eq!(dyadic(0.0).unwrap(), None);
    }
}
