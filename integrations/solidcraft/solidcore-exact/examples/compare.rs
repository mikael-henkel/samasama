//! The kernel's estimated mass properties against the exact ones, on planar test bodies.
//! `cargo run --profile goldens -p solidcore-exact --example compare [dump-dir]`
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    missing_docs
)]

use std::time::Instant;

use solidcore_exact::exact_mass_properties;
use solidcore_ops::boolean::boolean;
use solidcore_ops::{Body, BooleanOp, make_box, session};

fn all_fixes() {
    session::set_thread_fixes(solidcore::kernel::UpstreamFixes::NAMES.iter().copied()).unwrap();
}

fn ulps(a: f64, exact: f64) -> f64 {
    if a == exact {
        return 0.0;
    }
    let ulp = if exact == 0.0 {
        f64::MIN_POSITIVE
    } else {
        let b = exact.abs();
        f64::from_bits(b.to_bits() + 1) - b
    };
    (a - exact).abs() / ulp
}

fn bx(o: [f64; 3], s: [f64; 3]) -> Body {
    make_box(o, s).unwrap()
}

fn op(a: Body, b: Body, o: BooleanOp) -> Body {
    boolean(a, b, o).unwrap().unwrap()
}

fn translated(b: Body, t: [f64; 3]) -> Body {
    b.transform(&[
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [t[0], t[1], t[2], 1.0],
    ])
    .unwrap();
    b
}

/// A rotation from a unit quaternion, rows the images of x, y, z.
fn rotated(b: Body, q: [f64; 4], t: [f64; 3]) -> Body {
    let n = (q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]).sqrt();
    let [w, x, y, z] = [q[0] / n, q[1] / n, q[2] / n, q[3] / n];
    let r = [
        [
            1.0 - 2.0 * (y * y + z * z),
            2.0 * (x * y - z * w),
            2.0 * (x * z + y * w),
        ],
        [
            2.0 * (x * y + z * w),
            1.0 - 2.0 * (x * x + z * z),
            2.0 * (y * z - x * w),
        ],
        [
            2.0 * (x * z - y * w),
            2.0 * (y * z + x * w),
            1.0 - 2.0 * (x * x + y * y),
        ],
    ];
    b.transform(&[
        [r[0][0], r[1][0], r[2][0], 0.0],
        [r[0][1], r[1][1], r[2][1], 0.0],
        [r[0][2], r[1][2], r[2][2], 0.0],
        [t[0], t[1], t[2], 1.0],
    ])
    .unwrap();
    b
}

struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((self.0 >> 11) as f64) / ((1u64 << 53) as f64) * 2.0 - 1.0
    }
}

fn pocket() -> Body {
    op(
        bx([0.0; 3], [100.0, 60.0, 20.0]),
        bx([10.0, 10.0, 5.0], [30.0, 20.0, 20.0]),
        BooleanOp::Subtract,
    )
}

fn cases() -> Vec<(String, Body)> {
    let mut v: Vec<(String, Body)> = vec![
        ("box 1x2x3".into(), bx([1.0, -2.0, 3.0], [1.0, 2.0, 3.0])),
        (
            "box 0.7x1.3x2.9".into(),
            bx([0.1, 0.2, 0.3], [0.7, 1.3, 2.9]),
        ),
        (
            "box far (1e5 mm)".into(),
            bx([123456.7, -98765.4, 5000.1], [10.1, 20.2, 30.3]),
        ),
        (
            "thin plate 1000x1000x0.01".into(),
            bx([0.0; 3], [1000.0, 1000.0, 0.01]),
        ),
        ("pocket".into(), pocket()),
        (
            "pocket far (1e6 mm)".into(),
            translated(pocket(), [1.0e6, 2.5e6, -3.0e5]),
        ),
        (
            "coplanar join".into(),
            op(
                bx([0.0; 3], [10.0, 10.0, 10.0]),
                bx([10.0, 0.0, 0.0], [10.0, 10.0, 10.0]),
                BooleanOp::Union,
            ),
        ),
        (
            "through slot".into(),
            op(
                bx([0.0; 3], [50.0, 30.0, 10.0]),
                bx([20.0, -1.0, -1.0], [10.0, 32.0, 12.0]),
                BooleanOp::Subtract,
            ),
        ),
    ];
    let mut stair = bx([0.0; 3], [10.0, 50.0, 1.0]);
    for i in 1..6 {
        let f = f64::from(i);
        stair = op(
            stair,
            bx([10.0 * f, 0.0, 0.0], [10.0, 50.0, 1.0 + f * 0.3]),
            BooleanOp::Union,
        );
    }
    v.push(("stair (6 boxes)".into(), stair));
    let mut comb = bx([0.0; 3], [400.0, 20.0, 5.0]);
    for i in 0..40 {
        let f = f64::from(i);
        comb = op(
            comb,
            bx([10.0 * f + 2.5, 10.0, -1.0], [5.0, 11.0, 7.0]),
            BooleanOp::Subtract,
        );
    }
    v.push(("comb (40 slots)".into(), comb));
    let mut rng = Lcg(42);
    for i in 0..12 {
        let q = [rng.next(), rng.next(), rng.next(), rng.next()];
        let t = [rng.next() * 100.0, rng.next() * 100.0, rng.next() * 100.0];
        let b = if i % 2 == 0 {
            bx([0.1, 0.2, 0.3], [0.7, 1.3, 2.9])
        } else {
            pocket()
        };
        let name = if i % 2 == 0 {
            "rotated box"
        } else {
            "rotated pocket"
        };
        v.push((format!("{name} #{}", i / 2 + 1), rotated(b, q, t)));
    }
    v
}

fn main() {
    all_fixes();
    let dump = std::env::args().nth(1);
    let reps = 50;
    println!(
        "{:<28} {:>6} | {:>9} {:>9} {:>9} {:>9} | {:>9} {:>9} | {:>5} {:>6}",
        "case",
        "faces",
        "vol ulp",
        "cen ulp",
        "mom ulp",
        "area ulp",
        "kernel µs",
        "exact µs",
        "bits",
        "planar"
    );
    let (mut tk, mut te) = (0.0, 0.0);
    for (i, (name, b)) in cases().into_iter().enumerate() {
        let t0 = Instant::now();
        let (record, _) = b.to_record().unwrap();
        let rus = t0.elapsed().as_secs_f64() * 1e6;
        let ex = match exact_mass_properties(&record) {
            Ok(e) => e,
            Err(r) => {
                println!("{name:<28} refused: {r:?}");
                continue;
            }
        };
        let k = b.mass_properties(1e-8).unwrap();
        let t0 = Instant::now();
        for _ in 0..reps {
            std::hint::black_box(b.mass_properties(1e-8).unwrap());
        }
        let kus = t0.elapsed().as_secs_f64() * 1e6 / f64::from(reps);
        if name.starts_with("comb") || name.starts_with("pocket far") {
            println!("  ({name}: to_record took {rus:.0} µs once)");
        }
        let t0 = Instant::now();
        for _ in 0..reps {
            std::hint::black_box(exact_mass_properties(std::hint::black_box(&record)).unwrap());
        }
        let eus = t0.elapsed().as_secs_f64() * 1e6 / f64::from(reps);
        tk += kus;
        te += eus;
        let cen = (0..3)
            .map(|j| ulps(k.centroid[j], ex.centroid[j]))
            .fold(0.0, f64::max);
        let mom = (0..3)
            .map(|j| ulps(k.moments[j], ex.moments[j]))
            .fold(0.0, f64::max);
        println!(
            "{:<28} {:>6} | {:>9.0} {:>9.0} {:>9.0} {:>9.0} | {:>9.1} {:>9.1} | {:>5} {:>6}",
            name,
            record.faces.len(),
            ulps(k.volume, ex.volume),
            cen,
            mom,
            ulps(k.area, ex.area),
            kus,
            eus,
            ex.width_bits,
            ex.planar
        );
        if let Some(d) = &dump {
            let out = serde_json::json!({
                "name": name,
                "record": record,
                "exact": {
                    "volume": ex.volume, "area": ex.area, "area_cr": ex.area_correctly_rounded, "planar": ex.planar,
                    "centroid": ex.centroid, "moments": ex.moments, "products": ex.products,
                },
                "kernel": {
                    "volume": k.volume, "area": k.area, "centroid": k.centroid,
                    "moments": k.moments, "products": k.products,
                },
            });
            std::fs::write(format!("{d}/case{i:02}.json"), out.to_string()).unwrap();
        }
    }
    println!("total: kernel {tk:.0} µs, exact {te:.0} µs");
}
