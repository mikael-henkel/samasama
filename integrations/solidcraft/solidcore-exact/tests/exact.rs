//! Exact mass properties against closed forms, on bodies the kernel builds.
#![allow(clippy::unwrap_used, missing_docs)]

use solidcore_exact::{ExactMass, Refusal, exact_mass_properties};
use solidcore_ops::boolean::boolean;
use solidcore_ops::{Body, BooleanOp, make_box, make_cylinder, session};

fn all_fixes() {
    session::set_thread_fixes(solidcore::kernel::UpstreamFixes::NAMES.iter().copied()).unwrap();
}

fn exact(b: &Body) -> Result<ExactMass, Refusal> {
    exact_mass_properties(&b.to_record().unwrap().0)
}

fn pocket(at: [f64; 3]) -> Body {
    let [x, y, z] = at;
    boolean(
        make_box([x, y, z], [100.0, 60.0, 20.0]).unwrap(),
        make_box([x + 10.0, y + 10.0, z + 5.0], [30.0, 20.0, 20.0]).unwrap(),
        BooleanOp::Subtract,
    )
    .unwrap()
    .unwrap()
}

#[test]
fn a_box_is_its_closed_form_to_the_bit() {
    all_fixes();
    let m = exact(&make_box([1.0, -2.0, 3.0], [1.0, 2.0, 3.0]).unwrap()).unwrap();
    assert_eq!(m.volume, 6.0);
    assert_eq!(m.area, 22.0);
    assert!(m.area_correctly_rounded && m.planar);
    assert_eq!(m.centroid, [1.5, -1.0, 4.5]);
    assert_eq!(m.moments, [6.5, 5.0, 2.5]);
    assert_eq!(m.products, [0.0; 3]);
}

#[test]
fn a_pocket_is_its_closed_form_to_the_bit() {
    all_fixes();
    let m = exact(&pocket([0.0; 3])).unwrap();
    // 100·60·20 less the 30·20·15 cavity.
    assert_eq!(m.volume, 111000.0);
    // Each coordinate one correctly rounded division of exact integers.
    let cx = (120000.0 * 50.0 - 9000.0 * 25.0) / 111000.0;
    let cy = (120000.0 * 30.0 - 9000.0 * 20.0) / 111000.0;
    let cz = (120000.0 * 10.0 - 9000.0 * 12.5) / 111000.0;
    assert_eq!(m.centroid, [cx, cy, cz]);
    // Area: the block's 18400, the opening's 600 moved to the cavity's floor, and its walls
    // 2·(30+20)·15.
    assert_eq!(m.area, 18400.0 + 1500.0);
}

#[test]
fn moving_a_body_exactly_leaves_its_moments_to_the_bit() {
    all_fixes();
    let near = exact(&pocket([0.0; 3])).unwrap();
    let far = exact(&pocket([1.0e6, 2.5e6, -3.0e5])).unwrap();
    assert_eq!(near.volume, far.volume);
    assert_eq!(near.moments, far.moments);
    assert_eq!(near.products, far.products);
    assert_eq!(near.area, far.area);
    for k in 0..3 {
        assert_eq!(
            far.centroid[k],
            near.centroid[k] + [1.0e6, 2.5e6, -3.0e5][k]
        );
    }
}

#[test]
fn a_cylinder_is_refused_by_its_face() {
    all_fixes();
    let r = exact(&make_cylinder([0.0; 3], 1.0, 2.0).unwrap());
    assert!(
        matches!(
            r,
            Err(Refusal::NotPlanar { .. } | Refusal::NotStraight { .. })
        ),
        "{r:?}"
    );
}
