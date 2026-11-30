//! Exact measures of B-rep records, from SNAM's exact-number core: each result computed as an
//! exact rational and rounded once, where the kernel's integrator holds an estimate under a
//! requested accuracy. [`mass::exact_mass_properties`] measures bodies bounded by planes.
pub mod int;
pub mod mass;
pub mod wide;

pub use mass::{ExactMass, Refusal, exact_mass_properties};
