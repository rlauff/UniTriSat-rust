//! Exact pipeline stages (lattice points, intersections, CNF, regularity,
//! flagness) behind unitrisat.
//!
//! Implementation crate of [unitrisat](https://docs.rs/unitrisat): it has no
//! stable API and may change in any release. Use `unitrisat`, which
//! documents the guarantees and re-exports the stable parts ([`matrix::Matrix`],
//! [`families`], [`input`]) and, with its `unstable` feature, these stages.

#![forbid(unsafe_code)]
#![cfg_attr(
    not(test),
    deny(
        clippy::unwrap_used,
        clippy::expect_used,
        clippy::panic,
        clippy::todo,
        clippy::unimplemented,
        clippy::unreachable,
        clippy::disallowed_macros,
        clippy::indexing_slicing,
        clippy::arithmetic_side_effects,
        clippy::panic_in_result_fn,
        clippy::assertions_on_constants
    )
)]
#![cfg_attr(
    test,
    allow(
        clippy::disallowed_macros,
        reason = "tests may assert; production code may not"
    )
)]
#![deny(unused_crate_dependencies)]

#[cfg(test)]
use criterion as _;

pub mod cnf;
pub mod enumerate;
pub mod families;
pub mod fibre;
pub mod flag;
pub mod front;
pub mod heights;
pub mod hull;
pub mod input;
pub mod intersect;
pub mod io;
pub mod lattice;
pub mod matrix;
#[cfg(test)]
mod oracle;
pub mod output;
pub mod quadratic;
pub mod regular;
pub mod solve;
pub mod symmetry;
