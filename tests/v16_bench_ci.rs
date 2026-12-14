//! Wires the `v16-bench` example's unit tests into the default `cargo test` suite.

#![allow(dead_code)]

#[path = "../scripts/v16-bench/main.rs"]
mod v16_bench;

use v16_bench::{bundle, metrics, rev14, v16_arms};
