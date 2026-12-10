//! Genomic Resistance Mapping: from BV-BRC records and genome assemblies to
//! interpretable antimicrobial-resistance models and a presentable report.

pub mod ablate;
pub mod analysis;
pub mod annotate;
pub mod baselines;
pub mod bits;
pub mod breakpoints;
pub mod bvbrc;
pub mod catalog;
pub mod cluster;
pub mod confine;
pub mod curate;
pub mod cutoff;
pub mod dedup;
pub mod dna;
pub mod drugs;
pub mod export;
pub mod fasta;
mod fnv;
pub mod input_arms;
pub mod input_build;
pub mod intervals;
pub mod kcount;
pub mod kset;
pub mod layout;
pub mod learn;
pub mod matrix;
pub mod panels;
pub mod predict;
pub mod probes;
pub mod provenance;
pub mod report;
pub mod research;
pub mod saved_models;
pub mod serve;
pub mod species;
pub mod species_check;
