//! Absolute counts for the two views of the laboratory records chart.
//! Each printed number contributes once, even when the number is a limit.

use anyhow::{Context, Result, bail};
use clap::Parser;
use grm::bvbrc::AmrRecord;
use serde::Serialize;
use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::PathBuf;

/// Count reported mg/L values and records per ID. Writes aggregate JSON to stdout.
#[derive(Parser)]
struct Args {
    /// Local genome_amr JSONL snapshot, or - for standard input.
    input: PathBuf,
}

#[derive(Default, Serialize)]
struct Counts {
    number: u64,
    upper_limit: u64,
    lower_limit: u64,
}

#[derive(Serialize)]
struct ValueCount {
    mg_l: f64,
    #[serde(flatten)]
    counts: Counts,
}

#[derive(Default, Serialize)]
struct Report {
    input_rows: u64,
    other_or_missing_unit: u64,
    missing_or_nonscalar: u64,
    nonpositive: u64,
    positive_mg_l: u64,
    distinct_ids: usize,
    values: Vec<ValueCount>,
    /// Number of qualifying records per ID -> number of IDs with that count.
    records_per_id: BTreeMap<u64, u64>,
}

fn summarize(mut input: impl BufRead) -> Result<Report> {
    let mut report = Report::default();
    let mut by_id = HashMap::<String, u64>::new();
    let mut by_value = BTreeMap::<u64, Counts>::new();
    let mut line = String::new();
    loop {
        line.clear();
        if input.read_line(&mut line)? == 0 {
            break;
        }
        report.input_rows += 1;
        let n = report.input_rows;
        // Report the location of corrupt input without echoing any record contents.
        let row: AmrRecord = serde_json::from_str(&line)
            .map_err(|e| anyhow::anyhow!("invalid record on line {n}, column {}", e.column()))?;
        if row.measurement_unit.as_deref() != Some("mg/L") {
            report.other_or_missing_unit += 1;
            continue;
        }
        let Some(value) = row
            .measurement_value
            .as_deref()
            .and_then(|v| v.parse::<f64>().ok())
            .filter(|v| v.is_finite())
        else {
            report.missing_or_nonscalar += 1;
            continue;
        };
        if value <= 0.0 {
            report.nonpositive += 1;
            continue;
        }
        // For positive finite f64 values the bit ordering is numeric ordering.
        let counts = by_value.entry(value.to_bits()).or_default();
        match row.measurement_sign.as_deref() {
            None | Some("=") => counts.number += 1,
            Some("<" | "<=" | "≤") => counts.upper_limit += 1,
            Some(">" | ">=" | "≥") => counts.lower_limit += 1,
            _ => bail!("unrecognized measurement sign on line {n}"),
        }
        *by_id.entry(row.genome_id).or_default() += 1;
        report.positive_mg_l += 1;
    }
    report.distinct_ids = by_id.len();
    for count in by_id.into_values() {
        *report.records_per_id.entry(count).or_default() += 1;
    }
    report.values = by_value
        .into_iter()
        .map(|(bits, counts)| ValueCount {
            mg_l: f64::from_bits(bits),
            counts,
        })
        .collect();
    Ok(report)
}

fn main() -> Result<()> {
    let args = Args::parse();
    let report = if args.input.as_os_str() == "-" {
        summarize(io::stdin().lock())?
    } else {
        let file = File::open(args.input).context("opening the laboratory snapshot")?;
        summarize(BufReader::new(file))?
    };
    let mut out = BufWriter::new(io::stdout().lock());
    serde_json::to_writer_pretty(&mut out, &report)?;
    writeln!(out)?;
    out.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    #[test]
    fn signs_and_duplicate_ids_are_counted_separately() {
        let input = concat!(
            r#"{"genome_id":"id-A","antibiotic":"x","measurement_unit":"mg/L","measurement_value":2}"#,
            "\n",
            r#"{"genome_id":"id-A","antibiotic":"y","measurement_unit":"mg/L","measurement_value":"2.0","measurement_sign":"<="}"#,
            "\n",
            r#"{"genome_id":"id-B","antibiotic":"x","measurement_unit":"mg/L","measurement_value":2,"measurement_sign":">"}"#,
        );
        let report = summarize(input.as_bytes()).unwrap();
        let data = serde_json::to_value(report).unwrap();
        assert_eq!(data["positive_mg_l"], 3);
        assert_eq!(data["distinct_ids"], 2);
        assert_eq!(data["records_per_id"], json!({"1":1,"2":1}));
        assert_eq!(
            data["values"],
            json!([{"mg_l":2.0,"number":1,"upper_limit":1,"lower_limit":1}])
        );
        assert!(!data.to_string().contains("id-"));
    }

    #[test]
    fn exclusions_do_not_add_ids_or_measurements() {
        let input = concat!(
            r#"{"genome_id":"a","antibiotic":"x","measurement_unit":"mm","measurement_value":2}"#,
            "\n",
            r#"{"genome_id":"b","antibiotic":"x","measurement_unit":"mg/L","measurement_value":"1/2"}"#,
            "\n",
            r#"{"genome_id":"c","antibiotic":"x","measurement_unit":"mg/L","measurement_value":0}"#,
            "\n",
            r#"{"genome_id":"d","antibiotic":"x","measurement_unit":"mg/L","measurement_value":"NaN"}"#,
            "\n",
            r#"{"genome_id":"e","antibiotic":"x","measurement_unit":"mg/L","measurement_value":null}"#,
        );
        let report = summarize(input.as_bytes()).unwrap();
        assert_eq!(report.input_rows, 5);
        assert_eq!(report.other_or_missing_unit, 1);
        assert_eq!(report.missing_or_nonscalar, 3);
        assert_eq!(report.nonpositive, 1);
        assert_eq!(report.distinct_ids, 0);
        assert!(report.values.is_empty() && report.records_per_id.is_empty());
    }

    #[test]
    fn output_is_sorted_and_independent_of_input_order() {
        let mut lines = vec![];
        for (v, op) in [(10., "<"), (2., "≥"), (0.5, "="), (2., ">="), (2., "≤")] {
            lines.push(
                json!({
                    "genome_id":123,"antibiotic":"x","measurement_unit":"mg/L",
                    "measurement_value":v,"measurement_sign":op
                })
                .to_string(),
            );
        }
        let a = summarize(lines.join("\n").as_bytes()).unwrap();
        lines.reverse();
        let b = summarize(lines.join("\r\n").as_bytes()).unwrap();
        assert_eq!(
            serde_json::to_vec(&a).unwrap(),
            serde_json::to_vec(&b).unwrap()
        );
        let values: Vec<_> = a.values.iter().map(|v| v.mg_l).collect();
        assert_eq!(values, [0.5, 2.0, 10.0]);
        assert_eq!(a.values[1].counts.lower_limit, 2);
        assert_eq!(a.values[1].counts.upper_limit, 1);
        assert_eq!(a.values[2].counts.upper_limit, 1);
    }

    #[test]
    fn invalid_input_fails_with_a_line_number_only() {
        let valid = r#"{"genome_id":"a","antibiotic":"x"}"#;
        for invalid in [
            r#"{"genome_id":"private","antibiotic":"x","measurement_unit":"mg/L","measurement_value":1,"measurement_sign":"?"}"#,
            r#"{"genome_id":"private","antibiotic":"x""#,
        ] {
            let error = summarize(format!("{valid}\n{invalid}").as_bytes())
                .err()
                .unwrap()
                .to_string();
            assert!(error.contains("line 2"));
            assert!(!error.contains("private"));
        }
    }
}
