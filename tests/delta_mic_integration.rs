//! Integration and planted-fault tests for `delta_mic_sister`, `phylogeny`
//! (Newick + UPGMA), `curate::Mic` bridging, and the `grm delta-mic` /
//! `grm learn --exp-delta-mic` CLI entrypoints.

use grm::bits::{BitMatrix, Bits};
use grm::curate::{Censor, Mic};
use grm::learn::delta_mic_sister::{
    CONTRACT, DeltaMicConfig, Direction, MicInterval, MicObservation, analyze,
};
use grm::learn::phylogeny::{DistanceMetric, parse_newick, upgma_tree_from_bitmatrix};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use std::process::Command;

fn grm_bin() -> &'static str {
    env!("CARGO_BIN_EXE_grm")
}

fn normal(rng: &mut ChaCha8Rng) -> f64 {
    let radius = (-2.0 * (1.0 - rng.random::<f64>()).ln()).sqrt();
    radius * (2.0 * std::f64::consts::PI * rng.random::<f64>()).cos()
}

/// Quantizes a latent log2 MIC onto a curated two-fold dilution plate
/// (`<= -3` -> `AtMost(-3)`, `> 5` -> `Above(5)`, else `Exact(ceil(y))`),
/// then converts via `MicInterval::from_mic`.
fn curated_quantize(y: f64) -> (Mic, MicInterval) {
    let mic = if y <= -3.0 {
        Mic {
            log2: -3,
            censor: Censor::AtMost,
        }
    } else if y > 5.0 {
        Mic {
            log2: 5,
            censor: Censor::Above,
        }
    } else {
        Mic {
            log2: y.ceil() as i32,
            censor: Censor::Exact,
        }
    };
    (mic, MicInterval::from_mic(mic))
}

/// Builds a balanced rooted Newick string with branch lengths and internal
/// support values over a power-of-two slice of tip labels.
fn balanced_newick(tips: &[String]) -> String {
    fn rec(slice: &[String], depth: usize) -> String {
        if slice.len() == 1 {
            return format!("{}:0.05", slice[0]);
        }
        let mid = slice.len() / 2;
        format!(
            "({},{}){}:0.10",
            rec(&slice[..mid], depth + 1),
            rec(&slice[mid..], depth + 1),
            90 + depth
        )
    }
    format!("{};", rec(tips, 0))
}

/// Builds a `tip_features[tip][feature]` table over `n_tips` (power of 2)
/// holding strong tree-structured phylogenetic background markers (so UPGMA
/// recovers the tree cleanly and discordant pruning spots swapped tips) plus
/// `n_neutral_multi` multi-origin neutral features.
fn build_phylogenetic_background(
    n_tips: usize,
    n_neutral_multi: usize,
    seed: u64,
) -> Vec<Vec<bool>> {
    assert!(n_tips.is_power_of_two() && n_tips >= 8);
    let mut cols: Vec<Vec<bool>> = Vec::new();
    let max_depth = n_tips.trailing_zeros();
    // Depth 1..max_depth internal clades, 3 copies each, plus 1 unique tip marker.
    for depth in 1..max_depth {
        let block = n_tips >> depth;
        for start in (0..n_tips).step_by(block) {
            for _ in 0..3 {
                let mut f = vec![false; n_tips];
                for slot in &mut f[start..start + block] {
                    *slot = true;
                }
                cols.push(f);
            }
        }
    }
    for tip in 0..n_tips {
        let mut f = vec![false; n_tips];
        f[tip] = true;
        cols.push(f);
    }
    // Multi-origin neutral features (4 independent non-sister tips each).
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    for _ in 0..n_neutral_multi {
        let mut f = vec![false; n_tips];
        let mut chosen = Vec::new();
        while chosen.len() < 4 {
            let pair = rng.random_range(0..n_tips / 2);
            let t = pair * 2 + rng.random_range(0..2);
            if !chosen.iter().any(|&c| c / 2 == pair) {
                chosen.push(t);
                f[t] = true;
            }
        }
        cols.push(f);
    }
    // Transpose to `[tip][feature]`.
    let n_features = cols.len();
    let mut by_tip = vec![vec![false; n_features]; n_tips];
    for (f, col) in cols.into_iter().enumerate() {
        for tip in 0..n_tips {
            by_tip[tip][f] = col[tip];
        }
    }
    by_tip
}

fn bitmatrix_from_sample_tips(
    tip_features: &[Vec<bool>],
    sample_source_tip: &[usize],
) -> BitMatrix {
    let n_features = tip_features[0].len();
    let n_samples = sample_source_tip.len();
    let mut x = BitMatrix::with_cols(n_samples);
    #[allow(clippy::needless_range_loop)]
    for f in 0..n_features {
        let carriers = (0..n_samples).filter(|&s| tip_features[sample_source_tip[s]][f]);
        x.push_row(Bits::from_indices(n_samples, carriers).words());
    }
    x
}

fn json_rows_from_sample_tips(
    tip_features: &[Vec<bool>],
    sample_source_tip: &[usize],
) -> Vec<Vec<u8>> {
    let n_features = tip_features[0].len();
    (0..n_features)
        .map(|f| {
            sample_source_tip
                .iter()
                .map(|&t| u8::from(tip_features[t][f]))
                .collect()
        })
        .collect()
}

/// Planted-fault test 1: a single giant clonal expansion (both as 64 identical
/// clonal isolates collapsed by UPGMA and as a huge 16-tip monophyletic clade
/// in a Newick tree) must NOT inflate multi-origin significance.
#[test]
fn planted_fault_single_giant_clonal_expansion_does_not_inflate_significance() {
    let n_tips = 32;
    let mut tip_features = build_phylogenetic_background(n_tips, 20, 101);
    let f_clone = tip_features[0].len();
    // Feature `f_clone` marks ONLY tip 0 (for UPGMA clonal expansion) and
    // `f_clade` marks the entire 16-tip clade 0..16 (single origin in Newick).
    let f_clade = f_clone + 1;
    for (t, row) in tip_features.iter_mut().enumerate() {
        row.push(t == 0);
        row.push(t < 16);
    }

    // (A) Auto-UPGMA with a giant 64-isolate identical clone at tip 0 (+3.5 dilutions)
    //     versus 4 isolates each at the other 31 tips (total 188 isolates).
    let mut rng = ChaCha8Rng::seed_from_u64(202);
    let mut sources = Vec::new();
    let mut mics = Vec::new();
    for tip in 0..n_tips {
        let count = if tip == 0 { 64 } else { 4 };
        let mean = if tip == 0 { 3.5 } else { -0.5 };
        for _ in 0..count {
            sources.push(tip);
            mics.push(curated_quantize(mean + 0.45 * normal(&mut rng)).1);
        }
    }
    let matrix = bitmatrix_from_sample_tips(&tip_features, &sources);
    let upgma =
        upgma_tree_from_bitmatrix(&matrix, &Bits::ones(sources.len()), DistanceMetric::Jaccard)
            .unwrap();
    // All 64 identical clonal isolates collapse onto ONE tip.
    assert_eq!(upgma.tree.n_tips(), n_tips);
    assert_eq!(upgma.tip_samples[0].len(), 64);

    let obs: Vec<MicObservation> = (0..sources.len())
        .map(|i| MicObservation {
            tip: upgma.sample_to_tip[i].unwrap(),
            mic: mics[i],
            rep2: None,
            lab_id: None,
        })
        .collect();
    let report = analyze(&upgma.tree, &matrix, &obs, &DeltaMicConfig::default()).unwrap();
    assert!(
        report.findings.is_empty(),
        "giant clonal expansion must not yield significant multi-origin findings, got {:?}",
        report.findings
    );
    let clone_bundle = report
        .single_origin_bundles
        .iter()
        .find(|b| b.bundle_members.contains(&f_clone))
        .expect("clonal marker should be listed under single_origin_bundles");
    assert!(!clone_bundle.identifiable_single_locus);
    assert!(clone_bundle.delta_mic_log2 > 2.5);

    // (B) Newick tree with a 16-tip monophyletic clonal expansion (64 isolates)
    //     having +4.0 dilutions above the sister clade.
    let tip_names: Vec<String> = (0..n_tips).map(|t| format!("t{t}")).collect();
    let parsed = parse_newick(&balanced_newick(&tip_names)).unwrap();
    let mut sources_b = Vec::new();
    let mut obs_b = Vec::new();
    for tip in 0..n_tips {
        let mean = if tip < 16 { 3.5 } else { -0.5 };
        for _ in 0..4 {
            sources_b.push(tip);
            obs_b.push(MicObservation {
                tip,
                mic: curated_quantize(mean + 0.45 * normal(&mut rng)).1,
                rep2: None,
                lab_id: None,
            });
        }
    }
    let matrix_b = bitmatrix_from_sample_tips(&tip_features, &sources_b);
    let report_b = analyze(&parsed.tree, &matrix_b, &obs_b, &DeltaMicConfig::default()).unwrap();
    assert!(
        report_b.findings.is_empty(),
        "monophyletic 16-tip clonal clade must not inflate multi-origin significance"
    );
    let clade_bundle = report_b
        .single_origin_bundles
        .iter()
        .find(|b| b.bundle_members.contains(&f_clade))
        .expect("single-origin clade marker listed apart");
    assert!(!clade_bundle.identifiable_single_locus);
    assert!(clade_bundle.delta_mic_log2 > 2.5);
}

/// Planted-fault test 2: a mislabeled/swapped tip is dropped cleanly by
/// discordant-sample pruning so it cannot turn a single-origin clonal decoy
/// into a spurious multi-origin finding.
#[test]
fn planted_fault_mislabeled_tip_is_dropped_cleanly() {
    let n_tips = 32;
    let per_tip = 6;
    let mut tip_features = build_phylogenetic_background(n_tips, 20, 303);
    let f_decoy = tip_features[0].len();
    let f_causal = f_decoy + 1;
    let causal_tips = [18, 20, 22, 24, 26];
    for (t, row) in tip_features.iter_mut().enumerate() {
        row.push(t < 8); // Single-origin resistant clonal clade 0..8
        row.push(causal_tips.contains(&t)); // 5 independent origins (+2.0 dilutions)
    }

    let tip_names: Vec<String> = (0..n_tips).map(|t| format!("t{t}")).collect();
    let parsed = parse_newick(&balanced_newick(&tip_names)).unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(404);

    // Swap tip 2 (inside resistant decoy clade 0..8) with tip 30 (susceptible clade).
    let mut filed_under: Vec<usize> = (0..n_tips).collect();
    filed_under.swap(2, 30);

    let mut sources = Vec::new();
    let mut obs = Vec::new();
    for (tip, &filed) in filed_under.iter().enumerate() {
        let mean = -1.0
            + if tip < 8 { 4.0 } else { 0.0 }
            + if causal_tips.contains(&tip) { 2.0 } else { 0.0 };
        for _ in 0..per_tip {
            sources.push(tip);
            obs.push(MicObservation {
                tip: filed,
                mic: curated_quantize(mean + 0.45 * normal(&mut rng)).1,
                rep2: None,
                lab_id: None,
            });
        }
    }
    let matrix = bitmatrix_from_sample_tips(&tip_features, &sources);

    // Without pruning, the swapped tip creates a spurious second origin of `f_decoy`.
    let unpruned = analyze(
        &parsed.tree,
        &matrix,
        &obs,
        &DeltaMicConfig {
            enable_outlier_pruning: false,
            ..DeltaMicConfig::default()
        },
    )
    .unwrap();
    assert!(
        unpruned.findings.iter().any(|f| f.feature == f_decoy),
        "planted fault sanity check: unpruned swap should create a spurious finding for f_decoy"
    );

    // With default pruning, BOTH mislabeled tips (2 and 30) are cleanly dropped,
    // no clean isolate is pruned, `f_decoy` is NOT called, and `f_causal` IS called.
    let pruned = analyze(&parsed.tree, &matrix, &obs, &DeltaMicConfig::default()).unwrap();
    assert_eq!(pruned.pruned_tips, vec![2, 30]);
    assert_eq!(pruned.pruned_samples.len(), 2 * per_tip);
    assert!(
        pruned
            .pruned_samples
            .iter()
            .all(|&s| sources[s] == 2 || sources[s] == 30)
    );
    let called: Vec<usize> = pruned.findings.iter().map(|f| f.feature).collect();
    assert_eq!(called, vec![f_causal]);
    assert!(pruned.findings[0].delta_mic_log2 > 1.4 && pruned.findings[0].delta_mic_log2 < 2.6);
}

/// Planted-fault test 3: lab drift is controlled when `lab_id` is supplied:
/// - Uniform lab shifts shared by both sides of an origin cancel out in
///   sister-clade contrasts (null marker stays uncalled).
/// - A lab-confounded marker whose carriers were read exclusively by one
///   drifted lab is explicitly flagged (`cross_lab_replicated == false`,
///   `single_lab_features`, `lab_confounded_features`, warning), whereas a
///   multi-lab causal feature is marked `cross_lab_replicated == true`.
#[test]
fn planted_fault_lab_drift_controlled_and_flagged_when_lab_id_supplied() {
    let n_tips = 32;
    let per_tip = 6;
    let mut tip_features = build_phylogenetic_background(n_tips, 16, 505);
    let f_causal = tip_features[0].len();
    let f_lab_confounded = f_causal + 1;
    let f_shared_lab_null = f_causal + 2;

    let causal_tips = [0, 4, 8, 12, 16];
    let lab_only_tips = [2, 6, 10, 14, 20, 24];
    // For `f_shared_lab_null`, carrier and sister share the SAME drifted lab (LabShared),
    // so sister-clade differencing cancels the +2.5 dilution lab drift cleanly.
    let shared_drift_tips = [18, 22, 26, 28, 30];

    for (t, row) in tip_features.iter_mut().enumerate() {
        row.push(causal_tips.contains(&t));
        row.push(lab_only_tips.contains(&t));
        row.push(shared_drift_tips.contains(&t));
    }

    let tip_names: Vec<String> = (0..n_tips).map(|t| format!("t{t}")).collect();
    let mut rng = ChaCha8Rng::seed_from_u64(606);
    let mut sources = Vec::new();
    let mut sample_ids = Vec::new();
    let mut tip_ids = Vec::new();
    let mut mics_json = Vec::new();
    let mut lab_ids_json = Vec::new();

    for (tip, tip_name) in tip_names.iter().enumerate() {
        let (lab_name, lab_shift) = if lab_only_tips.contains(&tip) {
            ("LabDrift", 2.0)
        } else if shared_drift_tips.contains(&tip) || shared_drift_tips.contains(&(tip ^ 1)) {
            // Both carrier and its sister tip share LabShared (+2.5 drift).
            ("LabShared", 2.5)
        } else if tip < 16 {
            ("LabA", 0.0)
        } else {
            ("LabB", 0.0)
        };
        let bio_shift = if causal_tips.contains(&tip) { 2.0 } else { 0.0 };
        for rep in 0..per_tip {
            sources.push(tip);
            sample_ids.push(format!("s{tip}_{rep}"));
            tip_ids.push(tip_name.clone());
            let (mic, _) = curated_quantize(-1.0 + bio_shift + lab_shift + 0.40 * normal(&mut rng));
            mics_json.push(serde_json::json!({
                "log2": mic.log2,
                "censor": match mic.censor {
                    Censor::Exact => "Exact",
                    Censor::AtMost => "AtMost",
                    Censor::Above => "Above",
                }
            }));
            lab_ids_json.push(serde_json::Value::String(lab_name.to_string()));
        }
    }

    let n_features = tip_features[0].len();
    let mut feature_names: Vec<String> = (0..n_features).map(|f| format!("bg_{f}")).collect();
    feature_names[f_causal] = "causal_2dil".into();
    feature_names[f_lab_confounded] = "lab_confounded_marker".into();
    feature_names[f_shared_lab_null] = "shared_lab_null_marker".into();

    let dir = tempfile::tempdir().unwrap();
    let tree_path = dir.path().join("tree.nwk");
    std::fs::write(&tree_path, balanced_newick(&tip_names)).unwrap();
    let spec_path = dir.path().join("spec.json");
    let out_path = dir.path().join("report.json");
    let spec = serde_json::json!({
        "sample_ids": sample_ids,
        "tip_ids": tip_ids,
        "feature_names": feature_names,
        "features": json_rows_from_sample_tips(&tip_features, &sources),
        "mics": mics_json,
        "lab_ids": lab_ids_json,
    });
    std::fs::write(&spec_path, serde_json::to_vec(&spec).unwrap()).unwrap();

    let status = Command::new(grm_bin())
        .args([
            "delta-mic",
            "--input",
            spec_path.to_str().unwrap(),
            "--tree",
            tree_path.to_str().unwrap(),
            "--out",
            out_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        status.status.success(),
        "grm delta-mic failed: {}",
        String::from_utf8_lossy(&status.stderr)
    );

    let report: serde_json::Value =
        serde_json::from_slice(&std::fs::read(&out_path).unwrap()).unwrap();
    assert_eq!(report["contract"], CONTRACT);
    let findings = report["findings"].as_array().unwrap();
    let called: Vec<usize> = findings
        .iter()
        .map(|f| f["feature"].as_u64().unwrap() as usize)
        .collect();

    // Shared-lab +2.5 drift cancels out completely in sister contrasts!
    assert!(
        !called.contains(&f_shared_lab_null),
        "uniform within-origin lab drift must cancel out in sister contrasts"
    );
    // True causal feature is called and verified cross-lab replicated.
    let causal_row = findings
        .iter()
        .find(|f| f["feature"].as_u64() == Some(f_causal as u64))
        .expect("causal feature detected");
    assert_eq!(causal_row["cross_lab_replicated"], true);

    // Lab-confounded marker is excluded from `findings`, routed to
    // `lab_confounded_findings`, and explicitly flagged in Explanation 1 vs 2.
    assert!(
        !called.contains(&f_lab_confounded),
        "lab-confounded marker must be excluded from primary findings"
    );
    let confounded_findings = report["lab_confounded_findings"].as_array().unwrap();
    let lab_row = confounded_findings
        .iter()
        .find(|f| f["feature"].as_u64() == Some(f_lab_confounded as u64))
        .expect("confounded lab marker routed to lab_confounded_findings");
    assert_eq!(lab_row["cross_lab_replicated"], false);
    assert_eq!(
        report["explanation1_vs_2_summary"]["single_lab_features"],
        serde_json::json!([f_lab_confounded])
    );
    assert_eq!(
        report["explanation1_vs_2_summary"]["lab_confounded_features"],
        serde_json::json!([f_lab_confounded])
    );
    assert_eq!(
        report["explanation1_vs_2_summary"]["warnings"]
            .as_array()
            .unwrap()
            .len(),
        1
    );
}

/// Planted-fault test 4 + CLI integration: >=4 independent origins with a
/// +2-dilution shift cleanly detected via `grm delta-mic` BOTH with an
/// external Newick tree (including quoted labels, branch lengths, polytomy,
/// and repeat plates) AND with automatic UPGMA from the binary matrix; plus
/// CLI fault rejection checks on bad Newick/matrix/interval inputs.
#[test]
fn planted_fault_four_plus_origins_plus_2_dilutions_detected_via_cli_newick_and_upgma() {
    let n_tips = 32;
    let per_tip = 6;
    let mut tip_features = build_phylogenetic_background(n_tips, 20, 707);
    let f_causal = tip_features[0].len();
    let causal_tips = [2, 8, 14, 20, 26]; // 5 independent origins (>= 4)
    for (t, row) in tip_features.iter_mut().enumerate() {
        row.push(causal_tips.contains(&t));
    }

    let tip_names: Vec<String> = (0..n_tips).map(|t| format!("tip {t}")).collect();
    let quoted_tips: Vec<String> = tip_names.iter().map(|t| format!("'{t}'")).collect();
    // Inject a 3-way polytomy at the top level by joining three subtrees of sizes 8, 8, 16.
    let sub_a = balanced_newick(&quoted_tips[0..8]);
    let sub_b = balanced_newick(&quoted_tips[8..16]);
    let sub_c = balanced_newick(&quoted_tips[16..32]);
    let polytomy_nwk = format!(
        "({},{},{});",
        sub_a.trim_end_matches(';'),
        sub_b.trim_end_matches(';'),
        sub_c.trim_end_matches(';'),
    );

    let mut rng = ChaCha8Rng::seed_from_u64(808);
    let mut sources = Vec::new();
    let mut sample_ids = Vec::new();
    let mut tip_ids = Vec::new();
    let mut mics_json = Vec::new();
    let mut rep2_json = Vec::new();

    for (tip, tip_name) in tip_names.iter().enumerate() {
        let shift = if causal_tips.contains(&tip) { 2.0 } else { 0.0 };
        for rep in 0..per_tip {
            sources.push(tip);
            sample_ids.push(format!("iso_{tip}_{rep}"));
            tip_ids.push(tip_name.clone());
            let (_, iv1) = curated_quantize(-1.0 + shift + 0.45 * normal(&mut rng));
            let (_, iv2) = curated_quantize(-1.0 + shift + 0.45 * normal(&mut rng));
            let to_json = |iv: MicInterval| {
                serde_json::json!([
                    if iv.lo.is_finite() {
                        serde_json::json!(iv.lo)
                    } else {
                        serde_json::Value::Null
                    },
                    if iv.hi.is_finite() {
                        serde_json::json!(iv.hi)
                    } else {
                        serde_json::Value::Null
                    },
                ])
            };
            mics_json.push(to_json(iv1));
            rep2_json.push(to_json(iv2));
        }
    }

    let n_features = tip_features[0].len();
    let mut feature_names: Vec<String> = (0..n_features).map(|f| format!("kmer_{f}")).collect();
    feature_names[f_causal] = "planted_2dil_locus".into();
    let rows = json_rows_from_sample_tips(&tip_features, &sources);

    let dir = tempfile::tempdir().unwrap();
    let tree_path = dir.path().join("polytomy.nwk");
    std::fs::write(&tree_path, &polytomy_nwk).unwrap();

    // (A) CLI with external --tree (polytomy + quoted tips + branch lengths + rep2).
    let spec_nwk_path = dir.path().join("spec_nwk.json");
    let out_nwk_path = dir.path().join("report_nwk.json");
    std::fs::write(
        &spec_nwk_path,
        serde_json::to_vec(&serde_json::json!({
            "sample_ids": sample_ids,
            "tip_ids": tip_ids,
            "feature_names": feature_names,
            "features": rows,
            "mics": mics_json,
            "rep2": rep2_json,
        }))
        .unwrap(),
    )
    .unwrap();

    let run_nwk = Command::new(grm_bin())
        .args([
            "delta-mic",
            "--input",
            spec_nwk_path.to_str().unwrap(),
            "--tree",
            tree_path.to_str().unwrap(),
            "--out",
            out_nwk_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        run_nwk.status.success(),
        "grm delta-mic --tree failed: {}",
        String::from_utf8_lossy(&run_nwk.stderr)
    );
    let rep_nwk: serde_json::Value =
        serde_json::from_slice(&std::fs::read(&out_nwk_path).unwrap()).unwrap();
    assert_eq!(rep_nwk["contract"], CONTRACT);
    assert_eq!(rep_nwk["tree_source"], "newick");
    assert_eq!(rep_nwk["resolved_polytomies"], 1);
    assert_eq!(rep_nwk["n_tips"], 32);
    let findings = rep_nwk["findings"].as_array().unwrap();
    assert_eq!(
        findings.len(),
        1,
        "expected only planted locus, got {findings:?}"
    );
    let f = &findings[0];
    assert_eq!(f["feature"], f_causal);
    assert_eq!(rep_nwk["feature_names"][f_causal], "planted_2dil_locus");
    assert_eq!(f["direction"], serde_json::json!(Direction::Positive));
    assert!(f["n_origins"].as_u64().unwrap() >= 4);
    let delta = f["delta_mic_log2"].as_f64().unwrap();
    assert!(
        (delta - 2.0).abs() < 0.5,
        "expected ~+2.0 dilutions, got {delta}"
    );
    assert!(f["p_value"].as_f64().unwrap() < 0.05);
    assert_eq!(f["identifiable_single_locus"], true);
    let repeat = rep_nwk["explanation1_vs_2_summary"]["repeat_plate"]
        .as_array()
        .unwrap();
    assert_eq!(repeat.len(), 1);
    assert_eq!(repeat[0]["same_direction"], true);

    // (B) CLI WITHOUT --tree: automatic UPGMA collapses the 192 isolates into 32
    //     clone tips and cleanly detects the exact same +2-dilution locus.
    let spec_upgma_path = dir.path().join("spec_upgma.json");
    let out_upgma_path = dir.path().join("report_upgma.json");
    std::fs::write(
        &spec_upgma_path,
        serde_json::to_vec(&serde_json::json!({
            "sample_ids": sample_ids,
            "feature_names": feature_names,
            "features": rows,
            "mics": mics_json,
        }))
        .unwrap(),
    )
    .unwrap();

    let run_upgma = Command::new(grm_bin())
        .args([
            "delta-mic",
            "--input",
            spec_upgma_path.to_str().unwrap(),
            "--out",
            out_upgma_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        run_upgma.status.success(),
        "grm delta-mic (auto-UPGMA) failed: {}",
        String::from_utf8_lossy(&run_upgma.stderr)
    );
    let rep_upgma: serde_json::Value =
        serde_json::from_slice(&std::fs::read(&out_upgma_path).unwrap()).unwrap();
    assert_eq!(rep_upgma["contract"], CONTRACT);
    assert_eq!(rep_upgma["tree_source"], "upgma-jaccard");
    assert_eq!(rep_upgma["n_tips"], 32);
    let u_findings = rep_upgma["findings"].as_array().unwrap();
    assert_eq!(
        u_findings.len(),
        1,
        "expected only planted locus on UPGMA, got {u_findings:?}"
    );
    assert_eq!(u_findings[0]["feature"], f_causal);
    assert!(u_findings[0]["n_origins"].as_u64().unwrap() >= 4);
    let u_delta = u_findings[0]["delta_mic_log2"].as_f64().unwrap();
    assert!(
        (u_delta - 2.0).abs() < 0.5,
        "expected ~+2.0 dilutions on UPGMA, got {u_delta}"
    );

    // (C) CLI fault checks: malformed Newick and invalid spec fail cleanly.
    let bad_nwk = dir.path().join("bad.nwk");
    std::fs::write(&bad_nwk, "(a,(b,a));").unwrap();
    let bad_run = Command::new(grm_bin())
        .args([
            "delta-mic",
            "--input",
            spec_nwk_path.to_str().unwrap(),
            "--tree",
            bad_nwk.to_str().unwrap(),
            "--out",
            dir.path().join("should_not_exist.json").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!bad_run.status.success());
    assert!(
        String::from_utf8_lossy(&bad_run.stderr).contains("duplicate tip"),
        "stderr: {}",
        String::from_utf8_lossy(&bad_run.stderr)
    );

    let bad_spec = dir.path().join("bad_spec.json");
    std::fs::write(
        &bad_spec,
        serde_json::to_vec(&serde_json::json!({
            "sample_ids": ["a", "b"],
            "features": [[1, 2]],
            "mics": [[0.0, 1.0], [0.0, 1.0]],
        }))
        .unwrap(),
    )
    .unwrap();
    let bad_spec_run = Command::new(grm_bin())
        .args([
            "delta-mic",
            "--input",
            bad_spec.to_str().unwrap(),
            "--out",
            dir.path().join("bad_out.json").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!bad_spec_run.status.success());
}
