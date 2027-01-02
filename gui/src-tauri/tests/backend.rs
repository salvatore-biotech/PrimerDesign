//! The commands without a window.

use std::sync::atomic::AtomicBool;

use primerdesign_gui::{
    Conditions, DesignRequest, LibraryRequest, ProbeRequest, design, details, export,
};

fn dna(len: usize, seed: u64) -> String {
    let mut state = seed;
    (0..len)
        .map(|_| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            b"ACGT"[(state >> 62) as usize] as char
        })
        .collect()
}

fn request(preset: &str) -> DesignRequest {
    DesignRequest {
        sequence: format!(">=cmd,x\n{}\n", dna(600, 5)),
        conditions: Conditions {
            preset: preset.into(),
            na_mm: 0.0,
            k_mm: 50.0,
            mg_mm: 1.5,
            dntp_mm: 0.8,
            dna_nm: 250.0,
            dmso_pct: 0.0,
        },
        size: [18, 20, 25],
        tm: [57.0, 60.0, 63.0],
        gc: [20.0, 50.0, 80.0],
        gc_clamp: 1,
        max_poly_x: 4,
        max_tm_difference: 3.0,
        product: [100, 300],
        num_return: 3,
        targets: "250-300".into(),
        probe: None,
        library: None,
        reference: None,
        junctions: None,
    }
}

#[test]
fn positions_are_one_based_and_exports_are_clean() {
    let request = request("taq");
    let got = design(&request, &AtomicBool::new(false), None, &[]).unwrap();
    assert_eq!(got.pairs.len(), 3);
    for p in &got.pairs {
        let [a, b] = p.left_at;
        assert_eq!(p.left, got.template[a - 1..b]);
        assert!(b < 250 && p.right_at[0] > 300);
        assert_eq!(p.product, p.right_at[1] - p.left_at[0] + 1);
        for primer in [&p.left, &p.right] {
            assert!(primer.ends_with(['G', 'C']), "{primer}");
            let mut runs = primer.as_bytes().windows(5);
            assert!(!runs.any(|w| w.iter().all(|&b| b == w[0])), "{primer}");
        }
    }
    let csv = export("csv", &got.id, &got.pairs).unwrap();
    assert!(
        csv.lines().nth(1).unwrap().starts_with("p_cmd_x_1_F,"),
        "{csv}"
    );
    assert_eq!(csv.lines().count(), 7);
    assert_eq!(
        export("tsv", &got.id, &got.pairs).unwrap().lines().count(),
        4
    );
    assert_eq!(
        export("fasta", &got.id, &got.pairs)
            .unwrap()
            .lines()
            .count(),
        12
    );
    assert!(export("pdf", &got.id, &got.pairs).is_err());

    let p = &got.pairs[0];
    let amplicon = &got.template[p.left_at[0] - 1..p.right_at[1]];
    let d = details(&p.left, &p.right, None, amplicon, &request.conditions).unwrap();
    assert_eq!(d.shapes.len(), 5);
    assert_eq!(d.melting.len(), 101);
}

#[test]
fn bad_input_and_cancellation_are_errors() {
    let go = AtomicBool::new(false);
    for targets in ["0-5", "9-2", "x"] {
        let mut r = request("q5");
        r.targets = targets.into();
        assert!(design(&r, &go, None, &[]).is_err(), "{targets}");
    }
    let q5 = design(&request("q5"), &go, None, &[]).unwrap();
    assert!(q5.mg_mm != 1.5 && !q5.pairs.is_empty());
    assert!(design(&request("other"), &go, None, &[]).is_err());
    assert!(design(&request("taq"), &AtomicBool::new(true), None, &[]).is_err());
}

#[test]
fn probes_and_the_mispriming_library_reach_the_engine() {
    let mut request = request("taq");
    request.targets = String::new();
    request.probe = Some(ProbeRequest {
        tm: [62.0, 68.0, 74.0],
        dna_nm: None,
    });
    let got = design(&request, &AtomicBool::new(false), None, &[]).unwrap();
    let pair = &got.pairs[0];
    let probe = pair.probe.as_ref().unwrap();
    let [a, b] = probe.at;
    assert!(a > pair.left_at[1] && b < pair.right_at[0]);
    if !probe.reverse {
        assert_eq!(probe.sequence, got.template[a - 1..b]);
    }
    let tsv = export("tsv", &got.id, &got.pairs).unwrap();
    let mut lines = tsv.lines().map(|l| l.split('\t').count());
    let columns = lines.next().unwrap();
    assert!(lines.all(|n| n == columns));
    assert!(
        export("fasta", &got.id, &got.pairs)
            .unwrap()
            .contains("_1_P\n")
    );
    assert!(!export("csv", &got.id, &got.pairs).unwrap().contains("_P,"));
    let found = details(
        &pair.left,
        &pair.right,
        Some(&probe.sequence),
        &got.template[pair.left_at[0] - 1..pair.right_at[1]],
        &request.conditions,
    )
    .unwrap();
    assert_eq!(found.shapes.len(), 6);

    // The primer just chosen is in the library: it cannot be chosen again.
    let first = pair.left.clone();
    request.library = Some(LibraryRequest {
        fasta: format!(">repeat\n{first}\n"),
        max_score: None,
    });
    let screened = design(&request, &AtomicBool::new(false), None, &[]).unwrap();
    assert!(screened.pairs.iter().all(|p| p.left != first));

    request.library = Some(LibraryRequest {
        fasta: "ACGT".into(),
        max_score: None,
    });
    assert!(design(&request, &AtomicBool::new(false), None, &[]).is_err());
}

#[test]
fn the_tm_difference_limit_is_enforced() {
    let mut request = request("taq");
    request.targets = String::new();
    for limit in [3.0, 0.2] {
        request.max_tm_difference = limit;
        let got = design(&request, &AtomicBool::new(false), None, &[]).unwrap();
        assert!(!got.pairs.is_empty(), "{limit}");
        for p in &got.pairs {
            assert!((p.tm[0] - p.tm[1]).abs() <= limit + 1e-4, "{:?}", p.tm);
        }
    }
    request.max_tm_difference = -1.0;
    assert!(design(&request, &AtomicBool::new(false), None, &[]).is_err());
}

#[test]
fn a_reference_checks_the_pairs() {
    let mut request = request("taq");
    let go = AtomicBool::new(false);
    let run = |fasta: String, request: &DesignRequest| {
        let genome = primerdesign_masker::Genome::read(fasta.as_bytes(), None).unwrap();
        design(request, &go, Some(&genome), &[]).unwrap()
    };
    let own = run(request.sequence.clone(), &request);
    assert!(!own.pairs.is_empty());
    assert!(own.explain[2].contains("off-target pairs 0"));
    assert!(
        !own.warnings
            .iter()
            .any(|w| w.contains("not in the reference"))
    );
    let foreign = run(format!(">other\n{}\n", dna(2000, 77)), &request);
    assert!(
        foreign
            .warnings
            .iter()
            .any(|w| w.contains("not in the reference"))
    );
    request.targets.clear();
    assert!(!run(request.sequence.clone(), &request).pairs.is_empty());
    assert!(!own.transcripts);

    // With transcripts appended, as the built-in human genome has them.
    let template = &own.template;
    let mut genome =
        primerdesign_masker::Genome::read(format!(">chr\n{}\n", dna(2000, 77)).as_bytes(), None)
            .unwrap();
    let rna = format!(">NM_1.1 Homo sapiens a (AAA), mRNA\n{template}\n");
    genome.append(primerdesign_masker::Genome::read_transcripts(rna.as_bytes(), None).unwrap());
    let both = design(&request, &go, Some(&genome), &[]).unwrap();
    assert!(both.transcripts && !both.pairs.is_empty());
}

#[test]
fn a_gene_with_close_copies_gets_flagged_pairs() {
    let mut request = request("taq");
    request.targets = String::new();
    // At most 4 bases differ within 23.
    request.size = [18, 20, 23];
    let template = design(&request, &AtomicBool::new(false), None, &[])
        .unwrap()
        .template;
    // One base in six differs: most primers have 3 or 4 mismatches there.
    let copy: String = (template.chars().enumerate())
        .map(|(at, base)| match base {
            _ if at % 6 != 0 => base,
            'A' => 'C',
            _ => 'A',
        })
        .collect();
    let fasta = format!(">gene\n{template}\n>copy\n{copy}\n");
    let genome = primerdesign_masker::Genome::read(fasta.as_bytes(), None).unwrap();
    let got = design(&request, &AtomicBool::new(false), Some(&genome), &[]).unwrap();
    assert!(!got.pairs.is_empty());
    let warned = |w: &String| w.contains("Primer-BLAST may show other products");
    assert_eq!(
        got.warnings.iter().filter(|w| warned(w)).count(),
        1,
        "{:?}",
        got.warnings
    );
}

#[test]
fn the_window_names_its_reference() {
    let read = |json: &str| serde_json::from_str::<primerdesign_gui::Reference>(json).unwrap();
    assert!(
        matches!(read(r#"{"builtin":"human"}"#), primerdesign_gui::Reference::Builtin(id) if id == "human")
    );
    assert!(matches!(
        read(r#"{"file":"/x.fa"}"#),
        primerdesign_gui::Reference::File(_)
    ));
}

// Pairs obey the quality rules and say by how much; exports list that at the end.
#[test]
fn quality_rules_are_met_and_reported() {
    let got = design(&request("taq"), &AtomicBool::new(false), None, &[]).unwrap();
    assert!(!got.pairs.is_empty());
    assert!(!got.warnings.iter().any(|w| w.contains("quality rule")));
    for p in &got.pairs {
        assert!(p.self_any.iter().all(|&s| s <= 4), "{:?}", p.self_any);
        assert!(p.self_end.iter().all(|&s| s <= 2), "{:?}", p.self_end);
        assert!(p.cross[0] <= 5 && p.cross[1] <= 2, "{:?}", p.cross);
        for (primer, end_gc) in [&p.left, &p.right].into_iter().zip(p.end_gc) {
            let tail = &primer[primer.len() - 5..];
            assert_eq!(end_gc, tail.matches(['G', 'C']).count());
            assert!(end_gc <= 3, "{primer}");
        }
        // 250 nM primer and 50 mM K+ melt higher than Primer-BLAST's 50 nM.
        for (mix, shown) in p.reaction_tm.into_iter().zip(p.tm) {
            assert!(mix > shown && mix < shown + 10.0, "{mix} {shown}");
        }
    }
    let tsv = export("tsv", &got.id, &got.pairs).unwrap();
    let mut lines = tsv.lines();
    let header = lines.next().unwrap();
    assert!(header.contains("\tpenalty\tforward_tm_mix\t"), "{header}");
    assert!(header.ends_with("\treverse_end_gc"), "{header}");
    let columns = header.split('\t').count();
    assert!(lines.all(|l| l.split('\t').count() == columns));
}

// With no pair under the rules, they give way a little and a warning says so.
#[test]
fn rules_are_relaxed_only_when_no_pair_is_found() {
    let mut request = request("taq");
    request.targets = String::new();
    // No primer has exactly this Tm: only the wider window of the second try
    // holds any.
    request.tm = [60.0; 3];
    let warned = |w: &String| w.contains("No pair meets every quality rule");
    let got = design(&request, &AtomicBool::new(false), None, &[]).unwrap();
    assert!(!got.pairs.is_empty());
    assert_eq!(got.warnings.iter().filter(|w| warned(w)).count(), 1);
    for p in &got.pairs {
        assert!(p.tm.iter().all(|t| (59.0..=61.0).contains(t)), "{:?}", p.tm);
        assert!(p.self_any.iter().all(|&s| s <= 6) && p.self_end.iter().all(|&s| s <= 3));
        assert!(p.cross[0] <= 6 && p.cross[1] <= 3);
    }
    // Nothing to relax into: no pair and no claim about any.
    request.tm = [90.0; 3];
    let none = design(&request, &AtomicBool::new(false), None, &[]).unwrap();
    assert!(none.pairs.is_empty() && !none.warnings.iter().any(warned));
}
