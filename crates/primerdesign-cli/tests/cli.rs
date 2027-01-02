//! The binary as a user runs it, including the Milestone 5 gate.

use std::io::Write;
use std::path::PathBuf;
use std::process::{Command, Output, Stdio};

fn run(args: &[&str], stdin: &str) -> Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_primerdesign"))
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    // A command that fails on its arguments may close the pipe first.
    let _ = child.stdin.take().unwrap().write_all(stdin.as_bytes());
    child.wait_with_output().unwrap()
}

fn stdout(o: &Output) -> String {
    String::from_utf8(o.stdout.clone()).unwrap()
}

fn code(o: &Output) -> i32 {
    o.status.code().unwrap()
}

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

fn scratch(name: &str) -> PathBuf {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

// F09 gate.
#[test]
fn dmso_flags_work_in_both_orders_and_prefixes_are_refused() {
    let oligo = "AGCGGATAACAATTTCACACAGG";
    let a = run(&["tm", oligo, "--dmso", "10.0", "--dmso-factor", "0.6"], "");
    let b = run(&["tm", oligo, "--dmso-factor", "0.6", "--dmso", "10.0"], "");
    let plain = run(&["tm", oligo], "");
    assert_eq!((code(&a), code(&b), code(&plain)), (0, 0, 0));
    assert_eq!(stdout(&a), stdout(&b));
    let tm = |o: &Output| -> f64 {
        stdout(o)
            .lines()
            .nth(1)
            .unwrap()
            .split('\t')
            .nth(1)
            .unwrap()
            .parse()
            .unwrap()
    };
    assert!((tm(&plain) - tm(&a) - 6.0).abs() < 0.02);
    for bad in [
        ["--dmso-fac", "0.6"],
        ["--dms", "10"],
        ["--dmso_fact", "0.6"],
        ["--unknown", "1"],
    ] {
        assert_eq!(code(&run(&["tm", oligo, bad[0], bad[1]], "")), 2, "{bad:?}");
    }
}

// F22.
#[test]
fn numbers_must_be_finite_and_sequences_valid() {
    for bad in ["", "NaN", "inf", "1e999", "ten"] {
        assert_eq!(
            code(&run(&["tm", "ACGTACGT", "--mg", bad], "")),
            2,
            "{bad:?}"
        );
    }
    assert_eq!(code(&run(&["tm", "ACGTXCGT"], "")), 3);
    assert_eq!(code(&run(&["tm", "A"], "")), 3);
    assert_eq!(code(&run(&["design", "/no/such/file"], "")), 4);
    let lower = run(&["tm", "acgtacgtac"], "");
    assert!(stdout(&lower).contains("ACGTACGTAC"));
}

// F01 gate.
#[test]
fn five_hundred_introns() {
    let template = dna(60_000, 3);
    let introns: Vec<String> = (0..500).map(|i| format!("{},1", 100 + i * 110)).collect();
    let record = format!(
        "SEQUENCE_ID=many\nSEQUENCE_TEMPLATE={template}\nSEQUENCE_INTRON_LIST={}\n=\n",
        introns.join(" ")
    );
    let out = run(&["design"], &record);
    assert_eq!(code(&out), 0, "{}", stdout(&out));
    assert!(stdout(&out).contains("PRIMER_PAIR_NUM_RETURNED=5"));
    // Over the limit: refused before anything is stored.
    let many = "5,1 ".repeat(10_001);
    let record = format!("SEQUENCE_TEMPLATE={template}\nSEQUENCE_INTRON_LIST={many}\n=\n");
    let out = run(&["design"], &record);
    assert_eq!(code(&out), 3);
    assert!(stdout(&out).contains("exceed the limit"));
}

// F23 gate: nothing carries over from one record to the next.
#[test]
fn records_do_not_contaminate_each_other() {
    let (a, b) = (dna(600, 1), dna(600, 2));
    let first = format!(
        "SEQUENCE_ID=a\nSEQUENCE_TEMPLATE={a}\nSEQUENCE_TARGET=300,20\nPRIMER_NUM_RETURN=2\n\
         PRIMER_MIN_TM=58\nPRIMER_SALT_DIVALENT=3.0\nPRIMER_FIRST_BASE_INDEX=1\n=\n"
    );
    let second = format!("SEQUENCE_ID=b\nSEQUENCE_TEMPLATE={b}\n=\n");
    let both = run(&["design"], &format!("{first}{second}"));
    let alone = run(&["design"], &second);
    assert_eq!((code(&both), code(&alone)), (0, 0));
    assert!(stdout(&both).ends_with(&stdout(&alone)));
    // A broken record is reported and the others are still designed.
    let broken = "SEQUENCE_ID=x\nSEQUENCE_TEMPLATE=ACGT\nPRIMER_MIN_TM=abc\n=\n";
    let out = run(&["design"], &format!("{broken}{second}"));
    assert_eq!(code(&out), 3);
    assert!(stdout(&out).contains("PRIMER_ERROR=") && stdout(&out).ends_with(&stdout(&alone)));
    // Truncated input is not designed at all.
    let out = run(&["design"], &format!("{second}SEQUENCE_TEMPLATE={a}\n"));
    assert_eq!(code(&out), 3);
    assert!(out.stdout.is_empty());
}

#[test]
fn boulder_positions_follow_the_first_base() {
    let template = dna(500, 4);
    let record = format!("SEQUENCE_TEMPLATE={template}\nPRIMER_FIRST_BASE_INDEX=1\n=\n");
    let out = stdout(&run(&["design"], &record));
    let value = |tag: &str| -> String {
        out.lines()
            .find_map(|l| l.strip_prefix(&format!("{tag}=")))
            .unwrap()
            .to_owned()
    };
    let at = |tag: &str| -> (usize, usize) {
        let v = value(tag);
        let (a, b) = v.split_once(',').unwrap();
        (a.parse().unwrap(), b.parse().unwrap())
    };
    let (start, len) = at("PRIMER_LEFT_0");
    assert_eq!(
        value("PRIMER_LEFT_0_SEQUENCE"),
        template[start - 1..start - 1 + len]
    );
    let (end, len) = at("PRIMER_RIGHT_0");
    let forward: String = value("PRIMER_RIGHT_0_SEQUENCE")
        .chars()
        .rev()
        .map(|c| match c {
            'A' => 'T',
            'C' => 'G',
            'G' => 'C',
            _ => 'A',
        })
        .collect();
    assert_eq!(forward, template[end - len..end]);
}

#[test]
fn fasta_and_json_give_the_same_pairs() {
    let template = dna(500, 5);
    let fasta = run(&["design"], &format!(">one\n{template}\n"));
    let json = run(
        &["design", "--threads", "2"],
        &format!("{{\"id\":\"one\",\"sequence\":\"{template}\"}}"),
    );
    assert_eq!((code(&fasta), code(&json)), (0, 0));
    assert_eq!(stdout(&fasta), stdout(&json));
    let parsed: serde_json::Value = serde_json::from_slice(&fasta.stdout).unwrap();
    assert_eq!(parsed[0]["pairs"].as_array().unwrap().len(), 5);
    // A template that yields nothing: exit 1, still valid JSON.
    let none = run(&["design"], &format!(">r\n{}\n", "GATC".repeat(13)));
    assert_eq!(code(&none), 1);
    let parsed: serde_json::Value = serde_json::from_slice(&none.stdout).unwrap();
    assert!(parsed[0]["pairs"].as_array().unwrap().is_empty());
    let typo = run(&["design"], "{\"sequence\":\"ACGT\",\"target\":[]}");
    assert_eq!(code(&typo), 3);
}

#[test]
fn reference_and_mask_reduce_the_pairs() {
    let dir = scratch("reference");
    let template = dna(400, 6);
    let reference = dir.join("genome.fa");
    std::fs::write(&reference, format!(">a\n{template}\n>b\n{template}\n")).unwrap();
    let out = run(
        &["design", "--reference", reference.to_str().unwrap()],
        &format!(">t\n{template}\n"),
    );
    assert_eq!(code(&out), 1);

    // One copy, gzip or not, is the target; a foreign genome is reported.
    let once = format!(">a\n{template}\n");
    std::fs::write(&reference, &once).unwrap();
    let design = |extra: &[&str]| {
        let mut args = vec!["design", "--reference", reference.to_str().unwrap()];
        args.extend(extra);
        run(&args, &format!(">t\n{template}\n"))
    };
    let out = design(&["--max-mismatches", "2", "--max-off-target-size", "2000"]);
    assert_eq!(code(&out), 0);
    assert!(stdout(&out).contains("\"in_reference\":true"));
    assert!(stdout(&out).contains("off-target pairs 0"));
    assert!(!stdout(&out).contains("not in the reference"));
    std::fs::write(&reference, format!(">a\n{}\n", dna(2000, 99))).unwrap();
    let out = design(&[]);
    assert_eq!(code(&out), 0);
    assert!(stdout(&out).contains("\"in_reference\":false"));
    assert!(stdout(&out).contains("not in the reference"));
    assert_ne!(code(&design(&["--max-mismatches", "6"])), 0);
    assert_ne!(code(&run(&["design", "--max-mismatches", "2"], "")), 0);

    // Every word of the template is very frequent.
    let path = |name: &str| dir.join(name).to_str().unwrap().to_owned();
    for k in [11, 16] {
        let mut counts = String::new();
        for word in template.as_bytes().windows(k) {
            counts.push_str(std::str::from_utf8(word).unwrap());
            counts.push_str(" 1000000\n");
        }
        std::fs::write(path(&format!("{k}.txt")), counts).unwrap();
        let out = run(
            &[
                "mask",
                "build",
                &path(&format!("{k}.txt")),
                "--k",
                &k.to_string(),
                "--out",
                &path(&format!("{k}.list")),
            ],
            "",
        );
        assert_eq!(code(&out), 0);
    }
    let lists = ["--list11", &path("11.list"), "--list16", &path("16.list")];
    let mut args = vec!["mask", "apply", "-"];
    args.extend(lists);
    let out = run(&args, &format!(">t\n{template}\n"));
    assert_eq!(code(&out), 0);
    assert!(
        stdout(&out)
            .lines()
            .nth(1)
            .unwrap()
            .ends_with(|c: char| c.is_lowercase())
    );
    let mut args = vec!["design"];
    args.extend(lists);
    assert_eq!(code(&run(&args, &format!(">t\n{template}\n"))), 1);
}

#[test]
fn thal_and_melt() {
    let dimer = run(&["thal", "ACGTACGTACGT"], "");
    assert!(stdout(&dimer).contains("base_pairs\t12"));
    let hairpin = run(&["thal", "GGGCGCTTTTGCGCCC", "--mode", "hairpin"], "");
    assert!(
        stdout(&hairpin).contains("base_pairs\t6"),
        "{}",
        stdout(&hairpin)
    );
    assert_eq!(
        stdout(&run(&["thal", "AAAA", "AAAA"], "")),
        "no structure\n"
    );

    let sequence = dna(300, 9);
    let out = run(
        &[
            "melt", &sequence, "--from", "60", "--to", "110", "--step", "1",
        ],
        "",
    );
    assert_eq!(code(&out), 0);
    let text = stdout(&out);
    let closed: Vec<f64> = text
        .lines()
        .skip(1)
        .map(|l| l.split('\t').nth(2).unwrap().parse().unwrap())
        .collect();
    assert_eq!(closed.len(), 51);
    assert!(closed[0] > 0.9 && closed[50] < 0.1, "{closed:?}");
    assert!(closed.windows(2).all(|w| w[1] <= w[0] + 1e-4));
    assert_eq!(code(&run(&["melt", "ACGT", "--step", "0"], "")), 3);
}

// F18: a signal is noticed at a checkpoint and reported as exit code 6.
#[cfg(unix)]
#[test]
fn interrupt_exits_with_six() {
    let records = format!(">t\n{}\n", dna(100_000, 11)).repeat(40);
    let dir = scratch("signal");
    let input = dir.join("big.fa");
    std::fs::write(&input, records).unwrap();
    let mut child = Command::new(env!("CARGO_BIN_EXE_primerdesign"))
        .args(["design", input.to_str().unwrap()])
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .spawn()
        .unwrap();
    std::thread::sleep(std::time::Duration::from_millis(700));
    let sent = Command::new("kill")
        .args(["-INT", &child.id().to_string()])
        .status()
        .unwrap();
    assert!(sent.success());
    assert_eq!(child.wait().unwrap().code(), Some(6));
}

// Every Boulder tag reaches its own field.
#[test]
fn boulder_tags_reach_their_fields() {
    use primerdesign_cli::boulder;
    use primerdesign_core::{Chemistry, DesignConfig};
    let text = "SEQUENCE_ID=i\nSEQUENCE_TEMPLATE=ACGT\nSEQUENCE_TARGET=1,2\n\
        SEQUENCE_EXCLUDED_REGION=3,4\nSEQUENCE_INTRON_LIST=5,6\nSEQUENCE_INCLUDED_REGION=7,8\n\
        PRIMER_MIN_SIZE=11\nPRIMER_OPT_SIZE=12\nPRIMER_MAX_SIZE=13\nPRIMER_MIN_TM=21\n\
        PRIMER_OPT_TM=22\nPRIMER_MAX_TM=23\nPRIMER_MIN_GC=31\nPRIMER_MAX_GC=32\n\
        PRIMER_MAX_POLY_X=3\n\
        PRIMER_OPT_GC_PERCENT=31.5\nPRIMER_GC_CLAMP=2\nPRIMER_PRODUCT_SIZE_RANGE=40-50 60-70\nPRIMER_NUM_RETURN=9\n\
        PRIMER_SALT_MONOVALENT=41\nPRIMER_SALT_DIVALENT=2\nPRIMER_DNTP_CONC=0.3\n\
        PRIMER_DNA_CONC=55\nPRIMER_DMSO_CONC=3\nPRIMER_DMSO_FACTOR=0.5\nPRIMER_PAIR_MAX_DIFF_TM=1.5\n\
        PRIMER_NOPE=1\n=\n";
    let records = boulder::parse(text.as_bytes()).unwrap();
    let base = Chemistry {
        na_mm: 7.0,
        ..Chemistry::default()
    };
    let got = records[0].request(&DesignConfig::default(), &base).unwrap();
    let t = &got.target;
    assert_eq!((t.id.as_str(), t.sequence.as_str()), ("i", "ACGT"));
    assert_eq!(
        (&t.targets[0], &t.excluded[0], &t.introns[0]),
        (&(1..3), &(3..7), &(5..11))
    );
    assert_eq!(t.included_region, Some(7..15));
    let c = &got.config;
    assert_eq!(
        (c.primer_len.min, c.primer_len.opt, c.primer_len.max),
        (11, 12, 13)
    );
    assert_eq!((c.tm_c.min, c.tm_c.opt, c.tm_c.max), (21.0, 22.0, 23.0));
    assert_eq!(
        (c.min_gc_percent, c.opt_gc_percent, c.max_gc_percent),
        (31.0, 31.5, 32.0)
    );
    assert_eq!((c.gc_clamp, c.max_poly_x), (2, 3));
    assert_eq!(c.product_size_ranges, [40..=50, 60..=70]);
    let m = &got.chemistry;
    assert_eq!((m.na_mm, m.k_mm, m.mg_mm, m.dntp_mm), (0.0, 41.0, 2.0, 0.3));
    assert_eq!((m.dna_nm, m.dmso_pct, m.dmso_factor), (55.0, 3.0, 0.5));
    assert_eq!(got.num_return, Some(9));
    assert_eq!(got.max_tm_difference, Some(1.5));
    assert_eq!(got.unknown, ["PRIMER_NOPE"]);
}

// Every command line option changes what it says, and nothing else.
#[test]
fn options_reach_their_fields() {
    let oligo = "AGCGGATAACAATTTCACACAGG";
    let tm = |extra: &[&str]| {
        let mut args = vec!["tm", oligo];
        args.extend(extra);
        stdout(&run(&args, ""))
    };
    let all = [
        "--na",
        "--k",
        "--mg",
        "--dntp",
        "--dna",
        "--dmso",
        "--formamide",
    ];
    let mut seen = vec![tm(&[])];
    for option in all {
        let value = tm(&[option, "7"]);
        assert!(!seen.contains(&value), "{option}");
        seen.push(value);
    }
    let factor = |a: &str, b: &str| tm(&[a, "5", b, "2"]);
    assert_ne!(factor("--dmso", "--dmso-factor"), tm(&["--dmso", "5"]));
    assert_ne!(
        factor("--formamide", "--formamide-factor"),
        tm(&["--formamide", "5"])
    );
    assert_eq!(
        tm(&["--dmso", "5", "--formamide-factor", "2"]),
        tm(&["--dmso", "5"])
    );

    let template = format!(">t\n{}\n", dna(500, 12));
    let design = |extra: &[&str]| {
        let mut args = vec!["design", "--output", "tsv"];
        args.extend(extra);
        run(&args, &template)
    };
    let plain = stdout(&design(&[]));
    for extra in [
        ["--max-tm", "60"],
        ["--opt-tm", "62"],
        ["--min-tm", "60"],
        ["--polymerase", "q5"],
        ["--polymerase", "phusion"],
        ["--product-size", "300-400"],
        ["--num-return", "2"],
        ["--opt-gc", "70"],
        ["--gc-clamp", "0"],
        ["--max-poly-x", "2"],
    ] {
        assert_ne!(stdout(&design(&extra)), plain, "{extra:?}");
    }
    assert_ne!(
        stdout(&design(&["--polymerase", "q5"])),
        stdout(&design(&["--polymerase", "phusion"]))
    );
    let warned = run(&["design", "--polymerase", "q5", "--mg", "5"], &template);
    assert!(stdout(&warned).contains("preset sets Mg2+"));
    // Taq, the default, designs with the Mg2+ it is given.
    let kept = design(&["--mg", "5"]);
    assert_ne!(stdout(&kept), plain);
    assert!(!stdout(&kept).contains("preset sets Mg2+"));
}

#[test]
fn ignored_input_is_refused() {
    let dir = scratch("empty");
    let empty = dir.join("empty.fa");
    std::fs::write(&empty, "").unwrap();
    let path = empty.to_str().unwrap();
    let template = format!(">t\n{}\n", dna(300, 13));
    assert_eq!(code(&run(&["design", "--reference", path], &template)), 3);
    assert_eq!(code(&run(&["melt", "--fasta", path], "")), 3);
    assert_eq!(code(&run(&["thal", "ACGTACGT", "--dmso", "10"], "")), 3);
    assert_eq!(
        code(&run(&["thal", "ACGTACGT", "ACGT", "--mode", "hairpin"], "")),
        3
    );
    // A bad line spoils its record only.
    let good = format!("SEQUENCE_TEMPLATE={}\n=\n", dna(300, 13));
    let out = run(&["design"], &format!("{good}oops\n=\n{good}"));
    assert_eq!(code(&out), 3);
    assert_eq!(stdout(&out).matches("PRIMER_PAIR_NUM_RETURNED=").count(), 2);
    assert!(stdout(&out).contains("PRIMER_ERROR="));
    // The worst outcome wins, whatever follows it.
    let none = format!("SEQUENCE_TEMPLATE={}\n=\n", "GATC".repeat(13));
    assert_eq!(code(&run(&["design"], &format!("oops\n=\n{none}"))), 3);
    let typo = run(&["design"], "{\"sequence\":\"ACGT\",\"target\":[]}");
    assert!(String::from_utf8_lossy(&typo.stderr).contains("target"));
    // DMSO lowers the melting curve.
    let at = |extra: &[&str]| -> f64 {
        let mut args = vec!["melt", "GCGCATATGCGCATATGCGC", "--from", "70", "--to", "70"];
        args.extend(extra);
        let text = stdout(&run(&args, ""));
        text.lines()
            .nth(1)
            .unwrap()
            .split('\t')
            .nth(2)
            .unwrap()
            .parse()
            .unwrap()
    };
    assert!(at(&["--dmso", "10"]) < at(&[]));
}

// F01: a huge JSON list is dropped while it is being read.
#[test]
fn json_interval_lists_are_capped() {
    let list = vec!["[5,6]"; 100_001].join(",");
    let out = run(
        &["design"],
        &format!("{{\"sequence\":\"{}\",\"introns\":[{list}]}}", dna(300, 14)),
    );
    assert_eq!(code(&out), 3);
    assert!(String::from_utf8_lossy(&out.stderr).contains("exceed the limit"));
}

#[test]
fn hairpin_limit_is_an_option() {
    let template = format!(">t\n{}\n", dna(300, 13));
    let bad = run(&["design", "--max-hairpin-tm", "NaN"], &template);
    assert_eq!(code(&bad), 2);
    let strict = run(&["design", "--max-hairpin-tm", "0"], &template);
    // 0 °C rejects every primer that folds at all.
    assert!(matches!(code(&strict), 0 | 1));
    assert_ne!(stdout(&strict), stdout(&run(&["design"], &template)));
}

// An optimum nobody gave follows the GC bounds; a given one must lie inside.
#[test]
fn the_unset_gc_optimum_follows_the_bounds() {
    use primerdesign_cli::boulder;
    use primerdesign_core::{Chemistry, DesignConfig};
    let template = format!(">t\n{}\n", dna(500, 12));
    for bound in [["--min-gc", "55"], ["--max-gc", "45"]] {
        let moved = run(&["design", bound[0], bound[1]], &template);
        assert_eq!(code(&moved), 0, "{bound:?}");
    }
    let outside = run(&["design", "--min-gc", "55", "--opt-gc", "50"], &template);
    assert_eq!(code(&outside), 3);
    assert_eq!(
        code(&run(
            &["design", "--min-gc", "60", "--max-gc", "40"],
            &template
        )),
        3
    );

    // A record that sets only bounds, over an optimum from the command line.
    let text = "SEQUENCE_TEMPLATE=ACGT\nPRIMER_MAX_GC=40\n=\n\
        SEQUENCE_TEMPLATE=ACGT\nPRIMER_MIN_GC=65\n=\n\
        SEQUENCE_TEMPLATE=ACGT\nPRIMER_MAX_GC=40\nPRIMER_OPT_GC_PERCENT=60\n=\n";
    let records = boulder::parse(text.as_bytes()).unwrap();
    let base = DesignConfig {
        opt_gc_percent: 60.0,
        ..DesignConfig::default()
    };
    let config = |i: usize| {
        records[i]
            .request(&base, &Chemistry::default())
            .unwrap()
            .config
    };
    assert_eq!(config(0).opt_gc_percent, 40.0);
    assert_eq!(config(1).opt_gc_percent, 65.0);
    assert!(config(2).validate().is_err());
}

#[test]
fn qpcr_sets_defaults_that_explicit_options_override() {
    let template = format!(">t\n{}\n", dna(2000, 12));
    let design = |extra: &[&str]| {
        let mut args = vec!["design", "--output", "tsv"];
        args.extend(extra);
        let out = run(&args, &template);
        assert_eq!(code(&out), 0, "{extra:?}");
        stdout(&out)
    };
    let spelled = [
        "--product-size",
        "70-150",
        "--min-tm",
        "59",
        "--max-tm",
        "61",
        "--min-gc",
        "40",
        "--max-gc",
        "60",
        "--mg",
        "3",
        "--max-tm-difference",
        "1",
        "--strict",
    ];
    let preset = design(&["--qpcr"]);
    assert_eq!(preset, design(&spelled));
    assert_ne!(preset, design(&[]));
    // --no-strict keeps the rest of the preset and drops the rules.
    let loose = design(&["--qpcr", "--no-strict"]);
    assert_eq!(loose, design(&spelled[..spelled.len() - 1]));
    assert_ne!(loose, preset);
    let both = run(&["design", "--strict", "--no-strict"], &template);
    assert_eq!(code(&both), 2);
    let mut other = spelled;
    (other[1], other[11], other[13]) = ("100-300", "1.5", "0.5");
    let overridden = design(&[
        "--qpcr",
        "--product-size",
        "100-300",
        "--mg",
        "1.5",
        "--max-tm-difference",
        "0.5",
    ]);
    assert_eq!(overridden, design(&other));
    assert_ne!(overridden, preset);

    // Boulder tags win over the preset too.
    let record = |tags: &str| format!("SEQUENCE_TEMPLATE={}\n{tags}=\n", dna(2000, 12));
    let boulder = |args: &[&str], tags: &str| stdout(&run(args, &record(tags)));
    let tags = "PRIMER_PRODUCT_SIZE_RANGE=100-300\nPRIMER_SALT_DIVALENT=1.5\n\
        PRIMER_PAIR_MAX_DIFF_TM=0.5\n";
    let flags = [
        "design",
        "--qpcr",
        "--product-size",
        "100-300",
        "--mg",
        "1.5",
        "--max-tm-difference",
        "0.5",
    ];
    assert_eq!(boulder(&["design", "--qpcr"], tags), boulder(&flags, ""));

    // An optimum moved by --min-gc does not survive a record that widens the
    // bounds again.
    let wide = "PRIMER_MIN_GC=20\n";
    assert_eq!(
        boulder(&["design", "--min-gc", "55"], wide),
        boulder(&["design"], wide)
    );
}

fn annotation(name: &str) -> String {
    format!(
        "{}/../primerdesign-masker/tests/data/{name}",
        env!("CARGO_MANIFEST_DIR")
    )
}

// `SEQUENCE_OVERLAP_JUNCTION_LIST` names the base before each junction.
#[test]
fn boulder_junctions_are_read_as_primer3_does() {
    use primerdesign_cli::boulder;
    use primerdesign_core::{Chemistry, DesignConfig, JunctionMode};
    let template = dna(600, 5);
    let text = format!(
        "SEQUENCE_TEMPLATE={template}\nSEQUENCE_OVERLAP_JUNCTION_LIST=299\n=\n\
         SEQUENCE_TEMPLATE={template}\nSEQUENCE_OVERLAP_JUNCTION_LIST=300\n\
         PRIMER_FIRST_BASE_INDEX=1\nPRIMER_MIN_5_PRIME_OVERLAP_OF_JUNCTION=8\n\
         PRIMER_MIN_3_PRIME_OVERLAP_OF_JUNCTION=5\n=\n"
    );
    let records = boulder::parse(text.as_bytes()).unwrap();
    for (record, minima) in records.iter().zip([(7, 4), (8, 5)]) {
        let request = record
            .request(&DesignConfig::default(), &Chemistry::default())
            .unwrap();
        assert_eq!(request.target.junctions[0].position, 300);
        let rule = request.config.junction_rule.unwrap();
        assert_eq!(rule.mode, JunctionMode::Span);
        assert_eq!((rule.min_five_prime, rule.min_three_prime), minima);
        assert!(request.unknown.is_empty());
    }
    let out = run(&["design"], &text);
    assert_eq!(code(&out), 0, "{}", stdout(&out));
    // Written back in the same convention: 299 and 1 + 299.
    let text = stdout(&out);
    let (zero, one) = text.split_once("\n=\n").unwrap();
    for (record, before) in [(zero, ":299:?"), (one, ":300:?")] {
        let line = record
            .lines()
            .find(|l| l.starts_with("PRIMER_PAIR_0_JUNCTIONS="))
            .unwrap();
        assert!(line.contains(before), "{line}");
    }
}

#[test]
fn junctions_from_json_and_an_annotation() {
    let sequence = dna(2336, 9);
    let json =
        format!(r#"{{"id":"a","sequence":"{sequence}","junctions":[[668,92],[1500,null]]}}"#);
    let args = ["design", "--junctions", "span"];
    let out = run(&args, &json);
    assert_eq!(code(&out), 0, "{}", stdout(&out));
    assert!(
        stdout(&out).contains(r#""covered_by":"#),
        "{}",
        stdout(&out)
    );
    assert!(!stdout(&out).contains("not in the reference"));
    // Without junctions nothing changes in the output.
    let plain = run(&["design"], &format!(">a\n{sequence}\n"));
    assert!(!stdout(&plain).contains("junction"));

    // One record is in the file, one is not, one has another length.
    let short = &sequence[..2000];
    let fasta = format!(
        ">NM_004994.3 MMP9\n{sequence}AAAA\n>NM_000001.1\n{sequence}\n>NM_004994\n{short}\n"
    );
    let file = annotation("mmp9.gff3");
    let args = [
        "design",
        "--annotation",
        &file,
        "--junctions",
        "span",
        "--output",
        "tsv",
    ];
    let out = run(&args, &fasta);
    assert_eq!(code(&out), 3, "{}", stdout(&out));
    let text = stdout(&out);
    let mut lines = text.lines();
    assert!(lines.next().unwrap().ends_with("\tpenalty\tjunctions"));
    assert!(
        text.contains("NM_000001.1 is not in the annotation"),
        "{text}"
    );
    assert!(text.contains("paste the whole transcript"), "{text}");
    let pair = lines.next().unwrap();
    assert!(pair.starts_with("NM_004994.3 MMP9\t0\t"), "{pair}");
    let used = pair.split('\t').next_back().unwrap();
    assert!(used.contains("left:") || used.contains("right:"), "{used}");

    // Junctions of the record win; a rule without any is an error.
    let own =
        format!(r#"{{"id":"NM_004994.3","sequence":"{sequence}","junctions":[[1000,null]]}}"#);
    let out = run(
        &["design", "--annotation", &file, "--junctions", "span"],
        &own,
    );
    assert!(
        stdout(&out).contains(r#""position":1000"#),
        "{}",
        stdout(&out)
    );
    let bare = run(
        &["design", "--junctions", "span"],
        &format!(">a\n{sequence}\n"),
    );
    assert!(stdout(&bare).contains("no exon junctions given"));
    let long = run(&["design", "--junctions", "intron"], &own);
    assert!(
        stdout(&long).contains("let a primer span a junction instead"),
        "{}",
        stdout(&long)
    );
    assert_eq!(code(&run(&["design", "--min-intron", "5"], &own)), 2);
}
