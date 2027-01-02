//! `primerdesign design`.

use std::io::Write;
use std::sync::atomic::AtomicBool;

use primerdesign_core::{Junction, QPCR_MAX_TM_DIFFERENCE};
use primerdesign_engine::{
    DesignResult, Designer, EngineSettings, HairpinLimit, JunctionSite, JunctionUse, OligoStats,
    Probe, Quality, Sites,
};
use primerdesign_masker::{accession, check_length, missing, open_annotation};
use serde::de::{SeqAccess, Visitor};
use serde::{Deserialize, Deserializer, Serialize};

use super::{
    Chemistry, DEFAULT_MAX_LIBRARY_SCORE, DesignArgs, DnaSequence, Genome, InputFormat, Mask,
    Masker, MisprimingLibrary, OutputFormat, PrimerError, Result, SeqTarget, check, chemistry,
    config, database, library, masker, read_all, settle_gc_optimum, write_error,
};
use crate::{boulder, exit, exit_code, fasta};

/// Most intervals of one kind read from JSON; the design limit is lower, and
/// this one only bounds memory.
const MAX_JSON_INTERVALS: usize = 100_000;

const NOT_IN_REFERENCE: &str =
    "The amplicons are not in the reference: wrong genome, or a cDNA split by introns?";

/// A JSON list that stops reading when it grows too long.
struct Capped<T>(Vec<T>);

impl<T> Default for Capped<T> {
    fn default() -> Self {
        Self(Vec::new())
    }
}

impl<'de, T: Deserialize<'de>> Deserialize<'de> for Capped<T> {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> std::result::Result<Self, D::Error> {
        struct Items<T>(std::marker::PhantomData<T>);
        impl<'de, T: Deserialize<'de>> Visitor<'de> for Items<T> {
            type Value = Capped<T>;
            fn expecting(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
                f.write_str("a list of pairs")
            }
            fn visit_seq<A: SeqAccess<'de>>(
                self,
                mut seq: A,
            ) -> std::result::Result<Capped<T>, A::Error> {
                let mut list = Vec::new();
                while let Some(item) = seq.next_element()? {
                    if list.len() == MAX_JSON_INTERVALS {
                        return Err(serde::de::Error::custom("intervals exceed the limit"));
                    }
                    list.push(item);
                }
                Ok(Capped(list))
            }
        }
        deserializer.deserialize_seq(Items(std::marker::PhantomData))
    }
}

/// `[start, end]` items.
type Intervals = Capped<(usize, usize)>;

/// One template of JSON input; coordinates are 0-based, end excluded.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct JsonTarget {
    #[serde(default)]
    id: String,
    sequence: String,
    included_region: Option<(usize, usize)>,
    #[serde(default)]
    targets: Intervals,
    #[serde(default)]
    excluded: Intervals,
    #[serde(default)]
    introns: Intervals,
    /// `[position, intron length or null]`.
    #[serde(default)]
    junctions: Capped<(usize, Option<usize>)>,
}

impl From<JsonTarget> for SeqTarget {
    fn from(t: JsonTarget) -> Self {
        let ranges = |list: Intervals| list.0.into_iter().map(|(a, b)| a..b).collect();
        Self {
            id: t.id,
            sequence: t.sequence,
            included_region: t.included_region.map(|(a, b)| a..b),
            targets: ranges(t.targets),
            excluded: ranges(t.excluded),
            introns: ranges(t.introns),
            junctions: t
                .junctions
                .0
                .into_iter()
                .map(|(position, intron_len)| Junction {
                    position,
                    intron_len,
                })
                .collect(),
        }
    }
}

/// One object or an array of them, told apart by the first character so that
/// errors name the offending field.
fn json_targets(data: &[u8]) -> serde_json::Result<Vec<JsonTarget>> {
    if data.trim_ascii_start().first() == Some(&b'[') {
        serde_json::from_slice(data)
    } else {
        serde_json::from_slice(data).map(|one| vec![one])
    }
}

/// One record to design: a failure to even read it stays with the record.
struct Job {
    id: String,
    request: Result<boulder::Request>,
}

#[derive(Serialize)]
struct Primer<'a> {
    sequence: &'a str,
    /// 0-based leftmost template position.
    start: usize,
    length: usize,
    tm_c: f32,
    gc_percent: f32,
}

#[derive(Serialize)]
struct Pair<'a> {
    left: Primer<'a>,
    right: Primer<'a>,
    product_size: usize,
    ta_c: f64,
    cross_dimer_dg: f64,
    penalty: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    probe: Option<Oligo<'a>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    in_reference: Option<bool>,
    /// Only for records that have junctions.
    #[serde(skip_serializing_if = "Option::is_none")]
    junctions: Option<Vec<Covered>>,
}

#[derive(Serialize)]
struct Covered {
    position: usize,
    intron_length: Option<usize>,
    covered_by: &'static str,
}

impl From<&JunctionUse> for Covered {
    fn from(used: &JunctionUse) -> Self {
        Self {
            position: used.junction.position,
            intron_length: used.junction.intron_len,
            covered_by: match used.by {
                JunctionSite::Left => "left",
                JunctionSite::Right => "right",
                JunctionSite::Between => "amplicon",
            },
        }
    }
}

/// `left:157:801;amplicon:390:?`, with positions moved by `shift`.
fn listed(junctions: &[Covered], shift: impl Fn(usize) -> usize) -> String {
    let one = |c: &Covered| {
        let intron = c
            .intron_length
            .map_or_else(|| "?".to_owned(), |l| l.to_string());
        format!("{}:{}:{intron}", c.covered_by, shift(c.position))
    };
    junctions.iter().map(one).collect::<Vec<_>>().join(";")
}

#[derive(Serialize)]
struct Oligo<'a> {
    sequence: &'a str,
    /// 0-based leftmost template position.
    start: usize,
    length: usize,
    /// `+` for the template strand, `-` for its complement.
    strand: char,
    tm_c: f64,
    gc_percent: f64,
}

impl<'a> From<&'a Probe> for Oligo<'a> {
    fn from(p: &'a Probe) -> Self {
        Self {
            sequence: &p.sequence,
            start: p.start,
            length: p.len,
            strand: if p.reverse { '-' } else { '+' },
            tm_c: p.tm_c,
            gc_percent: p.gc_percent,
        }
    }
}

#[derive(Serialize)]
struct Report<'a> {
    id: &'a str,
    #[serde(skip_serializing_if = "Option::is_none")]
    error: Option<String>,
    warnings: Vec<String>,
    pairs: Vec<Pair<'a>>,
    explain_left: String,
    explain_right: String,
    explain_pairs: String,
    selection_optimal: bool,
}

struct Outcome {
    id: String,
    first_base: usize,
    warnings: Vec<String>,
    /// Whether the record has junctions, and whether they are asked for.
    junctions: bool,
    rule: bool,
    result: Result<(DesignResult, String)>,
}

/// A counter only a junction rule raises, shown when it did.
fn junction_count(count: u64) -> String {
    if count == 0 {
        String::new()
    } else {
        format!(", junction {count}")
    }
}

fn explain(s: &OligoStats) -> String {
    format!(
        "considered {}, excluded region {}, ambiguous {}, GC {}, GC clamp {}, 3' G/C {}, poly-X {}, \
         Tm {}, masked {}, SNP {}, 3' stability {}, self complementarity {}, hairpin {}, homodimer {}, \
         ok {}, not needed {}{}",
        s.considered,
        s.excluded_region,
        s.ambiguous,
        s.gc,
        s.gc_clamp,
        s.end_gc,
        s.poly_x,
        s.tm,
        s.masked,
        s.snp,
        s.end_stability,
        s.self_complementarity,
        s.hairpin,
        s.homodimer,
        s.ok,
        s.unchecked,
        junction_count(s.junction)
    )
}

fn explain_pairs(r: &DesignResult) -> String {
    let p = r.pair_stats;
    format!(
        "considered {}, geometry {}, Tm difference {}, heterodimer {}, unspecific primers {}, \
         library primers {}, off-target pairs {}, no probe {}, ok {}{}",
        p.considered,
        p.geometry,
        p.tm_difference,
        p.heterodimer,
        p.unspecific_primers,
        p.library_primers,
        p.off_target,
        p.no_probe,
        p.ok,
        junction_count(p.junction)
    )
}

fn jobs(args: &DesignArgs, data: &[u8]) -> Result<(Vec<Job>, InputFormat)> {
    let format = match args.format {
        InputFormat::Auto => match data.trim_ascii_start().first() {
            Some(b'>') => InputFormat::Fasta,
            Some(b'{' | b'[') => InputFormat::Json,
            _ => InputFormat::Boulder,
        },
        other => other,
    };
    let config = config(args);
    let settled = settle_gc_optimum(args, config.clone());
    let chemistry = chemistry(args);
    let plain = |target: SeqTarget| Job {
        id: target.id.clone(),
        request: Ok(boulder::Request {
            target,
            config: settled.clone(),
            chemistry: chemistry.clone(),
            num_return: None,
            max_tm_difference: None,
            first_base: 0,
            unknown: Vec::new(),
        }),
    };
    let jobs = match format {
        InputFormat::Fasta => fasta::parse(data)?
            .into_iter()
            .map(|(id, sequence)| {
                plain(SeqTarget {
                    id,
                    sequence,
                    ..SeqTarget::default()
                })
            })
            .collect(),
        InputFormat::Json => {
            let targets = json_targets(data).map_err(|e| PrimerError::InvalidParameter {
                name: "JSON",
                reason: e.to_string(),
            })?;
            targets.into_iter().map(|t| plain(t.into())).collect()
        }
        InputFormat::Boulder | InputFormat::Auto => boulder::parse(data)?
            .iter()
            .map(|record| Job {
                id: record.get("SEQUENCE_ID").unwrap_or_default().to_owned(),
                request: record.request(&config, &chemistry),
            })
            .collect(),
    };
    Ok((jobs, format))
}

/// Gives every record without junctions of its own those of its transcript,
/// reading the annotation once. A record whose transcript is not there, or does
/// not have its length, fails alone.
fn annotate(jobs: &mut [Job], path: &std::path::Path, cancel: &AtomicBool) -> Result<()> {
    let bare = |job: &Job| {
        job.request
            .as_ref()
            .is_ok_and(|r| r.target.junctions.is_empty())
    };
    let wanted: Vec<&str> = jobs
        .iter()
        .filter(|job| bare(job))
        .map(|job| accession(&job.id))
        .collect();
    let found = open_annotation(path, &wanted, Some(cancel))?;
    for job in jobs.iter_mut().filter(|job| bare(job)) {
        let name = accession(&job.id);
        let checked = found
            .get(name)
            .ok_or_else(|| missing(name))
            .and_then(|transcript| {
                let sequence = job.request.as_ref().map_or("", |r| &r.target.sequence);
                check_length(transcript, sequence)?;
                Ok(transcript)
            });
        match (checked, &mut job.request) {
            (Ok(transcript), Ok(request)) => {
                request.target.junctions.clone_from(&transcript.junctions);
            }
            (Err(error), request) => *request = Err(error),
            (Ok(_), Err(_)) => {}
        }
    }
    Ok(())
}

/// What stays the same for all records.
struct Shared {
    masker: Option<Masker>,
    reference: Option<Genome>,
    library: Option<MisprimingLibrary>,
}

fn one(
    args: &DesignArgs,
    shared: &Shared,
    request: &boulder::Request,
    cancel: &AtomicBool,
) -> Result<(DesignResult, String)> {
    let mut settings = EngineSettings {
        quality: (args.strict || args.qpcr && !args.no_strict).then(Quality::default),
        ..EngineSettings::default()
    };
    if let Some(n) = request.num_return.or(args.num_return) {
        settings.num_return = n;
    }
    // The record wins over the command line, which wins over --qpcr.
    if let Some(difference) = request
        .max_tm_difference
        .or(args.max_tm_difference)
        .or(args.qpcr.then_some(QPCR_MAX_TM_DIFFERENCE))
    {
        settings.max_tm_difference = difference;
    }
    if let Some(temp_c) = args.max_hairpin_tm {
        settings.hairpin_limit = HairpinLimit::Celsius(temp_c);
    }
    if let Some(mismatches) = args.max_mismatches {
        settings.site_search.max_mismatches = mismatches;
    }
    settings.site_search.blast = !args.no_blast;
    if let Some(size) = args.max_off_target_size {
        settings.max_off_target_size = size;
    }
    let designer = Designer::new(&request.config, &request.chemistry, &settings)?;
    let mask: Option<Mask> = match &shared.masker {
        Some(m) => Some(m.mask(&DnaSequence::parse(&request.target.sequence)?)?),
        None => None,
    };
    let sites = Sites {
        mask: mask.as_ref(),
        snps: None,
        specificity: None,
        library: shared.library.as_ref(),
        genome: shared.reference.as_ref(),
    };
    let result = designer.design(&request.target, sites, Some(cancel))?;
    Ok((result, request.target.sequence.clone()))
}

fn report(outcome: &Outcome) -> Report<'_> {
    let mut report = Report {
        id: &outcome.id,
        error: None,
        warnings: outcome.warnings.clone(),
        pairs: Vec::new(),
        explain_left: String::new(),
        explain_right: String::new(),
        explain_pairs: String::new(),
        selection_optimal: false,
    };
    match &outcome.result {
        Err(error) => report.error = Some(error.to_string()),
        Ok((result, _)) => {
            report
                .warnings
                .extend(result.warnings.iter().map(|w| format!("{w:?}")));
            report.explain_left = explain(&result.left_stats);
            report.explain_right = explain(&result.right_stats);
            report.explain_pairs = explain_pairs(result);
            report.selection_optimal = result.selection_optimal;
            report.pairs = result
                .pairs
                .iter()
                .map(|p| {
                    let primer = |sequence, c: &primerdesign_engine::Candidate| Primer {
                        sequence,
                        start: c.range().start,
                        length: c.range().len(),
                        tm_c: c.tm_c,
                        gc_percent: c.gc_percent,
                    };
                    Pair {
                        left: primer(p.left_sequence.as_str(), &p.left),
                        right: primer(p.right_sequence.as_str(), &p.right),
                        product_size: p.product_size,
                        ta_c: p.ta_c,
                        cross_dimer_dg: p.cross_dimer_dg,
                        penalty: p.penalty,
                        probe: p.probe.as_ref().map(Oligo::from),
                        in_reference: p.in_reference,
                        junctions: outcome
                            .junctions
                            .then(|| p.junctions.iter().map(Covered::from).collect()),
                    }
                })
                .collect();
            let absent = |p: &primerdesign_engine::PrimerPair| p.in_reference == Some(false);
            // With a junction rule that is the expected place for a cDNA.
            if !outcome.rule && !result.pairs.is_empty() && result.pairs.iter().all(absent) {
                report.warnings.push(NOT_IN_REFERENCE.into());
            }
        }
    }
    report
}

fn warnings(request: &boulder::Request) -> Vec<String> {
    let mut out: Vec<String> = request
        .unknown
        .iter()
        .map(|t| format!("unknown tag {t}"))
        .collect();
    let salts = request.config.polymerase.salt_override();
    let asked = &request.chemistry;
    for (name, preset, given) in [
        ("Na+", salts.na_mm, asked.na_mm),
        ("K+", salts.k_mm, asked.k_mm),
        ("Mg2+", salts.mg_mm, asked.mg_mm),
    ] {
        let default = Chemistry::default();
        let changed = given
            != match name {
                "Na+" => default.na_mm,
                "K+" => default.k_mm,
                _ => default.mg_mm,
            };
        if let Some(preset) = preset.filter(|&p| changed && p != given) {
            out.push(format!(
                "the polymerase preset sets {name} to {preset} mM, not {given} mM"
            ));
        }
    }
    out
}

/// Keeps a value on its own line in line-based formats.
fn clean(text: &str) -> String {
    text.replace(['\n', '\r', '\t'], " ")
}

fn write_boulder(out: &mut dyn Write, outcome: &Outcome) -> std::io::Result<()> {
    let report = report(outcome);
    let base = outcome.first_base;
    writeln!(out, "SEQUENCE_ID={}", clean(report.id))?;
    if let Ok((_, sequence)) = &outcome.result {
        writeln!(out, "SEQUENCE_TEMPLATE={}", clean(sequence))?;
    }
    if let Some(error) = &report.error {
        writeln!(out, "PRIMER_ERROR={}", clean(error))?;
    }
    if !report.warnings.is_empty() {
        writeln!(out, "PRIMER_WARNING={}", clean(&report.warnings.join("; ")))?;
    }
    if report.error.is_none() {
        writeln!(out, "PRIMER_LEFT_EXPLAIN={}", report.explain_left)?;
        writeln!(out, "PRIMER_RIGHT_EXPLAIN={}", report.explain_right)?;
        writeln!(out, "PRIMER_PAIR_EXPLAIN={}", report.explain_pairs)?;
        writeln!(out, "PRIMER_PAIR_NUM_RETURNED={}", report.pairs.len())?;
    }
    for (i, p) in report.pairs.iter().enumerate() {
        writeln!(out, "PRIMER_PAIR_{i}_PENALTY={:.4}", p.penalty)?;
        writeln!(out, "PRIMER_LEFT_{i}_SEQUENCE={}", p.left.sequence)?;
        writeln!(out, "PRIMER_RIGHT_{i}_SEQUENCE={}", p.right.sequence)?;
        // A right primer is located by its 5' end, the last base it covers.
        writeln!(
            out,
            "PRIMER_LEFT_{i}={},{}",
            p.left.start + base,
            p.left.length
        )?;
        writeln!(
            out,
            "PRIMER_RIGHT_{i}={},{}",
            p.right.start + p.right.length - 1 + base,
            p.right.length
        )?;
        writeln!(out, "PRIMER_LEFT_{i}_TM={:.3}", p.left.tm_c)?;
        writeln!(out, "PRIMER_RIGHT_{i}_TM={:.3}", p.right.tm_c)?;
        writeln!(out, "PRIMER_PAIR_{i}_PRODUCT_SIZE={}", p.product_size)?;
        if let Some(junctions) = &p.junctions {
            // As in the input: the index of the base before the junction.
            let text = listed(junctions, |p| p.saturating_sub(1) + base);
            writeln!(out, "PRIMER_PAIR_{i}_JUNCTIONS={text}")?;
        }
        if let Some(probe) = &p.probe {
            writeln!(out, "PRIMER_INTERNAL_{i}_SEQUENCE={}", probe.sequence)?;
            writeln!(
                out,
                "PRIMER_INTERNAL_{i}={},{}",
                probe.start + base,
                probe.length
            )?;
            writeln!(out, "PRIMER_INTERNAL_{i}_TM={:.3}", probe.tm_c)?;
            writeln!(out, "PRIMER_INTERNAL_{i}_STRAND={}", probe.strand)?;
        }
    }
    writeln!(out, "=")
}

fn write_tsv(
    out: &mut dyn Write,
    outcome: &Outcome,
    with_probe: bool,
    with_junctions: bool,
) -> std::io::Result<()> {
    let report = report(outcome);
    if let Some(error) = &report.error {
        writeln!(out, "{}\tERROR\t{}", clean(report.id), clean(error))?;
    }
    for (i, p) in report.pairs.iter().enumerate() {
        write!(
            out,
            "{}\t{i}\t{}\t{}\t{}\t{}\t{:.2}\t{:.2}\t{}\t{:.1}\t{:.4}",
            clean(report.id),
            p.left.sequence,
            p.right.sequence,
            p.left.start,
            p.right.start,
            p.left.tm_c,
            p.right.tm_c,
            p.product_size,
            p.ta_c,
            p.penalty
        )?;
        // Columns that only runs with probes have.
        if let Some(probe) = &p.probe {
            write!(
                out,
                "\t{}\t{}\t{:.2}\t{}",
                probe.sequence, probe.start, probe.tm_c, probe.strand
            )?;
        } else if with_probe {
            write!(out, "\t\t\t\t")?;
        }
        if with_junctions {
            let text = p.junctions.as_deref().map(|j| listed(j, |p| p));
            write!(out, "\t{}", text.unwrap_or_default())?;
        }
        writeln!(out)?;
    }
    Ok(())
}

pub(super) fn run(args: &DesignArgs, cancel: &AtomicBool, out: &mut dyn Write) -> Result<u8> {
    if args.threads > 0 {
        rayon::ThreadPoolBuilder::new()
            .num_threads(args.threads.min(1024))
            .build_global()
            .map_err(|e| PrimerError::InvalidParameter {
                name: "threads",
                reason: e.to_string(),
            })?;
    }
    // Command line settings are checked before any input is read.
    settle_gc_optimum(args, config(args)).validate()?;
    chemistry(args).validate()?;
    let shared = Shared {
        masker: match (&args.list11, &args.list16) {
            (Some(a), Some(b)) => Some(masker(a, b)?),
            _ => None,
        },
        reference: database(
            args.reference.as_deref(),
            args.transcripts.as_deref(),
            cancel,
        )?,
        library: args
            .mispriming_library
            .as_deref()
            .map(|path| {
                let max = args.max_library_score.unwrap_or(DEFAULT_MAX_LIBRARY_SCORE);
                library(path, max)
            })
            .transpose()?,
    };
    let data = read_all(&args.input)?;
    // A signal during a long read must not be reported as bad input.
    check(cancel)?;
    let (mut jobs, format) = jobs(args, &data)?;
    if jobs.is_empty() {
        return Err(PrimerError::InvalidParameter {
            name: "input",
            reason: "no records".into(),
        });
    }
    if let Some(path) = &args.annotation {
        annotate(&mut jobs, path, cancel)?;
    }
    let output = args.output.unwrap_or(if format == InputFormat::Boulder {
        OutputFormat::Boulder
    } else {
        OutputFormat::Json
    });
    // One header for all records: any of them may ask for a probe.
    let with_probe = jobs
        .iter()
        .any(|j| j.request.as_ref().is_ok_and(|r| r.config.probe.is_some()));
    let with_junctions = jobs.iter().any(|j| {
        j.request
            .as_ref()
            .is_ok_and(|r| !r.target.junctions.is_empty())
    });
    match output {
        OutputFormat::Json => write!(out, "[").map_err(write_error)?,
        OutputFormat::Tsv => writeln!(
            out,
            "id\trank\tleft\tright\tleft_start\tright_start\tleft_tm\tright_tm\tproduct\tta\tpenalty{}{}",
            if with_probe {
                "\tprobe\tprobe_start\tprobe_tm\tprobe_strand"
            } else {
                ""
            },
            if with_junctions { "\tjunctions" } else { "" }
        )
        .map_err(write_error)?,
        OutputFormat::Boulder => {}
    }
    let mut code = exit::OK;
    for (index, job) in jobs.into_iter().enumerate() {
        check(cancel)?;
        let outcome = match job.request {
            Ok(request) => Outcome {
                id: job.id,
                first_base: request.first_base,
                warnings: warnings(&request),
                junctions: !request.target.junctions.is_empty(),
                rule: request.config.junction_rule.is_some(),
                result: one(args, &shared, &request, cancel),
            },
            Err(error) => Outcome {
                id: job.id,
                first_base: 0,
                warnings: Vec::new(),
                junctions: false,
                rule: false,
                result: Err(error),
            },
        };
        match &outcome.result {
            Err(PrimerError::Cancelled) => return Err(PrimerError::Cancelled),
            // The worst outcome of all records decides.
            Err(error) => code = code.max(exit_code(error)),
            Ok((r, _)) if r.pairs.is_empty() => code = code.max(exit::NO_PAIRS),
            Ok(_) => {}
        }
        match output {
            OutputFormat::Json => {
                if index > 0 {
                    write!(out, ",").map_err(write_error)?;
                }
                writeln!(out).map_err(write_error)?;
                serde_json::to_writer(&mut *out, &report(&outcome))
                    .map_err(|e| write_error(e.into()))?;
            }
            OutputFormat::Tsv => {
                write_tsv(out, &outcome, with_probe, with_junctions).map_err(write_error)?
            }
            OutputFormat::Boulder => write_boulder(out, &outcome).map_err(write_error)?,
        }
    }
    if output == OutputFormat::Json {
        writeln!(out, "\n]").map_err(write_error)?;
    }
    Ok(code)
}
