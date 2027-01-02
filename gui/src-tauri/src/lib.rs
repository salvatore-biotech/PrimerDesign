//! What the window asks the engine for, in plain Rust. Every call carries its
//! whole request: nothing is remembered between calls.
//!
//! Positions crossing this boundary are 1-based and include both ends.

pub mod exons;
pub mod genomes;

use std::path::PathBuf;
use std::sync::atomic::AtomicBool;

use primerdesign_core::{
    Base, Bounds, Chemistry, DesignConfig, DnaSequence, Junction, JunctionMode, JunctionRule,
    PolymeraseProfile, PrimerError, ProbeConfig, Result, SeqTarget, Warning,
};
use primerdesign_dp::{AlignMode, DimerScoringMode, EnergyModel, ThalScratchpad};
use primerdesign_engine::{
    DEFAULT_MAX_LIBRARY_SCORE, Designer, EngineSettings, JunctionSite, MisprimingLibrary,
    OligoStats, Quality, Sites, complementarity,
};
use primerdesign_masker::Genome;
use primerdesign_thermo::{DuplexThermo, Melting};
use serde::{Deserialize, Serialize};

/// Reaction conditions as entered.
#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct Conditions {
    /// `taq`, `q5` or `phusion`.
    pub preset: String,
    /// Na+ in mM.
    pub na_mm: f64,
    /// K+ in mM.
    pub k_mm: f64,
    /// Mg2+ in mM; replaced by the Q5 and Phusion presets.
    pub mg_mm: f64,
    /// dNTP in mM.
    pub dntp_mm: f64,
    /// Primer concentration in nM.
    pub dna_nm: f64,
    /// DMSO in percent.
    pub dmso_pct: f64,
}

/// The genome a run is checked against.
#[derive(Debug, Clone, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Reference {
    /// A built-in one, by identifier.
    Builtin(String),
    /// A FASTA file of the user's.
    File(PathBuf),
}

/// One design run.
#[derive(Debug, Clone, Deserialize)]
pub struct DesignRequest {
    /// Plain sequence or one FASTA record.
    pub sequence: String,
    /// Reaction conditions.
    pub conditions: Conditions,
    /// Primer length: minimum, optimum, maximum.
    pub size: [usize; 3],
    /// Tm in °C: minimum, optimum, maximum.
    pub tm: [f64; 3],
    /// GC %: minimum, optimum, maximum.
    pub gc: [f64; 3],
    /// G/C bases required at the 3' end, 0 to disable.
    pub gc_clamp: usize,
    /// Longest run of one base.
    pub max_poly_x: usize,
    /// Largest Tm difference within a pair in °C.
    pub max_tm_difference: f64,
    /// Amplicon length: minimum and maximum.
    pub product: [usize; 2],
    /// Pairs wanted.
    pub num_return: usize,
    /// `start-end` items the amplicon must span, separated by commas or blanks.
    pub targets: String,
    /// Ask for a qPCR probe inside each amplicon.
    #[serde(default)]
    pub probe: Option<ProbeRequest>,
    /// Sequences that primers and probes must not resemble.
    #[serde(default)]
    pub library: Option<LibraryRequest>,
    /// Reference genome or transcriptome; the caller loads it.
    #[serde(default)]
    pub reference: Option<Reference>,
    /// Keep genomic DNA out by the exon junctions of the sequence; the caller
    /// finds them with [`exons::resolve`].
    #[serde(default)]
    pub junctions: Option<exons::JunctionRequest>,
}

/// Constraints of the probe; the rest are the engine defaults.
#[derive(Debug, Clone, Deserialize)]
pub struct ProbeRequest {
    /// Tm in °C: minimum, optimum, maximum.
    pub tm: [f64; 3],
    /// Concentration in nM; `None` uses the primers'.
    pub dna_nm: Option<f64>,
}

/// A mispriming library.
#[derive(Debug, Clone, Deserialize)]
pub struct LibraryRequest {
    /// FASTA text.
    pub fasta: String,
    /// Largest accepted alignment score; `None` is the engine default.
    pub max_score: Option<f64>,
}

/// The probe of a pair.
#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct ProbeOut {
    /// 5'→3'.
    pub sequence: String,
    /// First and last template position it covers.
    pub at: [usize; 2],
    /// `true` if it is the reverse strand of the template.
    pub reverse: bool,
    /// Tm in °C.
    pub tm: f64,
    /// GC %.
    pub gc: f64,
}

/// A junction of the template that a pair uses.
#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct JunctionOut {
    /// Last base of the exon before it.
    pub position: usize,
    /// Length of the intron; `None` if unknown.
    pub intron_len: Option<usize>,
    /// `left` or `right` primer across it, or `between` the two.
    pub by: String,
}

/// A designed pair.
#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct Pair {
    /// Forward primer, 5'→3'.
    pub left: String,
    /// Reverse primer, 5'→3'.
    pub right: String,
    /// First and last template position of the forward primer.
    pub left_at: [usize; 2],
    /// First and last template position of the reverse primer.
    pub right_at: [usize; 2],
    /// Tm of both primers in °C, in Primer-BLAST's conditions.
    pub tm: [f64; 2],
    /// GC % of both primers.
    pub gc: [f64; 2],
    /// Amplicon length.
    pub product: usize,
    /// Annealing temperature in °C.
    pub ta_c: f64,
    /// ΔG of the duplex between the primers, kcal/mol.
    pub cross_dg: f64,
    /// Total penalty.
    pub penalty: f64,
    /// Probe inside the amplicon, if one was asked for.
    #[serde(default)]
    pub probe: Option<ProbeOut>,
    /// Tm of both primers in °C in the reaction conditions entered.
    pub reaction_tm: [f64; 2],
    /// Self-complementarity of both primers.
    pub self_any: [usize; 2],
    /// 3' self-complementarity of both primers.
    pub self_end: [usize; 2],
    /// Complementarity between the primers: anywhere, and at a 3' end.
    pub cross: [usize; 2],
    /// G/C among the last five bases of both primers.
    pub end_gc: [usize; 2],
    /// Junctions under or between the primers, if any were given.
    #[serde(default)]
    pub junctions: Vec<JunctionOut>,
}

/// Outcome of a run.
#[derive(Debug, Clone, Serialize)]
pub struct DesignResponse {
    /// FASTA name, or `template`.
    pub id: String,
    /// Mg2+ actually used, in mM: the Q5 and Phusion presets set their own.
    pub mg_mm: f64,
    /// The template as read, upper case.
    pub template: String,
    /// Chosen pairs, best first.
    pub pairs: Vec<Pair>,
    /// Non-fatal findings.
    pub warnings: Vec<String>,
    /// Primers and pairs dropped because they amplify elsewhere in the
    /// reference genome; `None` without one.
    pub dropped: Option<[u64; 2]>,
    /// Whether the reference held transcripts too.
    pub transcripts: bool,
    /// Rejection counts: forward, reverse, pairs.
    pub explain: [String; 3],
    /// Last base of each exon that another follows, if junctions were asked
    /// about.
    pub junctions: Vec<usize>,
}

fn invalid(name: &'static str, reason: impl Into<String>) -> PrimerError {
    PrimerError::InvalidParameter {
        name,
        reason: reason.into(),
    }
}

fn polymerase(name: &str) -> Result<PolymeraseProfile> {
    match name {
        "taq" => Ok(PolymeraseProfile::StandardTaq),
        "q5" => Ok(PolymeraseProfile::NebQ5),
        "phusion" => Ok(PolymeraseProfile::Phusion),
        _ => Err(invalid("preset", format!("unknown preset {name:?}"))),
    }
}

impl Conditions {
    fn chemistry(&self) -> Chemistry {
        Chemistry {
            na_mm: self.na_mm,
            k_mm: self.k_mm,
            mg_mm: self.mg_mm,
            dntp_mm: self.dntp_mm,
            dna_nm: self.dna_nm,
            dmso_pct: self.dmso_pct,
            ..Chemistry::default()
        }
    }
}

/// Name and sequence of a plain or one-record FASTA text.
fn read_template(text: &str) -> Result<(String, String)> {
    let mut name = None;
    let mut sequence = String::new();
    for line in text.lines().map(str::trim) {
        if let Some(header) = line.strip_prefix('>') {
            if name.is_some() || !sequence.is_empty() {
                return Err(invalid("sequence", "only one FASTA record at a time"));
            }
            name = Some(header.trim().to_owned());
        } else {
            sequence.extend(
                line.chars()
                    .filter(|c| !c.is_whitespace() && !c.is_ascii_digit())
                    .map(|c| c.to_ascii_uppercase()),
            );
        }
    }
    let name = name.filter(|n| !n.is_empty());
    Ok((name.unwrap_or_else(|| "template".into()), sequence))
}

fn read_targets(text: &str) -> Result<Vec<std::ops::Range<usize>>> {
    text.split(|c: char| c == ',' || c == ';' || c.is_whitespace())
        .filter(|item| !item.is_empty())
        .map(|item| {
            let bad = || {
                invalid(
                    "targets",
                    format!("{item:?} is not start-end, counted from 1"),
                )
            };
            let (a, b) = item.split_once('-').ok_or_else(bad)?;
            let start: usize = a.parse().map_err(|_| bad())?;
            let end: usize = b.parse().map_err(|_| bad())?;
            if start == 0 || end < start {
                return Err(bad());
            }
            Ok(start - 1..end)
        })
        .collect()
}

fn warning(w: &Warning) -> String {
    match w {
        Warning::TargetOutsideIncludedRegion { index } => {
            format!("Target {} is outside the included region.", index + 1)
        }
        Warning::TargetsExceedProductSize => {
            "No allowed product size contains all the targets.".into()
        }
        Warning::IncludedRegionShorterThanProducts => {
            "The sequence is shorter than every allowed product.".into()
        }
    }
}

fn explain(s: &OligoStats) -> String {
    format!(
        "considered {}, GC {}, GC clamp {}, 3′ G/C {}, poly-X {}, Tm {}, self-complementarity {}, hairpin {}, self-dimer {}, ambiguous {}, valid {}, not needed {}",
        s.considered,
        s.gc,
        s.gc_clamp,
        s.end_gc,
        s.poly_x,
        s.tm,
        s.self_complementarity,
        s.hairpin,
        s.homodimer,
        s.ambiguous,
        s.ok,
        s.unchecked
    ) + &junction_count(s.junction)
}

/// A counter only a junction rule raises, shown when it did.
fn junction_count(count: u64) -> String {
    if count == 0 {
        String::new()
    } else {
        format!(", junction {count}")
    }
}

/// Largest library text accepted.
pub const MAX_LIBRARY_BYTES: usize = 16 << 20;

/// The library of a FASTA text.
fn read_library(request: &LibraryRequest) -> Result<MisprimingLibrary> {
    if request.fasta.len() > MAX_LIBRARY_BYTES {
        return Err(invalid("library", "larger than 16 MiB"));
    }
    let mut records: Vec<String> = Vec::new();
    for line in request.fasta.lines().map(str::trim) {
        if line.starts_with('>') {
            records.push(String::new());
        } else if !line.is_empty() {
            let Some(record) = records.last_mut() else {
                return Err(invalid("library", "not a FASTA file: no '>' header"));
            };
            record.extend(line.chars().filter(|c| !c.is_whitespace()));
        }
    }
    records.retain(|r| !r.is_empty());
    if records.is_empty() {
        return Err(invalid("library", "no sequence in the file"));
    }
    let mut sequences = Vec::with_capacity(records.len());
    for (i, record) in records.into_iter().enumerate() {
        let parsed = DnaSequence::parse(&record)
            .map_err(|e| invalid("library", format!("sequence {}: {e}", i + 1)))?;
        sequences.push(
            parsed
                .codes()
                .iter()
                .map(|c| c.concrete().unwrap_or(Base::N))
                .collect(),
        );
    }
    MisprimingLibrary::new(
        sequences,
        request.max_score.unwrap_or(DEFAULT_MAX_LIBRARY_SCORE),
    )
}

/// Tm in the reaction, self-complementarity and G/C of the last five bases of
/// a primer, and its 3' complementarity to `other`.
struct Traits {
    tm: f64,
    self_any: usize,
    self_end: usize,
    end_gc: usize,
    cross_any: usize,
    cross_end: usize,
}

fn traits(primer: &str, other: &str, chemistry: &Chemistry) -> Result<Traits> {
    let (a, b) = (bases(primer)?, bases(other)?);
    let (own, cross) = (complementarity(&a, &a), complementarity(&a, &b));
    Ok(Traits {
        tm: DuplexThermo::new(&a, chemistry)?.tm_c(),
        self_any: own.any,
        self_end: own.end,
        end_gc: a
            .iter()
            .rev()
            .take(5)
            .filter(|b| matches!(b, Base::G | Base::C))
            .count(),
        cross_any: cross.any,
        cross_end: cross.end,
    })
}

/// Designs primer pairs under the quality rules, dropping those with
/// unintended amplicons in `genome`. Rules are relaxed only if no pair is
/// found, and a warning says so; the junction rule never is. `junctions` are
/// those of the sequence, used only if the request asks about them. Setting
/// `cancel` stops the run.
pub fn design(
    request: &DesignRequest,
    cancel: &AtomicBool,
    genome: Option<&Genome>,
    junctions: &[Junction],
) -> Result<DesignResponse> {
    let (id, template) = read_template(&request.sequence)?;
    let config = DesignConfig {
        primer_len: Bounds {
            min: request.size[0],
            opt: request.size[1],
            max: request.size[2],
        },
        tm_c: Bounds {
            min: request.tm[0],
            opt: request.tm[1],
            max: request.tm[2],
        },
        min_gc_percent: request.gc[0],
        opt_gc_percent: request.gc[1],
        max_gc_percent: request.gc[2],
        gc_clamp: request.gc_clamp,
        max_poly_x: request.max_poly_x,
        product_size_ranges: std::iter::once(request.product[0]..=request.product[1]).collect(),
        polymerase: polymerase(&request.conditions.preset)?,
        probe: request.probe.as_ref().map(|p| {
            let mut probe = ProbeConfig {
                dna_nm: p.dna_nm,
                ..ProbeConfig::default()
            };
            probe.tm_c = Bounds {
                min: p.tm[0],
                opt: p.tm[1],
                max: p.tm[2],
            };
            probe
        }),
        junction_rule: request.junctions.as_ref().map(|asked| JunctionRule {
            min_intron: asked.min_intron,
            ..JunctionRule::new(asked.mode.into())
        }),
        ..DesignConfig::default()
    };
    let library = request.library.as_ref().map(read_library).transpose()?;
    let settings = EngineSettings {
        num_return: request.num_return,
        max_tm_difference: request.max_tm_difference,
        quality: Some(Quality::default()),
        ..EngineSettings::default()
    };
    let target = SeqTarget {
        id: id.clone(),
        sequence: template.clone(),
        targets: read_targets(&request.targets)?,
        junctions: config
            .junction_rule
            .map_or_else(Vec::new, |_| junctions.to_vec()),
        ..SeqTarget::default()
    };
    let sites = Sites {
        library: library.as_ref(),
        genome,
        ..Sites::default()
    };
    let chemistry = request.conditions.chemistry();
    let run = |config: &DesignConfig, settings: &EngineSettings| {
        Designer::new(config, &chemistry, settings)?.design(&target, sites, Some(cancel))
    };
    let mut wider = config.clone();
    wider.tm_c.min -= 1.0;
    wider.tm_c.max += 1.0;
    let max = settings.site_search.max_mismatches;
    let mut result = run(&config, &settings)?;
    let mut relaxed = Vec::new();
    // While there is no pair: the quality rules give way a little first, then
    // the Primer-BLAST criterion, then both, then one mismatch. Genes
    // with many pseudogenes may need it.
    for (loose, max_mismatches) in [
        (true, None),
        (false, Some(max)),
        (true, Some(max)),
        (true, Some(max - 1)),
    ] {
        if !result.pairs.is_empty() {
            break;
        }
        let dropped = result.pair_stats.off_target + result.pair_stats.unspecific_primers > 0;
        if max_mismatches.is_some() && !dropped {
            continue;
        }
        let mut settings = settings.clone();
        relaxed.clear();
        if loose {
            settings.max_tm_difference += 1.0;
            settings.quality = Some(Quality::relaxed());
            relaxed.push(
                "No pair meets every quality rule: these allow self-complementarity up to 6 (3 at \
                 the 3′ end) and 1 °C more in Tm."
                    .to_owned(),
            );
        }
        if let Some(mismatches) = max_mismatches {
            settings.site_search.max_mismatches = mismatches;
            settings.site_search.blast = false;
            let only = if mismatches < max { " only" } else { "" };
            relaxed.push(format!(
                "No pair passes the full check: these are unique with up to {mismatches} \
                 mismatches per primer{only}. Primer-BLAST may show other products."
            ));
        }
        result = run(if loose { &wider } else { &config }, &settings)?;
    }
    let p = result.pair_stats;
    let mut warnings: Vec<String> = result.warnings.iter().map(warning).collect();
    if !result.pairs.is_empty() {
        warnings.append(&mut relaxed);
    }
    if !result.selection_optimal {
        warnings.push("The selected pairs may not be the best possible.".into());
    }
    if let Some(rule) = config.junction_rule.filter(|_| result.pairs.is_empty()) {
        let long = junctions
            .iter()
            .any(|j| j.intron_len.is_some_and(|len| len >= rule.min_intron));
        let other = match rule.mode {
            JunctionMode::Span if long => "“Long intron between the primers”",
            JunctionMode::Span => "a wider range of Tm, GC or product size",
            JunctionMode::Intron => "“A primer spans a junction”",
        };
        warnings.push(format!(
            "No pair under this junction rule: you can try {other}."
        ));
    }
    // With a junction rule that is the expected place for a cDNA.
    if config.junction_rule.is_none()
        && !result.pairs.is_empty()
        && result.pairs.iter().all(|p| p.in_reference == Some(false))
    {
        warnings.push(
            "The amplicons are not in the reference: wrong genome, or a cDNA split by introns?"
                .into(),
        );
    }
    let off_target = genome.map_or_else(String::new, |_| {
        format!(
            "off-target pairs {}, unspecific primers {}, ",
            p.off_target, p.unspecific_primers
        )
    });
    let reaction = config.polymerase.apply(&chemistry)?;
    Ok(DesignResponse {
        mg_mm: reaction.mg_mm,
        id,
        template,
        warnings,
        dropped: genome.map(|_| [p.unspecific_primers, p.off_target]),
        transcripts: genome.is_some_and(Genome::has_transcripts),
        explain: [
            explain(&result.left_stats),
            explain(&result.right_stats),
            format!(
                "considered {}, geometry {}, Tm difference {}, cross-dimer {}, no probe {}, \
                 primers similar to library {}, {off_target}valid {}{}",
                p.considered,
                p.geometry,
                p.tm_difference,
                p.heterodimer,
                p.no_probe,
                p.library_primers,
                p.ok,
                junction_count(p.junction)
            ),
        ],
        junctions: target.junctions.iter().map(|j| j.position).collect(),
        pairs: result
            .pairs
            .into_iter()
            .map(|p| {
                let at = |r: std::ops::Range<usize>| [r.start + 1, r.end];
                let f = traits(&p.left_sequence, &p.right_sequence, &reaction)?;
                let r = traits(&p.right_sequence, &p.left_sequence, &reaction)?;
                Ok(Pair {
                    left_at: at(p.left.range()),
                    right_at: at(p.right.range()),
                    tm: [f64::from(p.left.tm_c), f64::from(p.right.tm_c)],
                    gc: [f64::from(p.left.gc_percent), f64::from(p.right.gc_percent)],
                    reaction_tm: [f.tm, r.tm],
                    self_any: [f.self_any, r.self_any],
                    self_end: [f.self_end, r.self_end],
                    cross: [f.cross_any, f.cross_end.max(r.cross_end)],
                    end_gc: [f.end_gc, r.end_gc],
                    left: p.left_sequence,
                    right: p.right_sequence,
                    product: p.product_size,
                    ta_c: p.ta_c,
                    cross_dg: p.cross_dimer_dg,
                    penalty: p.penalty,
                    junctions: p
                        .junctions
                        .iter()
                        .map(|used| JunctionOut {
                            position: used.junction.position,
                            intron_len: used.junction.intron_len,
                            by: match used.by {
                                JunctionSite::Left => "left",
                                JunctionSite::Right => "right",
                                JunctionSite::Between => "between",
                            }
                            .to_owned(),
                        })
                        .collect(),
                    probe: p.probe.map(|q| ProbeOut {
                        at: [q.start + 1, q.start + q.len],
                        reverse: q.reverse,
                        tm: q.tm_c,
                        gc: q.gc_percent,
                        sequence: q.sequence,
                    }),
                })
            })
            .collect::<Result<_>>()?,
    })
}

/// A predicted structure, for drawing.
#[derive(Debug, Clone, Serialize)]
pub struct Shape {
    /// What it is.
    pub title: &'static str,
    /// First strand, 5'→3'.
    pub first: String,
    /// Second strand, 5'→3'; `None` for a hairpin.
    pub second: Option<String>,
    /// ΔG in kcal/mol, `None` if there is no structure.
    pub dg: Option<f64>,
    /// Paired 0-based indices.
    pub pairs: Vec<(usize, usize)>,
}

/// One point of a melting curve.
#[derive(Debug, Clone, Copy, Serialize)]
pub struct MeltPoint {
    /// Temperature in °C.
    pub t: f64,
    /// Fraction of closed base pairs.
    pub closed: f64,
    /// `-d closed / dT`.
    pub slope: f64,
}

/// Structures of a pair and melting curve of its amplicon.
#[derive(Debug, Clone, Serialize)]
pub struct Details {
    /// Hairpins, self dimers and the cross dimer, at 37 °C in 1 M Na+.
    pub shapes: Vec<Shape>,
    /// Empty if the amplicon has ambiguous bases or is over 100 000 bp.
    pub melting: Vec<MeltPoint>,
}

fn bases(text: &str) -> Result<Vec<Base>> {
    DnaSequence::parse(text)?.concrete()
}

/// Details of one pair.
pub fn details(
    left: &str,
    right: &str,
    probe: Option<&str>,
    amplicon: &str,
    conditions: &Conditions,
) -> Result<Details> {
    let chemistry = polymerase(&conditions.preset)?.apply(&conditions.chemistry())?;
    let model = EnergyModel::new(&chemistry, DimerScoringMode::ConditionIndependent37C)?;
    let (a, b) = (bases(left)?, bases(right)?);
    let mut pad = ThalScratchpad::new();
    let mut shapes = Vec::new();
    for (title, sequence, text) in [
        ("Forward hairpin", &a, left),
        ("Reverse hairpin", &b, right),
    ] {
        let found = pad.fold(&model, sequence)?;
        shapes.push(Shape {
            title,
            first: text.to_owned(),
            second: None,
            dg: found.map(|s| s.dg),
            pairs: found.map_or_else(Vec::new, |_| pad.pairs().to_vec()),
        });
    }
    if let Some(text) = probe {
        let found = pad.fold(&model, &bases(text)?)?;
        shapes.push(Shape {
            title: "Probe hairpin",
            first: text.to_owned(),
            second: None,
            dg: found.map(|s| s.dg),
            pairs: found.map_or_else(Vec::new, |_| pad.pairs().to_vec()),
        });
    }
    for (title, x, y, first, second) in [
        ("Forward self-dimer", &a, &a, left, left),
        ("Reverse self-dimer", &b, &b, right, right),
        ("Forward / reverse cross-dimer", &a, &b, left, right),
    ] {
        let found = pad.dimer(&model, x, y, AlignMode::Any)?;
        shapes.push(Shape {
            title,
            first: first.to_owned(),
            second: Some(second.to_owned()),
            dg: found.map(|s| s.dg),
            pairs: found.map_or_else(Vec::new, |_| pad.pairs().to_vec()),
        });
    }
    // Checked so that a primer the thermodynamics refuses is reported.
    DuplexThermo::new(&a, &chemistry)?;
    let mut melting = Vec::new();
    // Too long or ambiguous: the structures above are still worth showing.
    let usable = bases(amplicon)
        .ok()
        .filter(|s| s.len() <= primerdesign_thermo::MAX_MELT_LEN);
    if let Some(sequence) = usable {
        let curve = Melting::new(&sequence, &chemistry)?;
        for i in 0..=100u32 {
            let t = 60.0 + 0.4 * f64::from(i);
            melting.push(MeltPoint {
                t,
                closed: curve.fraction_closed(t)?,
                slope: (curve.fraction_closed(t - 0.05)? - curve.fraction_closed(t + 0.05)?) / 0.1,
            });
        }
    }
    Ok(Details { shapes, melting })
}

/// A name that no spreadsheet reads as a formula and that needs no quoting.
fn clean_name(name: &str) -> String {
    let mut out: String = name
        .chars()
        .take(40)
        .map(|c| {
            if c.is_ascii_alphanumeric() || matches!(c, '-' | '.') {
                c
            } else {
                '_'
            }
        })
        .collect();
    if !out.starts_with(|c: char| c.is_ascii_alphanumeric()) {
        out.insert(0, 'p');
    }
    out
}

/// `left:157:801;amplicon:390:?`, as the command line writes it.
fn listed(junctions: &[JunctionOut]) -> Result<String> {
    let one = |j: &JunctionOut| {
        let site = match j.by.as_str() {
            "left" => "left",
            "right" => "right",
            "between" => "amplicon",
            other => return Err(invalid("export", format!("unknown site {other:?}"))),
        };
        let intron = j.intron_len.map_or_else(|| "?".into(), |l| l.to_string());
        Ok(format!("{site}:{}:{intron}", j.position))
    };
    Ok(junctions
        .iter()
        .map(one)
        .collect::<Result<Vec<_>>>()?
        .join(";"))
}

/// The text of an export: `csv` for oligo orders, `tsv` for the whole table,
/// `fasta` for the primers.
pub fn export(kind: &str, id: &str, pairs: &[Pair]) -> Result<String> {
    let id = clean_name(id);
    // Only DNA goes into the files, whatever the window sends back.
    for p in pairs {
        bases(&p.left)?;
        bases(&p.right)?;
        if let Some(q) = &p.probe {
            bases(&q.sequence)?;
        }
    }
    let oligos = pairs.iter().enumerate().flat_map(|(i, p)| {
        [
            (format!("{id}_{}_F", i + 1), &p.left),
            (format!("{id}_{}_R", i + 1), &p.right),
        ]
    });
    Ok(match kind {
        // The columns of IDT's bulk order sheet, with its scale and
        // purification codes.
        "csv" => {
            let mut out = String::from("Name,Sequence,Scale,Purification\r\n");
            for (name, sequence) in oligos {
                out.push_str(&format!("{name},{sequence},25nm,STD\r\n"));
            }
            out
        }
        "tsv" => {
            let probes = pairs.iter().any(|p| p.probe.is_some());
            let mut out = String::from(
                "rank\tforward\treverse\tforward_start\tforward_end\treverse_start\treverse_end\t\
                 forward_tm\treverse_tm\tforward_gc\treverse_gc\tproduct\tta\tcross_dg\tpenalty",
            );
            if probes {
                out.push_str("\tprobe\tprobe_start\tprobe_end\tprobe_strand\tprobe_tm\tprobe_gc");
            }
            // Added later: at the end, so that the other columns keep their place.
            out.push_str(
                "\tforward_tm_mix\treverse_tm_mix\tforward_self_any\treverse_self_any\t\
                 forward_self_end\treverse_self_end\tcross_any\tcross_end\t\
                 forward_end_gc\treverse_end_gc",
            );
            let junctions = pairs.iter().any(|p| !p.junctions.is_empty());
            if junctions {
                out.push_str("\tjunctions");
            }
            out.push('\n');
            for (i, p) in pairs.iter().enumerate() {
                out.push_str(&format!(
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.2}\t{:.1}\t{:.1}\t{}\t{:.1}\t{:.2}\t{:.3}",
                    i + 1,
                    p.left,
                    p.right,
                    p.left_at[0],
                    p.left_at[1],
                    p.right_at[0],
                    p.right_at[1],
                    p.tm[0],
                    p.tm[1],
                    p.gc[0],
                    p.gc[1],
                    p.product,
                    p.ta_c,
                    p.cross_dg,
                    p.penalty
                ));
                if let Some(q) = &p.probe {
                    out.push_str(&format!(
                        "\t{}\t{}\t{}\t{}\t{:.2}\t{:.1}",
                        q.sequence,
                        q.at[0],
                        q.at[1],
                        if q.reverse { '-' } else { '+' },
                        q.tm,
                        q.gc
                    ));
                } else if probes {
                    out.push_str(&"\t".repeat(6));
                }
                out.push_str(&format!(
                    "\t{:.2}\t{:.2}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    p.reaction_tm[0],
                    p.reaction_tm[1],
                    p.self_any[0],
                    p.self_any[1],
                    p.self_end[0],
                    p.self_end[1],
                    p.cross[0],
                    p.cross[1],
                    p.end_gc[0],
                    p.end_gc[1]
                ));
                if junctions {
                    out.push('\t');
                    out.push_str(&listed(&p.junctions)?);
                }
                out.push('\n');
            }
            out
        }
        "fasta" => {
            let mut out = String::new();
            for (name, s) in oligos {
                out.push_str(&format!(">{name}\n{s}\n"));
            }
            for (i, p) in pairs.iter().enumerate() {
                if let Some(q) = &p.probe {
                    out.push_str(&format!(">{id}_{}_P\n{}\n", i + 1, q.sequence));
                }
            }
            out
        }
        _ => return Err(invalid("export", format!("unknown kind {kind:?}"))),
    })
}
