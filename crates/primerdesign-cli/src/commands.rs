//! The subcommands. Every output goes to the writer given by the caller.

use std::fs::File;
use std::io::{BufRead, BufReader, Read, Write};
use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};

use primerdesign_core::{
    Base, Chemistry, DesignConfig, DnaSequence, JunctionMode, JunctionRule, PolymeraseProfile,
    PrimerError, ProbeConfig, Result, SeqTarget,
};
use primerdesign_dp::{AlignMode, DimerScoringMode, EnergyModel, ThalScratchpad};
use primerdesign_engine::{DEFAULT_MAX_LIBRARY_SCORE, MisprimingLibrary};
use primerdesign_masker::{
    FailureModel, Genome, KmerList, Mask, MaskExtent, Masker, read_counts, write_list,
};
use primerdesign_thermo::{DuplexThermo, Melting};

use crate::options::{
    Command, DesignArgs, InputFormat, Junctions, MaskCommand, MeltArgs, OutputFormat, Polymerase,
    ThalArgs, ThalMode, TmArgs,
};
use crate::{Cli, exit, fasta};

mod design;

/// Most temperatures in one melting curve.
const MAX_POINTS: usize = 10_000;

/// An error of the output stream.
#[must_use]
pub fn write_error(source: std::io::Error) -> PrimerError {
    PrimerError::Io {
        path: "<output>".into(),
        source,
    }
}

fn open(path: &Path) -> Result<Box<dyn BufRead>> {
    if path == Path::new("-") {
        return Ok(Box::new(std::io::stdin().lock()));
    }
    let file = File::open(path).map_err(|source| PrimerError::Io {
        path: path.to_path_buf(),
        source,
    })?;
    Ok(Box::new(BufReader::new(file)))
}

/// The whole input, refusing anything oversized.
fn read_all(path: &Path) -> Result<Vec<u8>> {
    let mut data = Vec::new();
    open(path)?
        .take(crate::boulder::MAX_INPUT as u64 + 1)
        .read_to_end(&mut data)
        .map_err(|source| PrimerError::Io {
            path: path.to_path_buf(),
            source,
        })?;
    if data.len() > crate::boulder::MAX_INPUT {
        return Err(PrimerError::InvalidParameter {
            name: "input",
            reason: "larger than 256 MiB".into(),
        });
    }
    Ok(data)
}

fn check(cancel: &AtomicBool) -> Result<()> {
    if cancel.load(Ordering::Relaxed) {
        Err(PrimerError::Cancelled)
    } else {
        Ok(())
    }
}

fn bases(text: &str) -> Result<Vec<Base>> {
    DnaSequence::parse(text)?.concrete()
}

/// Runs the parsed command and returns the exit code.
pub fn run(cli: &Cli, cancel: &AtomicBool, out: &mut dyn Write) -> Result<u8> {
    match &cli.command {
        Command::Design(args) => design::run(args, cancel, out),
        Command::Tm(args) => tm(args, out),
        Command::Thal(args) => thal(args, out),
        Command::Mask(args) => mask(args, cancel, out),
        Command::Melt(args) => melt(args, cancel, out),
    }
}

fn tm(args: &TmArgs, out: &mut dyn Write) -> Result<u8> {
    let chemistry = args.chemistry.chemistry();
    chemistry.validate()?;
    let extra = if args.ta.is_some() {
        "\tdg_ta\tfraction_bound"
    } else {
        ""
    };
    writeln!(out, "oligo\ttm_c\tdh\tds\tdg37_1m{extra}").map_err(write_error)?;
    for oligo in &args.oligos {
        let thermo = DuplexThermo::new(&bases(oligo)?, &chemistry)?;
        write!(
            out,
            "{}\t{:.2}\t{:.1}\t{:.1}\t{:.2}",
            oligo.to_ascii_uppercase(),
            thermo.tm_c(),
            thermo.dh(),
            thermo.ds(),
            thermo.delta_g37_1m()
        )
        .map_err(write_error)?;
        if let Some(ta) = args.ta {
            write!(
                out,
                "\t{:.2}\t{:.4}",
                thermo.delta_g_at(ta)?,
                thermo.fraction_bound(ta)?
            )
            .map_err(write_error)?;
        }
        writeln!(out).map_err(write_error)?;
    }
    Ok(exit::OK)
}

fn thal(args: &ThalArgs, out: &mut dyn Write) -> Result<u8> {
    if args.reaction_temp.is_none() && args.chemistry.any() {
        return Err(PrimerError::InvalidParameter {
            name: "thal",
            reason: "chemistry options need --reaction-temp: the default score ignores them".into(),
        });
    }
    if matches!(args.mode, ThalMode::Hairpin) && args.second.is_some() {
        return Err(PrimerError::InvalidParameter {
            name: "thal",
            reason: "a hairpin has one strand".into(),
        });
    }
    let chemistry = args.chemistry.chemistry();
    let mode = args
        .reaction_temp
        .map_or(DimerScoringMode::ConditionIndependent37C, |temp_c| {
            DimerScoringMode::ReactionConditions { temp_c }
        });
    let model = EnergyModel::new(&chemistry, mode)?;
    let first = bases(&args.first)?;
    let second = args
        .second
        .as_deref()
        .map(bases)
        .transpose()?
        .unwrap_or_else(|| first.clone());
    let mut pad = ThalScratchpad::new();
    let found = match args.mode {
        ThalMode::Any => pad.dimer(&model, &first, &second, AlignMode::Any)?,
        ThalMode::End3 => pad.dimer(&model, &first, &second, AlignMode::End3)?,
        ThalMode::Hairpin => pad.fold(&model, &first)?,
    };
    let Some(s) = found else {
        writeln!(out, "no structure").map_err(write_error)?;
        return Ok(exit::OK);
    };
    let tm = s
        .tm_c
        .map_or_else(|| "NA".to_owned(), |t| format!("{t:.2}"));
    writeln!(
        out,
        "dg\t{:.2}\ndh\t{:.2}\nds\t{:.2}\ntm_c\t{tm}\ntemp_c\t{:.2}\nbase_pairs\t{}",
        s.dg, s.dh, s.ds, s.temp_c, s.base_pairs
    )
    .map_err(write_error)?;
    let list: Vec<String> = pad
        .pairs()
        .iter()
        .map(|(i, j)| format!("{i}-{j}"))
        .collect();
    writeln!(out, "pairs\t{}", list.join(" ")).map_err(write_error)?;
    Ok(exit::OK)
}

fn masker(list11: &Path, list16: &Path) -> Result<Masker> {
    Masker::new(
        KmerList::open(list11)?,
        KmerList::open(list16)?,
        FailureModel::default(),
        MaskExtent::default(),
    )
}

fn mask(command: &MaskCommand, cancel: &AtomicBool, out: &mut dyn Write) -> Result<u8> {
    match command {
        MaskCommand::Build {
            counts,
            k,
            out: path,
        } => {
            let counts = read_counts(open(counts)?, *k)?;
            check(cancel)?;
            write_list(path, *k, counts)?;
        }
        MaskCommand::Apply {
            input,
            list11,
            list16,
            reverse,
        } => {
            let masker = masker(list11, list16)?;
            for (name, sequence) in fasta::parse(open(input)?)? {
                check(cancel)?;
                let parsed = DnaSequence::parse(&sequence)?;
                let mask = masker.mask(&parsed)?;
                let flags = if *reverse {
                    &mask.reverse
                } else {
                    &mask.forward
                };
                let text: String = parsed
                    .to_string()
                    .chars()
                    .zip(flags)
                    .map(|(c, &masked)| if masked { c.to_ascii_lowercase() } else { c })
                    .collect();
                writeln!(out, ">{name}\n{text}").map_err(write_error)?;
            }
        }
    }
    Ok(exit::OK)
}

fn melt(args: &MeltArgs, cancel: &AtomicBool, out: &mut dyn Write) -> Result<u8> {
    let chemistry = args.chemistry.chemistry();
    let invalid = |reason: &str| PrimerError::InvalidParameter {
        name: "temperature grid",
        reason: reason.into(),
    };
    if args.step <= 0.0 || args.to < args.from {
        return Err(invalid("need --from <= --to and --step > 0"));
    }
    let steps = ((args.to - args.from) / args.step + 1e-9).floor();
    if steps >= MAX_POINTS as f64 {
        return Err(invalid("more than 10000 points"));
    }
    let records = match (&args.sequence, &args.fasta) {
        (Some(s), _) => vec![("sequence".to_owned(), s.clone())],
        (None, Some(path)) => fasta::parse(open(path)?)?,
        (None, None) => Vec::new(),
    };
    writeln!(out, "id\ttemp_c\tfraction_closed\tminus_derivative").map_err(write_error)?;
    for (name, sequence) in records {
        let melting = Melting::new(&bases(&sequence)?, &chemistry)?;
        for i in 0..=steps as usize {
            check(cancel)?;
            let temp = args.from + args.step * i as f64;
            let closed = melting.fraction_closed(temp)?;
            // Central difference, 0.05 °C on each side.
            let slope = (melting.fraction_closed(temp - 0.05)?
                - melting.fraction_closed(temp + 0.05)?)
                / 0.1;
            writeln!(out, "{name}\t{temp:.2}\t{closed:.5}\t{slope:.5}").map_err(write_error)?;
        }
    }
    Ok(exit::OK)
}

/// The reference genome (`-` for standard input) with the transcripts after
/// it, or either alone.
fn database(
    genome: Option<&Path>,
    transcripts: Option<&Path>,
    cancel: &AtomicBool,
) -> Result<Option<Genome>> {
    let genome = match genome {
        Some(path) if path == Path::new("-") => {
            Some(Genome::read(std::io::stdin().lock(), Some(cancel))?)
        }
        Some(path) => Some(Genome::open(path, Some(cancel))?),
        None => None,
    };
    let Some(path) = transcripts else {
        return Ok(genome);
    };
    let transcripts = Genome::open_transcripts(path, Some(cancel))?;
    Ok(Some(match genome {
        Some(mut genome) => {
            genome.append(transcripts);
            genome
        }
        None => transcripts,
    }))
}

/// The command line settings. A GC optimum that was not given is left at its
/// default, possibly outside the bounds: see [`settle_gc_optimum`].
fn config(args: &DesignArgs) -> DesignConfig {
    let mut config = if args.qpcr {
        DesignConfig::qpcr()
    } else {
        DesignConfig::default()
    };
    let set = |slot: &mut usize, value: Option<usize>| *slot = value.unwrap_or(*slot);
    set(&mut config.primer_len.min, args.min_size);
    set(&mut config.primer_len.opt, args.opt_size);
    set(&mut config.primer_len.max, args.max_size);
    set(&mut config.gc_clamp, args.gc_clamp);
    set(&mut config.max_poly_x, args.max_poly_x);
    let set = |slot: &mut f64, value: Option<f64>| *slot = value.unwrap_or(*slot);
    set(&mut config.tm_c.min, args.min_tm);
    set(&mut config.tm_c.opt, args.opt_tm);
    set(&mut config.tm_c.max, args.max_tm);
    set(&mut config.min_gc_percent, args.min_gc);
    set(&mut config.max_gc_percent, args.max_gc);
    config.opt_gc_percent = args.opt_gc.unwrap_or(config.opt_gc_percent);
    if !args.product_size.is_empty() {
        config.product_size_ranges = args.product_size.iter().map(|&(a, b)| a..=b).collect();
    }
    config.polymerase = match args.polymerase {
        Polymerase::Taq => PolymeraseProfile::StandardTaq,
        Polymerase::Q5 => PolymeraseProfile::NebQ5,
        Polymerase::Phusion => PolymeraseProfile::Phusion,
    };
    if args.probe {
        let mut probe = ProbeConfig::default();
        set(&mut probe.tm_c.min, args.probe_min_tm);
        set(&mut probe.tm_c.opt, args.probe_opt_tm);
        set(&mut probe.tm_c.max, args.probe_max_tm);
        probe.dna_nm = args.probe_dna;
        config.probe = Some(probe);
    }
    config.junction_rule = args.junctions.map(|mode| {
        let mut rule = JunctionRule::new(match mode {
            Junctions::Span => JunctionMode::Span,
            Junctions::Intron => JunctionMode::Intron,
        });
        let set = |slot: &mut usize, value: Option<usize>| *slot = value.unwrap_or(*slot);
        set(&mut rule.min_five_prime, args.min_junction_5p);
        set(&mut rule.min_three_prime, args.min_junction_3p);
        set(&mut rule.min_intron, args.min_intron);
        rule
    });
    config
}

/// `config` as used without a Boulder record: a GC optimum that was not given
/// moves to the nearest bound.
fn settle_gc_optimum(args: &DesignArgs, mut config: DesignConfig) -> DesignConfig {
    if args.opt_gc.is_none() {
        // Not f64::clamp: it panics when the bounds are crossed, which
        // `validate` reports instead.
        config.opt_gc_percent = config
            .opt_gc_percent
            .max(config.min_gc_percent)
            .min(config.max_gc_percent);
    }
    config
}

fn chemistry(args: &DesignArgs) -> Chemistry {
    let base = if args.qpcr {
        Chemistry::qpcr()
    } else {
        Chemistry::default()
    };
    args.chemistry.chemistry_over(base)
}

/// Longest library sequence, and largest library.
const MAX_LIBRARY: usize = 16 << 20;

fn library(path: &Path, max_score: f64) -> Result<MisprimingLibrary> {
    let mut sequences = Vec::new();
    for (_, sequence) in fasta::parse_with_limits(open(path)?, MAX_LIBRARY, MAX_LIBRARY)? {
        let parsed = DnaSequence::parse(&sequence)?;
        sequences.push(
            parsed
                .codes()
                .iter()
                .map(|c| c.concrete().unwrap_or(Base::N))
                .collect(),
        );
    }
    MisprimingLibrary::new(sequences, max_score)
}
