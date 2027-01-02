//! Command line. Long options match exactly: `clap` accepts no abbreviations.

use std::path::PathBuf;

use clap::{Args, Parser, Subcommand, ValueEnum};
use primerdesign_core::{Chemistry, MonovalentSalt};

/// Primer design from the command line.
#[derive(Debug, Parser)]
#[command(name = "primerdesign", version, about)]
pub struct Cli {
    #[command(subcommand)]
    pub(crate) command: Command,
}

#[derive(Debug, Subcommand)]
pub(crate) enum Command {
    /// Design primer pairs.
    Design(Box<DesignArgs>),
    /// Melting temperature and ΔG of oligos.
    Tm(TmArgs),
    /// Most stable dimer or hairpin.
    Thal(ThalArgs),
    /// Build k-mer lists, or mask repetitive positions of templates.
    #[command(subcommand)]
    Mask(MaskCommand),
    /// Melting curve of a duplex.
    Melt(MeltArgs),
}

/// A finite number: `NaN`, infinities, overflow and `""` are refused.
fn finite(text: &str) -> Result<f64, String> {
    match text.parse::<f64>() {
        Ok(value) if value.is_finite() => Ok(value),
        _ => Err("expected a finite number".into()),
    }
}

/// `START-END`, 0-based, end excluded.
fn interval(text: &str) -> Result<(usize, usize), String> {
    text.split_once('-')
        .and_then(|(a, b)| Some((a.parse().ok()?, b.parse().ok()?)))
        .ok_or_else(|| "expected START-END".into())
}

#[derive(Debug, Args)]
pub(crate) struct ChemistryArgs {
    /// Na+ in mM.
    #[arg(long, value_parser = finite)]
    na: Option<f64>,
    /// K+ in mM.
    #[arg(long, value_parser = finite)]
    k: Option<f64>,
    /// Mg2+ in mM.
    #[arg(long, value_parser = finite)]
    mg: Option<f64>,
    /// dNTP, total, in mM.
    #[arg(long, value_parser = finite)]
    dntp: Option<f64>,
    /// Primer concentration in nM.
    #[arg(long, value_parser = finite)]
    dna: Option<f64>,
    /// Limiting strand concentration in nM.
    #[arg(long, value_parser = finite)]
    template_nm: Option<f64>,
    /// DMSO in percent.
    #[arg(long, value_parser = finite)]
    dmso: Option<f64>,
    /// °C per percent DMSO.
    #[arg(long, value_parser = finite)]
    dmso_factor: Option<f64>,
    /// Formamide in percent.
    #[arg(long, value_parser = finite)]
    formamide: Option<f64>,
    /// °C per percent formamide.
    #[arg(long, value_parser = finite)]
    formamide_factor: Option<f64>,
    /// Salt correction when there is no free Mg2+.
    #[arg(long, value_enum)]
    monovalent_salt: Option<Salt>,
}

impl ChemistryArgs {
    /// Whether any option was given.
    pub(crate) fn any(&self) -> bool {
        [
            self.na,
            self.k,
            self.mg,
            self.dntp,
            self.dna,
            self.template_nm,
            self.dmso,
            self.dmso_factor,
            self.formamide,
            self.formamide_factor,
        ]
        .iter()
        .any(Option::is_some)
    }

    pub(crate) fn chemistry(&self) -> Chemistry {
        self.chemistry_over(Chemistry::default())
    }

    /// The options given, over `base`.
    pub(crate) fn chemistry_over(&self, base: Chemistry) -> Chemistry {
        Chemistry {
            na_mm: self.na.unwrap_or(base.na_mm),
            k_mm: self.k.unwrap_or(base.k_mm),
            mg_mm: self.mg.unwrap_or(base.mg_mm),
            dntp_mm: self.dntp.unwrap_or(base.dntp_mm),
            dna_nm: self.dna.unwrap_or(base.dna_nm),
            template_nm: self.template_nm.unwrap_or(base.template_nm),
            dmso_pct: self.dmso.unwrap_or(base.dmso_pct),
            dmso_factor: self.dmso_factor.unwrap_or(base.dmso_factor),
            formamide_pct: self.formamide.unwrap_or(base.formamide_pct),
            formamide_factor: self.formamide_factor.unwrap_or(base.formamide_factor),
            monovalent_salt: match self.monovalent_salt {
                Some(Salt::Owczarzy) => MonovalentSalt::Owczarzy,
                Some(Salt::Santalucia) => MonovalentSalt::SantaLucia,
                None => base.monovalent_salt,
            },
            ..base
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub(crate) enum Salt {
    Santalucia,
    Owczarzy,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub(crate) enum InputFormat {
    /// Decided by the first character: `>` FASTA, `{` or `[` JSON.
    Auto,
    Fasta,
    Boulder,
    Json,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub(crate) enum OutputFormat {
    Json,
    Tsv,
    Boulder,
}

#[derive(Debug, Clone, Copy, ValueEnum)]
pub(crate) enum Junctions {
    Span,
    Intron,
}

#[derive(Debug, Clone, Copy, ValueEnum)]
pub(crate) enum Polymerase {
    Taq,
    Q5,
    Phusion,
}

#[derive(Debug, Args)]
#[command(group(clap::ArgGroup::new("database").multiple(true)))]
pub(crate) struct DesignArgs {
    /// Input file, `-` for standard input.
    #[arg(default_value = "-")]
    pub input: PathBuf,
    #[arg(long, value_enum, default_value = "auto")]
    pub format: InputFormat,
    /// Default: Boulder-IO for Boulder-IO input, otherwise JSON.
    #[arg(long, value_enum)]
    pub output: Option<OutputFormat>,
    #[command(flatten)]
    pub chemistry: ChemistryArgs,
    #[arg(long, value_enum, default_value = "taq")]
    pub polymerase: Polymerase,
    /// Starting values for qPCR: product 70-150, Tm 59/60/61, GC 40/50/60,
    /// Tm difference 1, Mg2+ 3 mM, and --strict. Other options win; adapt
    /// salts and dNTP to your master mix.
    #[arg(long)]
    pub qpcr: bool,
    /// Strict primer rules: at most 3 G/C in the last 5 bases and limited
    /// complementarity; Tm at 50 mM Na+, 1.5 mM Mg2+, 0.6 mM dNTP, 50 nM.
    #[arg(long)]
    pub strict: bool,
    /// Turn off the rules that --qpcr turns on.
    #[arg(long, conflicts_with = "strict")]
    pub no_strict: bool,
    #[arg(long)]
    pub min_size: Option<usize>,
    #[arg(long)]
    pub opt_size: Option<usize>,
    #[arg(long)]
    pub max_size: Option<usize>,
    #[arg(long, value_parser = finite)]
    pub min_tm: Option<f64>,
    #[arg(long, value_parser = finite)]
    pub opt_tm: Option<f64>,
    #[arg(long, value_parser = finite)]
    pub max_tm: Option<f64>,
    #[arg(long, value_parser = finite)]
    pub min_gc: Option<f64>,
    #[arg(long, value_parser = finite)]
    pub max_gc: Option<f64>,
    /// Preferred GC %; default 50, or the nearest of --min-gc and --max-gc.
    #[arg(long, value_parser = finite)]
    pub opt_gc: Option<f64>,
    /// G/C bases required at the 3' end, 0 to disable; default 1.
    #[arg(long)]
    pub gc_clamp: Option<usize>,
    /// Longest run of one base; default 4.
    #[arg(long)]
    pub max_poly_x: Option<usize>,
    /// Largest Tm difference within a pair in °C; default 3.
    #[arg(long, value_parser = finite)]
    pub max_tm_difference: Option<f64>,
    /// Reject hairpins still formed at this temperature in °C; default: the
    /// annealing temperature (Primer3 uses 47).
    #[arg(long, value_parser = finite, allow_negative_numbers = true)]
    pub max_hairpin_tm: Option<f64>,
    /// Accepted amplicon sizes `MIN-MAX`, in order of preference.
    #[arg(long, value_parser = interval)]
    pub product_size: Vec<(usize, usize)>,
    /// Pairs to return for each template.
    #[arg(long)]
    pub num_return: Option<usize>,
    /// Also pick a hydrolysis (qPCR) probe in every amplicon.
    #[arg(long)]
    pub probe: bool,
    #[arg(long, value_parser = finite, requires = "probe")]
    pub probe_min_tm: Option<f64>,
    #[arg(long, value_parser = finite, requires = "probe")]
    pub probe_opt_tm: Option<f64>,
    #[arg(long, value_parser = finite, requires = "probe")]
    pub probe_max_tm: Option<f64>,
    /// Probe concentration in nM; default: as the primers.
    #[arg(long, value_parser = finite, requires = "probe")]
    pub probe_dna: Option<f64>,
    /// Sequences that oligos must not resemble (repeats, vectors), FASTA.
    #[arg(long)]
    pub mispriming_library: Option<PathBuf>,
    /// Largest accepted alignment score against the library.
    #[arg(long, value_parser = finite, requires = "mispriming_library")]
    pub max_library_score: Option<f64>,
    /// Reference genome, FASTA (.gz accepted) or packed: drop pairs with unintended amplicons.
    #[arg(long, group = "database")]
    pub reference: Option<PathBuf>,
    /// Transcripts, NCBI RNA FASTA (.gz accepted) or packed, searched too, or alone: pairs may
    /// amplify only splice variants of one gene, one of them at the intended size.
    #[arg(long, group = "database")]
    pub transcripts: Option<PathBuf>,
    /// Most mismatches at which a primer is still taken to bind [default: 4].
    #[arg(long, value_parser = clap::value_parser!(u8).range(0..=5), requires = "database")]
    pub max_mismatches: Option<u8>,
    /// Do not count the sites with 5 mismatches that Primer-BLAST reports.
    #[arg(long, requires = "database")]
    pub no_blast: bool,
    /// Longest unintended amplicon that drops a pair, in bp [default: 4000].
    #[arg(long, requires = "database")]
    pub max_off_target_size: Option<usize>,
    /// Transcript annotation (GFF3, GenBank or feature table, .gz accepted):
    /// exon junctions of the records, found by their identifiers.
    #[arg(long)]
    pub annotation: Option<PathBuf>,
    /// Keep genomic DNA out: a primer across an exon junction, or a long intron
    /// between the primers.
    #[arg(long, value_enum)]
    pub junctions: Option<Junctions>,
    /// Bases of a spanning primer 5' of the junction [default: 7].
    #[arg(long, requires = "junctions")]
    pub min_junction_5p: Option<usize>,
    /// Bases of a spanning primer 3' of the junction [default: 4].
    #[arg(long, requires = "junctions")]
    pub min_junction_3p: Option<usize>,
    /// Shortest intron that counts with --junctions intron, in bp [default: 1000].
    #[arg(long, requires = "junctions")]
    pub min_intron: Option<usize>,
    /// 11-mer list for repeat masking (needs --list16).
    #[arg(long, requires = "list16")]
    pub list11: Option<PathBuf>,
    /// 16-mer list for repeat masking.
    #[arg(long, requires = "list11")]
    pub list16: Option<PathBuf>,
    /// Worker threads; 0 means one per core.
    #[arg(long, default_value_t = 0)]
    pub threads: usize,
}

#[derive(Debug, Args)]
pub(crate) struct TmArgs {
    /// Oligos, 5'→3'.
    #[arg(required = true)]
    pub oligos: Vec<String>,
    #[command(flatten)]
    pub chemistry: ChemistryArgs,
    /// Also report ΔG and the bound fraction at this temperature in °C.
    #[arg(long, value_parser = finite, allow_negative_numbers = true)]
    pub ta: Option<f64>,
}

#[derive(Debug, Clone, Copy, ValueEnum)]
pub(crate) enum ThalMode {
    Any,
    End3,
    Hairpin,
}

#[derive(Debug, Args)]
pub(crate) struct ThalArgs {
    /// First strand, 5'→3'.
    pub first: String,
    /// Second strand; the first one again if omitted.
    pub second: Option<String>,
    #[arg(long, value_enum, default_value = "any")]
    pub mode: ThalMode,
    /// Score in the reaction's conditions at this temperature in °C, instead
    /// of 37 °C in 1 M Na+.
    #[arg(long, value_parser = finite)]
    pub reaction_temp: Option<f64>,
    #[command(flatten)]
    pub chemistry: ChemistryArgs,
}

#[derive(Debug, Subcommand)]
pub(crate) enum MaskCommand {
    /// Write a k-mer list from `WORD COUNT` lines.
    Build {
        counts: PathBuf,
        /// Word length.
        #[arg(long)]
        k: usize,
        #[arg(long)]
        out: PathBuf,
    },
    /// Print FASTA templates with masked 3' positions in lower case.
    Apply {
        input: PathBuf,
        #[arg(long)]
        list11: PathBuf,
        #[arg(long)]
        list16: PathBuf,
        /// Mask for reverse primers instead of forward ones.
        #[arg(long)]
        reverse: bool,
    },
}

#[derive(Debug, Args)]
pub(crate) struct MeltArgs {
    /// Sequence of one strand.
    #[arg(required_unless_present = "fasta")]
    pub sequence: Option<String>,
    /// Read sequences from a FASTA file instead.
    #[arg(long, conflicts_with = "sequence")]
    pub fasta: Option<PathBuf>,
    #[arg(long, value_parser = finite, default_value = "60", allow_negative_numbers = true)]
    pub from: f64,
    #[arg(long, value_parser = finite, default_value = "100", allow_negative_numbers = true)]
    pub to: f64,
    #[arg(long, value_parser = finite, default_value = "0.5")]
    pub step: f64,
    #[command(flatten)]
    pub chemistry: ChemistryArgs,
}
