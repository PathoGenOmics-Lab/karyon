//! The command line, which is the stack.
//!
//! A figure is a list of tracks in the order they are drawn, and `argv` is a
//! list in the order it was written, so the grammar is the obvious one: each
//! `--<track>` flag starts a track, and the flags after it describe that track
//! until the next one starts. It is [`crate::Plot`] with spaces instead of
//! dots, and the correspondence is exact:
//!
//! ```text
//! --coverage depth.bg --label depth --aggregate min
//!
//!     .add_coverage(..).label("depth").adjust(|t| t.aggregate(Aggregate::Min))
//! ```
//!
//! Figure flags such as `--title` are not attached to anything and may sit
//! anywhere.
//!
//! # What position alone cannot say
//!
//! Where a word sits is the whole of what binds it to a track, and two things
//! fall outside that.
//!
//! One is a track whose data is not one file. A `--<track>` flag takes one
//! path, and a tanglegram is two trees, so the second arrives by a name of its
//! own: `--tanglegram left.nwk --against right.nwk`. It is spelled by what the
//! file means rather than by where it sits, because a second phylogeny and a
//! second table are not interchangeable, and a track that takes one is refused
//! without it. That refusal is the point: a tanglegram of one tree against
//! itself has no crossings at all, which is what a perfect answer looks like.
//! Thirty-five of the crate's thirty-eight track types are what the command
//! line reaches.
//!
//! The other is a modifier the track before it has no use for, which the order
//! of the words does nothing to prevent. Every modifier therefore carries the
//! tracks it says anything to and is refused by name anywhere else: a flag
//! written and then ignored gives a figure that is not the one asked for and
//! does not look wrong.
//!
//! # Where `--format` overrules a guess
//!
//! A signal file is bedGraph, `samtools depth` or a bare column of values
//! according to how many columns it has, and an interval file is BED or GFF3
//! according to a pragma and to column seven. Either guess can be wrong without
//! failing, and a wrong one moves every coordinate in the figure by a base,
//! which is what `--format` settles. Its words spell formats for two readers at
//! once, so it is checked twice: against the track it follows, since only
//! coverage, features and loci ask for a format, and against that track's half
//! of the words, since a signal format after an interval track would parse and
//! go nowhere.

use std::fmt;
use std::path::PathBuf;

use crate::read::locus::Identity;
use crate::region::position;
use crate::track::tree::TreeProjection;
use crate::track::{MsaDisplay, PairStyle, SurveillanceStyle};
use crate::{Aggregate, CoverageStyle, Format, Region, VariantStyle, WindowStyle};

/// What went wrong before anything was read.
#[derive(Debug)]
#[non_exhaustive]
pub enum ArgError {
    /// No arguments at all.
    NoArguments,
    /// A flag that is not in the grammar.
    UnknownFlag(String),
    /// A flag whose value is missing.
    MissingValue(&'static str),
    /// A flag that takes no value, given one after an `=`, as `--no-axis=yes`.
    TakesNoValue {
        /// The flag.
        flag: &'static str,
        /// What came after its `=`, which may be nothing.
        given: String,
    },
    /// A flag that takes a file, given another flag where its file goes, or
    /// the end of the line after a file it could read: the file written
    /// before its flag, as `cohort.bcf --genotypes -o fig.svg`, which read
    /// `-o` as the file and refused it as one that does not exist.
    FileAfter {
        /// The flag.
        flag: &'static str,
        /// The flag written where its file goes; `None` at the end of the
        /// line.
        next: Option<String>,
        /// The file named on its own just before the flag, where the flag
        /// could read it.
        before: Option<String>,
    },
    /// A flag that takes a value, given one of karyon's own flags where its
    /// value goes, as `--label --no-axis`: the value left out, and the flag
    /// after it taken for it.
    ValueAfter {
        /// The flag.
        flag: &'static str,
        /// The flag written where its value goes.
        next: String,
    },
    /// A value that is not one of the words the flag takes.
    BadValue {
        /// The flag.
        flag: &'static str,
        /// What was written.
        given: String,
        /// What it takes.
        expected: &'static str,
    },
    /// A track modifier written before any track.
    NoTrackYet(&'static str),
    /// A modifier the track it follows has no use for.
    WrongTrack {
        /// The modifier.
        flag: &'static str,
        /// The track it landed on.
        track: &'static str,
    },
    /// A modifier the track it follows has no use for, written after a file
    /// an earlier track reads and that track takes it: it was meant for that
    /// one, and the grammar reads options as the file just before them.
    Misplaced {
        /// The modifier.
        flag: &'static str,
        /// The track it landed on.
        track: &'static str,
        /// The file, as written, of the track that takes it.
        belongs: String,
    },
    /// The first argument was not a locus string.
    BadRegion(crate::Error),
    /// A locus of one position, where a figure needs a span.
    OnePosition {
        /// The word as given.
        given: String,
        /// The sequence it names.
        sequence: String,
        /// The position, 1-based.
        position: u64,
    },
    /// A sequence's name, a colon and what is no span: `chr1:7610..7630`,
    /// `chr1:761000..763000`, or `chr1:` with nothing after it.
    NotASpan {
        /// The word as given.
        given: String,
        /// The sequence it names.
        sequence: String,
    },
    /// A locus was given twice, or a positional argument came after one.
    /// No locus at all.
    NoRegion,
    /// One sequence renamed to two names.
    RenamedTwice {
        /// The name the files use.
        from: String,
        /// The first name it was given.
        first: String,
        /// The second.
        second: String,
    },
    /// One value of a column given two colours by `--colors`.
    ColoredTwice {
        /// The column.
        column: String,
        /// The value.
        value: String,
        /// The first colour it was given.
        first: String,
        /// The second.
        second: String,
    },
    /// Colours for the values of a sheet's column, and no track given a
    /// sheet.
    ///
    /// Refused rather than passed over: the colours go nowhere, and the
    /// figure comes out in the palette looking as though they had been read.
    ColorsWithoutTraits,
    /// A locus whose span is larger than a figure is drawn over.
    HugeRegion {
        /// The locus as it was written.
        given: String,
        /// How many bases it spans.
        span: u64,
    },
    /// More than one track wanted standard input.
    StdinTwice,
    /// A change to look for, and no key saying where the changes are kept.
    ///
    /// An annotated Newick keeps its changes under a key the tool that wrote
    /// it chose, and `--mutations` is the only thing that names it. Without it
    /// the question was put to an annotation called after the change itself,
    /// which no node carries, and the tree came out with nothing marked, which
    /// is the figure of a change nobody carries.
    MissingMutations,
    /// A key saying where the changes are kept, and no change to look for.
    ///
    /// Only `--carrying` asks anything of the changes. Without it they were
    /// read, found and set aside, and the tree came out byte for byte as it
    /// would have with `--mutations` left off.
    MissingCarrying,
    /// A list of columns on a track that was given no sheet to take them from.
    ///
    /// Checked once the whole line is read rather than where the flag sits, so
    /// that `--columns` before `--traits` and after it are the same command.
    /// Two modifiers of one track are not in an order, and refusing one of the
    /// two spellings would be refusing a line that says exactly what it means.
    Unsourced {
        /// The track that has columns and no sheet.
        track: &'static str,
    },
    /// An output file named for a format karyon does not write.
    ///
    /// The figure is PDF when the name ends in `.pdf` and SVG under any other
    /// name, and a file called `fig.png` holding SVG opens as a broken image,
    /// or not at all, everywhere a PNG is expected, after the command has said
    /// nothing and exited nought. The name keeps its old spelling: it is part
    /// of the library's interface, and what it means, a name karyon would
    /// write the wrong thing under, has not changed.
    NotSvg {
        /// The path as it was written.
        path: String,
        /// The format its name promises, as it is usually spelt.
        format: &'static str,
    },
    /// A file named on its own whose name does not say what it holds.
    Unplaced(String),
    /// An index named on its own, which is read from beside the file it
    /// indexes and draws nothing itself.
    ///
    /// Named as a word, `calls.vcf.gz.tbi` was looked for as a gene or a
    /// sequence of that name, and refused as neither, which did not say that
    /// the file to name was the one beside it.
    IndexNamed {
        /// The index, as it was written.
        index: String,
        /// The file it indexes, where its name says: `calls.vcf.gz` for
        /// `calls.vcf.gz.tbi`, and `reads.bam` for `reads.bai`.
        file: Option<String>,
    },
    /// A bigWig and no place to draw it over, on a track that is not drawn
    /// across a whole genome.
    ///
    /// After `--coverage` or `--windows` a bigWig with no place is drawn
    /// across the whole genome; after `--dynseq` its scores are drawn as the
    /// bases under them, which need a place. It was answered with what the
    /// first argument is, which did not say why a file that names its own
    /// sequences needed one.
    PlacelessBigWig {
        /// The bigWig, as it was written.
        file: String,
    },
    /// A BAM or a CRAM and no place to draw it over.
    ///
    /// Its depth across a whole genome is every read it holds: a human
    /// genome's at thirty-fold is about a hundred million reads, and its
    /// depth written out a base a line is billions of lines. mosdepth counts
    /// it in windows in a few minutes, and those are drawn across the genome.
    GenomeWideReads {
        /// The file, as it was written.
        file: String,
    },
    /// A file drawn over a place, and no place.
    ///
    /// `karyon genes.gff3` is what a first try looks like, and it was answered
    /// with what every kind of track does without a place, and not with the
    /// word its own line lacked.
    PlaceFirst {
        /// The flag that reads the file, as it was written, and none for a
        /// file named on its own.
        flag: Option<&'static str>,
        /// The file, as it was written.
        file: String,
        /// Whether it is a sequence, which an alignment looks like by name.
        sequence: bool,
    },
    /// A track drawn over a place, in a figure that names none and whose
    /// other tracks would be drawn across the whole genome.
    ///
    /// Answered with the track, since the reader of `karyon trait.assoc
    /// genes.gff3` wrote a figure that is right but for one file.
    NotGenomeWide {
        /// The track's flag.
        track: &'static str,
        /// Its file, as it was written, where it has one.
        file: Option<String>,
        /// Where the track is of a kind drawn across a genome, the option
        /// that ties this one to a place, and why it does: `--ld` and
        /// `--with-recombination` read one stretch of one sequence, and
        /// `--format values` names no sequence at all.
        ///
        /// Said in place of the tracks drawn across a genome, since
        /// `--manhattan gwas.assoc is drawn over a place` beside a list that
        /// holds `--manhattan` says the opposite of itself and hides the
        /// option that is the cause.
        tied: Option<(&'static str, &'static str)>,
    },
    /// A codon ruler in a figure that names no place.
    ///
    /// It counts the codons of one gene, and with no place there is no gene:
    /// beside a scan the figure would be drawn across the whole genome, and
    /// the advice to name a sequence that the refusal of any other track
    /// gives would lead to a second refusal, since a whole sequence is no
    /// gene either.
    CodonsWithoutPlace,
    /// A track `--circular` has no ring for.
    ///
    /// Answered with the kinds it has, and for a phylogeny with how one is
    /// drawn round, since a reader who wrote `--circular` beside a tree
    /// wanted the tree's own circular projection.
    NotOnACircle {
        /// The track.
        track: Kind,
        /// Its file, as it was written, where it has one.
        file: Option<String>,
    },
    /// An option a ring would leave unsaid, on a circle.
    OptionOnARing {
        /// The option.
        flag: &'static str,
        /// The track it was given to, or `None` for a figure option.
        track: Option<&'static str>,
    },
    /// A circle placed on a stretch of a sequence that does not start at its
    /// first base.
    ///
    /// A circle closes where its sequence ends, so it is a whole replicon or
    /// nothing: a window of one drawn round would join its two ends as though
    /// they were neighbours. A span written from base 1 is the whole of a
    /// sequence that long, and is taken.
    CircleOfPart(Region),
    /// A circle of several places, which would be several circles.
    CircleOfSeveral,
    /// `--panel-columns` where the figure has one place, and so one panel to
    /// lay out.
    ColumnsOfOnePlace,
    /// `--panel-columns` where the figure names no place: a genome drawn
    /// whole, or a tree, which is one panel and names no place a second
    /// could be written beside.
    ColumnsWithoutPlace,
    /// A circle with no place, where the sequence it is of is the place.
    CircleWithoutPlace,
    /// A ruler in a figure drawn over no place, a figure of phylogenies and
    /// panels of variable sites, where it measures nothing.
    ///
    /// Refused where it was answered with what the first argument is, saying
    /// such a figure goes without one, and drawn as a ruler of a place
    /// nothing in the figure is over where a place was written.
    RulerOverNothing,
    /// Several places for a figure drawn over none, each of which drew the
    /// same phylogeny again in a panel with no name. How many there are.
    PlacesOverNothing(usize),
    /// A locus and no track to draw over it, which drew a bare ruler, or with
    /// `--no-axis` an empty image. The locus, as the figure writes it.
    NothingToDraw(String),
    /// A place given to `--highlight` where no tree is there to take it.
    ///
    /// `--highlight` is a phylogeny's, and marks its clades. A locus after it
    /// is someone asking for a stretch shaded across the tracks, which other
    /// tools call highlighting, and was answered that the flag meant nothing
    /// to a coverage track, which said nothing of how to ask.
    HighlightIsShade {
        /// The place as it was written.
        given: String,
    },
    /// A modifier given a second value where it takes one.
    ///
    /// The last one used to win without a word, so a `--label` meant for the
    /// next track and written before its flag renamed this one, and a second
    /// `--height` quietly undid the first.
    Twice {
        /// The flag.
        flag: &'static str,
        /// The track it was given twice to, or `None` for a figure option.
        track: Option<&'static str>,
    },
    /// A track drawn from two files was given one.
    MissingSecond {
        /// The flag that names the other file.
        flag: &'static str,
        /// The track that is short of it.
        track: &'static str,
    },
    /// `karyon completions` with no shell after it, or with a word that is
    /// none of the shells it writes for.
    ///
    /// The word may be a file: `karyon completions reads.bam` is a gene
    /// called completions written first, and the refusal says how to draw it.
    NoShell(Option<String>),
    /// A word after a command that takes nothing more, as `karyon man
    /// reads.bam`, which is most often a gene or a sequence of the command's
    /// name written first, where the place goes.
    AfterCommand {
        /// The command: `man`, `completions` after its shell, or `help`
        /// after its topic.
        command: &'static str,
        /// The word that came after it.
        word: String,
    },
}

/// The widest figure that is drawn, in pixels.
///
/// A width becomes a column of pixels per band, and no screen or page goes
/// past this, so a larger number is a typo rather than an intention.
const MAX_WIDTH: f64 = 100_000.0;

/// The longest region that is drawn, in bases.
///
/// A per-base track keeps one value for every base of the window, so the span
/// is what a figure costs in memory: eight bytes a base, and
/// [`CoverageTrack::from_pairs`](crate::CoverageTrack::from_pairs) allocates
/// the whole of it at once.
///
/// The number is the largest such buffer a 32-bit target can hold. A `Vec` may
/// not exceed `isize::MAX` bytes, so `1 << 28` values of eight bytes each is
/// exactly one byte too many, and asking for it is a capacity overflow rather
/// than an allocation failure: a panic, and in a build that aborts on one, a
/// trap. That is what this limit is for, and the old one, `1 << 32`, was
/// thirty-two gigabytes and above the ceiling on every target there is.
///
/// It leaves every chromosome anyone sequences inside it. The longest human
/// one is 248,956,422 bases, which is eight per cent under this.
const MAX_SPAN: u64 = (1 << 28) - 1;

impl ArgError {
    /// Whether the files on the line may say what it left out: which place to
    /// draw, or what a file is whose name does not say.
    ///
    /// Nothing is read from disk to parse a line, so these are refusals here.
    /// A caller that can read the files hands the line to
    /// [`completed`](crate::cli::opened::completed) before it gives up.
    #[must_use]
    pub fn is_for_the_files(&self) -> bool {
        matches!(
            self,
            ArgError::NoRegion
                | ArgError::PlaceFirst { .. }
                | ArgError::PlacelessBigWig { .. }
                | ArgError::GenomeWideReads { .. }
                | ArgError::NotGenomeWide { .. }
                | ArgError::CircleWithoutPlace
                | ArgError::Unplaced(_)
                | ArgError::IndexNamed { .. }
        )
    }
}

impl fmt::Display for ArgError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ArgError::NoArguments => write!(f, "no arguments: try karyon --help"),
            ArgError::UnknownFlag(flag) => match (spelled_elsewhere(flag), nearest_flag(flag)) {
                (Some(answer), _) => write!(f, "unknown flag {flag}; {answer}"),
                (None, Some(meant)) => write!(f, "unknown flag {flag}; did you mean {meant}?"),
                (None, None) => write!(
                    f,
                    "unknown flag {flag}; karyon --help lists the tracks, and \
                     karyon help <track> the options each one takes"
                ),
            },
            ArgError::MissingValue(flag) => write!(f, "{flag} needs a value"),
            ArgError::TakesNoValue { flag, given } if given.is_empty() => {
                write!(f, "{flag} takes no value: write it alone, without the =")
            }
            ArgError::TakesNoValue { flag, given } => write!(
                f,
                "{flag} takes no value, and was given {given:?}: write it alone"
            ),
            ArgError::FileAfter { flag, next, before } => {
                write!(f, "{flag} takes its file after it")?;
                let next = next.as_deref().unwrap_or("nothing");
                match before {
                    Some(file) => write!(
                        f,
                        ", as {flag} {file}; {file} came before it and {next} after"
                    ),
                    None => write!(f, "; {next} came next"),
                }
            }
            ArgError::ValueAfter { flag, next } => {
                let what = if matches!(*flag, "--label" | "--title") {
                    "text"
                } else {
                    "value"
                };
                write!(f, "{flag} takes its {what} after it; {next} came next")
            }
            ArgError::BadValue {
                flag,
                given,
                expected,
            } => write!(f, "{flag} does not take {given:?}, only {expected}"),
            ArgError::NoTrackYet(flag) => write!(
                f,
                "{flag} describes the track before it, and no track has been given yet"
            ),
            ArgError::WrongTrack { flag, track } => {
                write!(f, "{flag} means nothing to {} {track} track", article(track))
            }
            ArgError::Misplaced {
                flag,
                track,
                belongs,
            } => write!(
                f,
                "{flag} means nothing to {} {track} track; it is an option of {belongs}, so \
                 write it right after {belongs}",
                article(track)
            ),
            ArgError::BadRegion(error) => write!(f, "{error}"),
            ArgError::NotASpan { given, sequence } => write!(
                f,
                "invalid locus {given:?}: after {sequence} comes a span in bases counted from \
                 1, as {sequence}:1,001-2,000"
            ),
            ArgError::OnePosition {
                given,
                sequence,
                position,
            } => {
                use crate::track::axis::group_thousands;
                write!(
                    f,
                    "{given} is one position, and a figure is drawn over a span, such as \
                     {sequence}:{}-{} around it",
                    group_thousands(position.saturating_sub(AROUND).max(1)),
                    group_thousands(position + AROUND)
                )
            }
            ArgError::NoRegion => {
                // Worked out from the tracks rather than written down, so a
                // track that stops needing a place is named here as it does:
                // this listed five, and four more had long gone without one.
                let alone: Vec<&str> = Kind::ALL
                    .iter()
                    .filter(|kind| !kind.needs_region())
                    .map(|kind| kind.dashed())
                    .collect();
                let (last, rest) = alone.split_last().expect("some tracks need no place");
                write!(
                    f,
                    "the first argument is the place, as in NC_000962.3:761,000-763,000, or \
                     a gene or a sequence drawn whole; {} tracks alone are drawn across the \
                     whole genome, and a figure of {} or {last} tracks goes without one",
                    across_genome(),
                    rest.join(", ")
                )
            }
            ArgError::PlaceFirst {
                flag,
                file,
                sequence,
            } => {
                let named = match flag {
                    Some(flag) => format!("{flag} {file}"),
                    None => file.clone(),
                };
                write!(
                    f,
                    "{file} is drawn over a place, and the first argument is the place: karyon \
                     chr1 {named} draws the whole of a sequence called chr1, \
                     chr1:1-20,000 a stretch of it, and a gene's name the gene"
                )?;
                if *sequence {
                    write!(
                        f,
                        "; if it is an alignment, karyon --msa {file} draws it with no place"
                    )?;
                }
                Ok(())
            }
            ArgError::PlacelessBigWig { file } => write!(
                f,
                "{file} is a bigWig, which is drawn over a place here: write one first, as \
                 chr1 for a sequence drawn whole or chr1:1-2,000,000 for a stretch of it; with \
                 none, a bigWig after --coverage or --windows is drawn across the whole genome"
            ),
            ArgError::GenomeWideReads { file } => {
                let cram = file.to_ascii_lowercase().ends_with(".cram");
                let (format, fasta) = if cram {
                    ("CRAM", " --fasta ref.fa")
                } else {
                    ("BAM", "")
                };
                write!(
                    f,
                    "{file} is a {format}, which is drawn over a place, as karyon chr1 {file}: \
                     across a whole genome its depth is every read it holds, so count it in \
                     windows with mosdepth --by 100000{fasta} sample {file} and draw the \
                     sample.regions.bed.gz it writes"
                )
            }
            ArgError::CodonsWithoutPlace => write!(
                f,
                "--codons counts the codons of one gene, and a figure with no place has \
                 none: write the gene's name first, as karyon GENE genes.gff3 --codons, or \
                 a stretch it codes in"
            ),
            ArgError::NotOnACircle { track, file } => {
                let named = match file {
                    Some(file) => format!("{} {file}", track.dashed()),
                    None => track.dashed().to_string(),
                };
                match track {
                    Kind::Tree => write!(
                        f,
                        "a phylogeny drawn round is --projection circular after --tree; \
                         --circular draws a sequence as a circle, and {named} is none"
                    ),
                    Kind::Codons => write!(
                        f,
                        "--codons counts the codons of one gene, and --circular draws a \
                         whole sequence: draw the gene with a command of its own, as karyon \
                         GENE genes.gff3 --codons"
                    ),
                    _ => write!(
                        f,
                        "--circular draws {} tracks as rings, a FASTA as its GC skew, and \
                         {named} has none: draw it along the sequence, without --circular",
                        on_a_circle()
                    ),
                }
            }
            ArgError::OptionOnARing {
                flag: "--shade",
                track: None,
            } => write!(
                f,
                "--shade marks a stretch down a figure drawn along the sequence, and a \
                 circle has no wedge across its rings for it: leave it out, or draw the \
                 figure without --circular"
            ),
            ArgError::OptionOnARing { flag, track } => match track {
                Some(track) => write!(
                    f,
                    "{flag} means nothing to {} {track} ring: leave it out, or draw the \
                     figure along the sequence, without --circular",
                    article(track)
                ),
                None => write!(
                    f,
                    "{flag} means nothing on a circle: leave it out, or draw the figure \
                     along the sequence, without --circular"
                ),
            },
            ArgError::CircleOfPart(region) => write!(
                f,
                "a circle is a whole sequence, and {region} is part of one: name the \
                 sequence, as karyon {} --circular, or write the span from 1, as {}:1-LENGTH",
                region.seq(),
                region.seq()
            ),
            ArgError::CircleOfSeveral => write!(
                f,
                "--circular draws one sequence, and this line names several places: draw \
                 each with a command of its own"
            ),
            ArgError::ColumnsOfOnePlace => write!(
                f,
                "--panel-columns lays the panels of several places side by side, and this \
                 line names one place: write the others after it, as karyon rpoB katG \
                 reads.bam --panel-columns 2"
            ),
            ArgError::ColumnsWithoutPlace => write!(
                f,
                "--panel-columns lays the panels of several places side by side, and this \
                 line names none: write the places first, as karyon rpoB katG reads.bam \
                 --panel-columns 2"
            ),
            ArgError::CircleWithoutPlace => write!(
                f,
                "a circle is a whole sequence, and the first argument names it: write it \
                 first, as karyon NC_000962.3 --circular genes.gff3"
            ),
            ArgError::RulerOverNothing => write!(
                f,
                "--axis measures the place a figure is drawn over, and nothing in this one is \
                 drawn over a place: {OVER_NOTHING}; leave --axis out, since a tree's own scale \
                 bar measures its branch lengths"
            ),
            ArgError::PlacesOverNothing(count) => write!(
                f,
                "this line names {count} places, which draw a panel each, and nothing in this \
                 figure is drawn over a place: {OVER_NOTHING}; leave the places out"
            ),
            ArgError::NothingToDraw(place) => write!(
                f,
                "{place} is a place, and the line names nothing to draw over it: write the \
                 files after it, as karyon {place} reads.bam genes.gff3"
            ),
            ArgError::NotGenomeWide { track, file, tied } => {
                let named = match file {
                    Some(file) => format!("--{track} {file}"),
                    None => format!("--{track}"),
                };
                if let Some((option, why)) = tied {
                    return write!(
                        f,
                        "{named} is drawn over a place with {option}, since {why}: write the \
                         place first, as chr1 for a sequence drawn whole or chr1:1-2,000,000 \
                         for a stretch of it"
                    );
                }
                write!(
                    f,
                    "{named} is drawn over a place, and with none a figure is drawn across the \
                     whole genome, which {} tracks alone are: write the place first, as chr1 \
                     for a sequence drawn whole or chr1:1-2,000,000 for a stretch of it",
                    across_genome()
                )
            }
            ArgError::RenamedTwice {
                from,
                first,
                second,
            } => write!(
                f,
                "--rename names {from} twice, as {first} and as {second}; a sequence is one of them"
            ),
            ArgError::ColoredTwice {
                column,
                value,
                first,
                second,
            } => write!(
                f,
                "--colors paints {column} {value} twice, as {first} and as {second}; a value \
                 takes one colour"
            ),
            ArgError::ColorsWithoutTraits => write!(
                f,
                "--colors paints the values of a --traits sheet, and no track here has one: \
                 add --traits samples.tsv after the track whose rows it describes"
            ),
            ArgError::HugeRegion { given, span } => write!(
                f,
                "{given:?} spans {span} bases, and a figure is drawn over at most {MAX_SPAN}"
            ),
            ArgError::StdinTwice => write!(f, "only one track can read from standard input"),
            ArgError::MissingSecond { flag, track } => write!(
                f,
                "a {track} track is drawn from two files, and {flag} names the second"
            ),
            ArgError::MissingMutations => write!(
                f,
                "--carrying needs --mutations, which names the annotation the changes are kept under"
            ),
            ArgError::MissingCarrying => write!(
                f,
                "--mutations needs --carrying, which names the change to mark the carriers of"
            ),
            ArgError::HighlightIsShade { given } => write!(
                f,
                "--highlight marks clades of a --tree; to shade {given} across every track, \
                 write --shade {given}"
            ),
            ArgError::Unplaced(file) => write!(f, "{}", unplaced(file)),
            ArgError::IndexNamed { index, file } => {
                write!(
                    f,
                    "{index} is an index, and karyon reads it from beside the file it indexes; "
                )?;
                match file {
                    Some(file) => write!(f, "name {file} instead"),
                    None => write!(f, "name that file instead"),
                }
            }
            ArgError::NotSvg { path, format } => {
                // The names to write instead are the one given with another
                // ending, so the advice can be pasted back as it stands, and
                // each tool named is one that writes the format asked for:
                // pdftoppm writes PNG, JPEG and TIFF, and none of the others
                // refused here.
                let named = std::path::Path::new(path);
                let pdf = named.with_extension("pdf");
                let svg = named.with_extension("svg");
                let (pdf, svg) = (pdf.display(), svg.display());
                let article = if matches!(*format, "EPS" | "EMF" | "AVIF" | "xz") {
                    "an"
                } else {
                    "a"
                };
                write!(
                    f,
                    "{path} names {article} {format} file, and karyon writes SVG and PDF: "
                )?;
                match *format {
                    "PNG" => write!(
                        f,
                        "write {pdf} and convert it with pdftoppm, or {svg} with \
                         rsvg-convert, Inkscape or a browser"
                    ),
                    "JPEG" | "TIFF" => write!(
                        f,
                        "write {pdf} and convert it with pdftoppm, or {svg} with Inkscape"
                    ),
                    "EPS" | "PostScript" => {
                        let eps = if *format == "EPS" { " -eps" } else { "" };
                        write!(
                            f,
                            "write {pdf} and convert it with pdftops{eps}, or {svg} with \
                             rsvg-convert or Inkscape"
                        )
                    }
                    "EMF" | "WMF" => write!(f, "write {svg} and convert it with Inkscape"),
                    "compressed SVG" => {
                        write!(f, "write {svg} and compress it, as gzip -c {svg} > {path}")
                    }
                    // The name with the compressor's ending taken off is the
                    // file to write, where it is an SVG's or a PDF's, and the
                    // SVG of that name where it is not.
                    "gzip" | "bzip2" | "xz" | "zstd" => {
                        let inside = named.with_extension("");
                        let kept = inside
                            .extension()
                            .and_then(|ending| ending.to_str())
                            .is_some_and(|ending| {
                                ending.eq_ignore_ascii_case("svg")
                                    || ending.eq_ignore_ascii_case("pdf")
                            });
                        let inside = if kept {
                            inside
                        } else {
                            inside.with_extension("svg")
                        };
                        let inside = inside.display();
                        write!(
                            f,
                            "write {inside} and compress it, as {format} -c {inside} > {path}"
                        )
                    }
                    _ => write!(
                        f,
                        "write {svg} and convert it with an image editor, such as GIMP"
                    ),
                }
            }
            ArgError::Twice { flag, track: Some(track) } => write!(
                f,
                "{flag} is given twice to one {track} track, which takes one; \
                 a flag describes the track written before it"
            ),
            ArgError::Twice { flag, track: None } => {
                write!(f, "{flag} is given twice, and a figure takes one")
            }
            ArgError::Unsourced { track } => write!(
                f,
                "--columns picks out of the sheet --traits names, and this {track} track was given no sheet"
            ),
            ArgError::NoShell(None) => write!(
                f,
                "karyon completions writes a script for one shell, {}, as in karyon completions bash",
                Shell::named()
            ),
            ArgError::NoShell(Some(word)) => write!(
                f,
                "karyon completions writes a script for {}, and {word} is none of them; a gene or \
                 sequence called completions is drawn when it is written after a file, as in \
                 karyon genes.gff3 completions",
                Shell::named()
            ),
            ArgError::AfterCommand { command, word } => {
                let takes = match *command {
                    "completions" => "a shell and nothing after it",
                    "help" => "one topic and nothing after it",
                    _ => "nothing after it",
                };
                write!(
                    f,
                    "karyon {command} takes {takes}, and {word} came next; a gene or sequence \
                     called {command} is drawn when it is written after a file, as in karyon \
                     genes.gff3 {command}"
                )
            }
        }
    }
}

impl std::error::Error for ArgError {}

/// Why a figure of phylogenies and panels of variable sites is drawn over no
/// place, as the refusals of a ruler or places for one, and the note on a
/// place let go, say it.
pub(crate) const OVER_NOTHING: &str =
    "a phylogeny's x is a branch length, and a panel of variable sites' a site index";

/// The tracks a circle draws as rings, as a message names them: worked out
/// from [`Kind::ring`], so a ring added there is named here as it is.
pub(crate) fn on_a_circle() -> String {
    let flags: Vec<&str> = Kind::ALL
        .iter()
        .filter(|kind| kind.ring() && !kind.reads_nothing())
        .map(|kind| kind.dashed())
        .collect();
    match flags.split_last() {
        Some((last, rest)) if !rest.is_empty() => format!("{} and {last}", rest.join(", ")),
        _ => flags.join(""),
    }
}

/// The tracks drawn across a whole genome where no place is written, as a
/// message names them: worked out from the tracks, as [`ArgError::NoRegion`]
/// works out the ones that need no place.
fn across_genome() -> String {
    let flags: Vec<&str> = Kind::ALL
        .iter()
        .filter(|kind| kind.genome_wide())
        .map(|kind| kind.dashed())
        .collect();
    match flags.split_last() {
        Some((last, rest)) if !rest.is_empty() => format!("{} and {last}", rest.join(", ")),
        _ => flags.join(""),
    }
}

/// Where a track's data comes from.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Source {
    /// A file on disk.
    Path(PathBuf),
    /// Standard input, written as `-`.
    Stdin,
}

/// Which track a `--<track>` flag asked for.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Kind {
    /// Per-base signal from bedGraph or `samtools depth`.
    Coverage,
    /// Segmented copy number from a caller's segment table.
    CopyNumber,
    /// Per-base model attribution from a bedGraph, over a reference.
    Dynseq,
    /// Splice junctions from an aligner's SJ.out.tab.
    Junctions,
    /// Reference bases from FASTA.
    Sequence,
    /// Intervals from BED or GFF3.
    Features,
    /// Point calls from VCF.
    Variants,
    /// The call of each sample at each site of a VCF, a row per sample.
    Genotypes,
    /// A statistic in windows, from bedGraph.
    Windows,
    /// Association statistics from a table.
    Manhattan,
    /// Recombination rates along a chromosome, from a genetic map or a
    /// bedGraph of rates.
    Recombination,
    /// A phylogeny from Newick.
    Tree,
    /// An alignment from aligned FASTA.
    Msa,
    /// Variable sites of an alignment, from aligned FASTA.
    Snps,
    /// Cytogenetic bands from a cytoBand table.
    Ideogram,
    /// A value per sample per site, from a table.
    Matrix,
    /// A value per sample per window, from a table of windows with a column
    /// per sample: depth, copy number or methylation along a genome.
    Heatmap,
    /// Aligned reads from SAM text.
    Pileup,
    /// Alignment ribbons between two sequences, from PAF.
    Synteny,
    /// The same alignments as a dot plot, from the same PAF.
    Dotplot,
    /// Open reading frames in six frames, computed from FASTA bases.
    Orfs,
    /// A sequence logo, counted from aligned FASTA.
    Logo,
    /// Two phylogenies face to face, from two Newick files.
    Tanglegram,
    /// Spans carried by named taxa, painted onto a phylogeny.
    Clades,
    /// Gene neighbourhoods from several genomes, with their homologies drawn
    /// between them.
    Loci,
    /// Modified bases per strand, from a bedMethyl pileup.
    Methylation,
    /// Structural calls as arcs between their breakpoints, from a VCF.
    Structural,
    /// Pairs of places and a value between them, as a triangle or as arcs:
    /// linkage from PLINK, contacts or loops from BEDPE, or a table.
    Pairs,
    /// Molecules that aligned in pieces, from SAM and its SA tag.
    SplitReads,
    /// Methylation one molecule at a time, from a Bismark extractor file.
    Bisulfite,
    /// Protein domains, from an InterProScan table.
    Domains,
    /// How many of each group were seen at each time, out of how many: the
    /// lineages of a surveillance programme, or the mutations of an evolving
    /// population, as frequencies over time.
    Frequencies,
    /// An estimate over time with its interval: a skyline, an effective
    /// population size, a reproductive number.
    Phylodynamics,
    /// A test of selection at each site of a gene, from HyPhy or a table.
    Selection,
    /// The current of one nanopore read, from SLOW5 or a column of numbers.
    Squiggle,
    /// The coordinate ruler, which reads nothing.
    Axis,
    /// A ruler in codons over the coding sequence of the figure's gene,
    /// which reads no file of its own: the gene is the annotation's, and the
    /// letters are the reference's.
    Codons,
}

impl Kind {
    /// Every track the command line can draw, in the order the help text
    /// lists them.
    ///
    /// A caller offering a choice of tracks, a browser front end among them,
    /// wants the list rather than a copy of it that goes stale. The help text
    /// is checked against this, so a track added without a line in it is a
    /// failing test rather than a flag nobody can find.
    pub const ALL: [Kind; 37] = [
        Kind::Coverage,
        Kind::CopyNumber,
        Kind::Dynseq,
        Kind::Junctions,
        Kind::Sequence,
        Kind::Features,
        Kind::Variants,
        Kind::Genotypes,
        Kind::Windows,
        Kind::Manhattan,
        Kind::Recombination,
        Kind::Tree,
        Kind::Msa,
        Kind::Snps,
        Kind::Ideogram,
        Kind::Matrix,
        Kind::Heatmap,
        Kind::Pileup,
        Kind::Synteny,
        Kind::Dotplot,
        Kind::Orfs,
        Kind::Logo,
        Kind::Tanglegram,
        Kind::Clades,
        Kind::Loci,
        Kind::Methylation,
        Kind::Structural,
        Kind::Pairs,
        Kind::SplitReads,
        Kind::Bisulfite,
        Kind::Domains,
        Kind::Frequencies,
        Kind::Phylodynamics,
        Kind::Selection,
        Kind::Squiggle,
        Kind::Axis,
        Kind::Codons,
    ];

    /// The flag that asks for this track, without the dashes.
    pub fn flag(self) -> &'static str {
        match self {
            Kind::Coverage => "coverage",
            Kind::CopyNumber => "copy-number",
            Kind::Dynseq => "dynseq",
            Kind::Junctions => "junctions",
            Kind::Sequence => "sequence",
            Kind::Features => "features",
            Kind::Variants => "variants",
            Kind::Genotypes => "genotypes",
            Kind::Windows => "windows",
            Kind::Manhattan => "manhattan",
            Kind::Recombination => "recombination",
            Kind::Tree => "tree",
            Kind::Msa => "msa",
            Kind::Snps => "snps",
            Kind::Ideogram => "ideogram",
            Kind::Matrix => "matrix",
            Kind::Heatmap => "heatmap",
            Kind::Pileup => "pileup",
            Kind::Synteny => "synteny",
            Kind::Dotplot => "dotplot",
            Kind::Orfs => "orfs",
            Kind::Logo => "logo",
            Kind::Tanglegram => "tanglegram",
            Kind::Clades => "clades",
            Kind::Loci => "loci",
            Kind::Methylation => "methylation",
            Kind::Structural => "structural",
            Kind::Pairs => "pairs",
            Kind::SplitReads => "split-reads",
            Kind::Bisulfite => "bisulfite",
            Kind::Domains => "domains",
            Kind::Frequencies => "frequencies",
            Kind::Phylodynamics => "phylodynamics",
            Kind::Selection => "selection",
            Kind::Squiggle => "squiggle",
            Kind::Axis => "axis",
            Kind::Codons => "codons",
        }
    }

    /// The flag as it is written, for the errors that name one.
    ///
    /// Exhaustive on purpose. [`Kind::flag`] spells the track and this spells
    /// the word someone typed, and when the two were kept in step by a
    /// fallback arm instead of by the compiler, four tracks added later fell
    /// through it and `--synteny` with no path reported that `--axis` needed a
    /// value.
    pub fn dashed(self) -> &'static str {
        match self {
            Kind::Coverage => "--coverage",
            Kind::CopyNumber => "--copy-number",
            Kind::Dynseq => "--dynseq",
            Kind::Junctions => "--junctions",
            Kind::Sequence => "--sequence",
            Kind::Features => "--features",
            Kind::Variants => "--variants",
            Kind::Genotypes => "--genotypes",
            Kind::Windows => "--windows",
            Kind::Manhattan => "--manhattan",
            Kind::Recombination => "--recombination",
            Kind::Tree => "--tree",
            Kind::Msa => "--msa",
            Kind::Snps => "--snps",
            Kind::Ideogram => "--ideogram",
            Kind::Matrix => "--matrix",
            Kind::Heatmap => "--heatmap",
            Kind::Pileup => "--pileup",
            Kind::Synteny => "--synteny",
            Kind::Dotplot => "--dotplot",
            Kind::Orfs => "--orfs",
            Kind::Logo => "--logo",
            Kind::Tanglegram => "--tanglegram",
            Kind::Clades => "--clades",
            Kind::Loci => "--loci",
            Kind::Methylation => "--methylation",
            Kind::Structural => "--structural",
            Kind::Pairs => "--pairs",
            Kind::SplitReads => "--split-reads",
            Kind::Bisulfite => "--bisulfite",
            Kind::Domains => "--domains",
            Kind::Frequencies => "--frequencies",
            Kind::Phylodynamics => "--phylodynamics",
            Kind::Selection => "--selection",
            Kind::Squiggle => "--squiggle",
            Kind::Axis => "--axis",
            Kind::Codons => "--codons",
        }
    }

    /// Whether the flag reads no file: the ruler, and the codon ruler, which
    /// takes its gene from the figure's annotation and its letters from the
    /// figure's reference rather than from a file named after it.
    pub fn reads_nothing(self) -> bool {
        matches!(self, Kind::Axis | Kind::Codons)
    }

    /// Whether `flag` changes how a track of this kind looks in a way the
    /// track could want, whether or not this one takes it: a colour and a
    /// height, which every track is drawn in, and the top of a scale or a log
    /// one, for a track drawn against a scale of its own.
    ///
    /// Such an option written after one of these is refused by name and not
    /// sent to an earlier track that takes it, since the reader wrote it for
    /// the track it follows: `--color` after a VCF was sent to the genes
    /// before it, where it would have painted the genes and not the calls.
    fn styled_by(self, flag: &str) -> bool {
        match flag {
            "--color" | "--height" => true,
            "--max" | "--log" => self.scaled(),
            _ => false,
        }
    }

    /// Whether a track of this kind draws its values against a scale of its
    /// own: a depth, a stem's allele fraction, a count of reads, a ladder of
    /// copies, a colour ramp, a rate over time.
    fn scaled(self) -> bool {
        matches!(
            self,
            Kind::Coverage
                | Kind::CopyNumber
                | Kind::Dynseq
                | Kind::Junctions
                | Kind::Variants
                | Kind::Windows
                | Kind::Manhattan
                | Kind::Recombination
                | Kind::Matrix
                | Kind::Heatmap
                | Kind::Logo
                | Kind::Methylation
                | Kind::Pairs
                | Kind::Frequencies
                | Kind::Phylodynamics
                | Kind::Selection
                | Kind::Squiggle
        )
    }

    /// Whether `--aggregate` means anything here.
    fn takes_aggregate(self) -> bool {
        matches!(self, Kind::Coverage)
    }

    /// Whether `--log` means anything here: a signal whose peaks flatten
    /// the rest, an estimate that grows by orders of magnitude, as a
    /// population does, and contacts that fall by them with distance.
    fn takes_log(self) -> bool {
        matches!(self, Kind::Coverage | Kind::Phylodynamics | Kind::Pairs)
    }

    /// Whether `--max` means anything here: a track drawn against a scale its
    /// data set, which a reader comparing figures made apart wants pinned.
    /// The top of a value axis for a coverage, a rate or a scan. For windows
    /// drawn either side of their line, the top, and the bottom mirrors it,
    /// since a band symmetric about its line has one free number; a pinned
    /// window track leaves `--same-scale` alone, as a pinned coverage does.
    /// For a matrix, a heatmap or pairs, the value drawn at full colour,
    /// which the key then says.
    fn takes_max(self) -> bool {
        matches!(
            self,
            Kind::Coverage
                | Kind::Recombination
                | Kind::Manhattan
                | Kind::Windows
                | Kind::Matrix
                | Kind::Heatmap
                | Kind::Pairs
        )
    }

    /// Whether a sheet of metadata means anything to this track.
    ///
    /// The tracks drawn as a row per named thing, which are the ones a strip
    /// can sit beside and line up with. A pileup has rows too, and they are
    /// reads rather than samples: nobody keeps a sheet keyed by read name, and
    /// a flag accepted there would be a flag that draws nothing.
    ///
    /// A phylogeny is one of them and was refused for a while, which was the
    /// flag being wrong rather than the tree: the library has drawn strips and
    /// rings beside a tree since the trait columns were written, and the
    /// documented figures use them. What the tree reads them from is its own
    /// annotations rather than a sheet, so the sheet is copied onto the tips it
    /// names, which is done in `stack.rs` where the tree is already owned.
    pub fn takes_traits(self) -> bool {
        matches!(
            self,
            Kind::Matrix
                | Kind::Heatmap
                | Kind::Genotypes
                | Kind::Msa
                | Kind::Snps
                | Kind::Clades
                | Kind::Domains
                | Kind::Loci
                | Kind::Tree
        )
    }

    /// Whether `--max-rows` means anything here.
    ///
    /// The tracks that stack one row per record and cap themselves, and an
    /// annotation, which past its cap folds into a row for each strand.
    ///
    /// A tree is here and answers differently from the others. They stop
    /// opening rows and count what they left out, which a tree cannot do: a
    /// tip is not interchangeable with the tip below it and cutting the list
    /// would cut a clade in half. So it collapses the smallest clades instead
    /// until it fits, and every tip stays on the figure inside a triangle that
    /// says how many it holds.
    fn takes_max_rows(self) -> bool {
        matches!(
            self,
            Kind::Pileup
                | Kind::Msa
                | Kind::Snps
                | Kind::Genotypes
                | Kind::Bisulfite
                | Kind::Tree
                | Kind::Features
        )
    }

    /// Whether `--no-names` means anything here.
    ///
    /// The tracks that write a name for each thing they draw, which is not the
    /// same set as the tracks that have rows: an ideogram writes a name on each
    /// band and a feature track writes one on each feature. The builder behind
    /// it is called `show_names` in most of them, `show_row_names` in the
    /// matrix and `show_band_names` in the ideogram, and the flag is named for
    /// what the reader sees rather than for what the three of them are called.
    ///
    /// A coverage track has nothing to name, and a track whose only name is the
    /// one in the gutter is turned off with `--label ''` instead.
    ///
    /// An ideogram is not here, and it is the one case worth explaining.
    /// `IdeogramTrack::show_band_names` defaults to false, so there are no band
    /// names on the figure for this flag to take off, and accepting it would be
    /// a flag that draws the same picture. What the ideogram is missing is the
    /// opposite flag, one that turns the names on, and this grammar has no
    /// positive form: `--no-axis` and `--no-region-label` both take away
    /// something that is there by default. Adding one is a decision about the
    /// shape of the grammar rather than about this flag.
    fn takes_no_names(self) -> bool {
        matches!(
            self,
            Kind::Features
                | Kind::Msa
                | Kind::Snps
                | Kind::Matrix
                | Kind::Heatmap
                | Kind::Genotypes
                | Kind::SplitReads
                | Kind::Structural
                | Kind::Bisulfite
                | Kind::Domains
                | Kind::Loci
                | Kind::Clades
        )
    }

    /// Whether `--threshold` means anything here.
    ///
    /// One track, because one track draws a line across itself and colours
    /// what stands above it. The other numbers that decide what a track
    /// believes are floors on the data rather than a line on the figure, and
    /// giving them the same name would say they were the same thing.
    /// Whether `--projection` means anything here.
    ///
    /// One track. A tanglegram is two trees facing each other and a clade
    /// track paints spans onto one, and both of those are rectangular by
    /// construction: there is no second axis to bend into a circle.
    fn takes_projection(self) -> bool {
        matches!(self, Kind::Tree)
    }

    /// Whether `--color-by`, `--tip-color-by`, `--support-style` and
    /// `--scale-bar` mean anything here.
    ///
    /// All four are a phylogeny's own, and the first three were reachable
    /// only from the library until the command line took them: a branch or a
    /// tip coloured by an annotation, a support value made visible, and a
    /// rule in the tree's own units rather than the genomic ruler underneath
    /// it.
    fn takes_tree_marks(self) -> bool {
        matches!(self, Kind::Tree)
    }

    /// Whether `--focus` means anything here.
    fn takes_focus(self) -> bool {
        matches!(self, Kind::Tree)
    }

    /// Whether `--compare-to` means anything here.
    ///
    /// The two tracks that read every row against one of them. An alignment
    /// compares against the consensus until told otherwise, which its own
    /// documentation calls deliberate; a variable-site panel compares against
    /// whichever record the file happened to hold first, which is not a
    /// decision anyone made. A logo takes a nought in stack.rs too and is not
    /// here: that nought is a start coordinate.
    fn takes_compare_to(self) -> bool {
        matches!(self, Kind::Msa | Kind::Snps)
    }

    /// Whether `--no-counts` means anything here.
    ///
    /// The two tracks that print a number beside the thing it counts: the
    /// per-sample difference count down the right of a variable-site panel and
    /// the read count over each junction arc. Named for what the reader sees,
    /// the way `--no-names` is, and for the same reason: they are the same mark
    /// on the page even where they count different things.
    fn takes_no_counts(self) -> bool {
        matches!(self, Kind::Snps | Kind::Junctions)
    }

    /// Whether `--min-reads` means anything here.
    ///
    /// The two tracks with a read floor of their own, both of which say how
    /// many they dropped. The library calls them `min_coverage` and
    /// `min_reads`, and the difference is only the local noun: after
    /// `--methylation` the reads behind the site, after `--junctions` the reads
    /// across the intron. A structural track is not here, because support is a
    /// per-record setter there and the track has no floor, so the flag would
    /// filter nothing.
    fn takes_min_reads(self) -> bool {
        matches!(self, Kind::Methylation | Kind::Junctions)
    }

    /// Whether `--row-height` means anything here.
    ///
    /// The tracks whose height is a number of rows times the height of one,
    /// which is most of what `Kind::takes_height` refuses for that reason. The
    /// builder is `row_height` in ten of them, `read_height` on a pileup and
    /// `lane_height` on an ORF track, and the flag is named for what the
    /// reader sees, the way `--no-names` is over its three spellings.
    ///
    /// A locus track is not here and is the case worth explaining. Its row is
    /// two heights, `gene_height` and `link_height`, and one number cannot set
    /// both without this flag deciding the ratio between them, which is a
    /// decision about the figure rather than about its size.
    fn takes_row_height(self) -> bool {
        matches!(
            self,
            Kind::Features
                | Kind::Msa
                | Kind::Snps
                | Kind::Matrix
                | Kind::Heatmap
                | Kind::Genotypes
                | Kind::Pileup
                | Kind::Orfs
                | Kind::Tree
                | Kind::Tanglegram
                | Kind::Clades
                | Kind::SplitReads
                | Kind::Bisulfite
                | Kind::Domains
        )
    }

    /// Whether `--threshold` means anything here: the line a scan is read
    /// against, the least support a phylogeny shows, the reference an
    /// estimate is read against (a reproductive number of one), the evidence
    /// a site needs to count as selected, and the frequency a lineage is
    /// flagged at.
    fn takes_threshold(self) -> bool {
        matches!(
            self,
            Kind::Manhattan
                | Kind::Tree
                | Kind::Phylodynamics
                | Kind::Selection
                | Kind::Pairs
                | Kind::Frequencies
        )
    }

    /// The track a file's name says it holds, for a file named on the
    /// command line with no track flag in front of it.
    ///
    /// By the extension a tool writes, under any `.gz`: a BAM is drawn as
    /// its depth, and `--pileup` draws its reads; a SAM as its
    /// reads; a VCF as its calls; GFF3, GTF, BED and bigBed as features;
    /// bedGraph and bigWig as a signal; FASTA and 2bit as the reference; a
    /// Newick file as a tree; PAF as synteny; a PLINK or REGENIE association
    /// table as a scan; CNVkit's `.cns` and a `.seg` as copy number. A name
    /// that could be several things, `.tsv` or `.txt`, says nothing, and the
    /// file has to be given its flag.
    #[must_use]
    pub fn for_file(name: &str) -> Option<Kind> {
        let lower = name.to_ascii_lowercase();
        let lower = lower
            .strip_suffix(".gz")
            .or_else(|| lower.strip_suffix(".bgz"))
            .unwrap_or(&lower);
        let file = lower.rsplit(['/', '\\']).next().unwrap_or(lower);
        if file.ends_with("sj.out.tab") {
            return Some(Kind::Junctions);
        }
        if file.contains("cytoband") {
            return Some(Kind::Ideogram);
        }
        // The maps HapMap and the imputation panels ship are named for what
        // they are, and end in .txt, which says nothing.
        if file.contains("genetic_map") {
            return Some(Kind::Recombination);
        }
        // PLINK 2 names a binary trait's results `.glm.logistic.hybrid`
        // unless told otherwise, its firth-fallback default.
        for ending in [
            ".assoc.linear",
            ".assoc.logistic",
            ".glm.linear",
            ".glm.logistic",
            ".glm.logistic.hybrid",
            ".glm.firth",
        ] {
            if file.ends_with(ending) {
                return Some(Kind::Manhattan);
            }
        }
        let (_, extension) = file.rsplit_once('.')?;
        Some(match extension {
            "bam" | "cram" | "bedgraph" | "bdg" | "bg" | "depth" | "bw" | "bigwig" => {
                Kind::Coverage
            }
            "sam" => Kind::Pileup,
            "vcf" | "bcf" => Kind::Variants,
            "gff" | "gff3" | "gtf" | "bed" | "bb" | "bigbed" => Kind::Features,
            "fa" | "fasta" | "fna" | "fas" | "ffn" | "frn" | "2bit" => Kind::Sequence,
            "aln" | "afa" | "msa" => Kind::Msa,
            "nwk" | "newick" | "tree" | "tre" | "treefile" | "nhx" | "nex" | "nexus" | "nxs"
            | "trees" => Kind::Tree,
            "paf" => Kind::Synteny,
            "assoc" | "qassoc" | "regenie" => Kind::Manhattan,
            // CNVkit's segments, and the table IGV and GISTIC2 read.
            "cns" | "seg" => Kind::CopyNumber,
            "bedmethyl" => Kind::Methylation,
            "slow5" => Kind::Squiggle,
            // A contact map in cooler's or Juicer's own format is not text,
            // and is named for the track so the answer says how to make it
            // text for that track.
            "ld" | "vcor" | "bedpe" | "cool" | "mcool" | "hic" => Kind::Pairs,
            _ => return None,
        })
    }

    /// Whether a track of this kind reads the file `name`, as far as its name
    /// says: the track it is drawn by named on its own, or another that reads
    /// the same format, as `--genotypes` reads a BCF, which is drawn as calls
    /// named on its own. A CRAM, which every track answers with the command
    /// that writes what it reads, counts only for the track [`Kind::for_file`]
    /// gives it.
    pub fn could_read(self, name: &str) -> bool {
        let Some(own) = Kind::for_file(name) else {
            return false;
        };
        let lower = name.to_ascii_lowercase();
        let lower = lower
            .strip_suffix(".gz")
            .or_else(|| lower.strip_suffix(".bgz"))
            .unwrap_or(&lower);
        let extension = lower
            .rsplit_once('.')
            .map_or("", |(_, extension)| extension);
        let others: &[Kind] = match extension {
            "vcf" | "bcf" => &[Kind::Genotypes, Kind::Structural],
            "bam" => &[Kind::Pileup, Kind::SplitReads],
            "sam" => &[Kind::SplitReads],
            "bedgraph" | "bdg" | "bg" => &[Kind::Windows, Kind::Dynseq, Kind::Recombination],
            "bw" | "bigwig" => &[Kind::Windows, Kind::Dynseq],
            "fa" | "fasta" | "fna" | "fas" | "ffn" | "frn" => {
                &[Kind::Orfs, Kind::Msa, Kind::Snps, Kind::Logo]
            }
            "2bit" => &[Kind::Orfs],
            "aln" | "afa" | "msa" => &[Kind::Snps, Kind::Logo],
            "gff" | "gff3" => &[Kind::Loci, Kind::Clades],
            "bed" => &[Kind::Loci],
            "nwk" | "newick" | "tree" | "tre" | "treefile" | "nhx" => &[Kind::Tanglegram],
            "paf" => &[Kind::Dotplot],
            _ => &[],
        };
        own == self || others.contains(&self)
    }

    /// Whether this track is drawn in the region, so a command line with it
    /// has to name one.
    ///
    /// A phylogeny, a tanglegram and a panel of variable sites lay themselves
    /// out without asking where the window is: a tree's x is a branch length,
    /// and a variable-site panel places its own columns by site index. An
    /// alignment and its logo have a place of their own, their columns, and
    /// are drawn over all of them. A figure made of nothing else needs no
    /// region. Everything else does, the ruler included, since measuring a
    /// window is all it does; beside a track that is its own place, the
    /// ruler measures that, and a command line needs no region for it.
    pub fn needs_region(self) -> bool {
        !matches!(self, Kind::Tree | Kind::Tanglegram | Kind::Snps) && !self.own_place()
    }

    /// Whether this track is drawn over no place at all: a phylogeny, whose x
    /// is a branch length, a tanglegram, and a panel of variable sites, whose
    /// x is a site index. A figure of nothing else takes no place and no
    /// ruler.
    pub fn takes_no_place(self) -> bool {
        !self.needs_region() && !self.own_place()
    }

    /// Whether this track is drawn over the columns of an alignment, which a
    /// figure that names no region is laid over.
    pub fn over_columns(self) -> bool {
        matches!(self, Kind::Msa | Kind::Logo)
    }

    /// Whether this track's file is its own place: the columns of an
    /// alignment, the times of a table of counts or of estimates, the sites
    /// of a gene, the samples of a read. A figure that names no region is
    /// laid over all of it, and its ruler counts those units rather than
    /// bases.
    pub fn own_place(self) -> bool {
        matches!(
            self,
            Kind::Msa
                | Kind::Logo
                | Kind::Frequencies
                | Kind::Phylodynamics
                | Kind::Selection
                | Kind::Squiggle
        )
    }

    /// Whether a track of this kind is drawn across a whole genome where the
    /// command line writes no place: a scan, a signal, windows, a segment
    /// table and a heatmap's table of windows, each on the sequences its rows
    /// name, laid end to end. What a particular track of the kind reads may
    /// still need a place, which [`TrackSpec::genome_wide`] says.
    pub fn genome_wide(self) -> bool {
        matches!(
            self,
            Kind::Coverage | Kind::CopyNumber | Kind::Windows | Kind::Manhattan | Kind::Heatmap
        )
    }

    /// Whether `--circular` draws a track of this kind as a ring, and so
    /// what a circle can be made of.
    ///
    /// The kinds [`crate::rings`] has a ring for: annotation and the
    /// footprints of structural calls as arcs, a depth, windows and a
    /// reference's GC skew as a signal either side of a line, calls as
    /// ticks, and the ruler. A breakend join is a chord across the middle.
    /// Everything else is drawn along a sequence and has no ring: rows of
    /// reads or samples have nowhere to stack on one, a scan's height has no
    /// room in a ring of ticks, and a phylogeny drawn round is its own
    /// projection.
    pub fn ring(self) -> bool {
        matches!(
            self,
            Kind::Coverage
                | Kind::Sequence
                | Kind::Features
                | Kind::Variants
                | Kind::Windows
                | Kind::Structural
                | Kind::Axis
        )
    }

    fn takes_height(self) -> bool {
        matches!(
            self,
            Kind::Coverage
                | Kind::CopyNumber
                | Kind::Dynseq
                | Kind::Sequence
                | Kind::Variants
                | Kind::Windows
                | Kind::Manhattan
                | Kind::Recombination
                | Kind::Ideogram
                | Kind::Synteny
                | Kind::Dotplot
                | Kind::Methylation
                | Kind::Structural
                | Kind::Pairs
                | Kind::Junctions
                | Kind::Frequencies
                | Kind::Phylodynamics
                | Kind::Selection
                | Kind::Squiggle
                | Kind::Axis
        )
    }

    /// The flag that names this track's second file, where one file is not all
    /// of its data.
    ///
    /// Spelled by what the second file means and not by where it sits. A
    /// second phylogeny and a second table are different files asking
    /// different questions, so one spelling for both would be a flag that is
    /// accepted everywhere and correct in one place, which is the thing the
    /// module refuses to do with every other modifier.
    ///
    /// A track that takes a second file needs it. Drawing one from the single
    /// file it was given is not a smaller version of the figure asked for, it
    /// is a different figure: a tanglegram of one tree against itself has no
    /// crossings and looks like a perfect result.
    ///
    /// Public because it gates a public field: a caller building a
    /// [`TrackSpec`] by hand, which is what a front end that is not a shell
    /// does, has to be able to ask which tracks want a second file and what to
    /// call the control that asks for it.
    /// A second file this track will take and can do without.
    ///
    /// A pileup colours a base that disagrees with the reference, and the
    /// reference is the only place it can learn what a base should be. Without
    /// one it draws every read agreeing, which is a figure worth having and is
    /// what every pileup this command line has ever drawn looks like, so the
    /// file is offered rather than demanded. [`Kind::second_flag`] is the other
    /// half of this: the tracks there are refused without their second file.
    ///
    /// The tracks drawn as rows of samples take a tree the same way: named
    /// with `--with-tree`, it orders the rows as its tips and is drawn beside
    /// them, and without it the rows stay in the order of their file.
    pub fn optional_second(self) -> Option<&'static str> {
        match self {
            Kind::Pileup => Some("--with-sequence"),
            Kind::Manhattan => Some("--ld"),
            Kind::Squiggle => Some("--with-moves"),
            Kind::Msa
            | Kind::Snps
            | Kind::Matrix
            | Kind::Heatmap
            | Kind::Genotypes
            | Kind::Domains => Some("--with-tree"),
            _ => None,
        }
    }

    /// The flag that fills [`TrackSpec::second`] for a track that cannot be
    /// drawn without it, and `None` for one that can.
    pub fn second_flag(self) -> Option<&'static str> {
        // Exhaustive for the reason `dashed` is. A fallback arm here does not
        // give a wrong error message, it gives a track drawn without a file it
        // cannot do without, and each of the three has a figure that looks
        // finished when that happens.
        match self {
            Kind::Dynseq => Some("--with-sequence"),
            Kind::Tanglegram => Some("--against"),
            Kind::Clades => Some("--with-tree"),
            Kind::Loci => Some("--links"),
            Kind::Coverage
            | Kind::CopyNumber
            | Kind::Junctions
            | Kind::Sequence
            | Kind::Features
            | Kind::Variants
            | Kind::Genotypes
            | Kind::Windows
            | Kind::Manhattan
            | Kind::Recombination
            | Kind::Tree
            | Kind::Msa
            | Kind::Snps
            | Kind::Ideogram
            | Kind::Matrix
            | Kind::Heatmap
            | Kind::Pileup
            | Kind::Synteny
            | Kind::Dotplot
            | Kind::Orfs
            | Kind::Logo
            | Kind::Methylation
            | Kind::Structural
            | Kind::Pairs
            | Kind::SplitReads
            | Kind::Bisulfite
            | Kind::Domains
            | Kind::Frequencies
            | Kind::Phylodynamics
            | Kind::Selection
            | Kind::Squiggle
            | Kind::Axis
            | Kind::Codons => None,
        }
    }

    /// The flag that says which of the several things a file holds to draw.
    ///
    /// Three formats hold more than one dataset in one file and one of them is
    /// a track: a pileup counting two modifications of the same cytosine, an
    /// extractor file carrying three sequence contexts, a domain table where a
    /// dozen member databases describe the same kinase in their own words.
    /// Drawn together they are several marks in one place naming none of them.
    ///
    /// Spelled by what is being chosen, as [`Kind::second_flag`] is, and
    /// exhaustive for the same reason: a track added without one silently
    /// stacks whatever it found.
    pub fn selector(self) -> Option<&'static str> {
        match self {
            Kind::Methylation => Some("--modification"),
            Kind::Bisulfite => Some("--context"),
            Kind::Domains => Some("--analysis"),
            Kind::Squiggle => Some("--read"),
            Kind::Coverage
            | Kind::CopyNumber
            | Kind::Dynseq
            | Kind::Junctions
            | Kind::Sequence
            | Kind::Features
            | Kind::Variants
            | Kind::Genotypes
            | Kind::Windows
            | Kind::Manhattan
            | Kind::Recombination
            | Kind::Tree
            | Kind::Msa
            | Kind::Snps
            | Kind::Ideogram
            | Kind::Matrix
            | Kind::Heatmap
            | Kind::Pileup
            | Kind::Synteny
            | Kind::Dotplot
            | Kind::Orfs
            | Kind::Logo
            | Kind::Tanglegram
            | Kind::Clades
            | Kind::Loci
            | Kind::Structural
            | Kind::Pairs
            | Kind::SplitReads
            | Kind::Frequencies
            | Kind::Phylodynamics
            | Kind::Selection
            | Kind::Axis
            | Kind::Codons => None,
        }
    }
}

/// Either kind of style flag, since `--style` spells both.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Style {
    /// A filled area under the values.
    Area,
    /// A line through them.
    Line,
    /// One bar per point.
    Bars,
    /// A step function, which only a window track draws.
    Steps,
    /// A plain vertical mark, which only a variant track draws. The right
    /// choice once the calls are dense enough that lollipop heads would
    /// overlap into a smear, and the only way a command line reader could
    /// reach the library's answer to that.
    Tick,
    /// A stem with a head, which only a variant track draws, and what it draws
    /// while the heads fit.
    Lollipop,
    /// A small mark at each value with no stem, which only a variant track
    /// draws, and what it draws of calls with values too many for stems.
    Point,
    /// Bars of how many calls fall in each window, which only a variant track
    /// draws, and what it draws of calls with no value too many for heads.
    Count,
    /// Only the cells that disagree with the row an alignment is compared
    /// against, which is what it draws until it is told otherwise.
    ///
    /// Not to be confused with [`Style::ALL`], the associated constant one
    /// keystroke away, which is the list of every style. This one is a style.
    Differences,
    /// Every cell of an alignment, agreements included.
    All,
    /// Each time's groups stacked into one band that fills to the whole,
    /// which only a frequencies track draws, and its default.
    Stacked,
    /// Every pair a cell of a triangle hung under the axis, which only a
    /// pairs track draws.
    Triangle,
    /// Every pair an arc from one place to the other, which only a pairs
    /// track draws.
    Arcs,
}

impl Style {
    /// Every style the parser accepts, with the word it is written as.
    ///
    /// Here rather than in the help text, so a style wired up and left out of
    /// the help is a failing test instead of a value nobody can find.
    pub const ALL: [(Style, &'static str); 13] = [
        (Style::Area, "area"),
        (Style::Line, "line"),
        (Style::Bars, "bars"),
        (Style::Steps, "steps"),
        (Style::Lollipop, "lollipop"),
        (Style::Point, "point"),
        (Style::Count, "count"),
        (Style::Tick, "tick"),
        (Style::Differences, "differences"),
        (Style::All, "all"),
        (Style::Stacked, "stacked"),
        (Style::Triangle, "triangle"),
        (Style::Arcs, "arcs"),
    ];

    /// The coverage spelling, or `None` for a style coverage does not have.
    pub fn coverage(self) -> Option<CoverageStyle> {
        Some(match self {
            Style::Area => CoverageStyle::Area,
            Style::Line => CoverageStyle::Line,
            Style::Bars => CoverageStyle::Bars,
            Style::Steps
            | Style::Tick
            | Style::Lollipop
            | Style::Point
            | Style::Count
            | Style::Differences
            | Style::All
            | Style::Stacked
            | Style::Triangle
            | Style::Arcs => return None,
        })
    }

    /// The window spelling, or `None` for a style a window track has not got.
    pub fn window(self) -> Option<WindowStyle> {
        Some(match self {
            Style::Steps => WindowStyle::Steps,
            Style::Line => WindowStyle::Line,
            Style::Area
            | Style::Bars
            | Style::Tick
            | Style::Lollipop
            | Style::Point
            | Style::Count
            | Style::Differences
            | Style::All
            | Style::Stacked
            | Style::Triangle
            | Style::Arcs => return None,
        })
    }

    /// The variant spelling, or `None` for a style a variant track has not got.
    pub fn variant(self) -> Option<VariantStyle> {
        Some(match self {
            Style::Tick => VariantStyle::Tick,
            Style::Lollipop => VariantStyle::Lollipop,
            Style::Point => VariantStyle::Point,
            Style::Count => VariantStyle::Count,
            Style::Area
            | Style::Line
            | Style::Bars
            | Style::Steps
            | Style::Differences
            | Style::All
            | Style::Stacked
            | Style::Triangle
            | Style::Arcs => return None,
        })
    }

    /// The alignment spelling, or `None` for a style an alignment has not got.
    ///
    /// The word is `all` rather than the library's `Bases`, because the track
    /// draws proteins as readily as nucleotides and the variant's own doc
    /// comment says "every residue", which is the library correcting its own
    /// name. A library name may be loose; a word a reader types may not.
    pub fn msa(self) -> Option<MsaDisplay> {
        Some(match self {
            Style::Differences => MsaDisplay::Differences,
            Style::All => MsaDisplay::Bases,
            Style::Area
            | Style::Line
            | Style::Bars
            | Style::Steps
            | Style::Tick
            | Style::Lollipop
            | Style::Point
            | Style::Count
            | Style::Stacked
            | Style::Triangle
            | Style::Arcs => return None,
        })
    }

    /// The frequencies spelling, or `None` for a style a frequencies track
    /// has not got: stacked into one band, or a line per group, each read
    /// against the whole on its own.
    pub fn frequencies(self) -> Option<SurveillanceStyle> {
        Some(match self {
            Style::Stacked => SurveillanceStyle::Stacked,
            Style::Line => SurveillanceStyle::Lines,
            Style::Area
            | Style::Bars
            | Style::Steps
            | Style::Tick
            | Style::Lollipop
            | Style::Point
            | Style::Count
            | Style::Differences
            | Style::All
            | Style::Triangle
            | Style::Arcs => return None,
        })
    }

    /// The pairs spelling, or `None` for a style a pairs track has not got.
    pub fn pairs(self) -> Option<PairStyle> {
        Some(match self {
            Style::Triangle => PairStyle::Triangle,
            Style::Arcs => PairStyle::Arcs,
            Style::Area
            | Style::Line
            | Style::Bars
            | Style::Steps
            | Style::Tick
            | Style::Lollipop
            | Style::Point
            | Style::Count
            | Style::Differences
            | Style::All
            | Style::Stacked => return None,
        })
    }
}

/// The article a track name takes, which is not decided by its first letter.
///
/// Most of them are plain: a coverage track, a features track. Four begin with
/// a vowel and take `an`, and two more are read out letter by letter and begin
/// with a vowel sound while beginning with a consonant on the page: an msa
/// track is said "an em-ess-ay track", and an snps track "an ess-en-pees
/// track". Spelling this from the first character alone gets those two wrong,
/// which is why they are named here rather than derived.
fn article(track: &str) -> &'static str {
    let vowel = matches!(track.chars().next(), Some('a' | 'e' | 'i' | 'o' | 'u'));
    if vowel || matches!(track, "msa" | "snps") {
        "an"
    } else {
        "a"
    }
}

/// What `--support-style` was given.
///
/// A parallel to [`crate::track::tree::SupportStyle`] rather than the thing
/// itself, for the reason the other CLI enums are parallels: the words a
/// command line takes are its own, and `both` reads better at a shell than the
/// library's `SymbolsAndLabels`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum TreeSupport {
    /// Tooltips only, which is the default.
    None,
    /// A node marker scaled by its support.
    Symbols,
    /// The value printed beside the node.
    Labels,
    /// Both.
    Both,
}

/// What `--max-rows` was given.
///
/// The tracks that stack rows cap themselves, a pileup at forty, and say how
/// many they left out. The cap is there because a pile a thousand deep draws
/// off the bottom of the page, and it is worth moving because forty is a guess
/// about the reader's screen rather than about their data.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RowCap {
    /// A number of rows, at least one.
    Rows(usize),
    /// `all`, which lifts the cap and draws every row there is.
    All,
}

impl RowCap {
    /// Parses what `--max-rows` takes.
    #[must_use]
    pub fn parse(word: &str) -> Option<RowCap> {
        if word == "all" {
            return Some(RowCap::All);
        }
        match word.parse::<usize>() {
            Ok(rows) if rows >= 1 => Some(RowCap::Rows(rows)),
            _ => None,
        }
    }

    /// What the track builders take, where `None` is no cap at all.
    pub fn rows(self) -> Option<usize> {
        match self {
            RowCap::Rows(rows) => Some(rows),
            RowCap::All => None,
        }
    }
}

/// One track, and everything written about it before the next one started.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct TrackSpec {
    /// Which track.
    pub kind: Kind,
    /// Where its data is, or `None` for the axis.
    pub source: Option<Source>,
    /// The other file, for a track whose data is not one file.
    ///
    /// Which flag fills it is [`Kind::second_flag`], and a track that has one
    /// is refused without it, so this is `None` only where it means nothing.
    pub second: Option<Source>,
    /// `--label`.
    pub label: Option<String>,
    /// `--height`.
    pub height: Option<f64>,
    /// `--aggregate`.
    pub aggregate: Option<Aggregate>,
    /// `--style`.
    pub style: Option<Style>,
    /// `--log`.
    pub log: bool,
    /// `--color`.
    pub color: Option<String>,
    /// `--format`, when the file cannot be told by looking at it.
    pub format: Option<Format>,
    /// `--identity`, when a homology file's third column could be either unit.
    pub identity: Option<Identity>,
    /// Which of the several things a file holds to draw, named by the flag
    /// [`Kind::selector`] gives this track.
    pub selects: Option<String>,
    /// `--max-rows`, for the tracks that stack their data into rows.
    pub max_rows: Option<RowCap>,
    /// `--no-names`, which leaves out the names a track writes beside or on
    /// what it draws. Not the track's own name, which is `--label`.
    pub no_names: bool,
    /// `--threshold`, the line a scan is read against, or the least support
    /// a phylogeny shows.
    pub threshold: Option<Threshold>,
    /// `--compare-to`, the row every other row is read against.
    pub compare_to: Option<String>,
    /// `--projection`, the shape a phylogeny is laid out in.
    pub projection: Option<TreeProjection>,
    /// `--focus`, the one clade of a phylogeny to draw.
    pub focus: Option<Vec<String>>,
    /// `--color-by`, the annotation each branch takes its colour from.
    pub color_by: Option<String>,
    /// `--tip-color-by`, the annotation each tip's point and name take
    /// their colour from.
    pub tip_color_by: Option<String>,
    /// `--support-from`, the annotation each clade's support is read from.
    pub support_from: Option<String>,
    /// `--support-style`, how a node's support value is shown.
    pub support_style: Option<TreeSupport>,
    /// `--no-scale-bar`: no rule in the tree's own branch-length units,
    /// which a phylogram draws by default.
    pub no_scale_bar: bool,
    /// `--shape`, whether branch lengths are drawn or every branch is one step.
    pub cladogram: bool,
    /// `--mutations`, the annotation each branch keeps its changes under.
    pub mutations: Option<String>,
    /// `--carrying`, the change to mark the carriers of.
    pub carrying: Option<String>,
    /// `--highlight`, the clades to draw a band behind.
    pub highlight: Vec<String>,
    /// `--no-counts`, which leaves out the number printed beside the thing it
    /// counts.
    pub no_counts: bool,
    /// `--min-reads`, the fewest reads behind a record for it to be drawn.
    pub min_reads: Option<u32>,
    /// `--fade-by-mapq`, which draws a read at less than full strength the
    /// lower its mapping quality.
    pub fade_by_mapq: bool,
    /// `--relative`, which reads each sample of a heatmap against its own
    /// median, so one is its usual value.
    pub relative: bool,
    /// `--isoforms`, which draws each transcript of an annotation as a
    /// feature of its own rather than each gene once.
    pub isoforms: bool,
    /// `--max`, the top of the track's scale, pinned.
    pub max: Option<f64>,
    /// `--growth`, the rise in frequency from one time to the next that a
    /// table of counts flags.
    pub growth: Option<f64>,
    /// `--min-total`, the fewest samples a time needs for its counts to be
    /// drawn.
    pub min_total: Option<u64>,
    /// `--counts`, which draws a table of counts as counts rather than as
    /// frequencies.
    pub counts: bool,
    /// `--center`, the value a heatmap is read either side of, in two hues.
    pub center: Option<f64>,
    /// `--with-recombination`, a genetic map whose rate is laid over a scan,
    /// read off a scale on the right.
    pub recombination: Option<Source>,
    /// `--row-height`, for the tracks whose height follows from their rows.
    ///
    /// The complement of [`TrackSpec::height`], and the two never both apply:
    /// `Kind::takes_height` and `Kind::takes_row_height` are disjoint.
    pub row_height: Option<f64>,
    /// `--ploidy`, where balanced sits on a copy number ladder. `None` takes
    /// it from the file where the file says it, as
    /// [`read::segments::balanced`](crate::read::segments::balanced) reads
    /// it, and refuses a file that does not.
    pub ploidy: Option<f64>,
    /// `--sample`, for a file holding more than one: one name after
    /// `--copy-number`, and after `--genotypes` the samples to draw, in the
    /// order to draw them, joined by commas as they were written.
    pub sample: Option<String>,
    /// `--traits`, the sample sheet whose columns are drawn beside the rows.
    pub traits: Option<Source>,
    /// `--columns`, the columns of that sheet to draw and the order to draw
    /// them in. `None` draws every column the sheet has, in the order its
    /// header named them.
    pub columns: Option<Vec<String>>,
    /// `--genetic-code`, the NCBI translation table a codon ruler reads its
    /// residues with, where the annotation's own is not the one wanted.
    pub genetic_code: Option<u8>,
    /// `--resolution`, the bins in bases a contact map in a `.hic` is drawn
    /// at, one of those the file holds. `None` draws the finest that cuts the
    /// window into no more than [`read::hic::BINS`](crate::read::hic::BINS).
    pub resolution: Option<u32>,
    /// Whether the kind was read off the file's name, the file having been
    /// named on its own with no track flag in front of it. Such a track may
    /// be told apart once its file is read: a `.bed` that is modkit's
    /// bedMethyl is drawn as methylation.
    pub guessed: bool,
}

impl TrackSpec {
    /// A track with nothing said about it yet.
    pub(crate) fn new(kind: Kind, source: Option<Source>) -> Self {
        TrackSpec {
            kind,
            source,
            second: None,
            label: None,
            height: None,
            aggregate: None,
            style: None,
            log: false,
            color: None,
            format: None,
            identity: None,
            selects: None,
            max_rows: None,
            no_names: false,
            threshold: None,
            row_height: None,
            compare_to: None,
            projection: None,
            focus: None,
            color_by: None,
            tip_color_by: None,
            support_from: None,
            support_style: None,
            no_scale_bar: false,
            cladogram: false,
            mutations: None,
            carrying: None,
            highlight: Vec::new(),
            no_counts: false,
            min_reads: None,
            fade_by_mapq: false,
            relative: false,
            isoforms: false,
            max: None,
            growth: None,
            min_total: None,
            counts: false,
            center: None,
            recombination: None,
            ploidy: None,
            sample: None,
            traits: None,
            columns: None,
            genetic_code: None,
            resolution: None,
            guessed: false,
        }
    }

    /// Whether this track is drawn across a whole genome where the command
    /// line writes no place, every sequence its rows name laid end to end.
    ///
    /// A scan, unless it is read against a lead's linkage or a genetic map,
    /// which are read over one stretch of one sequence. A signal, unless it
    /// is a BAM's or a CRAM's depth, which across a genome is every read the
    /// file holds, or a bare column of values, which names no sequence to lay
    /// its values on. Windows, a segment table, and a heatmap's table of
    /// windows, whose first three columns are a bedGraph's. And a `.bed`
    /// named on its own, which may be mosdepth's depth in windows, a bedGraph
    /// by another name, as is told once it is read: one that holds features
    /// is refused then, as a figure of features with no place always was.
    pub fn genome_wide(&self) -> bool {
        match self.kind {
            Kind::Manhattan => self.second.is_none() && self.recombination.is_none(),
            Kind::Coverage => !self.reads_alignments() && self.format != Some(Format::Values),
            Kind::Windows | Kind::CopyNumber | Kind::Heatmap => true,
            Kind::Features => self.guessed && named_as(self.source.as_ref(), &[".bed"]),
            _ => false,
        }
    }

    /// The option that keeps a track of a kind drawn across a whole genome
    /// over a place, and why, where one does: a scan read against a lead's
    /// linkage or a genetic map, or a bare column of values. A BAM's depth is
    /// refused before this is asked.
    fn tied(&self) -> Option<(&'static str, &'static str)> {
        match self.kind {
            Kind::Manhattan if self.second.is_some() => Some((
                "--ld",
                "the linkage to a lead is read over one stretch of one sequence",
            )),
            Kind::Manhattan if self.recombination.is_some() => Some((
                "--with-recombination",
                "a genetic map is read over one stretch of one sequence",
            )),
            Kind::Coverage if self.format == Some(Format::Values) => Some((
                "--format values",
                "a column of values names no sequence to lay them on",
            )),
            _ => None,
        }
    }

    /// The first option given to this track that a ring of it would leave
    /// unsaid, where one was.
    ///
    /// A ring honours its name, `--label`, which the key and its tooltip
    /// say; its thickness, `--height`; a depth's `--aggregate`, which picks
    /// what each of its arcs shows; `--color` where the band takes one;
    /// `--format`; and `--no-names` on annotation and structural calls. Every
    /// other option draws something a ring has no room for, or reads a scale
    /// it has not got: a signal ring reaches as far either side of its line
    /// as its values do, with no ceiling to pin and no logarithm, and a ring
    /// of ticks has no style.
    pub fn ignored_on_a_ring(&self) -> Option<&'static str> {
        let second = self
            .kind
            .second_flag()
            .or(self.kind.optional_second())
            .unwrap_or("--against");
        let selector = self.kind.selector().unwrap_or("--modification");
        [
            (self.style.is_some(), "--style"),
            (self.log, "--log"),
            (self.max.is_some(), "--max"),
            (self.center.is_some(), "--center"),
            (self.relative, "--relative"),
            (self.threshold.is_some(), "--threshold"),
            (self.row_height.is_some(), "--row-height"),
            (self.max_rows.is_some(), "--max-rows"),
            (self.isoforms, "--isoforms"),
            (self.second.is_some(), second),
            (self.selects.is_some(), selector),
            (self.recombination.is_some(), "--with-recombination"),
            (self.identity.is_some(), "--identity"),
            (self.compare_to.is_some(), "--compare-to"),
            (self.projection.is_some(), "--projection"),
            (self.focus.is_some(), "--focus"),
            (self.color_by.is_some(), "--color-by"),
            (self.tip_color_by.is_some(), "--tip-color-by"),
            (self.support_from.is_some(), "--support-from"),
            (self.support_style.is_some(), "--support-style"),
            (self.no_scale_bar, "--no-scale-bar"),
            (self.cladogram, "--shape"),
            (self.mutations.is_some(), "--mutations"),
            (self.carrying.is_some(), "--carrying"),
            (!self.highlight.is_empty(), "--highlight"),
            (self.no_counts, "--no-counts"),
            (self.min_reads.is_some(), "--min-reads"),
            (self.fade_by_mapq, "--fade-by-mapq"),
            (self.growth.is_some(), "--growth"),
            (self.min_total.is_some(), "--min-total"),
            (self.counts, "--counts"),
            (self.ploidy.is_some(), "--ploidy"),
            (self.sample.is_some(), "--sample"),
            (self.traits.is_some(), "--traits"),
            (self.columns.is_some(), "--columns"),
            (self.genetic_code.is_some(), "--genetic-code"),
        ]
        .into_iter()
        .find_map(|(given, flag)| given.then_some(flag))
    }

    /// Whether the track reads a BAM or a CRAM, by its name: its depth or
    /// its reads, either way read through its index a window at a time.
    fn reads_alignments(&self) -> bool {
        matches!(self.kind, Kind::Coverage | Kind::Pileup | Kind::SplitReads)
            && named_as(self.source.as_ref(), &[".bam", ".cram"])
    }

    /// Every source the track reads: its data, its other file, its sample
    /// sheet and its recombination rates, where it names them.
    pub fn sources(&self) -> impl Iterator<Item = &Source> + '_ {
        [
            self.source.as_ref(),
            self.second.as_ref(),
            self.traits.as_ref(),
            self.recombination.as_ref(),
        ]
        .into_iter()
        .flatten()
    }
}

/// `--threshold`, as it was asked for.
///
/// Kept apart rather than turned into a number here, because what a number
/// means depends on the file: in the units the file is in, so for a scan read
/// from p-values it is a p-value, and the line is drawn at `-log10` of it. The
/// convention asked for by name is already on the scale the scan is drawn on.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Threshold {
    /// A number, as it was written.
    At(f64),
    /// `genome-wide`: `-log10(5e-8)`, about 7.3.
    GenomeWide,
}

impl Threshold {
    /// The line on the scale a scan is drawn on: `-log10(5e-8)` for the
    /// convention, and a number as it was written.
    pub fn drawn(self) -> f64 {
        match self {
            Threshold::At(value) => value,
            Threshold::GenomeWide => -(5e-8f64).log10(),
        }
    }
}

/// Which theme was asked for.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Palette {
    /// The default.
    Light,
    /// A selected set of colours, not an inversion of the light one.
    Dark,
}

/// A place a figure is drawn over, as the command line writes it.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Place {
    /// Coordinates, as `NC_000962.3:761,000-763,000`.
    Locus(Region),
    /// A word the files are asked about: a gene, or a sequence drawn whole.
    Named(String),
}

/// A stretch `--shade` asks for, as it was written.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct Shading {
    /// Where it is.
    pub place: ShadePlace,
    /// What it is called, written after an `=`, as `chr1:1,001-2,000=deletion`.
    pub name: Option<String>,
    /// The value as it was written, for the messages that name it.
    pub given: String,
}

/// Where a shade is, in the forms a place is written in, and two more.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ShadePlace {
    /// Coordinates on a sequence, as the place is written, or one base, as
    /// `chr1:1,500`, which is no figure but is a column worth marking.
    Locus(Region),
    /// A span with no sequence named, 0-based and half-open, on whatever
    /// axis the figure has: an alignment's columns, a table's weeks, or the
    /// one sequence it is drawn over.
    Along(u64, u64),
    /// A gene the figure's annotation names, shaded over its own span.
    Gene(String),
}

/// A whole command line, parsed and not yet acted on.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct Invocation {
    /// The region every track is drawn over.
    ///
    /// `None` only where no track is drawn in one: a stack of phylogenies,
    /// tanglegrams and variable-site panels, which [`Kind::needs_region`]
    /// names. Each of those lays itself out without asking where the window
    /// is, and a figure of them was made to carry an invented one, `x:1-1`,
    /// which it then printed.
    pub region: Option<Region>,
    /// The tracks, in the order they were written and will be drawn.
    pub tracks: Vec<TrackSpec>,
    /// `--title`.
    pub title: Option<String>,
    /// `--width`.
    pub width: Option<f64>,
    /// `--theme`.
    pub theme: Palette,
    /// `--background`: the colour under the figure, as `#rrggbb`, where the
    /// theme's own is not the colour of the page or the slide it goes on.
    pub background: Option<String>,
    /// Cleared by `--no-axis`.
    pub axis: bool,
    /// Cleared by `--no-region-label`.
    pub region_label: bool,
    /// `-o`, or standard output when absent.
    pub output: Option<PathBuf>,
    /// A place named by a word rather than by coordinates: a gene the
    /// annotation names, or a sequence, drawn whole.
    ///
    /// The figure's files say where that is, so it is found when they are
    /// read, and `region` is `None` until then.
    pub named: Option<String>,
    /// Cleared by `--no-legend`: the key to the colours of a phylogeny's
    /// branches and of every strip of metadata.
    pub legend: bool,
    /// `--rename FROM=TO`: a sequence a file calls `FROM` is the figure's
    /// `TO`, as PLINK's `1` is the FASTA's `NC_000962.3`.
    pub renames: Vec<(String, String)>,
    /// The places written after the first, as `karyon rpoB katG inhA ...`:
    /// each is drawn as a panel of its own under the one before, with the
    /// same tracks, and the key once under them all.
    pub more: Vec<Place>,
    /// `--same-scale`: the tracks that measure the same thing, as the depths
    /// of several samples, drawn on one scale, across every panel.
    pub same_scale: bool,
    /// `--panel-columns`: how many panels of several places stand side by
    /// side, in the order the places are written, a row at a time; one
    /// column, each panel under the one before, where it is not given.
    pub panel_columns: Option<usize>,
    /// `--colors COLUMN=VALUE:#rrggbb,...`: each column of a `--traits` sheet
    /// given colours, with the colour of each value named, in the order the
    /// columns were first written. Every sheet of the figure that has the
    /// column paints those values so, in its strips, its key and the branches
    /// `--color-by` colours by it.
    pub colors: Vec<(String, Vec<(String, String)>)>,
    /// `--shade`, each stretch shaded across every track laid on the
    /// coordinates, in the order written. None of them reads a file, so
    /// [`Invocation::files`] does not list them.
    pub shades: Vec<Shading>,
    /// `--circular`: the place, one whole sequence, drawn as a circle, each
    /// track a ring of it, the first outermost. Drawn by
    /// [`build_circle`](crate::cli::stack::build_circle), and only for the
    /// tracks [`Kind::ring`] names, which the parser has checked.
    pub circular: bool,
}

impl Invocation {
    /// Whether the figure is written as PDF: `-o` names a file ending in
    /// `.pdf`, in any case. Standard output is always SVG, since a PDF on a
    /// terminal is of no use to anyone and a pipe of SVG is one of the
    /// commonest ways a figure leaves this program.
    ///
    /// ```
    /// use karyon::cli::args::{parse, Request};
    ///
    /// let argv = ["rpoB", "reads.bam", "-o", "out/rpoB.PDF"].map(String::from);
    /// let Request::Draw(invocation) = parse(&argv).unwrap() else {
    ///     unreachable!("a command line that draws")
    /// };
    /// assert!(invocation.writes_pdf());
    /// ```
    pub fn writes_pdf(&self) -> bool {
        self.output.as_deref().is_some_and(crate::pdf::named_pdf)
    }

    /// Whether the figure is drawn across a whole genome: no place written,
    /// and every track one [`TrackSpec::genome_wide`] says is, a scan, a
    /// signal, windows, a segment table or a heatmap's table of windows,
    /// which are then laid over every sequence their files name, end to end.
    pub fn genome_wide(&self) -> bool {
        self.region.is_none()
            && self.named.is_none()
            && self.more.is_empty()
            && !self.tracks.is_empty()
            && self.tracks.iter().all(TrackSpec::genome_wide)
    }

    /// The files the command line names, each once, in the order it names
    /// them: what a caller with no disk has to hold before it can draw.
    ///
    /// ```
    /// use karyon::cli::args::{parse, Request};
    ///
    /// let argv = ["rpoB", "reads.bam", "genes.gff3", "--pileup", "reads.bam"].map(String::from);
    /// let Request::Draw(invocation) = parse(&argv).unwrap() else {
    ///     unreachable!("a command line that draws")
    /// };
    /// let files: Vec<String> = invocation
    ///     .files()
    ///     .iter()
    ///     .map(|path| path.display().to_string())
    ///     .collect();
    /// assert_eq!(files, ["reads.bam", "genes.gff3"]);
    /// ```
    #[must_use]
    pub fn files(&self) -> Vec<&std::path::Path> {
        let mut files: Vec<&std::path::Path> = Vec::new();
        for source in self.tracks.iter().flat_map(TrackSpec::sources) {
            if let Source::Path(path) = source {
                if !files.contains(&path.as_path()) {
                    files.push(path);
                }
            }
        }
        files
    }
}

/// What the command line asked for, which is not always a figure.
#[derive(Debug)]
#[non_exhaustive]
pub enum Request {
    /// Draw this.
    Draw(Box<Invocation>),
    /// Print the help text that fits on a screen.
    Help,
    /// Print the help on one topic: a track, named with its dashes or
    /// without them, or `all` for the whole of it.
    ///
    /// Asked for as `karyon help coverage`, or with `--help` after a track
    /// flag, `karyon chr1:1-100 --coverage d.bg --help`, which is where a
    /// reader in the middle of writing one is.
    HelpOn(String),
    /// Print the version.
    Version,
    /// Print a script that completes karyon's command lines in a shell, as
    /// `karyon completions zsh`.
    Completions(Shell),
    /// Print the help as a manual page, as `karyon man`.
    Manual,
}

/// A shell `karyon completions` writes a script for.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Shell {
    /// GNU bash, whose script registers a function with `complete -F`.
    Bash,
    /// zsh, whose script is a completion function for `compinit`.
    Zsh,
    /// fish, whose script is a list of `complete` commands.
    Fish,
}

impl Shell {
    /// Every shell there is a script for, with the word it is asked for by.
    pub const ALL: [(Shell, &'static str); 3] = [
        (Shell::Bash, "bash"),
        (Shell::Zsh, "zsh"),
        (Shell::Fish, "fish"),
    ];

    /// The shells, as a message names them: `bash, zsh or fish`.
    fn named() -> String {
        let words: Vec<&str> = Shell::ALL.iter().map(|(_, word)| *word).collect();
        match words.split_last() {
            Some((last, rest)) if !rest.is_empty() => format!("{} or {last}", rest.join(", ")),
            _ => words.join(""),
        }
    }
}

/// Every flag the grammar answers to, for a mistyped one to be matched against.
///
/// A test holds this to the parse loop's own arms, so a flag added there and
/// left out of here fails rather than going unsuggested.
pub const FLAGS: &[&str] = &[
    "--coverage",
    "--copy-number",
    "--dynseq",
    "--junctions",
    "--sequence",
    "--features",
    "--variants",
    "--genotypes",
    "--windows",
    "--manhattan",
    "--recombination",
    "--tree",
    "--msa",
    "--snps",
    "--ideogram",
    "--matrix",
    "--heatmap",
    "--pileup",
    "--synteny",
    "--dotplot",
    "--orfs",
    "--logo",
    "--tanglegram",
    "--clades",
    "--loci",
    "--methylation",
    "--structural",
    "--pairs",
    "--split-reads",
    "--bisulfite",
    "--domains",
    "--frequencies",
    "--phylodynamics",
    "--selection",
    "--squiggle",
    "--axis",
    "--codons",
    "--label",
    "--ploidy",
    "--sample",
    "--traits",
    "--columns",
    "--no-names",
    "--isoforms",
    "--threshold",
    "--max-rows",
    "--projection",
    "--color-by",
    "--tip-color-by",
    "--support-from",
    "--support-style",
    "--highlight",
    "--mutations",
    "--carrying",
    "--shape",
    "--no-scale-bar",
    "--focus",
    "--compare-to",
    "--no-counts",
    "--min-reads",
    "--fade-by-mapq",
    "--relative",
    "--growth",
    "--min-total",
    "--counts",
    "--center",
    "--row-height",
    "--height",
    "--aggregate",
    "--style",
    "--log",
    "--max",
    "--color",
    "--genetic-code",
    "--resolution",
    "--against",
    "--with-tree",
    "--links",
    "--with-sequence",
    "--ld",
    "--with-recombination",
    "--with-moves",
    "--modification",
    "--context",
    "--analysis",
    "--read",
    "--identity",
    "--format",
    "--title",
    "--width",
    "--theme",
    "--background",
    "--no-axis",
    "--no-region-label",
    "--no-legend",
    "--same-scale",
    "--panel-columns",
    "--shade",
    "--circular",
    "--rename",
    "--colors",
    "-o",
    "--output",
    "--help",
    "--version",
];

/// Flags other tools spell for what karyon says another way, each with how
/// karyon says it.
///
/// Someone who types `--vcf` or `--metadata` knows what they want and lacks
/// only the spelling, which is no typo for [`nearest_flag`] to find. A test
/// holds every flag an answer names to [`FLAGS`], and every word here to not
/// being a flag already.
const ELSEWHERE: &[(&[&str], &str)] = &[
    (
        &[
            "region", "locus", "loc", "r", "chr", "chrom", "contig", "gene", "interval",
            "position", "pos",
        ],
        "the place is the first word and takes no flag: a gene, a sequence or a span, \
         as in karyon rpoB reads.bam or karyon chr1:1-5,000 reads.bam",
    ),
    (
        &["bam", "sam", "reads"],
        "reads are --pileup FILE, from a BAM or SAM, and --coverage FILE draws their \
         depth; a BAM named on its own is drawn as its depth",
    ),
    (
        &["vcf", "bcf", "calls"],
        "variant calls are --variants FILE, or the VCF or BCF named on its own, and \
         --genotypes FILE draws each sample's calls, a row per sample",
    ),
    (
        &["gff", "gff3", "gtf", "bed", "genes", "bigbed", "bb"],
        "genes and other features are --features FILE, or the GFF3, GTF, BED or bigBed \
         named on its own",
    ),
    (
        &[
            "fasta",
            "fa",
            "fna",
            "reference",
            "ref",
            "genome",
            "2bit",
            "twobit",
        ],
        "a reference is --sequence FILE, or the FASTA or 2bit named on its own, and a \
         --pileup reads its mismatches against it",
    ),
    (
        &["newick", "nwk", "phylogeny", "phylo"],
        "a phylogeny is --tree FILE, or the Newick named on its own",
    ),
    (
        &["metadata", "meta", "samples", "sample-sheet", "samplesheet"],
        "a sample sheet is --traits FILE, written after the track whose rows it \
         describes, as in --tree tree.nwk --traits samples.tsv; --sample A,B picks \
         the samples a --genotypes track draws",
    ),
    (
        &["legend", "key", "show-legend"],
        "the key is drawn by itself for the colours --traits and --color-by deal, and \
         --no-legend leaves it out",
    ),
    (
        &["gwas", "assoc", "plink", "association"],
        "an association scan is --manhattan FILE, or the table named on its own",
    ),
    (
        &["depth", "bedgraph", "bigwig", "bw", "wig", "signal"],
        "a signal along the sequence is --coverage FILE, from a bedGraph, a bigWig, \
         samtools depth or a BAM, or the file named on its own",
    ),
    (
        &["out", "outfile", "save", "svg"],
        "the figure is written to the file -o names, as -o figure.svg or -o figure.pdf",
    ),
    (
        &["pdf"],
        "a PDF is written when the file -o names ends in .pdf, as -o figure.pdf",
    ),
    (
        &["png", "jpg", "jpeg", "tiff", "dpi"],
        "karyon writes SVG and PDF, to the file -o names; pdftoppm, rsvg-convert, Inkscape \
         or a browser converts either one to an image",
    ),
    (
        &["dark", "light"],
        "the theme is --theme dark or --theme light",
    ),
    (
        &[
            "ymax",
            "y-max",
            "max-value",
            "maxvalue",
            "ylim",
            "y-limit",
            "vmax",
            "zmax",
            "color-max",
            "colour-max",
        ],
        "the top of a track's scale, or the value a heatmap or pairs draw at full \
         colour, is --max after its file, as in reads.bam --max 100",
    ),
    (
        &[
            "roi",
            "region-of-interest",
            "regions-of-interest",
            "vhighlight",
            "highlight-region",
            "highlight-regions",
            "highlightregions",
            "axvspan",
            "vspan",
            "shading",
        ],
        "a stretch shaded across every track is --shade chr1:1,001-2,000, or --shade \
         GENE, and =NAME after it names it; the flag again for another",
    ),
    (
        &[
            "autoscale",
            "group-autoscale",
            "shared-scale",
            "share-y",
            "sharey",
            "same-y",
            "same-axis",
        ],
        "--same-scale draws the tracks that measure the same thing on one scale",
    ),
    (
        &["scale-bar", "scalebar"],
        "a phylogram draws its scale bar by default, and --no-scale-bar leaves it out",
    ),
    (
        &[
            "palette",
            "colormap",
            "color-map",
            "colour-map",
            "trait-colors",
            "level-colors",
        ],
        "the values of a --traits column take colours of their own with --colors \
         COLUMN=VALUE:#rrggbb, as in --colors country=Peru:#e7298a,Kenya:#1b9e77",
    ),
    (
        &[
            "tss",
            "operon",
            "operons",
            "transcription-units",
            "terminator",
            "terminators",
        ],
        "transcripts are --features FILE: a BED12 whose thick span is the part that \
         codes, or a GFF3 or GTF with UTR or CDS rows, draws each RNA with its 5' leader \
         at half height",
    ),
    (
        &[
            "gcode",
            "transl-table",
            "translation-table",
            "codon-table",
            "genetic-table",
        ],
        "the table a codon ruler translates with is --genetic-code N after --codons, as \
         --genetic-code 2 for vertebrate mitochondria; by default it is the one the \
         annotation's CDS names",
    ),
    (
        &[
            "circle",
            "circos",
            "circlize",
            "ring",
            "rings",
            "circular-map",
            "plasmid-map",
            "genome-map",
        ],
        "--circular draws the place, one whole sequence, as a circle with a ring a \
         track, as in karyon NC_000962.3 --circular genes.gff3 calls.vcf.gz",
    ),
    (
        &[
            "hic",
            "hi-c",
            "contacts",
            "contact-map",
            "juicer",
            "cool",
            "mcool",
        ],
        "a contact map is --pairs FILE, or the .hic named on its own; a .cool or a .mcool \
         comes in as BEDPE, as cooler writes it out",
    ),
    (
        &["binsize", "bin-size", "res"],
        "a .hic is drawn at the bins --resolution names after it, as contacts.hic \
         --resolution 10000, and by default at the finest that cuts the window into 250 \
         or fewer; a signal is drawn at the bins its file was written in, a pixel taking \
         what --aggregate says of them",
    ),
    (
        &[
            "norm",
            "normalization",
            "normalisation",
            "normalize",
            "normalise",
            "balance",
            "balanced",
        ],
        "a contact map is drawn as its raw counts, with none of the normalisations a \
         .hic may carry applied; --log spreads them",
    ),
    (
        &["flank", "padding", "pad", "margin", "extend"],
        "a gene is drawn with a margin of a tenth of its length, and at least 100 \
         bases, each side; for another margin write the span, as chr1:1,000-5,000",
    ),
];

/// How karyon says what another tool's flag asks for, when it is a flag
/// karyon knows another tool's name for.
#[must_use]
pub fn spelled_elsewhere(given: &str) -> Option<&'static str> {
    let word = given
        .trim_start_matches('-')
        .to_ascii_lowercase()
        .replace('_', "-");
    ELSEWHERE
        .iter()
        .find(|(words, _)| words.contains(&word.as_str()))
        .map(|(_, answer)| *answer)
}

/// The flag a mistyped one was most likely meant to be, if one is close.
///
/// Close is two edits for a long flag and one for a short one, counting a
/// swap of two neighbouring letters as one, so `--coverge`, `--colour`,
/// `-title` and `--lable` each find theirs and a word that is no flag at all
/// finds nothing rather than a guess.
#[must_use]
pub fn nearest_flag(given: &str) -> Option<&'static str> {
    // The help's and the version's short spellings are flags too, and a
    // capital where there is none, or none where there is one, is the
    // likeliest slip of all: `-v` was one edit from `-o`, the only other
    // short flag, and was answered with it.
    let every = || FLAGS.iter().copied().chain(["-h", "-V"]);
    if let Some(flag) = every().find(|flag| flag.eq_ignore_ascii_case(given)) {
        return Some(flag);
    }
    let allowed = if given.len() > 8 { 2 } else { 1 };
    let mut best: Option<(usize, &'static str)> = None;
    let mut tied = false;
    for flag in every() {
        let distance = edits(given, flag);
        if distance > allowed {
            continue;
        }
        match best {
            Some((closest, _)) if distance > closest => {}
            Some((closest, _)) if distance == closest => tied = true,
            _ => {
                best = Some((distance, flag));
                tied = false;
            }
        }
    }
    // Two flags as close as each other are a coin toss, and a suggestion
    // that picks one is a guess dressed as an answer.
    best.filter(|_| !tied).map(|(_, flag)| flag)
}

/// Edits between two words, counting a swap of neighbouring letters as one.
pub(crate) fn edits(a: &str, b: &str) -> usize {
    let a: Vec<char> = a.chars().collect();
    let b: Vec<char> = b.chars().collect();
    let mut table = vec![vec![0usize; b.len() + 1]; a.len() + 1];
    for (i, row) in table.iter_mut().enumerate() {
        row[0] = i;
    }
    for (j, cell) in table[0].iter_mut().enumerate() {
        *cell = j;
    }
    for i in 1..=a.len() {
        for j in 1..=b.len() {
            let change = usize::from(a[i - 1] != b[j - 1]);
            let mut best = (table[i - 1][j] + 1)
                .min(table[i][j - 1] + 1)
                .min(table[i - 1][j - 1] + change);
            if i > 1 && j > 1 && a[i - 1] == b[j - 2] && a[i - 2] == b[j - 1] {
                best = best.min(table[i - 2][j - 2] + 1);
            }
            table[i][j] = best;
        }
    }
    table[a.len()][b.len()]
}

/// Reads `args`, which must not include the program name.
///
/// # Errors
///
/// Returns the first thing that does not fit the grammar. Nothing is read from
/// disk here, so an error means the command line was wrong rather than the data.
pub fn parse(args: &[String]) -> Result<Request, ArgError> {
    match parse_line(args) {
        Err(ArgError::WrongTrack { flag, track }) => {
            Err(misplaced(args, flag, track).unwrap_or(ArgError::WrongTrack { flag, track }))
        }
        other => other,
    }
}

/// Whether `flag`, with `value` after it where it takes one, is an option of
/// a `kind` track.
///
/// Asked of the grammar itself, so the answer is the parser's: an option a
/// track has no use for is refused by name, and that refusal is the one thing
/// that means no. A line that fails for any other reason, such as a second
/// file not yet named, took the option.
#[must_use]
pub fn takes(kind: Kind, flag: &str, value: Option<&str>) -> bool {
    let line = |with: bool| {
        let mut line = vec!["chr1:1-10".to_string(), kind.dashed().to_string()];
        if !kind.reads_nothing() {
            line.push("x.txt".to_string());
        }
        line.push(flag.to_string());
        if let Some(value) = value.filter(|_| with) {
            line.push(value.to_string());
        }
        line
    };
    // Without a value first: a flag that takes none would read the value as
    // a file of its own and fail for that, which is not the answer asked for.
    let answer = match parse_line(&line(false)) {
        Err(ArgError::MissingValue(_)) => parse_line(&line(true)),
        answer => answer,
    };
    !matches!(answer, Err(ArgError::WrongTrack { .. }))
}

/// The track an option refused by the track it follows was meant for, where
/// an earlier track in the line takes it: `gwas.assoc genes.gff3 --threshold
/// genome-wide` gives the threshold to the genes, and the scan was the one
/// that wanted it.
fn misplaced(args: &[String], flag: &'static str, track: &'static str) -> Option<ArgError> {
    let words = split_equals(args).ok()?;
    for (at, word) in words.iter().enumerate() {
        if word != flag {
            continue;
        }
        let Ok(Request::Draw(before)) = parse_line(&words[..at]) else {
            continue;
        };
        let Some((last, earlier)) = before.tracks.split_last() else {
            continue;
        };
        if last.kind.flag() != track {
            continue;
        }
        // A colour, a height or a scale written after a track that could
        // have one was meant for that track, whichever earlier track takes
        // it: `--color` after calls.vcf sent the reader to put it after the
        // genes, which would have painted the genes.
        if last.kind.styled_by(flag) {
            return None;
        }
        let value = words.get(at + 1).map(String::as_str);
        let meant = earlier
            .iter()
            .rev()
            .find(|spec| takes(spec.kind, flag, value))?;
        let belongs = match &meant.source {
            Some(Source::Path(path)) => path.display().to_string(),
            Some(Source::Stdin) => "the track read from standard input".to_string(),
            None => meant.kind.dashed().to_string(),
        };
        return Some(ArgError::Misplaced {
            flag,
            track,
            belongs,
        });
    }
    None
}

/// `--flag=value` as `--flag value`, as most command lines take it, and
/// `-o=fig.svg` as `-o fig.svg`. Only a word that starts with two dashes, or
/// is `-o=`, is split, and only at its first `=`, so a title or a colour
/// holding one is left as it was.
///
/// A flag that takes no value given one is refused: split, `--no-axis=yes`
/// left `yes` standing alone, which was looked for as a gene, and
/// `--circular=` left an empty word that was taken for a second place.
pub(crate) fn split_equals(args: &[String]) -> Result<Vec<String>, ArgError> {
    let mut words = Vec::with_capacity(args.len());
    for word in args {
        let split = match word.strip_prefix("-o=") {
            Some(value) => Some(("-o".to_string(), value)),
            None => word
                .strip_prefix("--")
                .and_then(|rest| rest.split_once('='))
                .map(|(flag, value)| (format!("--{flag}"), value)),
        };
        let Some((flag, value)) = split else {
            words.push(word.clone());
            continue;
        };
        if let Some(alone) = ALONE.iter().find(|alone| **alone == flag) {
            return Err(ArgError::TakesNoValue {
                flag: alone,
                given: value.to_string(),
            });
        }
        words.push(flag);
        words.push(value.to_string());
    }
    Ok(words)
}

/// The flags that take no value, each saying what it says by being written:
/// the two rulers, which read no file, and the switches. A test holds this to
/// the parser, which refuses the end of a line after any other flag for the
/// value it has not got.
const ALONE: &[&str] = &[
    "--axis",
    "--circular",
    "--codons",
    "--counts",
    "--fade-by-mapq",
    "--isoforms",
    "--log",
    "--no-axis",
    "--no-counts",
    "--no-legend",
    "--no-names",
    "--no-region-label",
    "--no-scale-bar",
    "--relative",
    "--same-scale",
];

/// What a word asks for where it is `-h` or `-V`, in any of their spellings.
enum Asked<'a> {
    /// `-h` or `--help`, or `--help=TOPIC` with the topic after its sign.
    Help(Option<&'a str>),
    /// `-V` or `--version`, or `--version=` with whatever came after its sign,
    /// which it does not take.
    Version(Option<&'a str>),
}

/// What `word` asks for, where it is one of the help's or the version's
/// spellings.
fn asked(word: &str) -> Option<Asked<'_>> {
    match word {
        "-h" | "--help" => return Some(Asked::Help(None)),
        "-V" | "--version" => return Some(Asked::Version(None)),
        _ => {}
    }
    if let Some(topic) = word.strip_prefix("--help=") {
        return Some(Asked::Help(Some(topic)));
    }
    word.strip_prefix("--version=")
        .map(|given| Asked::Version(Some(given)))
}

fn parse_line(args: &[String]) -> Result<Request, ArgError> {
    if args.is_empty() {
        return Err(ArgError::NoArguments);
    }
    // `karyon help` and `karyon help coverage`, the way most command lines
    // take a topic, and `karyon completions zsh` and `karyon man` beside it.
    // A command is the first word and no other, which is where the place
    // goes, so a gene or a sequence of one of these names is drawn when it is
    // written after a file instead, as `karyon genes.gff3 man`.
    // `-h` and `-V` are answered before anything else on the line is looked
    // at, the commands included, and whichever is written first is the one
    // answered: `--help` won wherever it stood, so `karyon --version --help`
    // printed the help. Joined to a value by `=`, as any option may be, the
    // help takes a topic, `--help=coverage`, and the version is refused,
    // where both were unknown flags said to be meant as themselves.
    if let Some((at, asking)) = args
        .iter()
        .enumerate()
        .find_map(|(at, word)| asked(word).map(|asking| (at, asking)))
    {
        return match asking {
            Asked::Version(None) => Ok(Request::Version),
            Asked::Version(Some(given)) => Err(ArgError::TakesNoValue {
                flag: "--version",
                given: given.to_string(),
            }),
            Asked::Help(Some(topic)) if !topic.is_empty() => Ok(Request::HelpOn(topic.to_string())),
            // `karyon help coverage --help` asks for the help on coverage.
            Asked::Help(_) if args[0] == "help" && at > 1 => Ok(Request::HelpOn(args[1].clone())),
            Asked::Help(_) => {
                // After a track flag, the help asked for is that track's.
                let track = args[..at]
                    .iter()
                    .rev()
                    .find(|word| Kind::ALL.iter().any(|kind| kind.dashed() == word.as_str()));
                Ok(match track {
                    Some(flag) => Request::HelpOn(flag.clone()),
                    None => Request::Help,
                })
            }
        };
    }
    match args[0].as_str() {
        "help" => {
            // One topic, as the other commands take one shell or none: a
            // second word was passed over, so `karyon help coverage windows`
            // printed the help on coverage as if windows had not been asked.
            if let Some(word) = args.get(2) {
                return Err(ArgError::AfterCommand {
                    command: "help",
                    word: word.clone(),
                });
            }
            return Ok(match args.get(1) {
                Some(topic) => Request::HelpOn(topic.clone()),
                None => Request::Help,
            });
        }
        "completions" => return completions(&args[1..]),
        // Alone, since a line of one word draws nothing else.
        "version" if args.len() == 1 => return Ok(Request::Version),
        "man" => {
            return match args.get(1) {
                Some(word) => Err(ArgError::AfterCommand {
                    command: "man",
                    word: word.clone(),
                }),
                None => Ok(Request::Manual),
            };
        }
        _ => {}
    }
    let split = split_equals(args)?;
    let args = &split[..];

    let mut region: Option<Region> = None;
    let mut tracks: Vec<TrackSpec> = Vec::new();
    let mut title = None;
    let mut width = None;
    let mut theme = Palette::Light;
    let mut background = None;
    let mut axis = true;
    let mut region_label = true;
    let mut output = None;
    let mut named: Option<String> = None;
    let mut more: Vec<Place> = Vec::new();
    let mut legend = true;
    let mut same_scale = false;
    let mut panel_columns: Option<usize> = None;
    let mut circular = false;
    let mut shades: Vec<Shading> = Vec::new();
    let mut renames: Vec<(String, String)> = Vec::new();
    let mut colors: Vec<(String, Vec<(String, String)>)> = Vec::new();
    // Every value-taking flag given so far, with the track it went to, or
    // `None` for a figure option. See `once`.
    let mut given: Vec<(Option<usize>, &'static str)> = Vec::new();

    let mut rest = args.iter();
    while let Some(arg) = rest.next() {
        // The file named on its own just before this word, which a flag that
        // takes a file and finds none after it was most likely written for.
        let at = args.len() - rest.len() - 1;
        let before = at
            .checked_sub(1)
            .map(|before| args[before].as_str())
            .filter(|word| {
                tracks.last().is_some_and(|track| {
                    track.guessed
                        && matches!(&track.source, Some(Source::Path(path)) if path.as_os_str() == *word)
                })
            });
        let mut value = |flag: &'static str| {
            let word = rest.next();
            let next = word.filter(|word| FLAGS.contains(&word.as_str()));
            let before = before
                .filter(|before| file_read_by(flag).is_some_and(|kind| kind.could_read(before)));
            // A file before its flag leaves the flag the word after it, which
            // was read as the file and refused as one that does not exist.
            if takes_a_file(flag) && (next.is_some() || (word.is_none() && before.is_some())) {
                return Err(ArgError::FileAfter {
                    flag,
                    next: next.cloned(),
                    before: before.map(String::from),
                });
            }
            // And a value left out leaves the option the flag after it, which
            // a text took as its text: `--label --no-axis` named the track
            // `--no-axis` and drew the ruler it was meant to leave out.
            if let Some(next) = next {
                return Err(ArgError::ValueAfter {
                    flag,
                    next: next.clone(),
                });
            }
            word.ok_or(ArgError::MissingValue(flag))
        };

        // A track flag starts a track. `--axis` and `--codons` are the ones
        // that read nothing.
        let track = match arg.as_str() {
            "--coverage" => Some((Kind::Coverage, true)),
            "--copy-number" => Some((Kind::CopyNumber, true)),
            "--dynseq" => Some((Kind::Dynseq, true)),
            "--junctions" => Some((Kind::Junctions, true)),
            "--sequence" => Some((Kind::Sequence, true)),
            "--features" => Some((Kind::Features, true)),
            "--variants" => Some((Kind::Variants, true)),
            "--genotypes" => Some((Kind::Genotypes, true)),
            "--windows" => Some((Kind::Windows, true)),
            "--manhattan" => Some((Kind::Manhattan, true)),
            "--recombination" => Some((Kind::Recombination, true)),
            "--tree" => Some((Kind::Tree, true)),
            "--msa" => Some((Kind::Msa, true)),
            "--snps" => Some((Kind::Snps, true)),
            "--ideogram" => Some((Kind::Ideogram, true)),
            "--matrix" => Some((Kind::Matrix, true)),
            "--heatmap" => Some((Kind::Heatmap, true)),
            "--pileup" => Some((Kind::Pileup, true)),
            "--synteny" => Some((Kind::Synteny, true)),
            "--dotplot" => Some((Kind::Dotplot, true)),
            "--orfs" => Some((Kind::Orfs, true)),
            "--logo" => Some((Kind::Logo, true)),
            "--tanglegram" => Some((Kind::Tanglegram, true)),
            "--clades" => Some((Kind::Clades, true)),
            "--loci" => Some((Kind::Loci, true)),
            "--methylation" => Some((Kind::Methylation, true)),
            "--structural" => Some((Kind::Structural, true)),
            "--pairs" => Some((Kind::Pairs, true)),
            "--split-reads" => Some((Kind::SplitReads, true)),
            "--bisulfite" => Some((Kind::Bisulfite, true)),
            "--domains" => Some((Kind::Domains, true)),
            "--frequencies" => Some((Kind::Frequencies, true)),
            "--phylodynamics" => Some((Kind::Phylodynamics, true)),
            "--selection" => Some((Kind::Selection, true)),
            "--squiggle" => Some((Kind::Squiggle, true)),
            "--axis" => Some((Kind::Axis, false)),
            "--codons" => Some((Kind::Codons, false)),
            _ => None,
        };
        if let Some((kind, reads)) = track {
            let source = if reads {
                let word = value(kind.dashed())?;
                Some(if word == "-" {
                    Source::Stdin
                } else {
                    Source::Path(PathBuf::from(word))
                })
            } else {
                None
            };
            if matches!(source, Some(Source::Stdin)) && stdin_taken(&tracks) {
                return Err(ArgError::StdinTwice);
            }
            if kind == Kind::Axis {
                axis = false;
            }
            tracks.push(TrackSpec::new(kind, source));
            continue;
        }

        match arg.as_str() {
            "--label" => {
                let text = value("--label")?.clone();
                once(&mut tracks, &mut given, "--label")?.label = Some(text);
            }
            "--ploidy" => {
                let text = value("--ploidy")?;
                let copies = text
                    .parse::<f64>()
                    .ok()
                    // Greater than nought, not merely not negative. At nought
                    // a log ratio becomes nought copies everywhere, and every
                    // one of them lands on the rule that means unchanged, so a
                    // called amplification is drawn as a quiet arm.
                    .filter(|copies| copies.is_finite() && *copies > 0.0)
                    .ok_or_else(|| ArgError::BadValue {
                        flag: "--ploidy",
                        given: text.clone(),
                        expected: "a number of copies above nought, as in 2",
                    })?;
                let track = once(&mut tracks, &mut given, "--ploidy")?;
                if track.kind != Kind::CopyNumber {
                    return Err(ArgError::WrongTrack {
                        flag: "--ploidy",
                        track: track.kind.flag(),
                    });
                }
                track.ploidy = Some(copies);
            }
            "--sample" => {
                let text = value("--sample")?.clone();
                let track = once(&mut tracks, &mut given, "--sample")?;
                if !matches!(track.kind, Kind::CopyNumber | Kind::Genotypes) {
                    return Err(ArgError::WrongTrack {
                        flag: "--sample",
                        track: track.kind.flag(),
                    });
                }
                // After --genotypes it is a list, the rows to draw in the
                // order to draw them, so a name twice would be one sample on
                // two rows, and a list of commas would be no rows at all.
                // Kept as it was written, and split where the VCF is read.
                if track.kind == Kind::Genotypes {
                    let names: Vec<&str> = text
                        .split(',')
                        .map(str::trim)
                        .filter(|name| !name.is_empty())
                        .collect();
                    let repeated = names
                        .iter()
                        .enumerate()
                        .any(|(at, name)| names[..at].contains(name));
                    if names.is_empty() || repeated {
                        return Err(ArgError::BadValue {
                            flag: "--sample",
                            given: text,
                            expected: "one or more sample names separated by commas, each \
                                       named once",
                        });
                    }
                }
                track.sample = Some(text);
            }
            "--traits" => {
                let word = value("--traits")?.clone();
                // Checked before the track is borrowed, and against every
                // source: a pipe can be read once, and a third file per track
                // is a third way for one command to ask for it twice.
                let stdin = word == "-";
                if stdin && stdin_taken(&tracks) {
                    return Err(ArgError::StdinTwice);
                }
                let source = if stdin {
                    Source::Stdin
                } else {
                    Source::Path(PathBuf::from(word))
                };
                let track = once(&mut tracks, &mut given, "--traits")?;
                if !track.kind.takes_traits() {
                    return Err(ArgError::WrongTrack {
                        flag: "--traits",
                        track: track.kind.flag(),
                    });
                }
                track.traits = Some(source);
            }
            "--columns" => {
                let text = value("--columns")?.clone();
                let track = once(&mut tracks, &mut given, "--columns")?;
                if !track.kind.takes_traits() {
                    return Err(ArgError::WrongTrack {
                        flag: "--columns",
                        track: track.kind.flag(),
                    });
                }
                let wanted: Vec<String> = text
                    .split(',')
                    .map(str::trim)
                    .filter(|name| !name.is_empty())
                    .map(str::to_string)
                    .collect();
                if wanted.is_empty() {
                    return Err(ArgError::BadValue {
                        flag: "--columns",
                        given: text,
                        expected: "one or more column names separated by commas",
                    });
                }
                track.columns = Some(wanted);
            }
            "--no-names" => {
                let track = last(&mut tracks, "--no-names")?;
                if !track.kind.takes_no_names() {
                    return Err(ArgError::WrongTrack {
                        flag: "--no-names",
                        track: track.kind.flag(),
                    });
                }
                track.no_names = true;
            }
            "--max" => {
                let text = value("--max")?;
                let max = text
                    .parse::<f64>()
                    .ok()
                    .filter(|max| max.is_finite() && *max > 0.0)
                    .ok_or_else(|| ArgError::BadValue {
                        flag: "--max",
                        given: text.clone(),
                        expected: "a number above nought, the top of the track's scale, as in 100",
                    })?;
                let track = once(&mut tracks, &mut given, "--max")?;
                if !track.kind.takes_max() {
                    return Err(ArgError::WrongTrack {
                        flag: "--max",
                        track: track.kind.flag(),
                    });
                }
                track.max = Some(max);
            }
            "--isoforms" => {
                let track = last(&mut tracks, "--isoforms")?;
                if track.kind != Kind::Features {
                    return Err(ArgError::WrongTrack {
                        flag: "--isoforms",
                        track: track.kind.flag(),
                    });
                }
                track.isoforms = true;
            }
            "--threshold" => {
                let text = value("--threshold")?;
                // The word is here because the number behind it is
                // -log10(5e-8), which nobody types from memory, and because
                // asking for it by name is the only way to ask for it: the
                // track has no default threshold, deliberately, since a
                // Bonferroni correction for a million tests is the wrong
                // number wherever a million tests were not run.
                let value = if text == "genome-wide" {
                    Threshold::GenomeWide
                } else {
                    match text.parse::<f64>() {
                        Ok(number) if number.is_finite() => Threshold::At(number),
                        _ => {
                            return Err(ArgError::BadValue {
                                flag: "--threshold",
                                given: text.clone(),
                                expected: "a number, or genome-wide",
                            })
                        }
                    }
                };
                let track = once(&mut tracks, &mut given, "--threshold")?;
                if !track.kind.takes_threshold() {
                    return Err(ArgError::WrongTrack {
                        flag: "--threshold",
                        track: track.kind.flag(),
                    });
                }
                // The convention is a line on a scan. On a phylogeny it was
                // 7.3 read as a support value, which hid every value on a tree
                // whose support runs to one.
                if value == Threshold::GenomeWide && track.kind != Kind::Manhattan {
                    return Err(ArgError::BadValue {
                        flag: "--threshold",
                        given: text.clone(),
                        expected: match track.kind {
                            Kind::Phylodynamics => {
                                "a value on the estimate's own scale, as in 1 for a \
                                 reproductive number"
                            }
                            Kind::Selection => "a p-value, as in 0.05, or a posterior, as in 0.9",
                            Kind::Pairs => "the least value a pair is drawn with, as in 0.2",
                            Kind::Frequencies => "the frequency a lineage is flagged at, as in 0.5",
                            _ => "a support value on a phylogeny, as in 0.7",
                        },
                    });
                }
                // A p-value and a posterior both run from nought to one, and
                // a site is selected where its evidence passes the line: a
                // line outside that range selects every site or none.
                if track.kind == Kind::Selection
                    && !matches!(value, Threshold::At(at) if at > 0.0 && at <= 1.0)
                {
                    return Err(ArgError::BadValue {
                        flag: "--threshold",
                        given: text.clone(),
                        expected: "a p-value, as in 0.05, or a posterior, as in 0.9, \
                                   above nought and at most one",
                    });
                }
                // A frequency is a share of the samples, and an alert above
                // one or at nought flags every lineage or none.
                if track.kind == Kind::Frequencies
                    && !matches!(value, Threshold::At(at) if at > 0.0 && at <= 1.0)
                {
                    return Err(ArgError::BadValue {
                        flag: "--threshold",
                        given: text.clone(),
                        expected: "the frequency a lineage is flagged at, as in 0.5, \
                                   above nought and at most one",
                    });
                }
                track.threshold = Some(value);
            }
            "--growth" => {
                let text = value("--growth")?;
                let rise = text
                    .parse::<f64>()
                    .ok()
                    .filter(|rise| rise.is_finite() && *rise > 0.0 && *rise <= 1.0)
                    .ok_or_else(|| ArgError::BadValue {
                        flag: "--growth",
                        given: text.clone(),
                        expected: "a rise in frequency from one time to the next, as in \
                                   0.15, above nought and at most one",
                    })?;
                let track = once(&mut tracks, &mut given, "--growth")?;
                if track.kind != Kind::Frequencies {
                    return Err(ArgError::WrongTrack {
                        flag: "--growth",
                        track: track.kind.flag(),
                    });
                }
                track.growth = Some(rise);
            }
            "--min-total" => {
                let text = value("--min-total")?;
                let floor = text
                    .parse::<u64>()
                    .ok()
                    .filter(|floor| *floor > 0)
                    .ok_or_else(|| ArgError::BadValue {
                        flag: "--min-total",
                        given: text.clone(),
                        expected: "a whole number of samples, 1 or more",
                    })?;
                let track = once(&mut tracks, &mut given, "--min-total")?;
                if track.kind != Kind::Frequencies {
                    return Err(ArgError::WrongTrack {
                        flag: "--min-total",
                        track: track.kind.flag(),
                    });
                }
                track.min_total = Some(floor);
            }
            "--with-recombination" => {
                let word = value("--with-recombination")?;
                // Checked before the track is borrowed, as the other files a
                // track names are: a pipe can be read once.
                let stdin = word == "-";
                if stdin && stdin_taken(&tracks) {
                    return Err(ArgError::StdinTwice);
                }
                let source = if stdin {
                    Source::Stdin
                } else {
                    Source::Path(PathBuf::from(word))
                };
                let track = once(&mut tracks, &mut given, "--with-recombination")?;
                if track.kind != Kind::Manhattan {
                    return Err(ArgError::WrongTrack {
                        flag: "--with-recombination",
                        track: track.kind.flag(),
                    });
                }
                track.recombination = Some(source);
            }
            "--center" => {
                let text = value("--center")?;
                let center = text
                    .parse::<f64>()
                    .ok()
                    .filter(|center| center.is_finite())
                    .ok_or_else(|| ArgError::BadValue {
                        flag: "--center",
                        given: text.clone(),
                        expected: "the value read as neither side, as in 0 for a log ratio",
                    })?;
                let track = once(&mut tracks, &mut given, "--center")?;
                if track.kind != Kind::Heatmap {
                    return Err(ArgError::WrongTrack {
                        flag: "--center",
                        track: track.kind.flag(),
                    });
                }
                track.center = Some(center);
            }
            "--counts" => {
                let track = last(&mut tracks, "--counts")?;
                if track.kind != Kind::Frequencies {
                    return Err(ArgError::WrongTrack {
                        flag: "--counts",
                        track: track.kind.flag(),
                    });
                }
                track.counts = true;
            }
            "--max-rows" => {
                let text = value("--max-rows")?;
                let cap = RowCap::parse(text).ok_or_else(|| ArgError::BadValue {
                    flag: "--max-rows",
                    given: text.clone(),
                    expected: "a number of rows, or all",
                })?;
                let track = once(&mut tracks, &mut given, "--max-rows")?;
                if !track.kind.takes_max_rows() {
                    return Err(ArgError::WrongTrack {
                        flag: "--max-rows",
                        track: track.kind.flag(),
                    });
                }
                track.max_rows = Some(cap);
            }
            "--projection" => {
                let text = value("--projection")?;
                let projection = match text.as_str() {
                    "rectangular" => TreeProjection::Rectangular,
                    "circular" => TreeProjection::Circular,
                    "unrooted" => TreeProjection::Unrooted,
                    _ => {
                        return Err(ArgError::BadValue {
                            flag: "--projection",
                            given: text.clone(),
                            expected: "rectangular, circular or unrooted",
                        })
                    }
                };
                let track = once(&mut tracks, &mut given, "--projection")?;
                if !track.kind.takes_projection() {
                    return Err(ArgError::WrongTrack {
                        flag: "--projection",
                        track: track.kind.flag(),
                    });
                }
                track.projection = Some(projection);
            }
            "--color-by" => {
                let key = value("--color-by")?.clone();
                let track = once(&mut tracks, &mut given, "--color-by")?;
                if !track.kind.takes_tree_marks() {
                    return Err(ArgError::WrongTrack {
                        flag: "--color-by",
                        track: track.kind.flag(),
                    });
                }
                track.color_by = Some(key);
            }
            "--tip-color-by" => {
                let key = value("--tip-color-by")?.clone();
                let track = once(&mut tracks, &mut given, "--tip-color-by")?;
                if !track.kind.takes_tree_marks() {
                    return Err(ArgError::WrongTrack {
                        flag: "--tip-color-by",
                        track: track.kind.flag(),
                    });
                }
                track.tip_color_by = Some(key);
            }
            "--support-from" => {
                let key = value("--support-from")?.clone();
                let track = once(&mut tracks, &mut given, "--support-from")?;
                if track.kind != Kind::Tree {
                    return Err(ArgError::WrongTrack {
                        flag: "--support-from",
                        track: track.kind.flag(),
                    });
                }
                track.support_from = Some(key);
            }
            "--support-style" => {
                let text = value("--support-style")?;
                let style = match text.as_str() {
                    "none" => TreeSupport::None,
                    "symbols" => TreeSupport::Symbols,
                    "labels" => TreeSupport::Labels,
                    "both" => TreeSupport::Both,
                    _ => {
                        return Err(ArgError::BadValue {
                            flag: "--support-style",
                            given: text.clone(),
                            expected: "none, symbols, labels or both",
                        })
                    }
                };
                let track = once(&mut tracks, &mut given, "--support-style")?;
                if !track.kind.takes_tree_marks() {
                    return Err(ArgError::WrongTrack {
                        flag: "--support-style",
                        track: track.kind.flag(),
                    });
                }
                track.support_style = Some(style);
            }
            "--highlight" => {
                let named = value("--highlight")?.clone();
                // A place where no tree is there to take clades is a stretch
                // to shade, which is what other tools mean by highlighting.
                // Read whole, before the commas that list clades are split,
                // since a place is written with commas in its numbers.
                let a_place = Region::parse(&named).is_ok() || one_position(&named).is_some();
                if a_place && !tracks.last().is_some_and(|t| t.kind.takes_tree_marks()) {
                    return Err(ArgError::HighlightIsShade { given: named });
                }
                let track = last(&mut tracks, "--highlight")?;
                if !track.kind.takes_tree_marks() {
                    return Err(ArgError::WrongTrack {
                        flag: "--highlight",
                        track: track.kind.flag(),
                    });
                }
                track.highlight.extend(
                    named
                        .split(',')
                        .map(str::trim)
                        .filter(|part| !part.is_empty())
                        .map(str::to_string),
                );
            }
            "--mutations" => {
                let key = value("--mutations")?.clone();
                let track = once(&mut tracks, &mut given, "--mutations")?;
                if !track.kind.takes_tree_marks() {
                    return Err(ArgError::WrongTrack {
                        flag: "--mutations",
                        track: track.kind.flag(),
                    });
                }
                track.mutations = Some(key);
            }
            "--carrying" => {
                let spelling = value("--carrying")?.clone();
                let track = once(&mut tracks, &mut given, "--carrying")?;
                if !track.kind.takes_tree_marks() {
                    return Err(ArgError::WrongTrack {
                        flag: "--carrying",
                        track: track.kind.flag(),
                    });
                }
                track.carrying = Some(spelling);
            }
            "--shape" => {
                let text = value("--shape")?;
                let cladogram = match text.as_str() {
                    "phylogram" => false,
                    "cladogram" => true,
                    // One letter from --shade, and a place is what that takes.
                    _ if Region::parse(text).is_ok() || one_position(text).is_some() => {
                        return Err(ArgError::BadValue {
                            flag: "--shape",
                            given: text.clone(),
                            expected: "phylogram or cladogram, for a tree; a stretch shaded \
                                       across every track is --shade and the place",
                        })
                    }
                    _ => {
                        return Err(ArgError::BadValue {
                            flag: "--shape",
                            given: text.clone(),
                            expected: "phylogram or cladogram",
                        })
                    }
                };
                let track = once(&mut tracks, &mut given, "--shape")?;
                if !track.kind.takes_tree_marks() {
                    return Err(ArgError::WrongTrack {
                        flag: "--shape",
                        track: track.kind.flag(),
                    });
                }
                track.cladogram = cladogram;
            }
            "--no-scale-bar" => {
                let track = last(&mut tracks, "--no-scale-bar")?;
                if !track.kind.takes_tree_marks() {
                    return Err(ArgError::WrongTrack {
                        flag: "--no-scale-bar",
                        track: track.kind.flag(),
                    });
                }
                track.no_scale_bar = true;
            }
            "--focus" => {
                let text = value("--focus")?;
                let names: Vec<String> = text
                    .split(',')
                    .map(str::trim)
                    .filter(|name| !name.is_empty())
                    .map(str::to_string)
                    .collect();
                if names.is_empty() || names.len() > 2 {
                    return Err(ArgError::BadValue {
                        flag: "--focus",
                        given: text.clone(),
                        expected: "a clade name, a tip name, or two tip names separated by a comma",
                    });
                }
                let track = once(&mut tracks, &mut given, "--focus")?;
                if !track.kind.takes_focus() {
                    return Err(ArgError::WrongTrack {
                        flag: "--focus",
                        track: track.kind.flag(),
                    });
                }
                track.focus = Some(names);
            }
            "--compare-to" => {
                let name = value("--compare-to")?.clone();
                let track = once(&mut tracks, &mut given, "--compare-to")?;
                if !track.kind.takes_compare_to() {
                    return Err(ArgError::WrongTrack {
                        flag: "--compare-to",
                        track: track.kind.flag(),
                    });
                }
                track.compare_to = Some(name);
            }
            "--no-counts" => {
                let track = last(&mut tracks, "--no-counts")?;
                if !track.kind.takes_no_counts() {
                    return Err(ArgError::WrongTrack {
                        flag: "--no-counts",
                        track: track.kind.flag(),
                    });
                }
                track.no_counts = true;
            }
            "--min-reads" => {
                let text = value("--min-reads")?;
                let reads = text.parse::<u32>().map_err(|_| ArgError::BadValue {
                    flag: "--min-reads",
                    given: text.clone(),
                    expected: "a number of reads",
                })?;
                let track = once(&mut tracks, &mut given, "--min-reads")?;
                if !track.kind.takes_min_reads() {
                    return Err(ArgError::WrongTrack {
                        flag: "--min-reads",
                        track: track.kind.flag(),
                    });
                }
                track.min_reads = Some(reads);
            }
            "--fade-by-mapq" => {
                // One track, so no predicate: the flags several kinds share
                // have one, and the flags one kind has compare inline, the way
                // `--ploidy` and `--identity` do.
                let track = last(&mut tracks, "--fade-by-mapq")?;
                if track.kind != Kind::Pileup {
                    return Err(ArgError::WrongTrack {
                        flag: "--fade-by-mapq",
                        track: track.kind.flag(),
                    });
                }
                track.fade_by_mapq = true;
            }
            "--relative" => {
                let track = last(&mut tracks, "--relative")?;
                if track.kind != Kind::Heatmap {
                    return Err(ArgError::WrongTrack {
                        flag: "--relative",
                        track: track.kind.flag(),
                    });
                }
                track.relative = true;
            }
            "--row-height" => {
                let text = value("--row-height")?;
                let px = text
                    .parse::<f64>()
                    .ok()
                    // Refused rather than clamped, and refused at both ends.
                    // Every builder behind this flag ends in `height.max(n)`,
                    // and `f64::max` lets an infinity through and answers with
                    // the floor for a NaN. An infinite row height draws a
                    // figure whose clip is one pixel tall and whose rows are
                    // empty groups, and a NaN is indistinguishable from asking
                    // for the minimum. Both exit nought, which is the worst
                    // way for either to end.
                    .filter(|px| px.is_finite() && *px > 0.0)
                    .ok_or_else(|| ArgError::BadValue {
                        flag: "--row-height",
                        given: text.clone(),
                        expected: "a number of pixels above nought, as in 20",
                    })?;
                let track = once(&mut tracks, &mut given, "--row-height")?;
                if !track.kind.takes_row_height() {
                    return Err(ArgError::WrongTrack {
                        flag: "--row-height",
                        track: track.kind.flag(),
                    });
                }
                track.row_height = Some(px);
            }
            "--height" => {
                let text = value("--height")?;
                let px = text
                    .parse::<f64>()
                    .ok()
                    // Refused at both ends, as `--row-height` is. `NaN`
                    // parses, and a track given it collapsed to its floor or
                    // to nothing and the figure exited nought without it; an
                    // infinity asks for a band no renderer can lay out, and
                    // nought or less draws nothing.
                    .filter(|px| px.is_finite() && *px > 0.0)
                    .ok_or_else(|| ArgError::BadValue {
                        flag: "--height",
                        given: text.clone(),
                        expected: "a number of pixels above nought, as in 80",
                    })?;
                let track = once(&mut tracks, &mut given, "--height")?;
                if !track.kind.takes_height() {
                    return Err(ArgError::WrongTrack {
                        flag: "--height",
                        track: track.kind.flag(),
                    });
                }
                track.height = Some(px);
            }
            "--aggregate" => {
                let text = value("--aggregate")?;
                let how = match text.as_str() {
                    "max" => Aggregate::Max,
                    "mean" => Aggregate::Mean,
                    "min" => Aggregate::Min,
                    _ => {
                        return Err(ArgError::BadValue {
                            flag: "--aggregate",
                            given: text.clone(),
                            expected: "max, mean or min",
                        })
                    }
                };
                let track = once(&mut tracks, &mut given, "--aggregate")?;
                if !track.kind.takes_aggregate() {
                    return Err(ArgError::WrongTrack {
                        flag: "--aggregate",
                        track: track.kind.flag(),
                    });
                }
                track.aggregate = Some(how);
            }
            "--style" => {
                let text = value("--style")?;
                let style = match Style::ALL.iter().find(|(_, word)| *word == text) {
                    Some((style, _)) => *style,
                    None => {
                        return Err(ArgError::BadValue {
                            flag: "--style",
                            given: text.clone(),
                            expected: "area, line, bars, steps, lollipop, point, count, tick, \
                                       differences, all, stacked, triangle or arcs",
                        })
                    }
                };
                let track = once(&mut tracks, &mut given, "--style")?;
                // A track with no styles at all is the wrong track for the
                // flag rather than a track given the wrong word, and saying so
                // needs a different error. It used to fall through to the one
                // below and print `--style does not take "bars", only nothing:
                // this track has no style`, which is not a sentence.
                if !matches!(
                    track.kind,
                    Kind::Coverage
                        | Kind::Windows
                        | Kind::Variants
                        | Kind::Msa
                        | Kind::Frequencies
                        | Kind::Pairs
                ) {
                    return Err(ArgError::WrongTrack {
                        flag: "--style",
                        track: track.kind.flag(),
                    });
                }
                // The tracks that take a style do not take the same words.
                let fits = match track.kind {
                    Kind::Coverage => style.coverage().is_some(),
                    Kind::Windows => style.window().is_some(),
                    Kind::Variants => style.variant().is_some(),
                    Kind::Msa => style.msa().is_some(),
                    Kind::Frequencies => style.frequencies().is_some(),
                    Kind::Pairs => style.pairs().is_some(),
                    _ => unreachable!("every styled track is named above"),
                };
                if !fits {
                    return Err(ArgError::BadValue {
                        flag: "--style",
                        given: text.clone(),
                        expected: match track.kind {
                            Kind::Coverage => "area, line or bars for a coverage track",
                            Kind::Windows => "steps or line for a window track",
                            Kind::Variants => "lollipop, point, count or tick for a variant track",
                            Kind::Msa => "differences or all for an alignment track",
                            Kind::Frequencies => "stacked or line for a frequencies track",
                            Kind::Pairs => "triangle or arcs for a pairs track",
                            _ => unreachable!("every styled track is named above"),
                        },
                    });
                }
                track.style = Some(style);
            }
            "--log" => {
                let track = last(&mut tracks, "--log")?;
                if !track.kind.takes_log() {
                    return Err(ArgError::WrongTrack {
                        flag: "--log",
                        track: track.kind.flag(),
                    });
                }
                track.log = true;
            }
            "--color" => {
                let text = value("--color")?.clone();
                // The colour goes into an SVG attribute as it was written, so a
                // value carrying a quote or an angle bracket would end the
                // attribute early and leave a document that will not parse. No
                // spelling of a paint value needs one of these characters.
                if text.contains(['"', '\'', '<', '>', '&']) {
                    return Err(ArgError::BadValue {
                        flag: "--color",
                        given: text,
                        expected: "a colour, as in '#d55e00'",
                    });
                }
                // Nor an equals sign, which is `--colors` with its last
                // letter lost: taken as a paint, `country=Peru:#e7298a` was
                // written into the fill as it stood, which is no colour.
                if text.contains('=') {
                    return Err(ArgError::BadValue {
                        flag: "--color",
                        given: text,
                        expected: "one colour for the whole track, as in '#d55e00'; the \
                                   values of a --traits column take theirs from --colors",
                    });
                }
                // And it is a colour, in a spelling a browser paints and the
                // PDF reads: `#d55e0`, a digit short, was written into the
                // fill as it stood, and the SVG drew the track black with
                // nothing said, where the PDF said it could not read it.
                if crate::pdf::color::parse(&text).is_none() {
                    return Err(ArgError::BadValue {
                        flag: "--color",
                        given: text,
                        expected: "a colour, as '#d55e00', a CSS name such as DarkRed, \
                                   or rgb(213,94,0)",
                    });
                }
                let track = once(&mut tracks, &mut given, "--color")?;
                // Calls take one colour in place of a colour each consequence,
                // and keep each consequence's shape: a figure whose calls had
                // to be dark red had no way to say so, and the one hint it got
                // moved the colour onto the genes.
                if !matches!(
                    track.kind,
                    Kind::Coverage
                        | Kind::Features
                        | Kind::Variants
                        | Kind::Junctions
                        | Kind::Phylodynamics
                        | Kind::Squiggle
                        | Kind::Pairs
                        | Kind::Recombination
                        | Kind::Codons
                ) {
                    return Err(ArgError::WrongTrack {
                        flag: "--color",
                        track: track.kind.flag(),
                    });
                }
                track.color = Some(text);
            }
            "--genetic-code" => {
                let text = value("--genetic-code")?;
                // Checked against the tables there are, before the track is
                // looked at: a number NCBI retired, as 7, would translate with
                // whatever a fallback chose and nothing on the figure would
                // say so.
                let table = text
                    .trim()
                    .parse::<u8>()
                    .ok()
                    .filter(|table| crate::track::codon::ncbi_table(*table).is_some())
                    .ok_or_else(|| ArgError::BadValue {
                        flag: "--genetic-code",
                        given: text.clone(),
                        expected: "a translation table NCBI lists, 1 to 6, 9 to 16 or 21 to \
                                   33, as 2 for vertebrate mitochondria",
                    })?;
                let track = once(&mut tracks, &mut given, "--genetic-code")?;
                if track.kind != Kind::Codons {
                    return Err(ArgError::WrongTrack {
                        flag: "--genetic-code",
                        track: track.kind.flag(),
                    });
                }
                track.genetic_code = Some(table);
            }
            "--resolution" => {
                let text = value("--resolution")?;
                // A .hic writes its resolutions as 32-bit integers, so one
                // past that is none it can hold, and is refused with the
                // value rather than later as missing from the file.
                let size = text
                    .trim()
                    .replace(',', "")
                    .parse::<u32>()
                    .ok()
                    .filter(|size| *size > 0 && i32::try_from(*size).is_ok())
                    .ok_or_else(|| ArgError::BadValue {
                        flag: "--resolution",
                        given: text.clone(),
                        expected: "a size of bin in bases that the .hic holds, as 10000",
                    })?;
                let track = once(&mut tracks, &mut given, "--resolution")?;
                if track.kind != Kind::Pairs {
                    return Err(ArgError::WrongTrack {
                        flag: "--resolution",
                        track: track.kind.flag(),
                    });
                }
                track.resolution = Some(size);
            }
            flag @ ("--against" | "--with-tree" | "--links" | "--with-sequence" | "--ld"
            | "--with-moves") => {
                // One arm for every second path, because the mechanism is one
                // mechanism; only the spelling changes, and the spelling is
                // what says which file it is.
                let flag: &'static str = match flag {
                    "--with-tree" => "--with-tree",
                    "--links" => "--links",
                    "--with-sequence" => "--with-sequence",
                    "--ld" => "--ld",
                    "--with-moves" => "--with-moves",
                    _ => "--against",
                };
                let word = value(flag)?;
                // Checked before the track is borrowed, and against both
                // fields: a pipe can be read once, and it is now possible for
                // one track to ask for it twice by itself.
                let stdin = word == "-";
                if stdin && stdin_taken(&tracks) {
                    return Err(ArgError::StdinTwice);
                }
                let source = if stdin {
                    Source::Stdin
                } else {
                    Source::Path(PathBuf::from(word))
                };
                let track = once(&mut tracks, &mut given, flag)?;
                if track.kind.second_flag() != Some(flag)
                    && track.kind.optional_second() != Some(flag)
                {
                    return Err(ArgError::WrongTrack {
                        flag,
                        track: track.kind.flag(),
                    });
                }
                track.second = Some(source);
            }
            flag @ ("--modification" | "--context" | "--analysis" | "--read") => {
                let flag: &'static str = match flag {
                    "--context" => "--context",
                    "--analysis" => "--analysis",
                    "--read" => "--read",
                    _ => "--modification",
                };
                let chosen = value(flag)?.clone();
                let track = once(&mut tracks, &mut given, flag)?;
                if track.kind.selector() != Some(flag) {
                    return Err(ArgError::WrongTrack {
                        flag,
                        track: track.kind.flag(),
                    });
                }
                track.selects = Some(chosen);
            }
            "--identity" => {
                let text = value("--identity")?;
                let unit = Identity::parse(text).ok_or_else(|| ArgError::BadValue {
                    flag: "--identity",
                    given: text.clone(),
                    expected: "percent or fraction",
                })?;
                let track = once(&mut tracks, &mut given, "--identity")?;
                if track.kind != Kind::Loci {
                    return Err(ArgError::WrongTrack {
                        flag: "--identity",
                        track: track.kind.flag(),
                    });
                }
                track.identity = Some(unit);
            }
            "--format" => {
                let text = value("--format")?;
                let format = Format::parse(text).ok_or_else(|| ArgError::BadValue {
                    flag: "--format",
                    given: text.clone(),
                    expected: "bedgraph, depth, values, bed or gff3",
                })?;
                let track = once(&mut tracks, &mut given, "--format")?;
                // Three tracks read more than one format, and not the same
                // ones: a signal is one of three shapes and an interval file is
                // BED or GFF3. A signal word after an interval track goes
                // nowhere as surely as any word after a variant track does,
                // since the guess between BED and GFF3 runs as though it had
                // not been written.
                let fits = match track.kind {
                    Kind::Coverage => {
                        matches!(format, Format::BedGraph | Format::Depth | Format::Values)
                    }
                    Kind::Features | Kind::Loci => matches!(format, Format::Bed | Format::Gff3),
                    _ => {
                        return Err(ArgError::WrongTrack {
                            flag: "--format",
                            track: track.kind.flag(),
                        })
                    }
                };
                if !fits {
                    return Err(ArgError::BadValue {
                        flag: "--format",
                        given: text.clone(),
                        expected: match track.kind {
                            Kind::Coverage => "bedgraph, depth or values for a coverage track",
                            Kind::Features => "bed or gff3 for a feature track",
                            _ => "bed or gff3 for a locus track",
                        },
                    });
                }
                track.format = Some(format);
            }
            "--rename" => {
                let text = value("--rename")?;
                for pair in text.split(',').filter(|pair| !pair.trim().is_empty()) {
                    let Some((from, to)) = pair
                        .split_once('=')
                        .map(|(from, to)| (from.trim(), to.trim()))
                        .filter(|(from, to)| !from.is_empty() && !to.is_empty())
                    else {
                        return Err(ArgError::BadValue {
                            flag: "--rename",
                            given: text.clone(),
                            expected: "FROM=TO, as 1=NC_000962.3, or several joined by commas",
                        });
                    };
                    // The same pair twice says one thing twice; one name made two
                    // is a choice nobody made, and drew whichever came last.
                    match renames.iter().find(|(known, _)| known == from) {
                        Some((_, first)) if first != to => {
                            return Err(ArgError::RenamedTwice {
                                from: from.to_string(),
                                first: first.clone(),
                                second: to.to_string(),
                            })
                        }
                        Some(_) => {}
                        None => renames.push((from.to_string(), to.to_string())),
                    }
                }
            }
            "--colors" => {
                let text = value("--colors")?;
                let bad = || ArgError::BadValue {
                    flag: "--colors",
                    given: text.clone(),
                    expected: "COLUMN=VALUE:#rrggbb, as in country=Peru:#e7298a, several \
                               values joined by commas; one colour for a whole track is --color",
                };
                // The column at the first equals sign and each colour at the
                // last colon of its pair, so a value may hold either.
                let (column, pairs) = text
                    .split_once('=')
                    .map(|(column, pairs)| (column.trim(), pairs))
                    .filter(|(column, _)| !column.is_empty())
                    .ok_or_else(bad)?;
                let mut written: Vec<(String, String)> = Vec::new();
                // A piece with no colon is the start of a value that holds a
                // comma, and the piece after it is the rest of that value:
                // `country=Korea, Rep.:#aa0000` is one value. Split at every
                // comma, a value such as `Korea, Rep.` could not be given a
                // colour, and was refused as if the flag had been written
                // wrong. A piece with a colon is a pair, so a colour written
                // wrong is still refused here as one.
                let mut begun: Option<String> = None;
                for piece in pairs.split(',') {
                    let pair = match begun.take() {
                        Some(start) => format!("{start},{piece}"),
                        None if piece.trim().is_empty() => continue,
                        None => piece.to_string(),
                    };
                    if !pair.contains(':') {
                        begun = Some(pair);
                        continue;
                    }
                    // As `#rrggbb` and no other spelling, as --background
                    // takes it: the pairs are split at commas, which would
                    // cut `rgb(27,158,119)` in three. In small letters, since
                    // two values are found to share a colour by comparing
                    // the colours as written, and `#1B9E77` beside the
                    // palette's `#1b9e77` would be two.
                    let (level, color) = pair
                        .rsplit_once(':')
                        .map(|(level, color)| (level.trim(), color.trim()))
                        .filter(|(level, color)| !level.is_empty() && is_hex_color(color))
                        .ok_or_else(bad)?;
                    written.push((level.to_string(), color.to_ascii_lowercase()));
                }
                // A value and no colour after it.
                if written.is_empty() || begun.is_some() {
                    return Err(bad());
                }
                let at = match colors.iter().position(|(known, _)| known == column) {
                    Some(at) => at,
                    None => {
                        colors.push((column.to_string(), Vec::new()));
                        colors.len() - 1
                    }
                };
                let held = &mut colors[at].1;
                // The same colour twice says one thing twice; two colours for
                // one value is a choice nobody made, and drew whichever came
                // last.
                for (level, color) in written {
                    match held.iter().find(|(known, _)| *known == level) {
                        Some((_, first)) if *first != color => {
                            return Err(ArgError::ColoredTwice {
                                column: column.to_string(),
                                value: level,
                                first: first.clone(),
                                second: color,
                            })
                        }
                        Some(_) => {}
                        None => held.push((level, color)),
                    }
                }
            }
            "--title" => {
                figure_once(&mut given, "--title")?;
                title = Some(value("--title")?.clone());
            }
            "--width" => {
                figure_once(&mut given, "--width")?;
                let text = value("--width")?;
                let px = text.parse::<f64>().map_err(|_| ArgError::BadValue {
                    flag: "--width",
                    given: text.clone(),
                    expected: "a number of pixels",
                })?;
                // A width becomes one column of pixels per band, so a figure
                // wider than any screen or page asks for an allocation that
                // fails rather than a figure. One at or under nought is no
                // width at all, and was drawn at the narrowest a figure can
                // be with nothing said. A small one is raised to that further
                // down, which says so.
                if !px.is_finite() || px <= 0.0 || px > MAX_WIDTH {
                    return Err(ArgError::BadValue {
                        flag: "--width",
                        given: text.clone(),
                        expected: "a number of pixels above nought, at most 100000",
                    });
                }
                width = Some(px);
            }
            "--theme" => {
                figure_once(&mut given, "--theme")?;
                let text = value("--theme")?;
                theme = match text.as_str() {
                    "light" => Palette::Light,
                    "dark" => Palette::Dark,
                    _ => {
                        return Err(ArgError::BadValue {
                            flag: "--theme",
                            given: text.clone(),
                            expected: "light or dark",
                        })
                    }
                };
            }
            "--background" => {
                figure_once(&mut given, "--background")?;
                let text = value("--background")?;
                // As `#rrggbb` and no other spelling, since the shades a
                // figure mixes from its ground, as the pill behind the locus,
                // are worked out from those six digits and would stay mixed
                // from the theme's own under any other.
                if !is_hex_color(text) {
                    return Err(ArgError::BadValue {
                        flag: "--background",
                        given: text.clone(),
                        expected: "a colour as #rrggbb, as in '#fbfaff'",
                    });
                }
                background = Some(text.clone());
            }
            "--no-axis" => axis = false,
            "--no-region-label" => region_label = false,
            "--no-legend" => legend = false,
            "--same-scale" => same_scale = true,
            "--panel-columns" => {
                figure_once(&mut given, "--panel-columns")?;
                let text = value("--panel-columns")?;
                // A whole number of columns, and a sheet a hundred panels
                // across is already a strip no page holds.
                panel_columns = Some(
                    text.parse::<usize>()
                        .ok()
                        .filter(|columns| (1..=100).contains(columns))
                        .ok_or_else(|| ArgError::BadValue {
                            flag: "--panel-columns",
                            given: text.clone(),
                            expected: "a whole number of columns from 1 to 100, as 2 for two \
                                       places side by side",
                        })?,
                );
            }
            "--circular" => circular = true,
            "--shade" => {
                // Taken as the next word whatever it is, as every value is,
                // so a shade written before the place is never the place.
                let text = value("--shade")?;
                shades.push(shading(text)?);
            }
            flag @ ("-o" | "--output") => {
                figure_once(&mut given, "-o")?;
                // Named as it was written, for a refusal to say back.
                let flag = if flag == "-o" { "-o" } else { "--output" };
                let path = PathBuf::from(value(flag)?);
                // An empty name, as `-o ''` or `-o=` writes, was found out once
                // the figure was drawn, by the system: `karyon: : No such file
                // or directory`.
                if path.as_os_str().is_empty() {
                    return Err(ArgError::BadValue {
                        flag,
                        given: String::new(),
                        expected: "the name of a file to write, as fig.svg or fig.pdf",
                    });
                }
                if let Some(format) = named_format(&path) {
                    return Err(ArgError::NotSvg {
                        path: path.display().to_string(),
                        format,
                    });
                }
                output = Some(path);
            }
            flag if flag.starts_with('-') && flag != "-" => {
                return Err(ArgError::UnknownFlag(flag.to_string()))
            }
            word => {
                // An index draws nothing, and is read from beside its file.
                if let Some(file) = indexed_by(word) {
                    return Err(ArgError::IndexNamed {
                        index: word.to_string(),
                        file,
                    });
                }
                // A file named on its own is a track of the kind its name says,
                // and the options after it describe it as they would after its
                // flag.
                if let Some(kind) = Kind::for_file(word) {
                    let mut track = TrackSpec::new(kind, Some(Source::Path(PathBuf::from(word))));
                    track.guessed = true;
                    tracks.push(track);
                    continue;
                }
                // Standard input has no name to go by, so it takes its flag.
                if word == "-" || looks_like_a_file(word) {
                    return Err(ArgError::Unplaced(word.to_string()));
                }
                // A place after the first is a panel of its own.
                let first = region.is_none() && named.is_none();
                let parsed = match Region::parse(word) {
                    Ok(parsed) => parsed,
                    // A word with coordinates in it is a locus written wrong,
                    // and says so. Any other word names a place: a gene, or a
                    // sequence drawn whole, found once the files are read.
                    // One position, `chr1:18,350`, is a place too until then:
                    // a sequence may be called so, as GRCh38's HLA contigs
                    // are, `HLA-A*01:01:01:01`, and it is answered as one
                    // position only where no file names it.
                    Err(error) => {
                        if written_as_a_locus(word) && one_position(word).is_none() {
                            return Err(ArgError::BadRegion(error));
                        }
                        if first {
                            named = Some(word.to_string());
                        } else {
                            more.push(Place::Named(word.to_string()));
                        }
                        continue;
                    }
                };
                let locus = word;
                // A track that keeps one value per base of the window sizes its
                // buffer from the span, so a span past every sequence anyone
                // has is an allocation that fails rather than a figure.
                if parsed.len() > MAX_SPAN {
                    return Err(ArgError::HugeRegion {
                        given: locus.to_string(),
                        span: parsed.len(),
                    });
                }
                if first {
                    region = Some(parsed);
                } else {
                    more.push(Place::Locus(parsed));
                }
            }
        }
    }

    // A circle first, since `--circular` may be the last word on the line
    // and every refusal after this one is about a figure along a sequence.
    if circular {
        circled(&tracks, region.as_ref(), named.as_ref(), &more, &shades)?;
    }

    // Late, because the flag that fills it comes after the track flag and may
    // be anywhere before the next one.
    for spec in &tracks {
        if let Some(flag) = spec.kind.second_flag() {
            if spec.second.is_none() {
                return Err(ArgError::MissingSecond {
                    flag,
                    track: spec.kind.flag(),
                });
            }
        }
        // Late for the same reason: `--mutations` may be written after the
        // `--carrying` that needs it.
        if spec.carrying.is_some() && spec.mutations.is_none() {
            return Err(ArgError::MissingMutations);
        }
        if spec.mutations.is_some() && spec.carrying.is_none() {
            return Err(ArgError::MissingCarrying);
        }
        // Late for the same reason: `--columns` may be written before the
        // `--traits` it picks from, and both orders describe one track.
        if spec.columns.is_some() && spec.traits.is_none() {
            return Err(ArgError::Unsourced {
                track: spec.kind.flag(),
            });
        }
        // Late for the same reason: `--center` and `--relative` may follow
        // the `--max` they make wrong. A heatmap read either side of a centre
        // ends its gain at the top, and a top at or under the centre is no
        // gain at all.
        if let (Kind::Heatmap, Some(max)) = (spec.kind, spec.max) {
            if let Some(center) = spec.center.or(spec.relative.then_some(1.0)) {
                if max <= center {
                    return Err(ArgError::BadValue {
                        flag: "--max",
                        given: max.to_string(),
                        expected: "a number above the centre the heatmap is read either \
                                   side of: above 1 with --relative",
                    });
                }
            }
        }
    }
    // Late, as the places may follow it. Columns of one panel would be a
    // figure drawn as though the option were not there. A line of a genome
    // drawn whole, or of a tree, names no place, and was told it named one.
    if panel_columns.is_some() && more.is_empty() {
        return Err(if region.is_none() && named.is_none() {
            ArgError::ColumnsWithoutPlace
        } else {
            ArgError::ColumnsOfOnePlace
        });
    }
    // Late, as a figure option may sit before the track and the sheet it
    // paints. Whether the sheets hold the column is for when they are read.
    if !colors.is_empty() && tracks.iter().all(|track| track.traits.is_none()) {
        return Err(ArgError::ColorsWithoutTraits);
    }

    // A stack that no track is drawn in a window for needs none, and one that
    // holds a single track that is drawn in one needs it: a tree beside a
    // coverage track is still measured against the coverage's window. A place
    // named by a word is a window too, found once the files are read.
    // A scan, a signal, windows, a segment table or a heatmap's table of
    // windows read on their own are a place too: every sequence they name.
    let genome_wide = !tracks.is_empty() && tracks.iter().all(TrackSpec::genome_wide);
    // A figure made of phylogenies and panels of variable sites is drawn over
    // no place, so a ruler in it measures nothing, and several places would
    // draw the same tree once each: `S01:1-10 S02:1-10 tree.nwk` drew the
    // whole tree twice, in panels with no names. One place is let go, as it
    // always was, and said once the figure is drawn.
    let unplaced = tracks.iter().any(|track| track.kind.takes_no_place())
        && tracks
            .iter()
            .all(|track| track.kind.takes_no_place() || track.kind == Kind::Axis);
    if unplaced && tracks.iter().any(|track| track.kind == Kind::Axis) {
        return Err(ArgError::RulerOverNothing);
    }
    if unplaced && !more.is_empty() {
        return Err(ArgError::PlacesOverNothing(more.len() + 1));
    }
    // A locus and nothing to draw over it drew a bare ruler, and with
    // --no-axis an empty image, at exit 0. A place named by a word is looked
    // up in the files, and with none is refused there, as a gene no file
    // names or as a file whose name says nothing, which is the likelier.
    let worded = named.is_some() || more.iter().any(|place| matches!(place, Place::Named(_)));
    if tracks.is_empty() && !worded {
        if let Some(place) = &region {
            return Err(ArgError::NothingToDraw(place.to_string()));
        }
    }
    // The ruler counts the columns, the times, the sites or the samples of a
    // track that is its own place, where --axis sits, as it does when the
    // place is written: `--msa aln.fasta --axis` was refused for want of a
    // place that `aln:1-300 --axis --msa aln.fasta` drew without asking for.
    let own = tracks.iter().any(|track| track.kind.own_place());
    if region.is_none()
        && named.is_none()
        && !genome_wide
        && (tracks.is_empty()
            || tracks.iter().any(|track| match track.kind {
                Kind::Axis => !own,
                kind => kind.needs_region(),
            }))
    {
        return Err(placeless(&tracks));
    }
    Ok(Request::Draw(Box::new(Invocation {
        region,
        tracks,
        title,
        width,
        theme,
        background,
        axis,
        region_label,
        output,
        named,
        legend,
        renames,
        more,
        same_scale,
        panel_columns,
        colors,
        shades,
        circular,
    })))
}

/// What `karyon completions` asks for: one shell, and nothing after it.
fn completions(words: &[String]) -> Result<Request, ArgError> {
    let Some(word) = words.first() else {
        return Err(ArgError::NoShell(None));
    };
    let Some((shell, _)) = Shell::ALL.iter().find(|(_, name)| name == word) else {
        return Err(ArgError::NoShell(Some(word.clone())));
    };
    match words.get(1) {
        Some(more) => Err(ArgError::AfterCommand {
            command: "completions",
            word: more.clone(),
        }),
        None => Ok(Request::Completions(*shell)),
    }
}

/// Why a command line asking for a circle cannot have one, where it cannot.
///
/// In the order a reader would fix them: a track with no ring, then an option
/// a ring would ignore, then the place, which must be one whole sequence. An
/// option a ring cannot honour is refused rather than passed over, as every
/// option the track it follows has no use for is: `--log` accepted and drawn
/// without would be a figure that is not the one asked for and does not look
/// wrong.
fn circled(
    tracks: &[TrackSpec],
    region: Option<&Region>,
    named: Option<&String>,
    more: &[Place],
    shades: &[Shading],
) -> Result<(), ArgError> {
    for spec in tracks {
        if !spec.kind.ring() {
            return Err(ArgError::NotOnACircle {
                track: spec.kind,
                file: spec.source.as_ref().map(|source| match source {
                    Source::Path(path) => path.display().to_string(),
                    Source::Stdin => "-".to_string(),
                }),
            });
        }
    }
    for spec in tracks {
        if let Some(flag) = spec.ignored_on_a_ring() {
            return Err(ArgError::OptionOnARing {
                flag,
                track: Some(spec.kind.flag()),
            });
        }
    }
    if !shades.is_empty() {
        return Err(ArgError::OptionOnARing {
            flag: "--shade",
            track: None,
        });
    }
    if !more.is_empty() {
        return Err(ArgError::CircleOfSeveral);
    }
    match (region, named) {
        (Some(region), _) if region.start() > 0 => Err(ArgError::CircleOfPart(region.clone())),
        (None, None) => Err(ArgError::CircleWithoutPlace),
        _ => Ok(()),
    }
}

/// Why a figure that names no place needs one, said of the file that needs
/// it where one does.
///
/// A BAM first, whose depth across a genome is every read it holds. Then a
/// codon ruler, which wants a gene and not merely a place. Then a
/// bigWig on a track that draws one over a place, since a file that names its
/// own sequences needing one is worth saying in so many words. Then a track
/// drawn over a place beside tracks that alone would be drawn across the
/// genome, named, since that line is right but for it, and where it is of a
/// kind drawn across a genome itself, with the option that keeps it over a
/// place. Then the first file of a kind drawn over a place, with the line that
/// draws it. Otherwise, what the first argument is.
fn placeless(tracks: &[TrackSpec]) -> ArgError {
    let file = |track: &TrackSpec| match &track.source {
        Some(Source::Path(path)) => Some(path.display().to_string()),
        Some(Source::Stdin) => Some("-".to_string()),
        None => None,
    };
    if let Some(file) = tracks
        .iter()
        .filter(|track| track.reads_alignments())
        .find_map(file)
    {
        return ArgError::GenomeWideReads { file };
    }
    if tracks.iter().any(|track| track.kind == Kind::Codons) {
        return ArgError::CodonsWithoutPlace;
    }
    if let Some(file) = tracks
        .iter()
        .filter(|track| {
            !track.genome_wide() && named_as(track.source.as_ref(), &[".bw", ".bigwig"])
        })
        .find_map(file)
    {
        return ArgError::PlacelessBigWig { file };
    }
    let spread = tracks.iter().any(TrackSpec::genome_wide);
    match tracks
        .iter()
        .find(|track| track.kind.needs_region() && !track.genome_wide())
    {
        Some(track) if spread => ArgError::NotGenomeWide {
            track: track.kind.flag(),
            file: file(track),
            tied: track.tied(),
        },
        Some(track) if !track.kind.genome_wide() => match file(track) {
            Some(file) => place_first(track, file),
            None => ArgError::NoRegion,
        },
        _ => ArgError::NoRegion,
    }
}

/// What is said of `file`, read by `track`, where the line names no place.
pub(crate) fn place_first(track: &TrackSpec, file: String) -> ArgError {
    ArgError::PlaceFirst {
        flag: (!track.guessed).then(|| track.kind.dashed()),
        file,
        sequence: track.kind == Kind::Sequence,
    }
}

/// What is said of a figure named among the files, its `-o` left out.
///
/// It was answered with the track to read it as, or, not being there yet, as a
/// gene no file names.
pub(crate) fn to_write(file: &str) -> Option<String> {
    let lower = file.to_ascii_lowercase();
    (lower.ends_with(".svg") || lower.ends_with(".pdf"))
        .then(|| format!("{file} is a figure to write: put -o before it, as -o {file}"))
}

/// What is said of a file named on its own whose name is no track's.
pub(crate) fn unplaced(file: &str) -> String {
    to_write(file).unwrap_or_else(|| {
        format!(
            "{file}: its name does not say what it holds; put its track before it, as --matrix \
             {file} or --manhattan {file}, or give it to a track as --traits {file}"
        )
    })
}

/// How a place no file names is written, where it reads as one written some
/// other way: a span with no sequence before it, a span as three words, which
/// come here together or as the first of its numbers, or several places joined
/// by commas. `sequence` is one the
/// files name, for the example.
pub(crate) fn written_as(place: &str, sequence: Option<&str>) -> Option<String> {
    // A short number is a chromosome's name, and is left as one.
    let position = |word: &str| {
        word.chars().filter(char::is_ascii_digit).count() > 3
            && word.chars().all(|c| c.is_ascii_digit() || c == ',')
    };
    let words: Vec<&str> = place.split_whitespace().collect();
    // A span whose sequence was left out, which every file here may be on.
    let ends = |word: &str| word.contains(['k', 'K', 'm', 'M', 'g', 'G']) || position(word);
    if let Some((from, to)) = place.split_once('-') {
        if along(place).flatten().is_some() && ends(from) && ends(to) {
            let sequence = sequence.unwrap_or("chr1");
            return Some(format!(
                "A span comes after the name of its sequence, as {sequence}:{place}."
            ));
        }
    }
    if matches!(words[..], [one] if position(one))
        || matches!(words[..], [_, from, to] if position(from) && position(to))
    {
        let sequence = sequence.unwrap_or("chr1");
        return Some(format!("A span is one word, as {sequence}:1,000-2,000."));
    }
    let names: Vec<&str> = place.split(',').map(str::trim).collect();
    (names.len() > 1 && names.iter().all(|name| !name.is_empty())).then(|| {
        format!(
            "Several places are written with a space between them, as {}.",
            names.join(" ")
        )
    })
}

/// Whether a source is a file whose name ends in one of `endings`, in any
/// case, under any `.gz`.
fn named_as(source: Option<&Source>, endings: &[&str]) -> bool {
    let Some(Source::Path(path)) = source else {
        return false;
    };
    let Some(name) = path.file_name().and_then(|name| name.to_str()) else {
        return false;
    };
    let lower = name.to_ascii_lowercase();
    let lower = lower
        .strip_suffix(".gz")
        .or_else(|| lower.strip_suffix(".bgz"))
        .unwrap_or(&lower);
    endings.iter().any(|ending| lower.ends_with(ending))
}

/// Whether a word is a colour written `#rrggbb`, the one spelling a figure
/// mixes shades from and picks an ink over by.
fn is_hex_color(word: &str) -> bool {
    word.strip_prefix('#')
        .is_some_and(|hex| hex.len() == 6 && hex.bytes().all(|b| b.is_ascii_hexdigit()))
}

/// What a `--shade` value says: a place, as the figure's place is written or
/// as one base, a span with no sequence, or a gene, with `=NAME` after any of
/// them.
///
/// Refused by what it looks like when it is none of those. A file's name is
/// the commonest, since other tools read their regions of interest from a
/// BED, and a file is a track here: a figure option that read one would be a
/// second way into everything [`Invocation::files`] keeps track of. A tree's
/// shape is the next, since `--shade` and `--shape` are one letter apart.
fn shading(text: &str) -> Result<Shading, ArgError> {
    let (place, name) = match text.split_once('=') {
        Some((place, name)) => (place.trim(), Some(name.trim())),
        None => (text.trim(), None),
    };
    let name = name.filter(|name| !name.is_empty()).map(str::to_string);
    // A flag where its value should be is a value left out, as everywhere
    // else a value is missing.
    if place.starts_with('-') && place != "-" {
        return Err(ArgError::MissingValue("--shade"));
    }
    let refused = |expected: &'static str| ArgError::BadValue {
        flag: "--shade",
        given: text.to_string(),
        expected,
    };
    let at = if let Ok(region) = Region::parse(place) {
        ShadePlace::Locus(region)
    } else if let Some((sequence, position)) = one_position(place) {
        // One base, which a figure is not drawn over and a shade marks.
        let region = Region::new(sequence, position - 1, position)
            .map_err(|_| refused("a place, as chr1:1,001-2,000 or a gene"))?;
        ShadePlace::Locus(region)
    } else if written_as_a_locus(place) {
        return Err(refused(
            "a place counted from 1, as chr1:1,001-2,000, whose end is not before its start",
        ));
    } else if let Some(span) = along(place) {
        let (start, end) = span.ok_or_else(|| {
            refused("a span counted from 1, as 120-180, whose end is not before its start")
        })?;
        ShadePlace::Along(start, end)
    } else if matches!(place, "cladogram" | "phylogram") {
        return Err(refused(
            "a place to shade, as chr1:1,001-2,000 or a gene; --shape takes cladogram or \
             phylogram",
        ));
    } else if place == "-" || Kind::for_file(place).is_some() || looks_like_a_file(place) {
        return Err(refused(
            "a place, as chr1:1,001-2,000 or a gene; the intervals of a file are a track, \
             --features FILE",
        ));
    } else if place.is_empty() {
        return Err(refused("a place, as chr1:1,001-2,000 or a gene"));
    } else if let Some(written) = nearly_a_span(place) {
        return Err(refused(written));
    } else {
        ShadePlace::Gene(place.to_string())
    };
    Ok(Shading {
        place: at,
        name,
        given: text.to_string(),
    })
}

/// How a shade that is a span but for how it is written is written: its name
/// after a colon in place of an equals sign, or its two ends joined by a long
/// dash. Looked up as a gene, each was answered with the annotation to
/// add.
fn nearly_a_span(place: &str) -> Option<&'static str> {
    let a_span = |word: &str| {
        Region::parse(word).is_ok() || one_position(word).is_some() || along(word).is_some()
    };
    if place.rsplit_once(':').is_some_and(|(span, _)| a_span(span)) {
        return Some("its name after an equals sign, as chr1:1,001-2,000=peak");
    }
    let dashed = place.replace(['\u{2012}', '\u{2013}', '\u{2014}'], "-");
    (dashed != place && a_span(&dashed))
        .then_some("a span with a hyphen between its ends, as chr1:1,001-2,000")
}

/// A span written with no sequence, as `120-180` or `150`, 1-based and
/// inclusive, as 0-based half-open: `None` for a word that is not written as
/// one, and `Some(None)` for one written as one that counts from nought or
/// ends before it starts.
fn along(word: &str) -> Option<Option<(u64, u64)>> {
    let (start, end) = match word.split_once("..").or_else(|| word.split_once('-')) {
        Some((start, end)) => (position(start)?, position(end)?),
        None => {
            let at = position(word)?;
            (at, at)
        }
    };
    Some((start >= 1 && end >= start).then(|| (start - 1, end)))
}

/// For a word named as an index by its extension, the file it indexes where
/// its name says which: `Some(None)` for an index whose file it does not say,
/// and `None` for a word that is no index.
///
/// The extensions are the six an index beside a genomics file is written
/// with: tabix's `.tbi`, `.csi` for a BAM, a BCF or a bgzipped text file,
/// samtools' `.bai`, `.crai` and `.fai`, and bgzip's `.gzi`. An index named
/// after its whole file, as `calls.vcf.gz.tbi`, names that file; one in place
/// of its file's extension, as `reads.bai`, names it where only one kind of
/// file has that index.
fn indexed_by(word: &str) -> Option<Option<String>> {
    let (stem, extension) = word.rsplit_once('.')?;
    let extension = extension.to_ascii_lowercase();
    if !matches!(
        extension.as_str(),
        "tbi" | "csi" | "bai" | "crai" | "fai" | "gzi"
    ) || stem.is_empty()
        || stem.ends_with('/')
    {
        return None;
    }
    let named = std::path::Path::new(stem)
        .file_name()
        .and_then(|name| name.to_str())
        .is_some_and(|name| name.contains('.'));
    if named {
        return Some(Some(stem.to_string()));
    }
    Some(match extension.as_str() {
        "bai" => Some(format!("{stem}.bam")),
        "crai" => Some(format!("{stem}.cram")),
        _ => None,
    })
}

/// Whether `flag` takes a file, as every track's flag does but `--axis` and
/// `--codons`, as the flags naming a track's second file do, and as `-o`
/// does, the file the figure is written to: `-o --title` wrote the figure to
/// a file called `--title` and said nothing.
///
/// Public for the scripts `karyon completions` writes, which offer the names
/// of files after these flags and after no others.
#[must_use]
pub fn takes_a_file(flag: &str) -> bool {
    file_read_by(flag).is_some() || matches!(flag, "--traits" | "--links" | "-o" | "--output")
}

/// The kind of track whose file `flag` reads: its own, for a track's flag
/// that reads one, and for a track's second file the kind that file is drawn
/// as named on its own. `None` for a flag that takes no file, and for
/// `--traits` and `--links`, whose tables no track draws by their names.
fn file_read_by(flag: &str) -> Option<Kind> {
    if let Some(kind) = Kind::ALL.iter().find(|kind| kind.dashed() == flag) {
        return (!kind.reads_nothing()).then_some(*kind);
    }
    Some(match flag {
        "--with-tree" | "--against" => Kind::Tree,
        "--with-sequence" => Kind::Sequence,
        "--with-moves" => Kind::Pileup,
        "--ld" => Kind::Pairs,
        "--with-recombination" => Kind::Recombination,
        _ => return None,
    })
}

/// Whether a word is a file's name, going by an extension a tool would give
/// one, though not one [`Kind::for_file`] can place.
pub(crate) fn looks_like_a_file(word: &str) -> bool {
    let lower = word.to_ascii_lowercase();
    let lower = lower.strip_suffix(".gz").unwrap_or(&lower);
    matches!(
        lower.rsplit_once('.').map(|(_, extension)| extension),
        Some("tsv" | "txt" | "csv" | "tab" | "table" | "out" | "dat" | "json" | "xls" | "xlsx")
    )
}

/// How far either side of one position the span offered in its place
/// reaches, which is room for a read or two each way at a legible zoom.
const AROUND: u64 = 200;

/// The sequence and position of a locus written as one position,
/// `chr1:18,350`, which is where a reader looking at one variant starts.
pub(crate) fn one_position(word: &str) -> Option<(&str, u64)> {
    let (sequence, at) = word.rsplit_once(':')?;
    let at = position(at).filter(|at| *at > 0)?;
    (!sequence.is_empty()).then_some((sequence, at))
}

/// Whether a word is written the way a locus is, a name and a span, so that
/// failing to read it as one is the error rather than a place to look up. A
/// word whose span is written some other way, `chr1:7610..7630`, may be a
/// name, and is answered as [`ArgError::NotASpan`] once no file has it.
fn written_as_a_locus(word: &str) -> bool {
    word.rsplit_once(':').is_some_and(|(_, span)| {
        let digits = |c: char| c.is_ascii_digit() || matches!(c, ',' | '_' | '-');
        !span.is_empty()
            && (span.chars().all(digits) || span.split('-').all(|end| position(end).is_some()))
    })
}

/// Whether standard input has already been spoken for.
///
/// Both fields, since a track drawn from two files could otherwise ask for the
/// pipe twice and read the same text as each of them.
fn stdin_taken(tracks: &[TrackSpec]) -> bool {
    tracks
        .iter()
        .flat_map(TrackSpec::sources)
        .any(|source| matches!(source, Source::Stdin))
}

/// The format a file name promises when it is one karyon does not write.
///
/// Only names that promise something: a path ending in `.svg` or `.pdf`, with
/// no extension, or with one that names no image format is written as asked.
/// A compressed SVG is on the list, since a reader of `.svgz` expects gzip,
/// and so is a name ending as a compressor ends one, `fig.svg.gz` or
/// `fig.pdf.gz`, which was written as plain SVG under it.
fn named_format(path: &std::path::Path) -> Option<&'static str> {
    const OTHERS: &[(&str, &str)] = &[
        ("gz", "gzip"),
        ("bz2", "bzip2"),
        ("xz", "xz"),
        ("zst", "zstd"),
        ("png", "PNG"),
        ("jpg", "JPEG"),
        ("jpeg", "JPEG"),
        ("gif", "GIF"),
        ("bmp", "BMP"),
        ("tif", "TIFF"),
        ("tiff", "TIFF"),
        ("webp", "WebP"),
        ("avif", "AVIF"),
        ("heic", "HEIC"),
        ("eps", "EPS"),
        ("ps", "PostScript"),
        ("emf", "EMF"),
        ("wmf", "WMF"),
        ("svgz", "compressed SVG"),
    ];
    let extension = path.extension()?.to_str()?.to_ascii_lowercase();
    OTHERS
        .iter()
        .find(|(ending, _)| *ending == extension)
        .map(|(_, format)| *format)
}

/// The track a modifier belongs to, refusing a value it already has.
///
/// For the modifiers that take one value per track. The last one written used
/// to win without a word, which is the worst way a command line can disagree
/// with itself: a `--label` meant for the next track and written before its
/// flag renamed this one, and a second `--height` undid the first. A flag
/// that adds to a list, as `--highlight` does, and one that is only on or off
/// go through [`last`] instead, since saying either twice means the same as
/// saying it once.
fn once<'a>(
    tracks: &'a mut [TrackSpec],
    given: &mut Vec<(Option<usize>, &'static str)>,
    flag: &'static str,
) -> Result<&'a mut TrackSpec, ArgError> {
    let index = tracks
        .len()
        .checked_sub(1)
        .ok_or(ArgError::NoTrackYet(flag))?;
    if given.contains(&(Some(index), flag)) {
        return Err(ArgError::Twice {
            flag,
            track: Some(tracks[index].kind.flag()),
        });
    }
    given.push((Some(index), flag));
    Ok(&mut tracks[index])
}

/// The same for a figure option, which belongs to no track.
fn figure_once(
    given: &mut Vec<(Option<usize>, &'static str)>,
    flag: &'static str,
) -> Result<(), ArgError> {
    if given.contains(&(None, flag)) {
        return Err(ArgError::Twice { flag, track: None });
    }
    given.push((None, flag));
    Ok(())
}

/// The track a modifier belongs to, which is the one before it.
fn last<'a>(
    tracks: &'a mut [TrackSpec],
    flag: &'static str,
) -> Result<&'a mut TrackSpec, ArgError> {
    tracks.last_mut().ok_or(ArgError::NoTrackYet(flag))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn args(line: &str) -> Vec<String> {
        line.split_whitespace().map(String::from).collect()
    }

    fn draw(line: &str) -> Invocation {
        match parse(&args(line)).unwrap() {
            Request::Draw(invocation) => *invocation,
            other => panic!("expected a figure, got {other:?}"),
        }
    }

    /// Every file a command line names is one a caller with no disk has to
    /// hold: a track's own, its second, its sheet and its rates, once each,
    /// and standard input is not a file.
    #[test]
    fn a_command_line_lists_the_files_it_reads() {
        let files = |line: &str| -> Vec<String> {
            draw(line)
                .files()
                .iter()
                .map(|path| path.display().to_string())
                .collect()
        };
        assert_eq!(
            files("--msa aln.fa --with-tree t.nwk --traits s.tsv"),
            ["aln.fa", "t.nwk", "s.tsv"]
        );
        assert_eq!(
            files("1 gwas.assoc --ld lead.ld --with-recombination map.txt"),
            ["gwas.assoc", "lead.ld", "map.txt"]
        );
        assert_eq!(
            files("chr1:1-100 --coverage - --features genes.gff3 --variants genes.gff3"),
            ["genes.gff3"]
        );
    }

    /// The options the new tracks take, each refused by name where it means
    /// nothing, and each value refused where the track cannot use it.
    #[test]
    fn the_new_tracks_take_their_own_options_and_no_others() {
        let refused = |line: &str| parse(&args(line)).unwrap_err().to_string();
        // A table of counts takes its alerts, its floor and its metric.
        let counted =
            draw("--frequencies f.tsv --threshold 0.5 --growth 0.15 --min-total 20 --counts");
        let spec = &counted.tracks[0];
        assert_eq!(spec.threshold, Some(Threshold::At(0.5)));
        assert_eq!(
            (spec.growth, spec.min_total, spec.counts),
            (Some(0.15), Some(20), true)
        );
        assert!(refused("--frequencies f.tsv --threshold 2").contains("at most one"));
        assert!(refused("--frequencies f.tsv --threshold genome-wide").contains("flagged at"));
        assert!(refused("--frequencies f.tsv --growth 0").contains("above nought"));
        assert!(refused("--frequencies f.tsv --min-total 0").contains("1 or more"));
        assert_eq!(
            draw("chr1:1-9 --heatmap d.tsv --center 0").tracks[0].center,
            Some(0.0)
        );
        assert!(refused("chr1:1-9 --heatmap d.tsv --center nan").contains("neither side"));
        for flag in ["--growth 0.1", "--min-total 5", "--counts", "--center 0"] {
            assert!(
                refused(&format!("chr1:1-9 --coverage d.bg {flag}")).contains("coverage track"),
                "{flag}"
            );
        }
        // Their own place: no region needed.
        for flag in [
            "--frequencies",
            "--phylodynamics",
            "--selection",
            "--squiggle",
        ] {
            assert!(draw(&format!("{flag} t.tsv")).region.is_none(), "{flag}");
        }
        // A heatmap's table of windows is drawn across the genome.
        assert!(draw("--heatmap d.tsv").genome_wide());
        // Styles are a track's own words.
        assert_eq!(
            draw("--frequencies f.tsv --style line").tracks[0].style,
            Some(Style::Line)
        );
        assert!(refused("--frequencies f.tsv --style arcs").contains("stacked or line"));
        assert!(refused("chr1:1-9 --pairs p.tsv --style stacked").contains("triangle or arcs"));
        // A selection threshold is a p-value or a posterior, and a scan's
        // convention is a scan's.
        assert!(refused("--selection s.csv --threshold 2").contains("at most one"));
        assert!(refused("--phylodynamics r.tsv --threshold genome-wide").contains("reproductive"));
        assert!(draw("chr1:1-9 --pairs p.tsv --threshold 0.2 --log").tracks[0].log);
        // One track each.
        assert!(refused("chr1:1-9 --coverage d.bg --relative").contains("--relative"));
        assert!(draw("chr1:1-9 --heatmap d.tsv --relative").tracks[0].relative);
        assert!(refused("chr1:1-9 --coverage d.bg --ld l.ld").contains("--ld"));
        assert!(
            draw("chr1:1-9 --manhattan g.assoc --with-recombination m.txt").tracks[0]
                .recombination
                .is_some()
        );
        assert!(
            refused("chr1:1-9 --coverage d.bg --with-recombination m.txt")
                .contains("coverage track")
        );
        assert!(refused("chr1:1-9 --manhattan - --with-recombination -").contains("standard input"));
        assert!(draw("chr1:1-9 --manhattan g.assoc --ld l.ld").tracks[0]
            .second
            .is_some());
        assert!(refused("--frequencies f.tsv --read r1").contains("--read"));
        assert_eq!(
            draw("--squiggle r.slow5 --read r1").tracks[0]
                .selects
                .as_deref(),
            Some("r1")
        );
        // Named on their own, by the files their tools write.
        assert_eq!(draw("r.slow5").tracks[0].kind, Kind::Squiggle);
        assert_eq!(draw("chr1:1-9 plink.ld").tracks[0].kind, Kind::Pairs);
        assert_eq!(draw("chr1:1-9 loops.bedpe").tracks[0].kind, Kind::Pairs);
    }

    #[test]
    fn the_order_of_the_flags_is_the_order_of_the_stack() {
        let it = draw("chr1:1-1000 --features g.bed --coverage d.bg --variants v.vcf");
        let kinds: Vec<Kind> = it.tracks.iter().map(|t| t.kind).collect();
        assert_eq!(kinds, vec![Kind::Features, Kind::Coverage, Kind::Variants]);
    }

    #[test]
    fn the_flags_that_take_no_value_land_only_where_they_mean_something() {
        for (flag, good, bad) in [
            (
                "--no-counts",
                ["--snps a.fa", "--junctions j.tab"],
                ["--msa a.fa", "--coverage d.bg"],
            ),
            (
                "--fade-by-mapq",
                ["--pileup r.sam", "--pileup -"],
                ["--msa a.fa", "--split-reads s.sam"],
            ),
        ] {
            for track in good {
                let line = format!("chr1:1-1000 {track} {flag}");
                assert!(parse(&args(&line)).is_ok(), "{track} should take {flag}");
            }
            for track in bad {
                let line = format!("chr1:1-1000 {track} {flag}");
                let error = parse(&args(&line)).unwrap_err();
                assert!(
                    matches!(&error, ArgError::WrongTrack { flag: f, .. } if *f == flag),
                    "{track} should refuse {flag}, got {error:?}"
                );
            }
        }
    }

    #[test]
    fn a_read_floor_is_a_whole_number_of_reads() {
        let it = draw("chr1:1-1000 --junctions j.tab --min-reads 12");
        assert_eq!(it.tracks[0].min_reads, Some(12));
        assert_eq!(
            draw("chr1:1-1000 --junctions j.tab").tracks[0].min_reads,
            None
        );

        for word in ["-1", "2.5", "many"] {
            let line = format!("chr1:1-1000 --junctions j.tab --min-reads {word}");
            let error = parse(&args(&line)).unwrap_err();
            assert!(
                matches!(error, ArgError::BadValue { flag, .. } if flag == "--min-reads"),
                "{word} should be refused, got {error:?}"
            );
        }
        let error = parse(&args("chr1:1-1000 --structural v.vcf --min-reads 5")).unwrap_err();
        assert!(
            matches!(error, ArgError::WrongTrack { flag, .. } if flag == "--min-reads"),
            "a structural track has no floor to raise, {error:?}"
        );
    }

    #[test]
    fn an_alignment_takes_two_style_words_and_no_others() {
        for word in ["differences", "all"] {
            let line = format!("chr1:1-1000 --msa a.fa --style {word}");
            assert!(
                parse(&args(&line)).is_ok(),
                "an alignment should take {word}"
            );
        }
        for word in ["area", "bars", "tick", "steps"] {
            let line = format!("chr1:1-1000 --msa a.fa --style {word}");
            let error = parse(&args(&line)).unwrap_err();
            assert!(
                matches!(error, ArgError::BadValue { flag, .. } if flag == "--style"),
                "{word} is not an alignment style, got {error:?}"
            );
        }
        // A track with no styles at all is the wrong track for the flag, not a
        // track handed the wrong word, and it used to be told the second thing
        // in a sentence that did not parse as English.
        let error = parse(&args("chr1:1-1000 --logo a.fa --style bars")).unwrap_err();
        assert_eq!(error.to_string(), "--style means nothing to a logo track");
    }

    #[test]
    fn only_the_tracks_that_compare_rows_take_a_row_to_compare_against() {
        let it = draw("chr1:1-1000 --msa a.fa --compare-to H37Rv");
        assert_eq!(it.tracks[0].compare_to.as_deref(), Some("H37Rv"));
        for bad in ["--matrix m.tsv", "--logo a.fa", "--pileup r.sam"] {
            let line = format!("chr1:1-1000 {bad} --compare-to X");
            let error = parse(&args(&line)).unwrap_err();
            assert!(
                matches!(error, ArgError::WrongTrack { flag, .. } if flag == "--compare-to"),
                "{bad} should refuse --compare-to, got {error:?}"
            );
        }
    }

    #[test]
    fn a_row_height_is_a_finite_number_of_pixels_above_nought() {
        let it = draw("chr1:1-1000 --msa a.fa --row-height 24");
        assert_eq!(it.tracks[0].row_height, Some(24.0));
        assert_eq!(draw("chr1:1-1000 --msa a.fa").tracks[0].row_height, None);

        // All four are refused rather than clamped. Every builder behind this
        // flag ends in `height.max(n)`, which lets an infinity through and
        // answers with the floor for a NaN, so a clamp would draw a figure
        // nobody asked for and say nothing.
        for word in ["inf", "-inf", "NaN", "0", "-5", "tall"] {
            let line = format!("chr1:1-1000 --msa a.fa --row-height {word}");
            let error = parse(&args(&line)).unwrap_err();
            assert!(
                matches!(error, ArgError::BadValue { flag, .. } if flag == "--row-height"),
                "{word} should be refused, got {error:?}"
            );
        }
    }

    #[test]
    fn a_height_is_a_finite_number_of_pixels_above_nought() {
        assert_eq!(
            draw("chr1:1-1000 --coverage d.bg --height 80").tracks[0].height,
            Some(80.0)
        );
        // `NaN` parses as a number, and a coverage track given it shrank to
        // its floor while the figure exited nought; the rest draw nothing.
        for word in ["NaN", "inf", "-inf", "0", "-5", "tall"] {
            let line = format!("chr1:1-1000 --coverage d.bg --height {word}");
            let error = parse(&args(&line)).unwrap_err();
            assert!(
                matches!(error, ArgError::BadValue { flag, .. } if flag == "--height"),
                "{word} should be refused, got {error:?}"
            );
        }
    }

    #[test]
    fn an_output_named_for_another_format_is_refused_rather_than_written_as_svg() {
        // The figure is SVG or PDF, and a `fig.png` holding either is a
        // broken image everywhere a PNG is opened.
        for (name, format) in [
            ("fig.png", "PNG"),
            ("FIG.PNG", "PNG"),
            ("out/fig.jpeg", "JPEG"),
            ("fig.tiff", "TIFF"),
            ("fig.eps", "EPS"),
            ("fig.svgz", "compressed SVG"),
        ] {
            let error = parse(&args(&format!("chr1:1-10 -o {name}"))).unwrap_err();
            assert!(
                matches!(&error, ArgError::NotSvg { format: said, .. } if *said == format),
                "{name}: {error:?}"
            );
            // The advice names the files karyon would write instead, in the
            // folder and under the name that was asked for.
            let stem = &name[..name.rfind('.').unwrap()];
            let said = error.to_string();
            assert!(said.contains(&format!(" {stem}.svg ")), "{said}");
        }
        // And a tool that writes the format asked for: pdftoppm writes PNG,
        // JPEG and TIFF, and was named for EPS, EMF and .svgz as well.
        for (name, names, never) in [
            (
                "fig.png",
                &["write fig.pdf ", "pdftoppm", "rsvg-convert"][..],
                None,
            ),
            ("fig.jpg", &["write fig.pdf ", "pdftoppm"][..], None),
            ("fig.tif", &["write fig.pdf ", "pdftoppm"][..], None),
            (
                "fig.eps",
                &["names an EPS file", "write fig.pdf ", "pdftops -eps,"][..],
                Some("pdftoppm"),
            ),
            (
                "fig.ps",
                &["write fig.pdf ", "pdftops,"][..],
                Some("pdftoppm"),
            ),
            (
                "fig.emf",
                &["names an EMF file", "Inkscape"][..],
                Some("pdf"),
            ),
            ("fig.wmf", &["Inkscape"][..], Some("pdf")),
            ("fig.svgz", &["gzip -c fig.svg > fig.svgz"][..], Some("pdf")),
            ("fig.gif", &["image editor"][..], Some("pdf")),
            ("fig.webp", &["image editor"][..], Some("pdf")),
            (
                "fig.heic",
                &["names a HEIC file", "image editor"][..],
                Some("pdf"),
            ),
        ] {
            let said = parse(&args(&format!("chr1:1-10 -o {name}")))
                .unwrap_err()
                .to_string();
            for wanted in names {
                assert!(said.contains(wanted), "{name}: {wanted:?} in {said}");
            }
            if let Some(never) = never {
                let advice = &said[said.find("PDF: ").expect("the advice") + 5..];
                assert!(!advice.contains(never), "{name}: {never:?} in {said}");
            }
        }
        // A name a compressor writes promises what it writes, and is refused
        // with the file to write and the line that compresses it: under
        // `fig.svg.gz` and `fig.pdf.gz` the figure was written as plain SVG.
        for (name, said) in [
            (
                "fig.svg.gz",
                "fig.svg.gz names a gzip file, and karyon writes SVG and PDF: write fig.svg and \
                 compress it, as gzip -c fig.svg > fig.svg.gz",
            ),
            (
                "out/fig.pdf.gz",
                "out/fig.pdf.gz names a gzip file, and karyon writes SVG and PDF: write \
                 out/fig.pdf and compress it, as gzip -c out/fig.pdf > out/fig.pdf.gz",
            ),
            (
                "fig.gz",
                "fig.gz names a gzip file, and karyon writes SVG and PDF: write fig.svg and \
                 compress it, as gzip -c fig.svg > fig.gz",
            ),
            (
                "fig.svg.xz",
                "fig.svg.xz names an xz file, and karyon writes SVG and PDF: write fig.svg and \
                 compress it, as xz -c fig.svg > fig.svg.xz",
            ),
            (
                "fig.svg.bz2",
                "fig.svg.bz2 names a bzip2 file, and karyon writes SVG and PDF: write fig.svg \
                 and compress it, as bzip2 -c fig.svg > fig.svg.bz2",
            ),
        ] {
            let error = parse(&args(&format!("chr1:1-10 -o {name}"))).unwrap_err();
            assert_eq!(error.to_string(), said, "{name}");
        }
        // An empty name is refused before anything is drawn, where it was
        // found out by the system once the figure was.
        for line in ["chr1:1-10 -o", "chr1:1-10 --output"] {
            let mut words = args(line);
            words.push(String::new());
            assert_eq!(
                parse(&words).unwrap_err().to_string(),
                format!(
                    "{} does not take \"\", only the name of a file to write, as fig.svg or \
                     fig.pdf",
                    words[1]
                )
            );
        }
        assert!(parse(&args("chr1:1-10 -o=")).is_err());
        // A name that promises SVG, or nothing, is written as asked.
        for name in ["fig.svg", "FIG.SVG", "fig", "fig.v2", "-"] {
            assert!(
                draw(&format!("chr1:1-10 d.bg --output {name}"))
                    .output
                    .is_some(),
                "{name}"
            );
        }
    }

    #[test]
    fn an_output_ending_in_pdf_is_written_as_pdf() {
        for name in ["fig.pdf", "FIG.PDF", "fig.Pdf", "out/fig.pdf"] {
            let it = draw(&format!("chr1:1-10 d.bg -o {name}"));
            assert_eq!(it.output.as_deref(), Some(std::path::Path::new(name)));
            assert!(it.writes_pdf(), "{name}");
        }
        // Any other name is SVG, and so is standard output, which a PDF is
        // never written to.
        for line in [
            "chr1:1-10 d.bg -o fig.svg",
            "chr1:1-10 d.bg -o pdf",
            "chr1:1-10 d.bg -o fig.pdf.svg",
            "chr1:1-10 d.bg -o -",
            "chr1:1-10 d.bg",
        ] {
            assert!(!draw(line).writes_pdf(), "{line}");
        }
    }

    #[test]
    fn height_and_row_height_do_not_overlap() {
        // Two flags for one thing would be a grammar that cannot be read. A
        // track sizes itself by rows or it takes a height, and no track does
        // both, so every kind answers to exactly one of them or to neither.
        for kind in Kind::ALL {
            assert!(
                !(kind.takes_height() && kind.takes_row_height()),
                "{:?} takes both --height and --row-height",
                kind
            );
        }
        let error = parse(&args("chr1:1-1000 --coverage d.bg --row-height 20")).unwrap_err();
        assert!(
            matches!(error, ArgError::WrongTrack { flag, .. } if flag == "--row-height"),
            "{error:?}"
        );
        let error = parse(&args("chr1:1-1000 --msa a.fa --height 200")).unwrap_err();
        assert!(
            matches!(error, ArgError::WrongTrack { flag, .. } if flag == "--height"),
            "{error:?}"
        );
    }

    #[test]
    fn a_threshold_is_a_number_or_the_convention_by_name() {
        let it = draw("chr1:1-1000 --manhattan a.tsv --threshold 5.5");
        assert_eq!(it.tracks[0].threshold, Some(Threshold::At(5.5)));

        // The word is worth having only if it is the number the field means by
        // it, so this pins the number and not just that a word was accepted.
        let named = draw("chr1:1-1000 --manhattan a.tsv --threshold genome-wide");
        assert_eq!(named.tracks[0].threshold, Some(Threshold::GenomeWide));
        let wanted = Threshold::GenomeWide.drawn();
        assert!((wanted - 7.301_029_995_663_981).abs() < 1e-9);
        // And on a phylogeny, where a threshold is a support value, the
        // convention for a scan is refused rather than read as 7.3.
        let error = parse(&args("--tree t.nwk --threshold genome-wide")).unwrap_err();
        assert!(
            matches!(error, ArgError::BadValue { flag, .. } if flag == "--threshold"),
            "{error:?}"
        );

        assert_eq!(
            draw("chr1:1-1000 --manhattan a.tsv").tracks[0].threshold,
            None
        );
    }

    #[test]
    fn a_threshold_that_is_not_a_number_is_refused() {
        for word in ["lots", "genome_wide", "genomewide", "inf", "NaN", ""] {
            let line = format!("chr1:1-1000 --manhattan a.tsv --threshold {word}");
            let error = parse(&args(&line)).unwrap_err();
            assert!(
                matches!(&error, ArgError::BadValue { flag, .. } if *flag == "--threshold")
                    || matches!(&error, ArgError::MissingValue { .. }),
                "{word:?} should be refused, got {error:?}"
            );
        }
        let error = parse(&args("chr1:1-1000 --coverage d.bg --threshold 5")).unwrap_err();
        assert!(
            matches!(error, ArgError::WrongTrack { flag, .. } if flag == "--threshold"),
            "{error:?}"
        );
    }

    #[test]
    fn a_pileup_takes_a_reference_and_does_not_demand_one() {
        // Every pileup drawn from a command line before now had no reference,
        // so demanding one would refuse the commands that already exist.
        let plain = draw("chr1:1-1000 --pileup r.sam");
        assert_eq!(plain.tracks[0].second, None);

        let with = draw("chr1:1-1000 --pileup r.sam --with-sequence ref.fa");
        assert!(with.tracks[0].second.is_some());
        assert_eq!(Kind::Pileup.optional_second(), Some("--with-sequence"));
        assert_eq!(Kind::Pileup.second_flag(), None);

        // A dynseq track is the other half: the same flag, and refused without.
        assert_eq!(Kind::Dynseq.second_flag(), Some("--with-sequence"));
        let error = parse(&args("chr1:1-1000 --dynseq s.bg")).unwrap_err();
        assert!(matches!(error, ArgError::MissingSecond { .. }), "{error:?}");
    }

    #[test]
    fn a_second_file_still_lands_only_where_it_belongs() {
        let error = parse(&args("chr1:1-1000 --coverage d.bg --with-sequence ref.fa")).unwrap_err();
        assert!(
            matches!(error, ArgError::WrongTrack { flag, .. } if flag == "--with-sequence"),
            "{error:?}"
        );
    }

    #[test]
    fn a_refusal_names_the_track_with_the_right_article() {
        let refusal = |line: &str| parse(&args(line)).unwrap_err().to_string();
        assert_eq!(
            refusal("chr1:1-1000 --msa a.fa --aggregate max"),
            "--aggregate means nothing to an msa track"
        );
        assert_eq!(
            refusal("chr1:1-1000 --snps a.fa --aggregate max"),
            "--aggregate means nothing to an snps track"
        );
        assert_eq!(
            refusal("chr1:1-1000 --ideogram b.txt --no-names"),
            "--no-names means nothing to an ideogram track"
        );
        assert_eq!(
            refusal("chr1:1-1000 --logo a.fa --log"),
            "--log means nothing to a logo track"
        );
    }

    #[test]
    fn only_the_tracks_that_write_names_take_no_names() {
        for good in [
            "--msa a.fa",
            "--snps a.fa",
            "--matrix m.tsv",
            "--features g.bed",
            "--split-reads s.sam",
            "--structural v.vcf",
            "--bisulfite c.txt",
            "--domains d.tsv",
        ] {
            let line = format!("chr1:1-1000 {good} --no-names");
            assert!(parse(&args(&line)).is_ok(), "{good} should take --no-names");
        }
        // A coverage track has nothing to name, and an ideogram draws no band
        // names to begin with, so taking them off would draw the same figure.
        for bad in [
            "--coverage d.bg",
            "--ideogram b.txt",
            "--pileup r.sam",
            "--logo a.fa",
        ] {
            let line = format!("chr1:1-1000 {bad} --no-names");
            let error = parse(&args(&line)).unwrap_err();
            assert!(
                matches!(error, ArgError::WrongTrack { flag, .. } if flag == "--no-names"),
                "{bad} should refuse --no-names, got {error:?}"
            );
        }
    }

    /// The playground's own list of the flags that open a track, held against
    /// this one.
    ///
    /// `docs/assets/karyon-wasm.js` needs to know where one track's words end
    /// and the next track's begin, or a control cannot tell one track's
    /// `--style` from another's. It cannot ask the parser: the controls are
    /// drawn before the program has finished loading, so the list is written
    /// out there and this is what stops it falling behind. Both directions,
    /// for the reason the help text is checked both ways: a track added to the
    /// parser and not to the page fails here, and so does a spelling on the
    /// page that the parser has never heard of.
    /// The playground knows which flags take no value, since clearing one of
    /// them takes one word out of the command and clearing any other takes
    /// two. `--relative` arrived without its line there, and unticking it
    /// took `--with-tree` out of the command with it.
    #[test]
    fn the_playground_knows_which_flags_stand_alone() {
        const SHIM: &str = include_str!("../../docs/assets/karyon-wasm.js");
        let listed = SHIM
            .split_once("var ALONE = [")
            .expect("the playground has no ALONE list")
            .1
            .split_once("];")
            .expect("the ALONE list does not end")
            .0;
        let mut alone: Vec<&str> = listed
            .split('"')
            .filter(|piece| piece.starts_with("--"))
            .collect();
        // Asked of the parser: a flag that takes a value, written last, is
        // refused for the value it has not got.
        let mut parser: Vec<&str> = FLAGS
            .iter()
            .copied()
            .filter(|flag| !matches!(*flag, "--help" | "--version"))
            .filter(|flag| {
                let line = args(&format!("chr1:1-10 --coverage x.bg {flag}"));
                !matches!(parse_line(&line), Err(ArgError::MissingValue(_)))
            })
            .collect();
        alone.sort_unstable();
        parser.sort_unstable();
        assert_eq!(
            alone, parser,
            "the playground's ALONE and the parser disagree"
        );
    }

    /// The playground knows which flags describe the figure rather than a
    /// track, since those stay where a file is drawn by another track and the
    /// track's own options go.
    #[test]
    fn the_playground_knows_which_flags_are_the_figure_s() {
        const SHIM: &str = include_str!("../../docs/assets/karyon-wasm.js");
        let listed = SHIM
            .split_once("var FIGURE = [")
            .expect("the playground has no FIGURE list")
            .1
            .split_once("];")
            .expect("the FIGURE list does not end")
            .0;
        let mut figure: Vec<&str> = listed
            .split('"')
            .filter(|piece| piece.starts_with('-'))
            .collect();
        // Asked of the parser: written before any track, an option of a track
        // is refused for having none, once its value is one it takes, and an
        // option of the figure never is.
        let values = [
            "1",
            "max",
            "#112233",
            "bedgraph",
            "area",
            "circle",
            "circular",
            "labels",
            "2.5",
            "fraction",
            "cladogram",
        ];
        let mut parser: Vec<&str> = FLAGS
            .iter()
            .copied()
            .filter(|flag| !matches!(*flag, "--help" | "--version"))
            .filter(|flag| !Kind::ALL.iter().any(|kind| kind.dashed() == *flag))
            .filter(|flag| {
                !values.iter().any(|value| {
                    let line = args(&format!("chr1:1-10 {flag} {value} --coverage x.bg"));
                    matches!(parse_line(&line), Err(ArgError::NoTrackYet(_)))
                })
            })
            .collect();
        figure.sort_unstable();
        parser.sort_unstable();
        assert_eq!(
            figure, parser,
            "the playground's FIGURE and the parser disagree"
        );
    }

    /// The playground's examples between them use every track flag, as its
    /// page says they do. A track added without an example is a failing test
    /// here rather than a sentence on the page that has stopped being true,
    /// which is what happened when six tracks arrived at once.
    #[test]
    fn the_playground_examples_use_every_track_flag() {
        const PAGE: &str = include_str!("../../docs/assets/playground.js");
        let examples = PAGE
            .split_once("var EXAMPLES = [")
            .expect("the playground has no EXAMPLES list")
            .1;
        // Every command an example opens with, which is what a reader sees.
        let commands: Vec<&str> = examples
            .split("command:")
            .skip(1)
            .map(|rest| rest.split("files:").next().unwrap_or(rest))
            .collect();
        let missing: Vec<&str> = Kind::ALL
            .iter()
            .map(|kind| kind.dashed())
            .filter(|flag| {
                !commands.iter().any(|command| {
                    command
                        .split(|c: char| c.is_whitespace() || c == '"' || c == '\\')
                        .any(|word| word == *flag)
                })
            })
            .collect();
        assert!(missing.is_empty(), "no playground example uses {missing:?}");
    }

    #[test]
    fn the_playground_knows_every_track_the_parser_does() {
        const SHIM: &str = include_str!("../../docs/assets/karyon-wasm.js");

        let opened = SHIM
            .split_once("var TRACKS = [")
            .expect("the playground has no TRACKS list")
            .1
            .split_once("];")
            .expect("the TRACKS list does not end")
            .0;
        let listed: Vec<&str> = opened
            .split('"')
            .filter(|piece| piece.starts_with("--"))
            .collect();

        for kind in Kind::ALL {
            assert!(
                listed.contains(&kind.dashed()),
                "the playground's TRACKS does not know {}",
                kind.dashed()
            );
        }
        for word in &listed {
            assert!(
                Kind::ALL.iter().any(|kind| kind.dashed() == *word),
                "the playground's TRACKS has {word}, which opens no track here"
            );
        }
        assert_eq!(
            listed.len(),
            Kind::ALL.len(),
            "the playground lists {} tracks and the parser has {}",
            listed.len(),
            Kind::ALL.len()
        );
    }

    #[test]
    fn a_row_cap_is_a_number_or_the_word_all() {
        let it = draw("chr1:1-1000 --pileup r.sam --max-rows 12");
        assert_eq!(it.tracks[0].max_rows, Some(RowCap::Rows(12)));
        assert_eq!(it.tracks[0].max_rows.unwrap().rows(), Some(12));

        let lifted = draw("chr1:1-1000 --pileup r.sam --max-rows all");
        assert_eq!(lifted.tracks[0].max_rows, Some(RowCap::All));
        // `None` is what the track builders take for no cap at all, so the
        // word has to arrive as that and not as a very large number.
        assert_eq!(lifted.tracks[0].max_rows.unwrap().rows(), None);

        assert_eq!(draw("chr1:1-1000 --pileup r.sam").tracks[0].max_rows, None);
    }

    #[test]
    fn a_row_cap_of_none_is_refused_rather_than_drawn_empty() {
        // Zero rows is a figure with the data left out, and the caller almost
        // certainly meant `all`. The builders clamp it to one, which would
        // draw one row and say nothing about the other thousand.
        for word in ["0", "-3", "lots", "40.5"] {
            let error = parse(&args(&format!(
                "chr1:1-1000 --pileup r.sam --max-rows {word}"
            )))
            .unwrap_err();
            assert!(
                matches!(error, ArgError::BadValue { flag, .. } if flag == "--max-rows"),
                "{word} should be refused, got {error:?}"
            );
        }
    }

    #[test]
    fn only_the_tracks_that_cap_themselves_take_a_row_cap() {
        for good in [
            "--pileup r.sam",
            "--msa a.fa",
            "--snps a.fa",
            "--bisulfite c.txt",
            // A tree takes it and answers differently: it collapses the
            // smallest clades until it fits rather than dropping the rest,
            // because a tip is not interchangeable with the tip below it and
            // cutting the list would cut a clade in half.
            "--tree t.nwk",
            // And an annotation folds into a row for each strand, where most
            // of it is too narrow to be told apart.
            "--features g.bed",
        ] {
            let line = format!("chr1:1-1000 {good} --max-rows 5");
            assert!(parse(&args(&line)).is_ok(), "{good} should take --max-rows");
        }
        // The others have no cap to move, so the flag would be accepted and do
        // nothing.
        for bad in ["--coverage d.bg", "--logo a.fa", "--tanglegram t.nwk"] {
            let line = format!("chr1:1-1000 {bad} --max-rows 5");
            let error = parse(&args(&line)).unwrap_err();
            assert!(
                matches!(error, ArgError::WrongTrack { flag, .. } if flag == "--max-rows"),
                "{bad} should refuse --max-rows, got {error:?}"
            );
        }
    }

    #[test]
    fn a_modifier_lands_on_the_track_before_it() {
        let it = draw("chr1:1-1000 --coverage d.bg --label depth --features g.bed --label genes");
        assert_eq!(it.tracks[0].label.as_deref(), Some("depth"));
        assert_eq!(it.tracks[1].label.as_deref(), Some("genes"));
    }

    #[test]
    fn a_modifier_before_any_track_is_an_error() {
        let err = parse(&args("chr1:1-1000 --label depth")).unwrap_err();
        assert!(matches!(err, ArgError::NoTrackYet("--label")));
    }

    #[test]
    fn a_modifier_the_track_has_no_use_for_is_an_error() {
        let err = parse(&args("chr1:1-1000 --features g.bed --aggregate min")).unwrap_err();
        assert!(matches!(
            err,
            ArgError::WrongTrack {
                flag: "--aggregate",
                track: "features"
            }
        ));
    }

    #[test]
    fn the_region_can_sit_anywhere_and_a_second_one_is_a_panel() {
        let it = draw("--coverage d.bg chr1:1-1000");
        assert_eq!(it.region.as_ref().unwrap().seq(), "chr1");
        let two = draw("chr1:1-1000 --coverage d.bg chr2:1-1000");
        assert_eq!(two.region.as_ref().unwrap().seq(), "chr1");
        assert_eq!(
            two.more,
            [Place::Locus(Region::parse("chr2:1-1000").unwrap())]
        );
    }

    /// Several places are one panel each, in the order written, whichever
    /// way each is written; a place written wrong is refused as the first
    /// one is.
    #[test]
    fn several_places_are_kept_in_the_order_they_are_written() {
        let three = draw("rpoB katG chr1:1-100 reads.bam genes.gff3");
        assert_eq!(three.named.as_deref(), Some("rpoB"));
        assert_eq!(
            three.more,
            [
                Place::Named("katG".to_string()),
                Place::Locus(Region::parse("chr1:1-100").unwrap())
            ]
        );
        assert_eq!(three.tracks.len(), 2);
        let error = parse(&args("rpoB chr1:0-100 reads.bam")).unwrap_err();
        assert!(matches!(error, ArgError::BadRegion(_)), "{error:?}");
        // One position is a place until the files say whether one is called
        // so.
        let two = draw("rpoB chr1:5000 reads.bam");
        assert_eq!(two.more, [Place::Named("chr1:5000".to_string())]);
    }

    /// A bigWig with no place is drawn across the whole genome after
    /// `--coverage` and `--windows`, and refused saying it needs one after a
    /// track that draws it over a place, rather than told what the first
    /// argument is; with a place it is drawn.
    #[test]
    fn a_bigwig_with_no_place_is_refused_only_where_it_needs_one() {
        for line in [
            "signal.bw",
            "--windows w.bw",
            "--coverage data/Signal.BigWig",
        ] {
            assert!(draw(line).genome_wide(), "{line}");
        }
        let line = "--dynseq s.bw --with-sequence ref.fa";
        let error = parse(&args(line)).unwrap_err();
        assert!(
            matches!(&error, ArgError::PlacelessBigWig { file } if file == "s.bw"),
            "{line}: {error:?}"
        );
        assert_eq!(
            error.to_string(),
            "s.bw is a bigWig, which is drawn over a place here: write one first, as chr1 \
             for a sequence drawn whole or chr1:1-2,000,000 for a stretch of it; with none, \
             a bigWig after --coverage or --windows is drawn across the whole genome"
        );
        // Beside a track drawn over a place, that track is the one named.
        let error = parse(&args("genes.gff3 --coverage data/Signal.BigWig")).unwrap_err();
        assert!(
            matches!(
                &error,
                ArgError::NotGenomeWide { track: "features", file: Some(file), tied: None }
                    if file == "genes.gff3"
            ),
            "{error:?}"
        );
        // A tree beside it needs no place, and windows beside a tree do.
        let error = parse(&args("--windows w.bw --tree t.nwk")).unwrap_err();
        assert!(matches!(error, ArgError::NoRegion), "{error:?}");
        assert!(draw("chr1 signal.bw").named.is_some());
    }

    /// A scan, a signal, windows and a segment table read on their own are
    /// drawn across the whole genome, and need no place, alone or together;
    /// a scan read against linkage or a recombination map is read over a
    /// region, and does. What goes without a place is said from the tracks.
    #[test]
    fn a_scan_alone_is_drawn_across_the_genome() {
        let scan = draw("gwas.assoc");
        assert!(scan.genome_wide(), "{scan:?}");
        let two = draw("--manhattan a.assoc --manhattan b.assoc --threshold genome-wide");
        assert!(two.genome_wide());
        assert!(!draw("1 gwas.assoc").genome_wide());
        for line in [
            "gwas.assoc d.bg",
            "d.bg",
            "--coverage depth.txt --format depth",
            "--coverage -",
            "--windows w.bg",
            "--copy-number t.cns --ploidy 2",
            "t.seg --ploidy 2 --sample S1",
            "sample.regions.bed.gz",
            "gwas.assoc d.bg --windows w.bg t.cns --ploidy 2",
            "--heatmap depths.tsv --max 150",
            "--heatmap depths.tsv --relative --traits s.tsv --with-tree t.nwk",
            "t.cns --heatmap depths.tsv",
        ] {
            assert!(draw(line).genome_wide(), "{line}");
        }
        for line in [
            "gwas.assoc --ld lead.ld",
            "gwas.assoc --with-recombination map.txt",
            "--coverage values.txt --format values",
            "--tree t.nwk --coverage d.bg",
        ] {
            let error = parse(&args(line)).unwrap_err();
            assert!(matches!(error, ArgError::NoRegion), "{line}: {error:?}");
            let said = error.to_string();
            for alone in [
                "--tree",
                "--msa",
                "--frequencies",
                "--squiggle",
                "--coverage, --copy-number, --windows, --manhattan and --heatmap tracks alone \
                 are drawn across the whole genome",
            ] {
                assert!(said.contains(alone), "{alone} not in: {said}");
            }
        }
    }

    /// A track drawn over a place beside tracks that alone would be drawn
    /// across the genome is named, since the line is right but for it.
    #[test]
    fn a_track_that_needs_a_place_beside_a_genome_is_named() {
        for (line, track, file) in [
            ("trait.assoc genes.gff3", "features", Some("genes.gff3")),
            ("d.bg calls.vcf.gz", "variants", Some("calls.vcf.gz")),
            ("--axis d.bg", "axis", None),
            ("t.cns --ploidy 2 --sequence -", "sequence", Some("-")),
        ] {
            let error = parse(&args(line)).unwrap_err();
            assert!(
                matches!(
                    &error,
                    ArgError::NotGenomeWide { track: named, file: given, tied: None }
                        if *named == track && given.as_deref() == file
                ),
                "{line}: {error:?}"
            );
        }
        assert_eq!(
            parse(&args("trait.assoc genes.gff3"))
                .unwrap_err()
                .to_string(),
            "--features genes.gff3 is drawn over a place, and with none a figure is drawn \
             across the whole genome, which --coverage, --copy-number, --windows, \
             --manhattan and --heatmap tracks alone are: write the place first, as chr1 for \
             a sequence drawn whole or chr1:1-2,000,000 for a stretch of it"
        );
    }

    /// A scan or a signal beside a genome is drawn across it too, but for an
    /// option that keeps it over a place, and that option is what is said:
    /// told that `--manhattan` is drawn over a place beside a list of the
    /// tracks drawn across a genome that holds `--manhattan`, a reader of
    /// `karyon trait.assoc gwas.assoc --ld lead.ld` was told the opposite of
    /// the list and not why.
    #[test]
    fn a_genome_wide_track_kept_over_a_place_says_by_which_option() {
        for (line, track, file, option, why) in [
            (
                "trait.assoc gwas.assoc --ld lead.ld",
                "manhattan",
                "gwas.assoc",
                "--ld",
                "the linkage to a lead is read over one stretch of one sequence",
            ),
            (
                "d.bg --manhattan gwas.assoc --with-recombination map.txt",
                "manhattan",
                "gwas.assoc",
                "--with-recombination",
                "a genetic map is read over one stretch of one sequence",
            ),
            (
                "tumour.bedgraph --coverage v.txt --format values",
                "coverage",
                "v.txt",
                "--format values",
                "a column of values names no sequence to lay them on",
            ),
        ] {
            let error = parse(&args(line)).unwrap_err();
            assert!(
                matches!(
                    &error,
                    ArgError::NotGenomeWide { track: named, file: Some(given), tied: Some(tie) }
                        if *named == track && given == file && *tie == (option, why)
                ),
                "{line}: {error:?}"
            );
            let said = error.to_string();
            assert_eq!(
                said,
                format!(
                    "--{track} {file} is drawn over a place with {option}, since {why}: write \
                     the place first, as chr1 for a sequence drawn whole or chr1:1-2,000,000 \
                     for a stretch of it"
                )
            );
            // The track is not named beside a list that holds its own flag.
            assert!(!said.contains("tracks alone are"), "{said}");
        }
    }

    /// A BAM or a CRAM with no place is every read it holds, and is refused
    /// with the command that counts its depth in windows, alone or beside
    /// files that would be drawn across the genome.
    #[test]
    fn a_bam_alone_is_refused_with_how_to_make_windows() {
        for (line, file) in [
            ("reads.bam", "reads.bam"),
            ("reads.bam genes.gff3", "reads.bam"),
            ("trait.assoc --coverage runs/Reads.BAM", "runs/Reads.BAM"),
            ("--pileup reads.bam", "reads.bam"),
            ("aln.cram", "aln.cram"),
        ] {
            let error = parse(&args(line)).unwrap_err();
            assert!(
                matches!(&error, ArgError::GenomeWideReads { file: named } if named == file),
                "{line}: {error:?}"
            );
        }
        assert_eq!(
            parse(&args("reads.bam")).unwrap_err().to_string(),
            "reads.bam is a BAM, which is drawn over a place, as karyon chr1 reads.bam: across \
             a whole genome its depth is every read it holds, so count it in windows with \
             mosdepth --by 100000 sample reads.bam and draw the sample.regions.bed.gz it writes"
        );
        assert!(parse(&args("aln.cram")).unwrap_err().to_string().contains(
            "is a CRAM, which is drawn over a place, as karyon chr1 aln.cram: across \
                       a whole genome its depth is every read it holds, so count it in windows \
                       with mosdepth --by 100000 --fasta ref.fa sample aln.cram"
        ));
        assert!(draw("chr1 reads.bam").named.is_some());
    }

    /// CNVkit's segments and a `.seg` are copy number by their names, with
    /// the ploidy where balanced sits left to the file where none is written.
    #[test]
    fn a_segment_table_is_copy_number_by_its_name() {
        for name in ["tumour.cns", "cohort.seg", "T1.CNS.gz"] {
            assert_eq!(Kind::for_file(name), Some(Kind::CopyNumber), "{name}");
        }
        assert_eq!(draw("tumour.cns").tracks[0].ploidy, None);
        let invocation = draw("tumour.cns --ploidy 2");
        assert_eq!(invocation.tracks[0].ploidy, Some(2.0));
        assert!(invocation.tracks[0].guessed);
    }

    /// The grammar gives one path per flag, and a tanglegram is two trees. The
    /// second arrives by a name rather than by a position, because a second
    /// phylogeny and a second table are different files, and a modifier that
    /// means one thing here and another there is the thing this module refuses
    /// to have.
    /// `ALL` is a list, and a list is the kind of thing that goes stale. The
    /// compiler checks its length and nothing else, so this checks that every
    /// entry is a different track and that each one is a flag the parser
    /// actually answers to.
    #[test]
    fn the_list_of_tracks_is_every_track_exactly_once() {
        let mut spellings: Vec<&str> = Kind::ALL.iter().map(|k| k.dashed()).collect();
        spellings.sort_unstable();
        spellings.dedup();
        assert_eq!(spellings.len(), Kind::ALL.len(), "a track is listed twice");

        for kind in Kind::ALL {
            let line = format!("chr1:1-1000 {} f.txt --against t.nwk", kind.dashed());
            let parsed = parse(&args(&line));
            // Every one of them starts a track, so none is an unknown flag.
            assert!(
                !matches!(parsed, Err(ArgError::UnknownFlag(_))),
                "{} is listed and the parser does not know it",
                kind.dashed()
            );
        }
    }

    #[test]
    fn a_second_path_arrives_by_name_and_lands_on_the_track_before_it() {
        let it = draw("chr1:1-1000 --tanglegram before.nwk --against after.nwk --label topology");
        assert_eq!(it.tracks.len(), 1, "the second path started a second track");
        assert_eq!(
            it.tracks[0].source,
            Some(Source::Path("before.nwk".into())),
            "the first path moved"
        );
        assert_eq!(
            it.tracks[0].second,
            Some(Source::Path("after.nwk".into())),
            "the second path did not arrive"
        );
        // And an ordinary modifier still lands after it, so the second path
        // did not end the track.
        assert_eq!(it.tracks[0].label.as_deref(), Some("topology"));
    }

    /// A tanglegram of one tree against itself has no crossings, which is what
    /// a perfect result looks like, so the missing half has to be refused
    /// rather than filled in. The check is late because `--against` may sit
    /// anywhere before the next track flag.
    #[test]
    fn a_track_drawn_from_two_files_is_refused_with_one() {
        let error = parse(&args("chr1:1-1000 --tanglegram before.nwk")).unwrap_err();
        assert!(
            matches!(
                error,
                ArgError::MissingSecond {
                    flag: "--against",
                    track: "tanglegram"
                }
            ),
            "{error}"
        );

        // Written after other flags, which is the whole reason for a late pass.
        let it = draw("chr1:1-1000 --tanglegram a.nwk --label x --against b.nwk --title t");
        assert_eq!(it.tracks[0].second, Some(Source::Path("b.nwk".into())));
    }

    /// Every other modifier is refused by name where it says nothing, and this
    /// one is no different: a coverage track has no second file, so `--against`
    /// on one is a flag that would be read and then ignored.
    #[test]
    fn the_second_path_flag_is_refused_where_a_track_has_no_second_file() {
        let error = parse(&args("chr1:1-1000 --coverage d.bg --against t.nwk")).unwrap_err();
        assert!(
            matches!(
                error,
                ArgError::WrongTrack {
                    flag: "--against",
                    track: "coverage"
                }
            ),
            "{error}"
        );

        let error = parse(&args("chr1:1-1000 --against t.nwk")).unwrap_err();
        assert!(
            matches!(error, ArgError::NoTrackYet("--against")),
            "{error}"
        );
    }

    /// A pipe can be read once, and a track drawn from two files is the first
    /// thing that can ask for it twice on its own.
    #[test]
    fn one_track_cannot_take_standard_input_for_both_of_its_files() {
        let error = parse(&args("chr1:1-1000 --tanglegram - --against -")).unwrap_err();
        assert!(matches!(error, ArgError::StdinTwice), "{error}");

        // And the second path is counted against the other tracks too, in
        // both directions.
        let error = parse(&args(
            "chr1:1-1000 --tanglegram a.nwk --against - --coverage -",
        ));
        assert!(matches!(error, Err(ArgError::StdinTwice)), "{error:?}");
        let error = parse(&args(
            "chr1:1-1000 --coverage - --tanglegram a.nwk --against -",
        ));
        assert!(matches!(error, Err(ArgError::StdinTwice)), "{error:?}");

        // A sheet is a third file per track, so it is a third way to ask for
        // the pipe twice. The list `stdin_taken` walks is an array literal,
        // and a field left out of it is a silent second read of a drained
        // pipe, which comes back as an empty file rather than as an error.
        let error = parse(&args("chr1:1-1000 --matrix - --traits -"));
        assert!(matches!(error, Err(ArgError::StdinTwice)), "{error:?}");
        let error = parse(&args("chr1:1-1000 --matrix m.tsv --traits - --coverage -"));
        assert!(matches!(error, Err(ArgError::StdinTwice)), "{error:?}");
        let error = parse(&args("chr1:1-1000 --coverage - --matrix m.tsv --traits -"));
        assert!(matches!(error, Err(ArgError::StdinTwice)), "{error:?}");

        // One of the two, on the other hand, is the ordinary case.
        let it = draw("chr1:1-1000 --tanglegram - --against after.nwk");
        assert_eq!(it.tracks[0].source, Some(Source::Stdin));
        let it = draw("chr1:1-1000 --matrix - --traits sheet.tsv");
        assert_eq!(it.tracks[0].source, Some(Source::Stdin));
    }

    /// A copy number track takes its ploidy anywhere after it, and none at
    /// all: whether the file says where balanced sits is known once it is
    /// read, and a file that does not is refused then.
    #[test]
    fn a_copy_number_track_takes_its_ploidy_anywhere_after_it() {
        let it = draw("chr8:1-1000 --copy-number seg.cns");
        assert_eq!(it.tracks[0].ploidy, None);

        // Late, so the flag may sit anywhere after the track it describes.
        let it = draw("chr8:1-1000 --copy-number seg.cns --label copies --ploidy 2");
        assert_eq!(it.tracks[0].ploidy, Some(2.0));

        let error = parse(&args("chr8:1-1000 --copy-number seg.cns --ploidy two")).unwrap_err();
        assert!(
            matches!(
                error,
                ArgError::BadValue {
                    flag: "--ploidy",
                    ..
                }
            ),
            "{error}"
        );

        let error = parse(&args("chr8:1-1000 --coverage d.bg --ploidy 2")).unwrap_err();
        assert!(
            matches!(
                error,
                ArgError::WrongTrack {
                    flag: "--ploidy",
                    track: "coverage"
                }
            ),
            "{error}"
        );
    }

    #[test]
    fn a_sheet_of_metadata_is_refused_by_a_track_that_has_no_rows() {
        // The refusal is the point. A coverage track has nothing for a strip
        // to line up with, and a flag accepted and then ignored gives a figure
        // that is not the one asked for and does not look wrong.
        let error = parse(&args("chr1:1-1000 --coverage d.bg --traits sheet.tsv")).unwrap_err();
        assert!(
            matches!(
                error,
                ArgError::WrongTrack {
                    flag: "--traits",
                    track: "coverage"
                }
            ),
            "{error}"
        );

        for line in [
            "chr1:1-1000 --matrix m.tsv --traits s.tsv",
            "chr1:1-1000 --msa a.fa --traits s.tsv",
            "chr1:1-1000 --snps a.fa --traits s.tsv",
            "chr1:1-1000 --clades b.gff --with-tree t.nwk --traits s.tsv",
            "chr1:1-1000 --domains d.tsv --traits s.tsv",
            "chr1:1-1000 --loci l.gff --links h.tsv --traits s.tsv",
            // A phylogeny is a row per named thing like the rest of them, and
            // the library has drawn strips beside one since the trait columns
            // were written.
            "chr1:1-1000 --tree t.nwk --traits s.tsv",
        ] {
            let it = draw(line);
            assert_eq!(
                it.tracks[0].traits,
                Some(Source::Path(PathBuf::from("s.tsv"))),
                "{line}"
            );
        }
    }

    #[test]
    fn a_ploidy_of_nought_is_refused_and_the_height_is_not() {
        // At nought copies a log ratio becomes nought everywhere, and every one
        // of them lands on the rule that means unchanged.
        let error = parse(&args("chr8:1-1000 --copy-number s.cns --ploidy 0")).unwrap_err();
        assert!(
            matches!(
                error,
                ArgError::BadValue {
                    flag: "--ploidy",
                    ..
                }
            ),
            "{error}"
        );

        // Both new tracks size themselves by a field rather than by rows, so
        // both take a height, and a flag refused where it means something is
        // as wrong as one accepted where it does not.
        for line in [
            "chr8:1-1000 --copy-number s.cns --ploidy 2 --height 90",
            "chr1:1-1000 --dynseq d.bg --with-sequence r.fa --height 90",
        ] {
            let it = draw(line);
            assert_eq!(it.tracks[0].height, Some(90.0), "{line}");
        }
    }

    #[test]
    fn the_columns_of_a_sheet_may_be_named_before_the_sheet_is() {
        // Two modifiers of one track are not in an order, so the check that
        // one needs the other waits until the whole line has been read.
        let it = draw("chr1:1-1000 --matrix m.tsv --columns host,lineage --traits s.tsv");
        assert_eq!(
            it.tracks[0].columns,
            Some(vec!["host".to_string(), "lineage".to_string()])
        );

        let error = parse(&args("chr1:1-1000 --matrix m.tsv --columns host")).unwrap_err();
        assert!(
            matches!(error, ArgError::Unsourced { track: "matrix" }),
            "{error}"
        );

        let error = parse(&args("chr1:1-1000 --coverage d.bg --columns host")).unwrap_err();
        assert!(
            matches!(
                error,
                ArgError::WrongTrack {
                    flag: "--columns",
                    track: "coverage"
                }
            ),
            "{error}"
        );

        let error = parse(&args(
            "chr1:1-1000 --matrix m.tsv --traits s.tsv --columns ,,",
        ))
        .unwrap_err();
        assert!(
            matches!(
                error,
                ArgError::BadValue {
                    flag: "--columns",
                    ..
                }
            ),
            "{error}"
        );
    }

    /// A file written before its flag leaves the flag the word after it,
    /// which was read as the file: `cohort.bcf --genotypes -o task3.svg`
    /// was refused as `--genotypes -o: No such file or directory`, blaming
    /// `-o`. It says the flag takes its file after it, and names the file
    /// before it where the flag could read that one.
    #[test]
    fn a_file_written_before_its_flag_is_named_there() {
        let said = |line: &str| parse(&args(line)).unwrap_err().to_string();
        for (line, wanted) in [
            (
                "chr17:1-70000 genes.gtf.gz cohort.bcf --genotypes -o task3.svg",
                "--genotypes takes its file after it, as --genotypes cohort.bcf; cohort.bcf came \
                 before it and -o after",
            ),
            (
                "chr17:1-70000 genes.gtf.gz cohort.bcf --genotypes",
                "--genotypes takes its file after it, as --genotypes cohort.bcf; cohort.bcf came \
                 before it and nothing after",
            ),
            (
                "reads.slow5 moves.sam --with-moves --title read",
                "--with-moves takes its file after it, as --with-moves moves.sam; moves.sam came \
                 before it and --title after",
            ),
            // A file the flag does not read is not offered to it, and a file
            // given to a flag is not one named on its own.
            (
                "chr17:1-70000 cohort.bcf genes.gtf.gz --genotypes -o task3.svg",
                "--genotypes takes its file after it; -o came next",
            ),
            (
                "chr1:1-1000 --features genes.gff3 --coverage --label depth",
                "--coverage takes its file after it; --label came next",
            ),
            (
                "tree.nwk --clades gubbins.gff --with-tree -o x.svg",
                "--with-tree takes its file after it; -o came next",
            ),
            (
                "chr1:1-1000 --manhattan gwas.assoc --traits -o x.svg",
                "--traits takes its file after it; -o came next",
            ),
        ] {
            assert_eq!(said(line), wanted, "{line}");
        }
        // The file the figure is written to is a file too, and a flag in
        // its place wrote the figure to a file named for the flag.
        for (line, wanted) in [
            (
                "chr17:1-70000 h3k4me3.bw -o --title",
                "-o takes its file after it; --title came next",
            ),
            (
                "chr17:1-70000 h3k4me3.bw --output --width 600",
                "--output takes its file after it; --width came next",
            ),
        ] {
            assert_eq!(said(line), wanted, "{line}");
        }
        // With nothing to offer and nothing after, it is the value it lacks.
        assert!(matches!(
            parse(&args("chr17:1-70000 genes.gtf.gz --genotypes")).unwrap_err(),
            ArgError::MissingValue("--genotypes")
        ));
        assert!(matches!(
            parse(&args("chr17:1-70000 h3k4me3.bw -o")).unwrap_err(),
            ArgError::MissingValue("-o")
        ));
        // A value that is no flag is a file, whatever it is called.
        assert!(parse(&args("chr17:1-70000 --genotypes -o-bcf -o x.svg")).is_ok());
    }

    /// [`Kind::flag`] spells the track and [`Kind::dashed`] spells the word,
    /// and a fallback arm once let four tracks fall through so that
    /// `--synteny` with no path reported that `--axis` needed a value.
    #[test]
    fn a_track_flag_missing_its_path_names_itself() {
        for flag in [
            "--synteny",
            "--dotplot",
            "--orfs",
            "--logo",
            "--tanglegram",
            "--clades",
            "--loci",
            "--methylation",
            "--structural",
            "--split-reads",
            "--bisulfite",
            "--domains",
        ] {
            let error = parse(&args(&format!("chr1:1-1000 {flag}"))).unwrap_err();
            let ArgError::MissingValue(named) = error else {
                panic!("{flag} without a path gave {error}");
            };
            assert_eq!(named, flag, "{flag} reported itself as {named}");
        }
    }

    /// The mechanism is one mechanism and the spellings are three, because a
    /// second phylogeny, a second table of names and the right-hand tree of a
    /// tanglegram are three different files. Each is refused by name anywhere
    /// it says nothing, which is what the spelling is for.
    #[test]
    fn every_track_drawn_from_two_files_asks_for_the_second_by_its_own_name() {
        for (track, flag, other) in [
            ("--tanglegram", "--against", "--links"),
            ("--clades", "--with-tree", "--against"),
            ("--loci", "--links", "--with-tree"),
        ] {
            let it = draw(&format!("chr1:1-1000 {track} one.txt {flag} two.txt"));
            assert_eq!(it.tracks.len(), 1, "{flag} started a second track");
            assert_eq!(
                it.tracks[0].second,
                Some(Source::Path("two.txt".into())),
                "{track} did not take {flag}"
            );

            // Without it, refused by name rather than drawn from one file.
            let error = parse(&args(&format!("chr1:1-1000 {track} one.txt"))).unwrap_err();
            let ArgError::MissingSecond { flag: named, .. } = error else {
                panic!("{track} with one file gave {error}");
            };
            assert_eq!(named, flag);

            // And another track's spelling means nothing here.
            let error = parse(&args(&format!(
                "chr1:1-1000 {track} one.txt {other} two.txt"
            )))
            .unwrap_err();
            assert!(
                matches!(error, ArgError::WrongTrack { flag, .. } if flag == other),
                "{track} accepted {other}: {error}"
            );

            // One pipe, whichever of the two files asks for it.
            let error = parse(&args(&format!("chr1:1-1000 {track} - {flag} -"))).unwrap_err();
            assert!(matches!(error, ArgError::StdinTwice), "{track}: {error}");
        }
    }

    /// `--identity` says whether a homology file's third column is a
    /// percentage or a fraction, which no other track has an opinion about.
    #[test]
    fn the_identity_unit_means_nothing_to_a_track_that_is_not_loci() {
        let it = draw("chr1:1-1000 --loci g.bed --links h.tsv --identity fraction");
        assert_eq!(it.tracks[0].identity, Some(Identity::Fraction));

        let error = parse(&args("chr1:1-1000 --coverage d.bg --identity percent")).unwrap_err();
        assert!(
            matches!(
                error,
                ArgError::WrongTrack {
                    flag: "--identity",
                    ..
                }
            ),
            "{error}"
        );

        let error = parse(&args(
            "chr1:1-1000 --loci g.bed --links h.tsv --identity half",
        ))
        .unwrap_err();
        assert!(
            matches!(
                error,
                ArgError::BadValue {
                    flag: "--identity",
                    ..
                }
            ),
            "{error}"
        );
    }

    /// Three formats hold more than one dataset in one file and one of them is
    /// a track, and each names what it is choosing among. The mechanism is one
    /// mechanism, and each spelling is refused everywhere it says nothing.
    #[test]
    fn every_track_that_picks_one_dataset_names_what_it_is_picking_among() {
        for (track, flag, other) in [
            ("--methylation", "--modification", "--context"),
            ("--bisulfite", "--context", "--analysis"),
            ("--domains", "--analysis", "--modification"),
        ] {
            let it = draw(&format!("chr1:1-1000 {track} f.txt {flag} chosen"));
            assert_eq!(it.tracks[0].selects.as_deref(), Some("chosen"), "{track}");

            let error = parse(&args(&format!("chr1:1-1000 {track} f.txt {other} x"))).unwrap_err();
            assert!(
                matches!(error, ArgError::WrongTrack { flag, .. } if flag == other),
                "{track} accepted {other}: {error}"
            );

            // And a track with nothing to choose among refuses all three.
            let error = parse(&args(&format!("chr1:1-1000 --coverage d.bg {flag} x"))).unwrap_err();
            assert!(
                matches!(error, ArgError::WrongTrack { .. }),
                "{flag} landed on a coverage track: {error}"
            );
        }
    }

    /// Neither of the last two sizes itself from a height, so a height flag on
    /// one would parse and go nowhere, and the figure would come out at the
    /// default with nothing saying the number was dropped.
    #[test]
    fn the_last_two_tracks_take_no_second_path_and_no_height() {
        for flag in ["--bisulfite", "--domains"] {
            let it = draw(&format!("chr1:1-1000 {flag} f.txt"));
            assert_eq!(it.tracks[0].second, None);

            for refused in ["--against x", "--height 90"] {
                let error =
                    parse(&args(&format!("chr1:1-1000 {flag} f.txt {refused}"))).unwrap_err();
                assert!(
                    matches!(error, ArgError::WrongTrack { .. }),
                    "{flag} accepted {refused}: {error}"
                );
            }
        }
    }

    /// The three that came last take one file each, so none of them may be
    /// given a second, and only the two that do not size themselves from their
    /// data take a height.
    #[test]
    fn the_single_file_tracks_take_no_second_path_and_the_right_heights() {
        for flag in ["--methylation", "--structural", "--split-reads"] {
            let it = draw(&format!("chr1:1-1000 {flag} f.txt"));
            assert_eq!(it.tracks[0].second, None);
            let error = parse(&args(&format!("chr1:1-1000 {flag} f.txt --against x"))).unwrap_err();
            assert!(
                matches!(
                    error,
                    ArgError::WrongTrack {
                        flag: "--against",
                        ..
                    }
                ),
                "{flag} accepted a second path: {error}"
            );
        }

        // A height flag that parses and goes nowhere is a figure that is not
        // the one asked for and does not look wrong, so the two that have no
        // height of their own refuse it by name.
        for flag in ["--methylation", "--structural"] {
            let it = draw(&format!("chr1:1-1000 {flag} f.txt --height 90"));
            assert_eq!(it.tracks[0].height, Some(90.0), "{flag}");
        }
        let error = parse(&args("chr1:1-1000 --split-reads r.sam --height 90")).unwrap_err();
        assert!(
            matches!(
                error,
                ArgError::WrongTrack {
                    flag: "--height",
                    ..
                }
            ),
            "{error}"
        );
    }

    /// The span is what a figure costs in memory, eight bytes a base, and the
    /// buffer is allocated in one piece. On a 32-bit target a `Vec` may not
    /// exceed `isize::MAX` bytes, so one base past this is a capacity overflow,
    /// which is a panic, which in the build the documentation site runs is a
    /// trap with no `Result` to carry it. The old limit was thirty-two
    /// gigabytes and refused nothing that mattered.
    #[test]
    fn the_longest_region_is_one_a_thirty_two_bit_target_can_hold() {
        assert_eq!(MAX_SPAN, 268_435_455);
        // Eight bytes a base has to stay inside what a Vec can address.
        assert!(MAX_SPAN * 8 <= i32::MAX as u64);

        // Every chromosome anyone sequences is inside it. The longest human
        // one is chromosome 1.
        assert!(draw("chr1:1-248,956,422 --coverage d.bg").tracks.len() == 1);

        let error = parse(&args("chr1:1-268,435,456 --coverage d.bg")).unwrap_err();
        assert!(matches!(error, ArgError::HugeRegion { .. }), "{error}");
    }

    #[test]
    fn a_dash_means_standard_input_and_only_one_track_gets_it() {
        let it = draw("chr1:1-1000 --coverage -");
        assert_eq!(it.tracks[0].source, Some(Source::Stdin));
        let err = parse(&args("chr1:1-1000 --coverage - --features -")).unwrap_err();
        assert!(matches!(err, ArgError::StdinTwice));
    }

    #[test]
    fn an_explicit_axis_cancels_the_automatic_one() {
        assert!(draw("chr1:1-1000 --coverage d.bg").axis);
        assert!(!draw("chr1:1-1000 --axis --coverage d.bg").axis);
        assert!(!draw("chr1:1-1000 --coverage d.bg --no-axis").axis);
    }

    #[test]
    fn figure_flags_are_not_attached_to_a_track() {
        let it = draw("chr1:1-1000 --title one --coverage d.bg --width 1200 --theme dark");
        assert_eq!(it.title.as_deref(), Some("one"));
        assert_eq!(it.width, Some(1200.0));
        assert_eq!(it.theme, Palette::Dark);
        assert!(it.tracks[0].label.is_none());
    }

    #[test]
    fn a_word_a_flag_does_not_take_says_what_it_does_take() {
        let err = parse(&args("chr1:1-1000 --coverage d.bg --aggregate median")).unwrap_err();
        assert_eq!(
            err.to_string(),
            "--aggregate does not take \"median\", only max, mean or min"
        );
    }

    #[test]
    fn a_flag_with_no_value_says_so() {
        let err = parse(&args("chr1:1-1000 --coverage")).unwrap_err();
        assert!(matches!(err, ArgError::MissingValue("--coverage")));
    }

    /// An option whose value was left out is refused naming the flag after
    /// it, as a track flag whose file was left out is. A text took the flag
    /// as its text: `--label --no-axis` named the depth `--no-axis` and drew
    /// the ruler it was meant to leave out, `--title --no-axis` titled the
    /// figure so, both at exit 0, and `--label --height 50` was answered
    /// that no gene is called 50.
    #[test]
    fn an_option_whose_value_was_left_out_names_the_flag_after_it() {
        for (line, said) in [
            (
                "rpoB reads.bam --label --no-axis genes.gff3",
                "--label takes its text after it; --no-axis came next",
            ),
            (
                "rpoB reads.bam genes.gff3 --title --no-axis",
                "--title takes its text after it; --no-axis came next",
            ),
            (
                "rpoB reads.bam --label --height 50 genes.gff3",
                "--label takes its text after it; --height came next",
            ),
            (
                "rpoB reads.bam --height --log",
                "--height takes its value after it; --log came next",
            ),
            (
                "rpoB reads.bam genes.gff3 --rename -o fig.svg",
                "--rename takes its value after it; -o came next",
            ),
        ] {
            assert_eq!(parse(&args(line)).unwrap_err().to_string(), said, "{line}");
        }
        // A value that only starts with a dash is still a value.
        assert_eq!(
            draw("chr1:1-10 --heatmap h.tsv --center -1").tracks[0].center,
            Some(-1.0)
        );
        assert_eq!(
            draw("chr1:1-10 d.bg --title -x").title.as_deref(),
            Some("-x")
        );
    }

    #[test]
    fn help_and_version_win_over_everything_else() {
        assert!(matches!(parse(&args("--help")).unwrap(), Request::Help));
        assert!(matches!(
            parse(&args("nonsense --version")).unwrap(),
            Request::Version
        ));
    }

    /// `-h` and `-V` are answered before anything else on the line, the
    /// commands included, and the one written first is the one answered:
    /// `--help` won wherever it stood, so `--version --help` printed the help,
    /// and `help --version` asked for help on a track called `--version`.
    /// Joined by `=`, the help takes a topic and the version is refused, where
    /// each was an unknown flag answered `did you mean --help?`. And a short
    /// flag in the wrong case finds its own, where `-v` and `-H` were both
    /// answered with `-o`.
    #[test]
    fn the_help_or_the_version_written_first_is_answered_first() {
        let asked = |line: &str| parse(&args(line)).unwrap();
        assert!(matches!(asked("--version --help"), Request::Version));
        assert!(matches!(asked("-h --version"), Request::Help));
        assert!(matches!(asked("help --version"), Request::Version));
        assert!(matches!(asked("man -V"), Request::Version));
        assert!(matches!(asked("completions bash --help"), Request::Help));
        for line in [
            "--help=coverage",
            "help coverage --help",
            "chr1:1-10 --features g.gff3 --help=coverage",
        ] {
            assert!(
                matches!(asked(line), Request::HelpOn(topic) if topic == "coverage"),
                "{line}"
            );
        }
        assert!(matches!(
            asked("chr1:1-10 --coverage d.bg --help="),
            Request::HelpOn(topic) if topic == "--coverage"
        ));
        assert_eq!(
            parse(&args("--version=1")).unwrap_err().to_string(),
            "--version takes no value, and was given \"1\": write it alone"
        );
        for (typed, meant) in [
            ("-v", "-V"),
            ("-H", "-h"),
            ("-O", "-o"),
            ("--Title", "--title"),
        ] {
            assert_eq!(nearest_flag(typed), Some(meant), "{typed}");
            assert_eq!(
                parse(&args(&format!("chr1:1-10 --coverage d.bg {typed}")))
                    .unwrap_err()
                    .to_string(),
                format!("unknown flag {typed}; did you mean {meant}?")
            );
        }
    }

    /// `help` takes one topic, as `man` takes nothing and `completions` one
    /// shell: a second word was passed over, and `karyon help coverage
    /// windows` printed the help on coverage at exit 0.
    #[test]
    fn help_takes_one_topic_and_refuses_a_second() {
        let said = parse(&args("help coverage windows"))
            .unwrap_err()
            .to_string();
        assert!(
            said.starts_with(
                "karyon help takes one topic and nothing after it, and windows came next"
            ),
            "{said}"
        );
    }

    /// A flag that takes no value, joined to one by `=`, is refused saying
    /// so. Split as any other, `--no-axis=yes` left `yes` to be looked for as
    /// a gene, and `--circular=` an empty word taken for a second place,
    /// which `--circular` refused as several. `-o=fig.svg` is split as
    /// `--output=fig.svg` is, where it was an unknown flag.
    #[test]
    fn a_flag_that_takes_no_value_is_refused_one_after_an_equals_sign() {
        for (line, said) in [
            (
                "--no-axis=yes",
                "--no-axis takes no value, and was given \"yes\": write it alone",
            ),
            (
                "--axis=top",
                "--axis takes no value, and was given \"top\": write it alone",
            ),
            (
                "--circular=",
                "--circular takes no value: write it alone, without the =",
            ),
        ] {
            let error = parse(&args(&format!("rpoB reads.bam genes.gff3 {line}"))).unwrap_err();
            assert_eq!(error.to_string(), said, "{line}");
        }
        assert_eq!(
            draw("chr1:1-10 --coverage d.bg -o=fig.svg").output,
            Some(PathBuf::from("fig.svg"))
        );
        // The list is the parser's: every flag on it reads nothing after it,
        // and every other flag is refused at the end of a line for the value
        // it has not got.
        for flag in FLAGS
            .iter()
            .filter(|flag| !matches!(**flag, "--help" | "--version"))
        {
            let line = args(&format!("chr1:1-10 --coverage x.bg {flag}"));
            let wants = matches!(
                parse_line(&line),
                Err(ArgError::MissingValue(_) | ArgError::FileAfter { .. })
            );
            assert_eq!(!wants, ALONE.contains(flag), "{flag}");
        }
    }

    /// A value that is no colour is refused, as `--background` and
    /// `--colors` refuse one. `#d55e0`, a digit short, was written into the
    /// SVG as it stood and drew the track and its key in black, at exit 0,
    /// and so did a word such as `notacolour`; a paint that names something
    /// else, as `url(#g)`, names nothing the command line can make.
    #[test]
    fn a_colour_that_is_no_colour_is_refused() {
        for given in [
            "#d55e0",
            "notacolour",
            "#ggg",
            "rgb(1,2)",
            "url(#g)",
            "none",
            "",
        ] {
            let line = vec![
                "chr1:1-1000".to_string(),
                "--coverage".to_string(),
                "d.bg".to_string(),
                "--color".to_string(),
                given.to_string(),
            ];
            assert_eq!(
                parse(&line).unwrap_err().to_string(),
                format!(
                    "--color does not take {given:?}, only a colour, as '#d55e00', a CSS \
                     name such as DarkRed, or rgb(213,94,0)"
                ),
            );
        }
    }

    #[test]
    fn a_colour_carrying_an_xml_metacharacter_is_refused() {
        // The value is written into an SVG attribute as it stands, so this is
        // attribute injection and not merely a malformed file: `blue"` closed
        // the attribute early, and a value carrying `<` went further and put
        // elements of the caller's choosing into the document.
        for given in ["blue\"", "<script>", "red\" onload=\"x", "a&b", "it's"] {
            let args = vec![
                "chr1:1-1000".to_string(),
                "--coverage".to_string(),
                "d.bg".to_string(),
                "--color".to_string(),
                given.to_string(),
            ];
            let err = parse(&args).unwrap_err();
            assert!(
                matches!(
                    &err,
                    ArgError::BadValue {
                        flag: "--color",
                        ..
                    }
                ),
                "{given:?} was taken: {err}"
            );
        }
    }

    #[test]
    fn every_spelling_of_a_colour_still_goes_through() {
        for given in [
            "#d55e00",
            "#D55E00",
            "#d50",
            "#d55e0080",
            "blue",
            "DarkRed",
            "rgb(0,0,255)",
            "rgba(0, 0, 255, 0.5)",
            "hsl(24 100% 42%)",
        ] {
            let args = vec![
                "chr1:1-1000".to_string(),
                "--coverage".to_string(),
                "d.bg".to_string(),
                "--color".to_string(),
                given.to_string(),
            ];
            match parse(&args).unwrap() {
                Request::Draw(it) => assert_eq!(it.tracks[0].color.as_deref(), Some(given)),
                other => panic!("expected a figure, got {other:?}"),
            }
        }
    }

    #[test]
    fn a_width_no_renderer_could_draw_is_an_error_rather_than_a_panic() {
        // 1e308 used to reach an allocation of one column per pixel and abort
        // the process with `capacity overflow`. And one at or under nought,
        // which is no width, was drawn at the narrowest a figure can be,
        // with nothing said.
        for given in ["1e308", "inf", "nan", "1e15", "100001", "0", "-0", "-900"] {
            let err = parse(&args(&format!(
                "chr1:1-200 --coverage d.bg --width {given}"
            )))
            .unwrap_err();
            assert!(
                matches!(
                    &err,
                    ArgError::BadValue {
                        flag: "--width",
                        ..
                    }
                ),
                "{given:?} was taken: {err}"
            );
        }
        assert_eq!(
            draw("chr1:1-200 d.bg --width 100000").width,
            Some(100_000.0)
        );
    }

    #[test]
    fn a_region_longer_than_a_figure_is_drawn_over_is_an_error() {
        // The whole u64 range used to reach `vec![0.0; region.len() as usize]`
        // and abort the process with `capacity overflow`. The limit that was
        // put in front of it stopped that and was still four gigabases, which
        // is sixteen times what a 32-bit target can hold, so the same abort
        // came back the moment the crate was compiled for one.
        let err = parse(&args("chr1:1-18446744073709551615 --coverage d.bg")).unwrap_err();
        assert_eq!(
            err.to_string(),
            "\"chr1:1-18446744073709551615\" spans 18446744073709551615 bases, \
             and a figure is drawn over at most 268435455"
        );
        // A whole large sequence is an ordinary figure and stays one.
        assert_eq!(
            draw("chr1:1-248956422 d.bg").region.unwrap().len(),
            248_956_422
        );
    }

    #[test]
    fn a_mistyped_flag_is_answered_with_the_one_it_was_meant_to_be() {
        for (typed, meant) in [
            ("--coverge", "--coverage"),
            ("--colour", "--color"),
            ("-title", "--title"),
            ("--lable", "--label"),
            ("--hieght", "--height"),
            ("--varaints", "--variants"),
        ] {
            assert_eq!(nearest_flag(typed), Some(meant), "{typed}");
            let error = parse(&args(&format!("chr1:1-10 {typed} x"))).unwrap_err();
            assert_eq!(
                error.to_string(),
                format!("unknown flag {typed}; did you mean {meant}?")
            );
        }
        // Nothing close is nothing suggested, rather than a guess.
        for typed in ["--nonsense", "--gff", "--x"] {
            assert_eq!(nearest_flag(typed), None, "{typed}");
        }
    }

    /// One position is where someone looking at one variant starts, and it
    /// was refused as a locus written wrong. It is answered with a span
    /// around it once the files are read, where none names it: a sequence
    /// may be called so, as GRCh38's HLA contigs are.
    #[test]
    fn one_position_is_answered_with_a_span_around_it() {
        for (given, span) in [
            ("NC_1:18350", "NC_1:18,150-18,550"),
            ("NC_1:18,350", "NC_1:18,150-18,550"),
            ("chr1:150", "chr1:1-350"),
        ] {
            assert_eq!(
                draw(&format!("{given} x.bam")).named.as_deref(),
                Some(given)
            );
            let (sequence, position) = one_position(given).unwrap();
            let error = ArgError::OnePosition {
                given: given.to_string(),
                sequence: sequence.to_string(),
                position,
            };
            assert_eq!(
                error.to_string(),
                format!(
                    "{given} is one position, and a figure is drawn over a span, such as \
                     {span} around it"
                )
            );
        }
        // Position nought is no position, and is refused as a locus.
        let error = parse(&args("chr1:0 x.bam")).unwrap_err();
        assert!(matches!(error, ArgError::BadRegion(_)), "{error:?}");
    }

    #[test]
    fn another_tool_s_flag_is_answered_with_how_karyon_says_it() {
        for (typed, said) in [
            ("--vcf", "--variants FILE"),
            ("--bcf", "the VCF or BCF named on its own"),
            ("--metadata", "--traits FILE"),
            ("--region", "the place is the first word"),
            ("-r", "the place is the first word"),
            ("--gene", "the place is the first word"),
            ("--bam", "--pileup FILE"),
            ("--GFF3", "--features FILE"),
            ("--legend", "--no-legend"),
            ("--sample_sheet", "--traits FILE"),
            ("--png", "karyon writes SVG and PDF"),
            ("--dpi", "pdftoppm"),
            ("--pdf", "-o figure.pdf"),
        ] {
            let error = parse(&args(&format!("chr1:1-10 {typed} x"))).unwrap_err();
            let error = error.to_string();
            assert!(
                error.starts_with(&format!("unknown flag {typed}; ")),
                "{error}"
            );
            assert!(error.contains(said), "{typed}: {error}");
        }
        // A word no tool uses still says where the flags are listed.
        let error = parse(&args("chr1:1-10 --nonsense x")).unwrap_err();
        assert_eq!(
            error.to_string(),
            "unknown flag --nonsense; karyon --help lists the tracks, and karyon help \
             <track> the options each one takes"
        );
    }

    #[test]
    fn every_answer_to_another_tool_s_flag_names_flags_that_exist() {
        for (words, answer) in ELSEWHERE {
            for word in *words {
                let dashes = if word.len() == 1 { "-" } else { "--" };
                let flag = format!("{dashes}{word}");
                assert!(!FLAGS.contains(&flag.as_str()), "{flag} is karyon's own");
                assert_eq!(spelled_elsewhere(&flag), Some(*answer), "{flag}");
            }
            let named: Vec<&str> = answer
                .split(|c: char| c.is_whitespace() || c == ',' || c == ';')
                .filter(|token| token.starts_with('-') && token.len() > 1)
                .collect();
            for flag in named {
                assert!(FLAGS.contains(&flag), "{flag}, in: {answer}");
            }
        }
    }

    #[test]
    fn a_flag_and_its_value_may_be_joined_by_an_equals_sign() {
        let it = draw("chr1:1-10 --coverage=d.bg --label=depth --height=80 --title=a=b");
        assert_eq!(
            it.tracks[0].source,
            Some(Source::Path(PathBuf::from("d.bg")))
        );
        assert_eq!(it.tracks[0].label.as_deref(), Some("depth"));
        assert_eq!(it.tracks[0].height, Some(80.0));
        // Split at the first sign only, so a title holding one keeps it.
        assert_eq!(it.title.as_deref(), Some("a=b"));
    }

    #[test]
    fn help_after_a_track_flag_is_help_on_that_track() {
        assert!(matches!(
            parse(&args("chr1:1-10 --coverage d.bg --label x --help")).unwrap(),
            Request::HelpOn(topic) if topic == "--coverage"
        ));
        assert!(matches!(
            parse(&args("chr1:1-10 --help")).unwrap(),
            Request::Help
        ));
        assert!(matches!(
            parse(&args("help tree")).unwrap(),
            Request::HelpOn(topic) if topic == "tree"
        ));
        assert!(matches!(parse(&args("help")).unwrap(), Request::Help));
    }

    /// `completions` and `man` are commands as the first word, as `help` is,
    /// and places anywhere else, so a gene or a sequence of any of the three
    /// names is still drawn: written after a file, as the refusals say.
    #[test]
    fn a_command_is_the_first_word_and_a_place_after_a_file() {
        for (shell, word) in Shell::ALL {
            assert!(matches!(
                parse(&args(&format!("completions {word}"))).unwrap(),
                Request::Completions(asked) if asked == shell
            ));
        }
        assert!(matches!(parse(&args("man")).unwrap(), Request::Manual));
        let none = parse(&args("completions")).unwrap_err().to_string();
        assert!(none.contains("one shell, bash, zsh or fish"), "{none}");
        for (line, command) in [
            ("completions reads.bam", "completions"),
            ("completions tcsh", "completions"),
            ("completions bash reads.bam", "completions"),
            ("man reads.bam genes.gff3", "man"),
        ] {
            let said = parse(&args(line)).unwrap_err().to_string();
            assert!(
                said.contains(&format!("as in karyon genes.gff3 {command}")),
                "{line}: {said}"
            );
        }
        for word in ["help", "completions", "man"] {
            let it = draw(&format!("genes.gff3 {word}"));
            assert_eq!(it.named.as_deref(), Some(word));
            assert_eq!(it.tracks.len(), 1);
        }
    }

    #[test]
    fn a_file_named_on_its_own_is_the_track_its_name_says() {
        let it = draw("rpoB reads.bam genes.gff3 calls.vcf.gz tree.nwk --label phylogeny");
        let kinds: Vec<Kind> = it.tracks.iter().map(|track| track.kind).collect();
        assert_eq!(
            kinds,
            [Kind::Coverage, Kind::Features, Kind::Variants, Kind::Tree]
        );
        assert!(it.tracks.iter().all(|track| track.guessed));
        // An option after a file describes that file's track.
        assert_eq!(it.tracks[3].label.as_deref(), Some("phylogeny"));
        assert_eq!(it.named.as_deref(), Some("rpoB"));
        assert!(it.region.is_none());

        for (file, kind) in [
            ("reads.sam", Kind::Pileup),
            ("calls.bcf", Kind::Variants),
            ("genes.GTF.gz", Kind::Features),
            ("depth.bedgraph.gz", Kind::Coverage),
            ("ref.fna", Kind::Sequence),
            ("core.aln", Kind::Msa),
            ("pair.paf", Kind::Synteny),
            ("scan.assoc", Kind::Manhattan),
            ("scan.PHENO1.glm.linear", Kind::Manhattan),
            ("plink2.PHENO1.glm.logistic.hybrid", Kind::Manhattan),
            ("scan.PHENO1.glm.firth.gz", Kind::Manhattan),
            ("step1.regenie", Kind::Manhattan),
            ("run/SJ.out.tab", Kind::Junctions),
            ("hg38.cytoBand.txt", Kind::Ideogram),
            ("calls.bedmethyl", Kind::Methylation),
            ("plink2.vcor", Kind::Pairs),
        ] {
            assert_eq!(Kind::for_file(file), Some(kind), "{file}");
        }
        assert_eq!(Kind::for_file("samples.tsv"), None);

        // A flag in front still chooses the kind, and the file keeps it.
        let chosen = draw("chr1:1-100 --pileup reads.bam");
        assert_eq!(chosen.tracks[0].kind, Kind::Pileup);
        assert!(!chosen.tracks[0].guessed);
    }

    /// An index named on its own is refused before any file is opened,
    /// naming the file it indexes. Looked for as a place, it was refused as
    /// no gene and no sequence.
    #[test]
    fn an_index_named_on_its_own_names_the_file_it_indexes() {
        for (word, file) in [
            ("calls.vcf.gz.tbi", Some("calls.vcf.gz")),
            ("calls.vcf.gz.csi", Some("calls.vcf.gz")),
            ("data/reads.bam.bai", Some("data/reads.bam")),
            ("reads.bai", Some("reads.bam")),
            ("aln.CRAI", Some("aln.cram")),
            ("ref.fa.fai", Some("ref.fa")),
            ("ref.fa.gz.gzi", Some("ref.fa.gz")),
            ("calls.tbi", None),
        ] {
            match parse(&args(&format!("chr1:1-100 {word}"))) {
                Err(ArgError::IndexNamed { index, file: named }) => {
                    assert_eq!((index.as_str(), named.as_deref()), (word, file), "{word}");
                }
                other => panic!("{word}: {other:?}"),
            }
        }
        assert_eq!(
            parse(&args("chr1:1-100 calls.vcf.gz.tbi"))
                .unwrap_err()
                .to_string(),
            "calls.vcf.gz.tbi is an index, and karyon reads it from beside the file it \
             indexes; name calls.vcf.gz instead"
        );
        // A gene may be called anything without a dot in it.
        assert!(parse(&args("tbi calls.vcf.gz")).is_ok());
    }

    #[test]
    fn a_file_whose_name_says_nothing_is_asked_for_its_track() {
        for word in ["samples.tsv", "values.txt", "-"] {
            let error = parse(&args(&format!("chr1:1-100 {word}"))).unwrap_err();
            assert!(matches!(error, ArgError::Unplaced(_)), "{word}: {error:?}");
            assert!(error.to_string().contains("--traits"), "{error}");
        }
    }

    #[test]
    fn a_rename_is_one_name_for_another_and_never_two() {
        let it = draw("chr1:1-10 d.bg --rename 1=NC_1,2=NC_2 --rename 3=NC_3 --rename 1=NC_1");
        assert_eq!(
            it.renames,
            [
                ("1".to_string(), "NC_1".to_string()),
                ("2".to_string(), "NC_2".to_string()),
                ("3".to_string(), "NC_3".to_string()),
            ]
        );
        let error = parse(&args("chr1:1-10 --rename 1=A --rename 1=B")).unwrap_err();
        assert_eq!(
            error.to_string(),
            "--rename names 1 twice, as A and as B; a sequence is one of them"
        );
        for bad in ["1", "=NC_1", "1=", "1=NC_1,2"] {
            let error = parse(&args(&format!("chr1:1-10 --rename {bad}"))).unwrap_err();
            assert!(
                matches!(
                    error,
                    ArgError::BadValue {
                        flag: "--rename",
                        ..
                    }
                ),
                "{bad}: {error:?}"
            );
        }
    }

    /// Colours are written column first, then each value and its colour, and
    /// the flag again adds to the same column or starts another. A colour is
    /// `#` and six digits, kept in small letters.
    #[test]
    fn colors_are_a_column_its_values_and_six_digit_colours() {
        let it = draw(
            "--tree t.nwk --traits s.tsv --colors country=Peru:#E7298A,Kenya:#1b9e77 \
             --colors lineage=L4.2:x:#b78a2c --colors=country=Spain:#e6ab02,Peru:#e7298a",
        );
        let pair = |value: &str, color: &str| (value.to_string(), color.to_string());
        assert_eq!(
            it.colors,
            [
                (
                    "country".to_string(),
                    vec![
                        pair("Peru", "#e7298a"),
                        pair("Kenya", "#1b9e77"),
                        pair("Spain", "#e6ab02"),
                    ]
                ),
                // A value may hold a colon; the colour is after the last.
                ("lineage".to_string(), vec![pair("L4.2:x", "#b78a2c")]),
            ]
        );
        for bad in [
            "country",
            "country=",
            "=Peru:#e7298a",
            "country=Peru",
            "country=Peru:#d55",
            "country=Peru:red",
            "country=:#e7298a",
            "country=Peru:#e7298a,Kenya",
            "#d55e00",
        ] {
            let error = parse(&args(&format!(
                "--tree t.nwk --traits s.tsv --colors {bad}"
            )))
            .unwrap_err();
            assert!(
                matches!(
                    error,
                    ArgError::BadValue {
                        flag: "--colors",
                        ..
                    }
                ),
                "{bad}: {error:?}"
            );
            // The one-colour flag is named, for the reader who meant it.
            assert!(error.to_string().ends_with("is --color"), "{error}");
        }
    }

    /// A value may hold a comma, as a place written `Korea, Rep.` does: a
    /// pair ends at its colour, so a piece with no colon is the start of the
    /// value the next piece ends. A piece with a colon is a pair, and a value
    /// with no colour after it is still refused.
    #[test]
    fn a_value_that_holds_a_comma_takes_a_colour() {
        let parsed = |colors: &str| {
            let mut line = args("--tree t.nwk --traits s.tsv --colors");
            line.push(colors.to_string());
            parse(&line)
        };
        let Ok(Request::Draw(it)) =
            parsed("country=Korea, Rep.:#AA0000,Peru:#e7298a, Congo,DR:#1b9e77")
        else {
            panic!("refused")
        };
        let pair = |value: &str, color: &str| (value.to_string(), color.to_string());
        assert_eq!(
            it.colors,
            [(
                "country".to_string(),
                vec![
                    pair("Korea, Rep.", "#aa0000"),
                    pair("Peru", "#e7298a"),
                    pair("Congo,DR", "#1b9e77"),
                ]
            )]
        );
        for bad in [
            "country=Korea, Rep.",
            "country=Peru:#e7298a,Korea, Rep.",
            "country=Peru:red,Kenya:#1b9e77",
            "country=Korea, Rep.:#d55",
        ] {
            assert!(
                matches!(
                    parsed(bad),
                    Err(ArgError::BadValue {
                        flag: "--colors",
                        ..
                    })
                ),
                "{bad}"
            );
        }
    }

    /// One value in two colours is a choice nobody made, and the same colour
    /// twice is one.
    #[test]
    fn a_value_given_two_colours_is_refused() {
        let error = parse(&args(
            "--tree t.nwk --traits s.tsv --colors country=Peru:#e7298a \
             --colors country=Peru:#1b9e77",
        ))
        .unwrap_err();
        assert_eq!(
            error.to_string(),
            "--colors paints country Peru twice, as #e7298a and as #1b9e77; a value takes \
             one colour"
        );
        let it = draw("--tree t.nwk --traits s.tsv --colors country=Peru:#e7298a,Peru:#E7298A");
        assert_eq!(it.colors[0].1.len(), 1);
    }

    /// Colours with no sheet to paint are refused before a file is read,
    /// wherever on the line the flag is written.
    #[test]
    fn colors_without_a_traits_sheet_are_refused() {
        for line in [
            "--tree t.nwk --colors country=Peru:#e7298a",
            "--colors country=Peru:#e7298a --tree t.nwk",
            "chr1:1-10 --coverage d.bg --colors country=Peru:#e7298a",
        ] {
            let error = parse(&args(line)).unwrap_err();
            assert!(matches!(error, ArgError::ColorsWithoutTraits), "{line}");
            assert_eq!(
                error.to_string(),
                "--colors paints the values of a --traits sheet, and no track here has one: \
                 add --traits samples.tsv after the track whose rows it describes"
            );
        }
        // Before the track and its sheet is as good as after them.
        let it = draw("--colors country=Peru:#e7298a --tree t.nwk --traits s.tsv");
        assert_eq!(it.colors.len(), 1);
    }

    /// `--color` is one colour for a track, and a value that is `--colors`
    /// with a letter lost names the flag it was meant for, on a track that
    /// takes a colour and on one that does not.
    #[test]
    fn a_track_s_colour_written_as_a_column_s_names_colors() {
        for line in [
            "chr1:1-10 --coverage d.bg --color country=Peru:#e7298a",
            "--tree t.nwk --traits s.tsv --color country=Peru:#e7298a",
        ] {
            let error = parse(&args(line)).unwrap_err();
            assert!(
                matches!(
                    error,
                    ArgError::BadValue {
                        flag: "--color",
                        ..
                    }
                ),
                "{line}: {error:?}"
            );
            assert!(error.to_string().ends_with("from --colors"), "{error}");
        }
        assert_eq!(
            nearest_flag("--colours"),
            Some("--colors"),
            "the British spelling"
        );
        assert_eq!(nearest_flag("--colour"), Some("--color"));
    }

    /// Another tool's word for colours by value finds `--colors`, and its
    /// words for transcription units find the flag that draws their start
    /// and leader, since no flag draws a unit's terminator.
    #[test]
    fn palettes_and_transcription_units_are_answered_by_name() {
        for word in ["--palette", "--colormap", "--colour-map"] {
            let answer = spelled_elsewhere(word).unwrap_or_else(|| panic!("{word}"));
            assert!(answer.contains("--colors COLUMN=VALUE:#rrggbb"), "{answer}");
        }
        for word in [
            "--tss",
            "--operons",
            "--terminators",
            "--transcription-units",
        ] {
            let answer = spelled_elsewhere(word).unwrap_or_else(|| panic!("{word}"));
            assert!(
                answer.starts_with("transcripts are --features FILE"),
                "{answer}"
            );
        }
    }

    #[test]
    fn a_word_is_a_locus_a_gene_or_a_sequence() {
        assert!(draw("chr1:1-100 --coverage d.bg").region.is_some());
        assert_eq!(
            draw("NC_000962.3 reads.bam").named.as_deref(),
            Some("NC_000962.3")
        );
        // Written as a locus and wrong, it is refused as one rather than
        // looked up as a gene called that.
        for bad in ["chr1:0-100", "chr1:200-100", "chr1:1-"] {
            let error = parse(&args(&format!("{bad} --coverage d.bg"))).unwrap_err();
            assert!(matches!(error, ArgError::BadRegion(_)), "{bad}: {error:?}");
        }
        // Two places are two panels, whichever way each is written.
        let two = draw("rpoB katG reads.bam");
        assert_eq!(two.more, [Place::Named("katG".to_string())]);
        // No place at all, and a track that is drawn in one.
        let error = parse(&args("calls.vcf genes.gff3")).unwrap_err();
        assert!(
            matches!(&error, ArgError::PlaceFirst { file, .. } if file == "calls.vcf"),
            "{error:?}"
        );
    }

    /// `--panel-columns` takes a whole number of columns for a line of
    /// several places, once, and is refused for a line of one.
    #[test]
    fn panel_columns_lay_out_several_places_and_only_several() {
        assert_eq!(
            draw("rpoB katG reads.bam --panel-columns 2").panel_columns,
            Some(2)
        );
        assert_eq!(draw("rpoB katG reads.bam").panel_columns, None);
        assert_eq!(
            draw("--panel-columns=3 rpoB katG reads.bam").panel_columns,
            Some(3)
        );
        let one = parse(&args("rpoB reads.bam --panel-columns 2")).unwrap_err();
        assert!(matches!(one, ArgError::ColumnsOfOnePlace), "{one:?}");
        assert!(one.to_string().contains("--panel-columns 2"), "{one}");
        // A line of no place is not told it names one.
        for line in [
            "sampleA.bw --panel-columns 2",
            "--tree tree.nwk --panel-columns 2",
        ] {
            let none = parse(&args(line)).unwrap_err();
            assert!(
                matches!(none, ArgError::ColumnsWithoutPlace),
                "{line}: {none:?}"
            );
            assert!(!none.to_string().contains("one place"), "{line}: {none}");
            assert!(none.to_string().contains("names none"), "{line}: {none}");
        }
        for bad in ["0", "two", "1.5", "101"] {
            let error =
                parse(&args(&format!("rpoB katG reads.bam --panel-columns {bad}"))).unwrap_err();
            assert!(
                matches!(
                    error,
                    ArgError::BadValue {
                        flag: "--panel-columns",
                        ..
                    }
                ),
                "{bad}: {error:?}"
            );
        }
        let twice = parse(&args(
            "rpoB katG reads.bam --panel-columns 2 --panel-columns 3",
        ))
        .unwrap_err();
        assert!(matches!(twice, ArgError::Twice { .. }), "{twice:?}");
        // `--columns` stays a sheet's, and says so.
        let traits = parse(&args("rpoB katG reads.bam --columns 2")).unwrap_err();
        assert!(!matches!(traits, ArgError::ColumnsOfOnePlace), "{traits:?}");
    }

    #[test]
    fn the_key_is_drawn_unless_it_is_asked_not_to_be() {
        assert!(draw("--tree t.nwk").legend);
        assert!(!draw("--tree t.nwk --no-legend").legend);
    }

    #[test]
    fn a_missing_region_is_its_own_message() {
        let err = parse(&args("--features genes.gff3")).unwrap_err();
        assert!(err.to_string().contains("the first argument is the place"));
    }

    /// A file and nothing else is what a first try looks like. It is answered
    /// with its own line and the word it lacked, in a command that parses.
    #[test]
    fn a_file_with_no_place_is_answered_with_the_line_that_draws_it() {
        for (line, shown) in [
            ("genes.gff3", "karyon chr1 genes.gff3"),
            ("calls.vcf.gz", "karyon chr1 calls.vcf.gz"),
            ("--features genes.gff3", "karyon chr1 --features genes.gff3"),
            ("--tree t.nwk genes.gff3", "karyon chr1 genes.gff3"),
            ("ref.fa", "karyon chr1 ref.fa"),
        ] {
            let said = parse(&args(line)).unwrap_err().to_string();
            assert!(said.contains(&format!("{shown} draws")), "{line}: {said}");
            draw(shown.strip_prefix("karyon ").unwrap());
            let aligned = said.contains("karyon --msa ref.fa draws it with no place");
            assert_eq!(aligned, line == "ref.fa", "{line}: {said}");
        }
        draw("--msa ref.fa");
    }

    /// A tree is not drawn in a window, and a command line of trees was made
    /// to invent one, `x:1-1`, which the figure then printed as its locus.
    #[test]
    fn a_figure_of_phylogenies_and_site_panels_names_no_region() {
        for line in [
            "--tree t.nwk",
            "--tree t.nwk --traits s.tsv --projection circular",
            "--tanglegram a.nwk --against b.nwk",
            "--snps aln.fa",
            "--tree t.nwk --snps aln.fa",
            "--msa aln.fa",
            "--logo aln.fa",
            "--msa aln.fa --tree t.nwk",
        ] {
            let invocation = draw(line);
            assert!(invocation.region.is_none(), "{line} kept a region");
        }
        // One track drawn in a window, and the window has to be named.
        for line in [
            "--tree t.nwk --coverage d.bg",
            "--axis",
            "--msa aln.fa --coverage d.bg",
        ] {
            let err = parse(&args(line)).unwrap_err();
            assert!(matches!(err, ArgError::NoRegion), "{line}: {err}");
            assert!(err.to_string().contains("--tree"), "{err}");
        }
        // And a region given to a tree is still taken, so no command line
        // that worked stops working.
        assert!(draw("tree:1-1 --tree t.nwk").region.is_some());
    }

    /// `--axis` beside a track that is its own place puts that track's ruler
    /// where the flag sits, counting columns or weeks, as it does where the
    /// place is written: `--msa aln.fasta --axis` was refused with a message
    /// saying a figure of alignments goes without a place. Beside nothing
    /// but phylogenies and variable sites it measures nothing, and is refused
    /// saying so, with a place written or without.
    #[test]
    fn a_ruler_goes_where_axis_sits_over_a_track_that_is_its_own_place() {
        for line in [
            "--msa aln.fa --axis",
            "--axis --frequencies counts.tsv",
            "--logo aln.fa --axis",
            "--selection fel.csv --axis",
            "--squiggle r.slow5 --axis",
            "--phylodynamics sky.tsv --axis --tree t.nwk",
        ] {
            let it = draw(line);
            assert!(it.region.is_none(), "{line}");
            assert!(!it.axis, "{line}: the automatic ruler is the flag's");
        }
        for line in [
            "--tree t.nwk --axis",
            "--axis --snps aln.fa",
            "--tanglegram a.nwk --against b.nwk --axis",
            "chr1:1-100 --tree t.nwk --axis",
        ] {
            let said = parse(&args(line)).unwrap_err().to_string();
            assert!(
                said.starts_with(
                    "--axis measures the place a figure is drawn over, and nothing in this one \
                     is drawn over a place: a phylogeny's x is a branch length"
                ),
                "{line}: {said}"
            );
        }
        // A track drawn over a place still needs one written, ruler or not.
        for line in [
            "--msa aln.fa --features g.gff3 --axis",
            "--msa aln.fa --ideogram c.txt --axis",
        ] {
            assert!(
                matches!(
                    parse(&args(line)).unwrap_err(),
                    ArgError::PlaceFirst { flag: Some(_), .. }
                ),
                "{line}"
            );
        }
    }

    /// Several places for a figure drawn over none drew the same tree once
    /// each, in panels with no names, and a place with nothing to draw over
    /// it drew a bare ruler, or with `--no-axis` an empty image: both are
    /// refused saying why.
    #[test]
    fn places_with_nothing_drawn_over_them_are_refused() {
        let said = parse(&args("S01:1-10 S02:1-10 tree.nwk"))
            .unwrap_err()
            .to_string();
        assert_eq!(
            said,
            "this line names 2 places, which draw a panel each, and nothing in this figure is \
             drawn over a place: a phylogeny's x is a branch length, and a panel of variable \
             sites' a site index; leave the places out"
        );
        for (line, place) in [
            ("NC_000962.3:1-1000", "NC_000962.3:1-1000"),
            (
                "NC_000962.3:1-1,000 --no-axis --title x",
                "NC_000962.3:1-1000",
            ),
            (
                "NC_000962.3:1-1000 NC_000962.3:2001-3000",
                "NC_000962.3:1-1000",
            ),
        ] {
            assert_eq!(
                parse(&args(line)).unwrap_err().to_string(),
                format!(
                    "{place} is a place, and the line names nothing to draw over it: write the \
                     files after it, as karyon {place} reads.bam genes.gff3"
                ),
                "{line}"
            );
        }
        // A ruler alone is something to draw, and is drawn; a gene's name
        // alone is looked for in the files, and refused once they are read.
        assert_eq!(draw("NC_000962.3:1-1000 --axis").tracks.len(), 1);
        assert!(draw("rpoB").tracks.is_empty());
    }
    #[test]
    fn an_option_after_the_wrong_file_names_the_file_it_belongs_to() {
        // Options describe the file just before them, so a threshold written
        // after the genes went to the genes, which have no use for one, and
        // the refusal named the genes and not the scan that wanted it.
        let error = parse(&args(
            "NC_1:1-100 gwas.assoc genes.gff3 --threshold genome-wide",
        ))
        .unwrap_err();
        assert_eq!(
            error.to_string(),
            "--threshold means nothing to a features track; it is an option of gwas.assoc, \
             so write it right after gwas.assoc"
        );
        // Written with an equals sign, and after a file two tracks back.
        let error = parse(&args(
            "NC_1:1-100 reads.bam genes.gff3 calls.vcf --aggregate=min",
        ))
        .unwrap_err();
        assert!(
            matches!(&error, ArgError::Misplaced { flag, belongs, .. }
                if *flag == "--aggregate" && belongs == "reads.bam"),
            "{error:?}"
        );
        // With no earlier track that takes it, the refusal stays as it was.
        let error = parse(&args("NC_1:1-100 genes.gff3 --aggregate min")).unwrap_err();
        assert!(
            matches!(error, ArgError::WrongTrack { flag, .. } if flag == "--aggregate"),
            "{error:?}"
        );
        // A colour, a height or a scale after a track that could have one was
        // written for that track, and is not sent to an earlier one: the
        // genes would have taken the colour meant for the genotypes, and the
        // depth the height meant for the reads.
        for (line, flag) in [
            (
                "NC_1:1-100 genes.gff3 --genotypes calls.vcf --color #8b0000",
                "--color",
            ),
            (
                "NC_1:1-100 reads.bam --pileup reads.bam --height 40",
                "--height",
            ),
            ("NC_1:1-100 depth.bedgraph calls.vcf --max 0.5", "--max"),
            ("NC_1:1-100 depth.bedgraph calls.vcf --log", "--log"),
        ] {
            let error = parse(&args(line)).unwrap_err();
            assert!(
                matches!(error, ArgError::WrongTrack { flag: said, .. } if said == flag),
                "{line}: {error:?}"
            );
        }
        // A scale's top after a track with no scale is still sent on.
        let error = parse(&args("NC_1:1-100 depth.bedgraph genes.gff3 --max 30")).unwrap_err();
        assert!(
            matches!(&error, ArgError::Misplaced { flag, belongs, .. }
                if *flag == "--max" && belongs == "depth.bedgraph"),
            "{error:?}"
        );
        // And the grammar is asked, not a copy of it.
        assert!(takes(Kind::Manhattan, "--threshold", Some("genome-wide")));
        assert!(!takes(Kind::Features, "--threshold", Some("genome-wide")));
        assert!(takes(Kind::Msa, "--with-tree", Some("t.nwk")));
        assert!(!takes(Kind::Coverage, "--with-tree", Some("t.nwk")));
    }

    #[test]
    fn focus_takes_a_clade_a_tip_or_a_pair_and_refuses_the_rest() {
        let focus = |value: &str| {
            parse(&args(&format!("tree:1-1 --tree t.nwk --focus {value}"))).map(|request| {
                match request {
                    Request::Draw(invocation) => invocation.tracks[0].focus.clone(),
                    other => panic!("expected a figure, got {other:?}"),
                }
            })
        };
        assert_eq!(
            focus("outbreak").unwrap(),
            Some(vec!["outbreak".to_string()])
        );
        assert_eq!(
            focus("A,B").unwrap(),
            Some(vec!["A".to_string(), "B".to_string()])
        );
        // Spaces round a comma survive, for the reader who quotes them. It
        // is spelled out as one word here because a shell would have done
        // that, and a helper that splits on spaces would not.
        let spaced: Vec<String> = ["tree:1-1", "--tree", "t.nwk", "--focus", "A, B"]
            .iter()
            .map(|word| word.to_string())
            .collect();
        match parse(&spaced).unwrap() {
            Request::Draw(invocation) => assert_eq!(
                invocation.tracks[0].focus,
                Some(vec!["A".to_string(), "B".to_string()])
            ),
            other => panic!("expected a figure, got {other:?}"),
        }
        // Three names name no clade: two pick one out and a third can only
        // agree or contradict.
        let refused = focus("A,B,C").unwrap_err().to_string();
        assert!(refused.contains("--focus"), "{refused}");
        assert!(
            refused.contains("two tip names"),
            "the refusal says what it wanted: {refused}"
        );
        assert!(focus(",").is_err(), "a comma alone names nothing");
    }

    #[test]
    fn focus_means_nothing_to_a_track_that_is_not_a_tree() {
        let refused = parse(&args(
            "NC_000962.3:1-1000 --coverage depth.bedgraph --focus A",
        ))
        .unwrap_err()
        .to_string();
        assert!(refused.contains("--focus"), "{refused}");
        assert!(refused.contains("coverage"), "{refused}");
    }
    #[test]
    fn the_three_marks_a_phylogeny_carries_land_only_on_a_phylogeny() {
        let it = draw(concat!(
            "tree:1-1 --tree t.nwk --color-by lineage --tip-color-by country ",
            "--support-style both --threshold 0.9 --no-scale-bar"
        ));
        assert_eq!(it.tracks[0].color_by.as_deref(), Some("lineage"));
        assert_eq!(it.tracks[0].tip_color_by.as_deref(), Some("country"));
        assert_eq!(it.tracks[0].support_style, Some(TreeSupport::Both));
        assert_eq!(it.tracks[0].threshold, Some(Threshold::At(0.9)));
        assert!(it.tracks[0].no_scale_bar);

        for flag in [
            "--color-by lineage",
            "--tip-color-by country",
            "--support-style both",
            "--no-scale-bar",
        ] {
            let line = format!("chr1:1-1000 --coverage d.bg {flag}");
            let refused = parse(&args(&line)).unwrap_err().to_string();
            assert!(refused.contains("coverage"), "{line}: {refused}");
        }

        // A word the styles do not have is refused against the ones they do,
        // rather than quietly drawing nothing.
        let refused = parse(&args("tree:1-1 --tree t.nwk --support-style loud"))
            .unwrap_err()
            .to_string();
        assert!(
            refused.contains("none, symbols, labels or both"),
            "{refused}"
        );
    }

    /// `--carrying` asks who carries a change, and the changes are kept under a
    /// key the tool that wrote the tree chose, which only `--mutations` names.
    /// Without it the question was put to an annotation named after the change
    /// itself, which no node carries, and the tree came out exactly as it would
    /// have with the flag left off.
    #[test]
    fn a_change_is_refused_without_the_key_the_changes_are_kept_under() {
        let error = parse(&args("tree:1-1 --tree t.nwk --carrying S:D614G")).unwrap_err();
        assert_eq!(
            error.to_string(),
            "--carrying needs --mutations, which names the annotation the changes are kept under"
        );

        // Late, so the key may be named on either side of the change.
        for line in [
            "tree:1-1 --tree t.nwk --mutations muts --carrying S:D614G",
            "tree:1-1 --tree t.nwk --carrying S:D614G --mutations muts",
        ] {
            let it = draw(line);
            assert_eq!(it.tracks[0].carrying.as_deref(), Some("S:D614G"), "{line}");
        }
    }

    /// The other way round: `--mutations` names where the changes are kept,
    /// and only `--carrying` asks anything of them. Alone it read them, found
    /// them and drew the tree byte for byte as it would have with the flag
    /// left off.
    #[test]
    fn a_key_is_refused_without_a_change_to_look_for() {
        let error = parse(&args("tree:1-1 --tree t.nwk --mutations muts")).unwrap_err();
        assert_eq!(
            error.to_string(),
            "--mutations needs --carrying, which names the change to mark the carriers of"
        );
    }

    /// Three tracks read more than one format, and they do not read the same
    /// ones. Anywhere else `--format` parsed and went nowhere, and so did a
    /// signal word after an interval track, where the guess between BED and
    /// GFF3 runs as though nothing had been written.
    #[test]
    fn a_format_is_refused_where_nothing_reads_it() {
        let refusal = |line: &str| parse(&args(line)).unwrap_err().to_string();
        assert_eq!(
            refusal("chr1:1-1000 --variants v.vcf --format bed"),
            "--format means nothing to a variants track"
        );
        assert_eq!(
            refusal("chr1:1-1000 --windows w.bg --format bedgraph"),
            "--format means nothing to a windows track"
        );
        assert_eq!(
            refusal("chr1:1-1000 --features g.bed --format depth"),
            "--format does not take \"depth\", only bed or gff3 for a feature track"
        );
        assert_eq!(
            refusal("chr1:1-1000 --loci l.bed --links h.tsv --format values"),
            "--format does not take \"values\", only bed or gff3 for a locus track"
        );
        assert_eq!(
            refusal("chr1:1-1000 --coverage d.bg --format gff3"),
            "--format does not take \"gff3\", only bedgraph, depth or values for a coverage track"
        );

        // And each of the three takes the words that are its own.
        for (line, format) in [
            ("chr1:1-1000 --coverage d.txt --format depth", Format::Depth),
            ("chr1:1-1000 --features g.txt --format gff3", Format::Gff3),
            (
                "chr1:1-1000 --loci l.txt --links h.tsv --format bed",
                Format::Bed,
            ),
        ] {
            assert_eq!(draw(line).tracks[0].format, Some(format), "{line}");
        }
    }

    /// A track of genotype rows takes what the other tracks of rows take,
    /// and not what a band sized by `--height` or coloured by `--color`
    /// does: the key names its colours, as a matrix's does.
    #[test]
    fn genotypes_takes_the_options_of_a_track_of_rows() {
        for (flag, value) in [
            ("--label", Some("cohort")),
            ("--row-height", Some("8")),
            ("--max-rows", Some("all")),
            ("--no-names", None),
            ("--traits", Some("s.tsv")),
            ("--with-tree", Some("t.nwk")),
            ("--sample", Some("S1,S2")),
        ] {
            assert!(takes(Kind::Genotypes, flag, value), "{flag}");
        }
        for (flag, value) in [
            ("--height", Some("80")),
            ("--style", Some("tick")),
            ("--color", Some("#d55e00")),
            ("--threshold", Some("1")),
        ] {
            assert!(!takes(Kind::Genotypes, flag, value), "{flag}");
        }
        let line = draw("chr1:1-100 --genotypes c.vcf --traits s.tsv --columns lineage,host");
        assert_eq!(
            line.tracks[0].columns.as_deref(),
            Some(&["lineage".to_string(), "host".to_string()][..])
        );
        // A VCF named on its own is still its calls.
        assert_eq!(Kind::for_file("cohort.vcf.gz"), Some(Kind::Variants));
        assert!(Kind::Genotypes.needs_region());
    }

    /// After `--genotypes`, `--sample` is the rows to draw in the order to
    /// draw them. A list of nothing would draw no rows, and a name twice one
    /// sample on two rows; after `--copy-number` it stays one name.
    #[test]
    fn sample_after_genotypes_takes_a_list_and_refuses_an_empty_or_repeated_one() {
        let line = draw("chr1:1-100 --genotypes c.vcf --sample S3,S1");
        assert_eq!(line.tracks[0].sample.as_deref(), Some("S3,S1"));
        for bad in [",", " , ", "S1,S2,S1"] {
            let mut words = args("chr1:1-100 --genotypes c.vcf --sample");
            words.push(bad.to_string());
            let error = parse(&words).unwrap_err();
            assert!(
                matches!(
                    error,
                    ArgError::BadValue {
                        flag: "--sample",
                        ..
                    }
                ),
                "{bad:?}: {error:?}"
            );
        }
        let copies = draw("chr1:1-100 --copy-number s.cns --ploidy 2 --sample S1,S1");
        assert_eq!(copies.tracks[0].sample.as_deref(), Some("S1,S1"));
        let error = parse(&args("chr1:1-100 --variants c.vcf --sample S1")).unwrap_err();
        assert!(
            matches!(
                error,
                ArgError::WrongTrack {
                    flag: "--sample",
                    ..
                }
            ),
            "{error:?}"
        );
    }

    /// The one `--shade` of a command line, as it was read.
    fn shade_of(value: &str) -> Shading {
        let it = draw(&format!("chr1:1-10000 d.bg --shade {value}"));
        assert_eq!(it.shades.len(), 1, "{value}");
        it.shades[0].clone()
    }

    #[test]
    fn a_shade_is_a_locus_a_base_a_span_or_a_gene_with_an_optional_name() {
        assert_eq!(
            shade_of("chr1:1,001-2,000").place,
            ShadePlace::Locus(Region::new("chr1", 1_000, 2_000).unwrap())
        );
        assert_eq!(
            shade_of("chr1:1,500").place,
            ShadePlace::Locus(Region::new("chr1", 1_499, 1_500).unwrap())
        );
        assert_eq!(shade_of("120-180").place, ShadePlace::Along(119, 180));
        assert_eq!(shade_of("120..180").place, ShadePlace::Along(119, 180));
        assert_eq!(
            shade_of("chr1:120..180").place,
            ShadePlace::Locus(Region::new("chr1", 119, 180).unwrap())
        );
        assert_eq!(
            shade_of("chr1:1k-1.5k").place,
            ShadePlace::Locus(Region::new("chr1", 999, 1_500).unwrap())
        );
        assert_eq!(shade_of("2k").place, ShadePlace::Along(1_999, 2_000));
        // A gene whose name has a colon or two dots in it is still one.
        for gene in ["HLA-DRA", "orf1:a", "a..b"] {
            assert_eq!(shade_of(gene).place, ShadePlace::Gene(gene.to_string()));
        }
        assert_eq!(shade_of("150").place, ShadePlace::Along(149, 150));
        let gene = shade_of("katG=target");
        assert_eq!(gene.place, ShadePlace::Gene("katG".to_string()));
        assert_eq!(gene.name.as_deref(), Some("target"));
        assert_eq!(gene.given, "katG=target");
        assert_eq!(shade_of("katG").name, None);
        assert_eq!(shade_of("katG=").name, None, "an empty name is none");
        // Joined by an equals sign to the flag, which splits at the first.
        let joined = draw("chr1:1-10000 d.bg --shade=chr1:1-2=x");
        assert_eq!(
            joined.shades[0].place,
            ShadePlace::Locus(Region::new("chr1", 0, 2).unwrap())
        );
        assert_eq!(joined.shades[0].name.as_deref(), Some("x"));
    }

    #[test]
    fn a_shade_written_wrong_is_refused_by_what_it_looks_like() {
        let refused = |value: &str| -> String {
            parse(&args(&format!("chr1:1-10000 d.bg --shade {value}")))
                .unwrap_err()
                .to_string()
        };
        for wrong in ["chr1:0-5", "chr1:5-1", "chr1:0"] {
            let said = refused(wrong);
            assert!(
                said.contains("counted from 1, as chr1:1,001-2,000"),
                "{said}"
            );
        }
        assert!(refused("0-5").contains("counted from 1, as 120-180"));
        // A span but for how it is written, and no gene to look up.
        for named in ["chr1:100-200:peak", "100-200:peak", "chr1:1k-2k:peak"] {
            let said = refused(named);
            assert!(said.contains("as chr1:1,001-2,000=peak"), "{said}");
        }
        for dashed in ["chr1:100\u{2013}200", "100\u{2013}200"] {
            let said = refused(dashed);
            assert!(said.contains("a hyphen between its ends"), "{said}");
        }
        assert!(refused("9-5").contains("counted from 1, as 120-180"));
        // A file is a track, and a shade reads none, the pipe included.
        for file in ["genes.bed", "regions.tsv", "peaks.bed.gz", "-"] {
            let said = refused(file);
            assert!(said.contains("--features FILE"), "{file}: {said}");
        }
        let said = refused("cladogram");
        assert!(said.contains("--shape takes cladogram"), "{said}");
        // A flag where the place should be is the place left out.
        let said = parse(&args("chr1:1-10000 d.bg --shade --label x")).unwrap_err();
        assert!(
            matches!(&said, ArgError::ValueAfter { flag: "--shade", next } if next == "--label"),
            "{said:?}"
        );
    }

    #[test]
    fn the_shade_flag_goes_anywhere_and_again_and_is_never_the_place() {
        // Before the place, with a place's spelling, after a track, and again.
        let it = draw(
            "--shade chr1:100-200=first chr1:1-10000 d.bg --label depth --shade 300-400 \
             genes.gff3",
        );
        assert_eq!(it.region, Some(Region::new("chr1", 0, 10_000).unwrap()));
        assert_eq!(it.shades.len(), 2);
        assert_eq!(it.shades[0].name.as_deref(), Some("first"));
        assert_eq!(it.shades[1].place, ShadePlace::Along(299, 400));
        assert_eq!(it.tracks.len(), 2);
        assert_eq!(it.tracks[0].label.as_deref(), Some("depth"));
        assert!(it.more.is_empty(), "a shade was taken for a panel");
        // It reads no file, so a page holding the files is told of none.
        assert_eq!(it.files().len(), 2);
        // And it is a flag the program answers to, not a misspelt --shape.
        assert!(FLAGS.contains(&"--shade"));
    }

    #[test]
    fn highlight_with_a_locus_is_answered_with_shade() {
        let answer = |line: &str| parse(&args(line)).unwrap_err().to_string();
        for line in [
            "chr1:1-10000 --coverage d.bg --highlight chr1:100-200",
            "chr1:1-10000 --highlight chr1:100-200",
            "chr1:1-10000 d.bg --highlight chr1:1,000-2,000",
            "chr1:1-10000 d.bg --highlight chr1:1,500",
        ] {
            let said = answer(line);
            assert!(
                said.starts_with("--highlight marks clades of a --tree"),
                "{said}"
            );
            assert!(said.contains("write --shade chr1:"), "{said}");
        }
        // After a tree it still means clades, commas and all.
        let tree = draw("chr1:1-10000 d.bg --tree t.nwk --highlight A,B");
        assert_eq!(tree.tracks[1].highlight, ["A", "B"]);
        // A place after --shape is pointed at --shade too.
        let said = answer("--tree t.nwk --shape chr1:100-200");
        assert!(said.contains("--shade"), "{said}");
        // And another tool's name for it says how karyon says it.
        let said = answer("chr1:1-10000 d.bg --roi chr1:100-200");
        assert!(said.contains("--shade chr1:1,001-2,000"), "{said}");
    }

    #[test]
    fn a_heatmap_max_must_sit_above_its_centre() {
        for line in [
            "chr1:1-10000 --heatmap d.tsv --relative --max 0.8",
            "chr1:1-10000 --heatmap d.tsv --max 0.8 --relative",
            "chr1:1-10000 --heatmap d.tsv --max 1 --center 2",
            "chr1:1-10000 --heatmap d.tsv --center 2 --max 2",
        ] {
            let said = parse(&args(line)).unwrap_err().to_string();
            assert!(said.contains("above the centre"), "{line}: {said}");
        }
        for line in [
            "chr1:1-10000 --heatmap d.tsv --max 0.8",
            "chr1:1-10000 --heatmap d.tsv --relative --max 3",
            "chr1:1-10000 --heatmap d.tsv --max 3 --center -1",
        ] {
            assert!(parse(&args(line)).is_ok(), "{line}");
        }
    }

    #[test]
    fn codons_read_nothing_and_take_a_label_a_colour_and_a_genetic_code() {
        let it = draw("rpoB genes.gff3 --codons --label residues --color #d55e00 --genetic-code 2");
        let ruler = &it.tracks[1];
        assert_eq!(ruler.kind, Kind::Codons);
        assert_eq!(ruler.source, None, "the ruler reads no file");
        assert_eq!(ruler.label.as_deref(), Some("residues"));
        assert_eq!(ruler.color.as_deref(), Some("#d55e00"));
        assert_eq!(ruler.genetic_code, Some(2));
        // The word after it is a file named on its own, not the ruler's.
        let it = draw("chr1:1-500 --codons genes.gff3");
        assert_eq!(it.tracks.len(), 2);
        assert_eq!(it.tracks[1].kind, Kind::Features);
        assert!(Kind::Codons.reads_nothing() && Kind::Axis.reads_nothing());
        assert!(Kind::ALL
            .iter()
            .filter(|kind| kind.reads_nothing())
            .all(|kind| matches!(kind, Kind::Axis | Kind::Codons)));
        assert!(takes(Kind::Codons, "--genetic-code", Some("11")));
        assert!(!takes(Kind::Codons, "--height", Some("50")));
        assert!(!takes(Kind::Features, "--genetic-code", Some("11")));
    }

    #[test]
    fn a_genetic_code_is_refused_off_a_codon_ruler_and_outside_the_ncbi_ids() {
        let error = parse(&args("chr1:1-10 --coverage d.bg --genetic-code 2")).unwrap_err();
        assert!(
            matches!(
                error,
                ArgError::WrongTrack {
                    flag: "--genetic-code",
                    track: "coverage"
                }
            ),
            "{error:?}"
        );
        for given in ["7", "0", "34", "256", "two", "-1"] {
            let error =
                parse(&args(&format!("chr1:1-10 --codons --genetic-code {given}"))).unwrap_err();
            assert!(
                matches!(&error, ArgError::BadValue { flag: "--genetic-code", given: said, .. }
                    if said == given),
                "{given}: {error:?}"
            );
            assert!(error.to_string().contains("1 to 6, 9 to 16 or 21 to 33"));
        }
        for table in [1, 2, 4, 11, 15, 32, 33] {
            let it = draw(&format!("chr1:1-10 --codons --genetic-code {table}"));
            assert_eq!(it.tracks[0].genetic_code, Some(table));
        }
    }

    /// `--resolution` is a size of bin in bases a .hic can hold, after
    /// `--pairs` and no other track, whichever file the pairs are in: only
    /// reading it says whether it is a .hic.
    #[test]
    fn a_resolution_is_a_size_of_bin_after_pairs_alone() {
        for (given, size) in [("10000", 10_000), ("10,000", 10_000), ("1", 1)] {
            let it = draw(&format!("chr1:1-10 contacts.hic --resolution {given}"));
            assert_eq!(it.tracks[0].kind, Kind::Pairs);
            assert_eq!(it.tracks[0].resolution, Some(size), "{given}");
            let it = draw(&format!(
                "chr1:1-10 --pairs loops.bedpe --resolution {given}"
            ));
            assert_eq!(it.tracks[0].resolution, Some(size), "{given}");
        }
        assert_eq!(draw("chr1:1-10 contacts.hic").tracks[0].resolution, None);
        for given in ["0", "-5", "10kb", "2147483648", "ten"] {
            let error = parse(&args(&format!(
                "chr1:1-10 --pairs contacts.hic --resolution {given}"
            )))
            .unwrap_err();
            assert!(
                matches!(&error, ArgError::BadValue { flag: "--resolution", given: said, .. }
                    if said == given),
                "{given}: {error:?}"
            );
        }
        let error = parse(&args("chr1:1-10 --coverage d.bg --resolution 1000")).unwrap_err();
        assert!(
            matches!(
                error,
                ArgError::WrongTrack {
                    flag: "--resolution",
                    track: "coverage"
                }
            ),
            "{error:?}"
        );
        assert!(takes(Kind::Pairs, "--resolution", Some("10000")));
        assert!(!takes(Kind::Coverage, "--resolution", Some("10000")));
        assert!(
            spelled_elsewhere("--binSize").is_some_and(|answer| answer.contains("--resolution"))
        );
        assert!(spelled_elsewhere("--hic").is_some_and(|answer| answer.contains("--pairs")));
    }

    /// A codon ruler with no place to find a gene in says so, rather than
    /// the advice to name a sequence that every other track gets, which
    /// would be refused again as no gene.
    #[test]
    fn codons_with_no_place_are_refused_for_want_of_a_gene() {
        for line in ["--codons", "genes.gff3 --codons", "gwas.assoc --codons"] {
            let error = parse(&args(line)).unwrap_err();
            assert!(
                matches!(error, ArgError::CodonsWithoutPlace),
                "{line}: {error:?}"
            );
            assert!(
                error.to_string().contains("write the gene's name first"),
                "{error}"
            );
        }
    }

    /// `--circular` is a figure option that takes no value and may sit
    /// anywhere on the line, as `--same-scale` may.
    #[test]
    fn circular_is_a_figure_option_that_takes_no_value() {
        for line in [
            "NC_000962.3 --circular genes.gff3 calls.vcf",
            "NC_000962.3 genes.gff3 calls.vcf --circular",
            "--circular NC_000962.3 genes.gff3 --circular",
        ] {
            let invocation = draw(line);
            assert!(invocation.circular, "{line}");
            assert_eq!(
                invocation.tracks.len(),
                if line.contains("calls") { 2 } else { 1 }
            );
        }
        assert!(!draw("NC_000962.3 genes.gff3").circular);
    }

    /// A track with no ring is refused by name, and a phylogeny is told how
    /// a tree is drawn round, which is what a reader writing `--circular`
    /// beside one wanted.
    #[test]
    fn a_track_with_no_ring_on_a_circle_is_refused_by_name() {
        let said = |line: &str| match parse(&args(line)) {
            Err(error @ ArgError::NotOnACircle { .. }) => error.to_string(),
            other => panic!("{line}: {other:?}"),
        };
        assert_eq!(
            said("NC_000962.3 --circular genes.gff3 --pileup reads.bam"),
            "--circular draws --coverage, --sequence, --features, --variants, --windows and \
             --structural tracks as rings, a FASTA as its GC skew, and --pileup reads.bam has \
             none: draw it along the sequence, without --circular"
        );
        assert!(said("NC_000962.3 --circular tree.nwk").contains("--projection circular"));
        assert!(said("NC_000962.3 --circular genes.gff3 --codons").contains("--codons counts"));
        for line in [
            "NC_000962.3 --circular gwas.assoc",
            "NC_000962.3 --circular --copy-number x.cns --ploidy 2",
            "NC_000962.3 --circular --heatmap depths.tsv",
            "NC_000962.3 --circular --split-reads reads.bam",
        ] {
            said(line);
        }
        // Every kind with a ring is taken, the ruler among them.
        for line in [
            "NC_000962.3 --circular reads.bam calls.vcf genes.gff3 ref.fa",
            "NC_000962.3 --circular --windows w.bg --structural sv.vcf --axis",
        ] {
            assert!(draw(line).circular, "{line}");
        }
    }

    /// An option a ring would leave unsaid is refused on a circle, as one
    /// the track has no use for is anywhere, and so is a shade, which has no
    /// wedge across the rings.
    #[test]
    fn an_option_a_ring_cannot_honour_is_refused_on_a_circle() {
        let refused = |line: &str| match parse(&args(line)) {
            Err(error @ ArgError::OptionOnARing { .. }) => error,
            other => panic!("{line}: {other:?}"),
        };
        for (line, flag) in [
            ("NC_000962.3 --circular reads.bam --log", "--log"),
            ("NC_000962.3 --circular reads.bam --max 100", "--max"),
            ("NC_000962.3 --circular reads.bam --style line", "--style"),
            ("NC_000962.3 --circular calls.vcf --style tick", "--style"),
            ("NC_000962.3 --circular --windows w.bg --max 2", "--max"),
            (
                "NC_000962.3 --circular genes.gff3 --row-height 9",
                "--row-height",
            ),
            ("NC_000962.3 --circular genes.gff3 --isoforms", "--isoforms"),
            ("NC_000962.3 --circular genes.gff3 --shade rpoB", "--shade"),
            ("NC_000962.3 reads.bam --log --circular", "--log"),
        ] {
            let error = refused(line);
            let ArgError::OptionOnARing { flag: given, .. } = &error else {
                unreachable!()
            };
            assert_eq!(*given, flag, "{line}");
            assert!(error.to_string().starts_with(flag), "{error}");
        }
        assert_eq!(
            refused("NC_000962.3 --circular reads.bam --log").to_string(),
            "--log means nothing to a coverage ring: leave it out, or draw the figure along \
             the sequence, without --circular"
        );
        assert!(refused("NC_000962.3 --circular genes.gff3 --shade rpoB")
            .to_string()
            .contains("no wedge"));
    }

    /// Every option a track with a ring takes is either honoured on its ring
    /// or refused there: asked of the parser for every flag, so an option
    /// added to one of these tracks later is a failing test here until a
    /// ring says it or the circle refuses it.
    #[test]
    fn every_option_a_ring_track_takes_is_honoured_or_refused_on_a_circle() {
        let honoured = |kind: Kind, flag: &str| {
            matches!(flag, "--label")
                || (flag == "--height" && kind != Kind::Features)
                || (flag == "--aggregate" && kind == Kind::Coverage)
                || (flag == "--color"
                    && matches!(kind, Kind::Coverage | Kind::Features | Kind::Variants))
                || (flag == "--format" && matches!(kind, Kind::Coverage | Kind::Features))
                || (flag == "--no-names" && matches!(kind, Kind::Features | Kind::Structural))
        };
        // A value each option takes, where it takes one, as the help asks
        // the parser with: one it would refuse says nothing about the track.
        let value = |kind: Kind, flag: &str| -> Option<&'static str> {
            Some(match flag {
                "--label" | "--sample" | "--columns" | "--focus" | "--compare-to"
                | "--highlight" | "--read" | "--modification" | "--color-by" | "--tip-color-by"
                | "--support-from" | "--mutations" => "a",
                "--against" | "--with-tree" => "t.nwk",
                "--with-sequence" => "ref.fa",
                "--ld" => "lead.ld",
                "--with-recombination" => "map.txt",
                "--with-moves" => "calls.sam",
                "--links" => "l.tsv",
                "--traits" => "s.tsv",
                "--identity" => "percent",
                "--context" => "CpG",
                "--analysis" => "Pfam",
                "--carrying" => "A1T",
                "--projection" => "circular",
                "--support-style" => "both",
                "--shape" => "cladogram",
                "--height" | "--row-height" | "--max" | "--max-rows" | "--min-total" => "9",
                "--ploidy" | "--min-reads" | "--threshold" => "2",
                "--growth" => "0.1",
                "--center" => "0",
                "--aggregate" => "min",
                "--style" if kind == Kind::Variants => "tick",
                "--style" => "line",
                "--color" => "#123456",
                "--genetic-code" => "11",
                "--resolution" => "10000",
                "--format" if kind == Kind::Features => "gff3",
                "--format" => "bedgraph",
                _ => return None,
            })
        };
        let mut checked = 0;
        for kind in Kind::ALL
            .iter()
            .copied()
            .filter(|kind| kind.ring() && !kind.reads_nothing())
        {
            for flag in FLAGS.iter().copied() {
                let given = value(kind, flag);
                let opens = Kind::ALL.iter().any(|other| other.dashed() == flag);
                if opens || !takes(kind, flag, given) || !flag.starts_with("--") {
                    continue;
                }
                // Figure options are not the track's, and are asked about by
                // the tests of the circle's own refusals.
                if matches!(
                    flag,
                    "--title"
                        | "--width"
                        | "--theme"
                        | "--background"
                        | "--no-axis"
                        | "--no-region-label"
                        | "--no-legend"
                        | "--same-scale"
                        | "--panel-columns"
                        | "--circular"
                        | "--rename"
                        | "--colors"
                        | "--shade"
                        | "--output"
                        | "--help"
                        | "--version"
                ) {
                    continue;
                }
                let mut line = vec![
                    "chr1".to_string(),
                    "--circular".to_string(),
                    kind.dashed().to_string(),
                    "x.txt".to_string(),
                    flag.to_string(),
                ];
                line.extend(given.map(str::to_string));

                let answer = parse_line(&line);
                if honoured(kind, flag) {
                    assert!(
                        matches!(answer, Ok(_) | Err(ArgError::MissingSecond { .. })),
                        "{line:?}: {answer:?}"
                    );
                } else {
                    assert!(
                        matches!(answer, Err(ArgError::OptionOnARing { flag: refused, .. }) if refused == flag),
                        "{line:?} was taken on a ring: {answer:?}"
                    );
                }
                checked += 1;
            }
        }
        assert!(checked >= 20, "only {checked} options were asked about");
    }

    /// A circle is a whole sequence: a span from base 1 is the whole of one
    /// that long, and any other span is part of one.
    #[test]
    fn a_circle_of_part_of_a_sequence_is_refused_and_one_written_from_base_one_is_not() {
        match parse(&args("NC_000962.3:761,000-763,000 --circular genes.gff3")) {
            Err(error @ ArgError::CircleOfPart(_)) => assert_eq!(
                error.to_string(),
                "a circle is a whole sequence, and NC_000962.3:761000-763000 is part of one: \
                 name the sequence, as karyon NC_000962.3 --circular, or write the span from 1, \
                 as NC_000962.3:1-LENGTH"
            ),
            other => panic!("{other:?}"),
        }
        let whole = draw("NC_000962.3:1-4,411,532 --circular genes.gff3");
        assert_eq!(whole.region.unwrap().end(), 4_411_532);
    }

    /// Several places would be several circles, which are left for a command
    /// each, and a circle with no place has no sequence to be.
    #[test]
    fn several_places_or_none_are_refused_on_a_circle() {
        assert!(matches!(
            parse(&args("NC_000962.3 pBR322 --circular genes.gff3")),
            Err(ArgError::CircleOfSeveral)
        ));
        assert!(matches!(
            parse(&args("--circular sampleA.bedgraph")),
            Err(ArgError::CircleWithoutPlace)
        ));
        assert!(matches!(
            parse(&args("--circular")),
            Err(ArgError::CircleWithoutPlace)
        ));
        assert!(spelled_elsewhere("--circos")
            .unwrap()
            .contains("--circular"));
        // Colours for a sheet's values, on a circle, where no ring has one.
        assert!(matches!(
            parse(&args(
                "NC_000962.3 --circular genes.gff3 --colors a=b:#123456"
            )),
            Err(ArgError::ColorsWithoutTraits)
        ));
    }
}
