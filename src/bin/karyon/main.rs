//! `karyon`, the command line front end.
//!
//! The parsing lives in the library, as [`karyon::read`], because a Rust
//! caller wanting a VCF has the same problem this binary does and should not
//! have to write the reader twice. What stays here is the part that is
//! genuinely the command line's: opening the path. Every reader takes a
//! `&str`, so nothing in `src/lib.rs` touches a disk to read, and `cargo add
//! karyon` still brings in no dependencies, because all nine formats are lines
//! of text.
//!
//! The grammar is in [`args`] and the walk from it to a figure in [`stack`],
//! which is also the only place a file is opened. The scripts `karyon
//! completions` prints and the page `karyon man` prints are in [`completions`]
//! and [`manual`], both written from the help text below and the parser.
//!
//! Errors stay values until `main`, which is the only place that prints one and
//! the only place that picks an exit code. Everything under it returns a
//! `Result`, so a test can drive a whole command line without spawning a
//! process, and a command line that makes no sense is an error message rather
//! than a panic in front of the person who wrote it.
//!
//! The figure goes to standard output unless `-o` names a file, since a track
//! plot is usually one step of a pipeline rather than the end of one, and the
//! same is true on the way in: any track may read `-`, and one of them may. On
//! a terminal, where nobody reads markup, it goes to a file named for the
//! place it is of. A
//! file whose name ends in `.pdf` gets the figure as PDF, converted from the
//! SVG by [`karyon::Pdf`]; any other name, and standard output, get the SVG.

use karyon::cli::{args, opened, stack};

use std::ffi::OsString;
use std::fs;
use std::io::{self, IsTerminal, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;

mod completions;
mod manual;

/// What `--help` prints: enough to write a first command, on one screen.
///
/// The whole of it is `karyon help all`, [`HELP`], which is two hundred lines
/// and was what `--help` printed. Everything a reader needs to choose is here,
/// and everything they need to use one track is one `karyon help <track>`
/// away, which prints only the options that track takes.
const SHORT: &str = "\
karyon, genomic tracks on one shared coordinate axis

USAGE
    karyon [PLACE] <FILE>... [options] -o fig.svg

    karyon genes.gff3 calls.vcf.gz -o genome.svg
    karyon rpoB reads.bam genes.gff3 calls.vcf.gz -o rpoB.pdf
    karyon tree.nwk samples.tsv -o tree.svg

Each file is drawn as what its name says it is: BAM, VCF, GFF3, GTF, BED,
bedGraph, FASTA, Newick, PAF or PLINK, .gz or not. The place goes first: a
gene, chr1:10,000-20,000 or a sequence; several draw a panel each. With none,
the sequence your files share is drawn whole and the full command is printed;
--windows, --copy-number, --manhattan, --heatmap and a bedGraph or bigWig of
--coverage alone span the genome. Options go after their file, and a flag before
it: a BAM is its depth over a place, and --pileup reads.bam its reads.

TRACKS, by what they draw
    signal and sequence   --coverage --windows --methylation --sequence
                          --logo --dynseq
    annotation            --features --orfs
    variation             --variants --genotypes --structural --copy-number
                          --snps --matrix --heatmap --manhattan --pairs
                          --recombination
    reads and molecules   --pileup --split-reads --bisulfite --junctions
    comparison            --msa --domains --dotplot --synteny --loci
    phylogeny             --tree --tanglegram --clades
    over time and sites   --frequencies --phylodynamics --selection --squiggle
    whole genome          --ideogram
    scales                --axis --codons

FIGURE OPTIONS, anywhere on the line
    --title <TEXT>   --width <PX>   --theme light|dark   -o fig.svg|fig.pdf

MORE
    karyon help <track>   what one track reads and the options it takes, as
                          in karyon help coverage; karyon help hic for a format
    karyon help all       every track and every option, in full
    karyon completions bash|zsh|fish   tab completion; karyon man, a man page
    https://pathogenomics-lab.github.io/karyon/
";

/// Where the guide describes each track, under the site's address.
fn guide_page(kind: args::Kind) -> &'static str {
    use args::Kind;
    match kind {
        Kind::Coverage => "tracks/signal-sequence/#coveragetrack",
        Kind::Windows => "tracks/signal-sequence/#windowtrack",
        Kind::Methylation => "tracks/signal-sequence/#methylationtrack",
        Kind::Sequence => "tracks/signal-sequence/#sequencetrack",
        Kind::Logo => "tracks/signal-sequence/#logotrack",
        Kind::Dynseq => "tracks/signal-sequence/#dynseqtrack",
        Kind::Features => "tracks/annotation/#featuretrack",
        Kind::Orfs => "tracks/annotation/#orftrack",
        Kind::Variants => "tracks/variation/#varianttrack",
        Kind::Genotypes => "tracks/variation/#genotypetrack",
        Kind::Structural => "tracks/variation/#structuraltrack",
        Kind::Pairs => "tracks/variation/#pairtrack",
        Kind::CopyNumber => "tracks/variation/#copynumbertrack",
        Kind::Snps => "tracks/variation/#snptrack",
        Kind::Matrix => "tracks/variation/#matrixtrack",
        Kind::Heatmap => "tracks/variation/#matrixtrack",
        Kind::Manhattan => "tracks/variation/#manhattantrack",
        Kind::Recombination => "tracks/signal-sequence/#coveragetrack",
        Kind::Pileup => "tracks/reads-molecules/#pileuptrack",
        Kind::SplitReads => "tracks/reads-molecules/#splitreadtrack",
        Kind::Bisulfite => "tracks/reads-molecules/#bisulfitetrack",
        Kind::Junctions => "tracks/reads-molecules/#junctiontrack",
        Kind::Msa => "tracks/comparison/#msatrack",
        Kind::Domains => "tracks/comparison/#domaintrack",
        Kind::Dotplot => "tracks/comparison/#dotplottrack",
        Kind::Synteny => "tracks/comparison/#syntenytrack",
        Kind::Loci => "tracks/comparison/#locustrack",
        Kind::Tree => "tracks/phylogeny/#treetrack",
        Kind::Tanglegram => "tracks/phylogeny/#tanglegramtrack",
        Kind::Clades => "tracks/phylogeny/#cladetrack",
        Kind::Ideogram => "tracks/whole-genome/#ideogramtrack",
        Kind::Frequencies => "tracks/evolution-surveillance/#surveillancetrack",
        Kind::Phylodynamics => "tracks/evolution-surveillance/#phylodynamictrack",
        Kind::Selection => "tracks/variation/#selectiontrack",
        Kind::Squiggle => "tracks/reads-molecules/#squiggletrack",
        Kind::Axis => "tracks/scales-keys/#axistrack",
        Kind::Codons => "tracks/scales-keys/#codontrack",
        // Kind is #[non_exhaustive], so this program, which is another crate,
        // has to have an arm for a kind it was not built knowing. None is
        // missing above: every_track_has_help_and_a_page_of_the_guide walks
        // Kind::ALL and fails on a kind that lands here, with no anchor.
        _ => "tracks/",
    }
}

/// The site's address, which every page of help ends by pointing at.
const GUIDE: &str = "https://pathogenomics-lab.github.io/karyon/";

/// A value each option that takes one accepts, for asking the parser whether
/// a track takes the option at all.
///
/// The help on a track lists the options the parser answers to after that
/// track and no others, and asks the parser rather than keeping a list, so
/// the two cannot come apart. The question needs a value the option would
/// take, since an option reads its value before it looks at the track, and a
/// value it would refuse says nothing about the track. A test checks there is
/// one here for every option that takes a value.
const SAMPLES: &[(&str, &str)] = &[
    ("--label", "depth"),
    ("--against", "b.nwk"),
    ("--with-sequence", "ref.fa"),
    ("--with-tree", "t.nwk"),
    ("--ld", "lead.ld"),
    ("--with-recombination", "map.txt"),
    ("--with-moves", "calls.sam"),
    ("--links", "l.tsv"),
    ("--identity", "percent"),
    ("--modification", "m"),
    ("--context", "CpG"),
    ("--analysis", "Pfam"),
    ("--read", "r1"),
    ("--resolution", "10000"),
    ("--ploidy", "2"),
    ("--sample", "s1"),
    ("--traits", "s.tsv"),
    ("--columns", "a"),
    ("--height", "50"),
    ("--threshold", "7"),
    ("--projection", "circular"),
    ("--color-by", "lineage"),
    ("--tip-color-by", "country"),
    ("--support-from", "posterior"),
    ("--support-style", "both"),
    ("--mutations", "muts"),
    ("--highlight", "a"),
    ("--carrying", "A1T"),
    ("--shape", "cladogram"),
    ("--focus", "a"),
    ("--compare-to", "r"),
    ("--min-reads", "2"),
    ("--max", "100"),
    ("--growth", "0.1"),
    ("--center", "0"),
    ("--min-total", "5"),
    ("--row-height", "10"),
    ("--max-rows", "10"),
    ("--aggregate", "max"),
    ("--style", "line"),
    ("--color", "#d55e00"),
    ("--genetic-code", "11"),
    ("--format", "bedgraph"),
];

/// The lines of one section of [`HELP`], from under its heading to the next.
fn section(heading: &str) -> &'static str {
    let from = HELP
        .find(&format!("\n{heading}"))
        .and_then(|at| HELP[at + 1..].find('\n').map(|end| at + 1 + end + 1))
        .unwrap_or(HELP.len());
    let rest = &HELP[from..];
    // A heading is a line that starts at the margin with a capital.
    let to = rest
        .match_indices('\n')
        .map(|(at, _)| at + 1)
        .find(|at| rest[*at..].starts_with(|c: char| c.is_ascii_uppercase()))
        .unwrap_or(rest.len());
    &rest[..to]
}

/// The entries of a section, each a flag and every line written about it.
fn entries(section: &str) -> Vec<(&str, String)> {
    let mut found: Vec<(&str, String)> = Vec::new();
    for line in section.lines() {
        let continues = line.starts_with("     ") && !found.is_empty();
        if continues {
            let text = &mut found.last_mut().expect("an entry to continue").1;
            text.push_str(line);
            text.push('\n');
            continue;
        }
        let Some(entry) = line
            .strip_prefix("    ")
            .filter(|entry| entry.starts_with('-'))
        else {
            continue;
        };
        let flag = entry.split_whitespace().next().unwrap_or(entry);
        found.push((flag.trim_end_matches(','), format!("{line}\n")));
    }
    found
}

/// One track's own entry for an option whose shared entry speaks for several.
///
/// `karyon help all` keeps the shared entry, since it is read as a whole; the
/// help on one track gives only what that track does with the option. The
/// tree's help was seventy lines, and a reader after its two options scanned
/// past what a scan does with a threshold and a pileup with a cap.
fn said_for(kind: args::Kind, flag: &str) -> Option<&'static str> {
    use args::Kind;
    Some(match (kind, flag) {
        (Kind::Tree, "--traits") => {
            "    --traits <FILE>      a sample sheet drawn as strips beside the tips, or as
                         rings around them in a circle: a header, names in
                         column one, one column per thing known about them. A
                         folded clade shows what its tips agree on
"
        }
        (
            Kind::Msa | Kind::Snps | Kind::Matrix | Kind::Heatmap | Kind::Genotypes | Kind::Domains,
            "--with-tree",
        ) => {
            "    --with-tree <FILE>   a Newick tree: the rows are drawn in the order of
                         its tips, with the tree beside them
"
        }
        (Kind::Manhattan, "--label") => {
            "    --label <TEXT>       the name in the left gutter. The axis is titled under
                         it by the table's header already: -log10 p for
                         p-values and LOG10P, or the column's own name, FST
"
        }
        (Kind::CopyNumber, "--sample") => {
            "    --sample <NAME>      which sample of a segment table holding several
"
        }
        (Kind::Genotypes, "--sample") => {
            "    --sample <A,B,C>     which samples of the VCF to draw, in this order; every
                         sample, in the order of its header, by default
"
        }
        (Kind::Tree, "--no-scale-bar") => {
            "    --no-scale-bar       leave out the rule in the tree's own branch-length
                         units, which a phylogram draws by default
"
        }
        (Kind::Tree, "--threshold") => {
            "    --threshold <V>      the least support worth showing: the weaker values
                         --support-style would draw are left out
"
        }
        (Kind::Tree, "--row-height") => {
            "    --row-height <PX>    how tall one tip's row is; a row too short for a
                         name shrinks the name with it
"
        }
        (Kind::Tree, "--max-rows") => {
            "    --max-rows <N|all>   fold the smallest clades until the tree fits in N
                         rows; every tip stays on the figure, inside a
                         triangle saying how many it holds. No cap by default
"
        }
        (Kind::Phylodynamics, "--threshold") => {
            "    --threshold <V>      a dashed reference line at this value, as 1 for a
                         reproductive number
"
        }
        (Kind::Selection, "--threshold") => {
            "    --threshold <V>      the evidence a site needs to count as selected: a
                         p-value, 0.05 by default, or a posterior, 0.9 by
                         default, where the table holds posteriors only
"
        }
        (Kind::Frequencies, "--threshold") => {
            "    --threshold <V>      flag a lineage once its frequency reaches this, as
                         0.5: a triangle in its colour marks each time it does
"
        }
        (Kind::Pairs, "--threshold") => {
            "    --threshold <V>      the least value a pair is drawn with, as 0.2 for an r²
"
        }
        (Kind::Manhattan, "--threshold") => {
            "    --threshold <V|genome-wide>
                         the line the scan is read against, labelled with its
                         value, in the units the file is in: a p-value where it
                         holds p-values. genome-wide is p = 5e-8, a correction
                         for a million tests and wrong wherever a million were
                         not run
"
        }
        (_, "--traits") => {
            "    --traits <FILE>      a sample sheet drawn as strips beside the rows: a
                         header, names in column one, one column per thing
                         known about them
"
        }
        (Kind::Coverage | Kind::Recombination, "--max") => {
            "    --max <V>            the top of the scale, pinned, as 100 for a depth, so
                         figures drawn apart are read off one ceiling; where
                         the profile runs past it, it is struck along the top
                         and the top label reads 100+
"
        }
        (Kind::Manhattan, "--max") => {
            "    --max <V>            the top of the scale, pinned, so figures drawn apart
                         are read off one ceiling; a point past it is struck
                         along the top and the top label reads 10+, and a
                         --threshold above it is said on standard error
"
        }
        (Kind::Windows, "--max") => {
            "    --max <V>            the top of the scale, and the bottom as far below the
                         line, as 2 for a scale from -2 to 2, so figures drawn
                         apart are read off one scale; a window past an end is
                         struck along it, and the end reads 2+ or ≤-2
"
        }
        (Kind::Matrix | Kind::Heatmap, "--max") => {
            "    --max <V>            the value drawn at full colour, as 150 for a depth;
                         read either side of a centre, the full gain, above
                         the centre, and the loss keeps its own end. A cell
                         past it carries a dot, and the key reads 150+
"
        }
        (Kind::Variants, "--color") => {
            "    --color <HEX>        every call in this colour, as in '#8b0000', in place
                         of a colour each consequence; each keeps its shape,
                         on the marks and in the key, and with four shapes,
                         five or more consequences in view are refused
"
        }
        (Kind::Pairs, "--max") => {
            "    --max <V>            the value drawn at full colour, as 0.5 to read weak
                         linkage; an r² is read against 1 until told. A pair
                         past it carries a dot, and the key reads 0.5+
"
        }
        (_, "--max-rows") => {
            "    --max-rows <N|all>   how deep the track is drawn before it stops and
                         counts the rest; 40 by default, and all lifts it
"
        }
        _ => return None,
    })
}

/// Whether the parser takes `flag` after a `kind` track, asked with a value
/// of the kind the flag reads.
fn takes(kind: args::Kind, flag: &str) -> bool {
    let value = SAMPLES
        .iter()
        .find(|(name, _)| *name == flag)
        .map(|(_, value)| *value);
    args::takes(kind, flag, value)
}

/// The help on one topic: everything for `all`, and for a track its entry,
/// the options it takes and the page of the guide about it.
fn help_on(topic: &str) -> Result<String, String> {
    if topic == "all" {
        return Ok(HELP.to_string());
    }
    let dashed = if topic.starts_with("--") {
        topic.to_string()
    } else {
        format!("--{topic}")
    };
    let Some(kind) = args::Kind::ALL
        .iter()
        .copied()
        .find(|kind| kind.dashed() == dashed)
    else {
        let near = args::nearest_flag(&dashed)
            .filter(|flag| args::Kind::ALL.iter().any(|kind| kind.dashed() == *flag));
        return Err(match near {
            Some(flag) => format!(
                "no track is called {topic}; did you mean {}? karyon --help lists them",
                &flag[2..]
            ),
            None => format!(
                "no track is called {topic}; karyon --help lists them, and karyon help all has everything"
            ),
        });
    };

    let mut out = String::new();
    for (flag, text) in entries(section("TRACKS")) {
        if flag == kind.dashed() {
            out.push_str(&text);
        }
    }
    let options: Vec<String> = entries(section("TRACK OPTIONS"))
        .into_iter()
        .filter(|(flag, _)| takes(kind, flag))
        .map(|(flag, text)| said_for(kind, flag).map_or(text, str::to_string))
        .collect();
    if !options.is_empty() {
        out.push_str(&format!(
            "\nOPTIONS, each written after {} and before the next track\n",
            kind.dashed()
        ));
        for text in options {
            out.push_str(&text);
        }
    }
    // `--circular` only where the track has a ring: a tree's help naming it
    // would offer a flag the tree is refused with. `--panel-columns` only
    // where the track is drawn over a place, its own or one written, the
    // panels it lays out being places; a tree's help kept under sixty lines
    // without it, and an alignment's left it out though it lays out two.
    // `--shade` only where the track is laid on the coordinates: a tree's, a
    // variable-site panel's and an ideogram's offered the flag they refuse.
    let mut options = vec![
        "--title",
        "--width",
        "--theme",
        "--background",
        "--colors",
        "--no-axis",
        "--no-region-label",
        "--no-legend",
        "--same-scale",
    ];
    if kind.needs_region() || kind.own_place() {
        options.push("--panel-columns");
    }
    if !kind.takes_no_place() && kind != args::Kind::Ideogram {
        options.push("--shade");
    }
    if kind.ring() {
        options.push("--circular");
    }
    options.extend(["--rename", "-o."]);
    let mut line = String::from("FIGURE OPTIONS, anywhere:");
    out.push('\n');
    for (at, option) in options.iter().enumerate() {
        let word = if at + 1 < options.len() {
            format!("{option},")
        } else {
            (*option).to_string()
        };
        if line.len() + 1 + word.len() > 80 {
            out.push_str(&line);
            out.push('\n');
            line = word;
        } else {
            line.push(' ');
            line.push_str(&word);
        }
    }
    out.push_str(&line);
    out.push('\n');
    out.push_str(&format!(
        "\nMore, with examples: {GUIDE}{}\n",
        guide_page(kind)
    ));
    Ok(out)
}

/// The help `karyon help` prints for `topic`, and the line said first on
/// standard error where the topic is a format's name and not a track's.
///
/// A format, as `hic`, `bcf` or `.gtf`, or a file's name, as `contacts.hic`,
/// is answered with the help on the track a file of that format is named on
/// its own, after a line saying which track that is and which others read
/// one. `karyon help hic` was refused as no track, and the options a `.hic`
/// takes were found by searching `karyon help all`, under `--pairs`. The line
/// goes to standard error, as a note does, so what is printed is the track's
/// help and no longer than it.
fn help_or_format(topic: &str) -> Result<(Option<String>, String), String> {
    let refused = match help_on(topic) {
        Ok(help) => return Ok((None, help)),
        Err(refused) => refused,
    };
    let Some((pointer, kind)) = format_track(topic) else {
        return Err(refused);
    };
    Ok((Some(pointer), help_on(&kind.dashed()[2..])?))
}

/// An entry of the help split into what is typed, the value it takes and
/// what it says: `-o, --output <FILE>` is `-o` and `--output`, `FILE`, and
/// the words after them; `karyon man` is `karyon` and `man`, and no value.
fn split_entry(entry: &str) -> (Vec<&str>, Option<&str>, String) {
    let mut words = entry.split_whitespace().peekable();
    let mut names = Vec::new();
    if words.peek() == Some(&"karyon") {
        names.extend(words.next());
        names.extend(words.next());
    } else {
        while let Some(name) = words.next_if(|word| word.starts_with('-')) {
            names.push(name.trim_end_matches(','));
        }
    }
    let value = words
        .next_if(|word| word.starts_with('<') && word.ends_with('>'))
        .map(|word| &word[1..word.len() - 1]);
    (names, value, words.collect::<Vec<_>>().join(" "))
}

/// The entries of the COMMANDS section of [`HELP`], each the word typed after
/// `karyon` and every line written about it.
fn commands() -> Vec<(&'static str, String)> {
    let mut found: Vec<(&'static str, String)> = Vec::new();
    for line in section("COMMANDS").lines() {
        if let Some(rest) = line.strip_prefix("    karyon ") {
            let word = rest.split_whitespace().next().unwrap_or(rest);
            found.push((word, format!("{line}\n")));
        } else if let Some((_, text)) = found.last_mut().filter(|_| line.starts_with("     ")) {
            text.push_str(line);
            text.push('\n');
        }
    }
    found
}

/// The track a file of the format `topic` is, named on its own, as
/// [`args::Kind::for_file`] decides it, and a line saying so and naming the
/// other tracks that read one: `a .bcf named on its own is a --variants
/// track; --genotypes and --structural read one too`. `topic` is a format's
/// extension, with its dot or without, or a file's name.
fn format_track(topic: &str) -> Option<(String, args::Kind)> {
    let word = topic.trim_start_matches('.').to_ascii_lowercase();
    if word.is_empty() {
        return None;
    }
    let named =
        |file: String, called: String| args::Kind::for_file(&file).map(|kind| (file, called, kind));
    let (file, called, kind) = named(topic.to_string(), topic.to_string())
        .filter(|_| word.contains('.'))
        .or_else(|| named(format!("file.{word}"), format!("a .{word}")))?;
    // A format karyon does not read is answered with the command that writes
    // the text of it a track reads, before that track's help: `karyon help
    // cram` said a .cram named on its own is a --coverage track, and every
    // track refuses one.
    let named_file = if word.contains('.') {
        topic.to_string()
    } else {
        format!("FILE.{word}")
    };
    if let Some(line) = unread(&word, &named_file) {
        return Some((line, kind));
    }
    let others: Vec<&str> = args::Kind::ALL
        .iter()
        .filter(|other| **other != kind && other.could_read(&file))
        .map(|other| other.dashed())
        .collect();
    let mut line = format!("{called} named on its own is a {} track", kind.dashed());
    match others.as_slice() {
        [] => {}
        [one] => line.push_str(&format!("; {one} reads one too")),
        [many @ .., last] => {
            line.push_str(&format!("; {} and {last} read one too", many.join(", ")))
        }
    }
    Some((line, kind))
}

/// What `karyon help` says of a format karyon does not read, named by its
/// extension, as `cram`, or by a file's name: that it is not read, and the
/// command that writes the text a track reads, which is piped in as `-`.
fn unread(word: &str, file: &str) -> Option<String> {
    let ending = word
        .strip_suffix(".gz")
        .unwrap_or(word)
        .rsplit('.')
        .next()
        .unwrap_or(word);
    Some(match ending {
        "cram" => format!(
            "a .cram is not read here: samtools depth -a -r REGION {file} writes its depth as \
             --coverage reads it, and samtools view -h {file} REGION its reads as --pileup and \
             --split-reads read them, each piped in as -"
        ),
        "cool" => format!(
            "a .cool is not read here, being cooler's HDF5: cooler dump --join -r REGION {file} \
             writes its contacts as the BEDPE --pairs reads, piped in as -"
        ),
        "mcool" => format!(
            "a .mcool is not read here, being cooler's HDF5: cooler ls {file} lists its \
             resolutions, and cooler dump --join -r REGION {file}::/resolutions/N writes one of \
             them as the BEDPE --pairs reads, piped in as -"
        ),
        _ => return None,
    })
}

/// What `karyon help all` prints: every track and every option, in full.
const HELP: &str = "\
karyon, genomic track plots on one shared coordinate axis

USAGE
    karyon <PLACE> [FILE | TRACK FILE]... [OPTIONS]

The place comes first: a 1-based inclusive locus string, a gene the figure's
annotation names, drawn with a margin, or a sequence's name, drawn whole. A
file named on its own is a track of the kind its name says: BAM draws its
depth, SAM its reads, VCF and BCF their calls, GFF3, GTF, BED and bigBed
features, bedGraph and bigWig a signal, FASTA and 2bit the reference, Newick a
tree, PAF synteny, Juicer's .hic its contacts, a PLINK or REGENIE table a
scan, and CNVkit's .cns and a .seg copy number; a .gz is read as the file
inside. Each track flag starts a
track of its own kind, and the flags after a track describe that one, so the
order of the words is the order of the stack. A coordinate ruler is added
under the last track laid on the coordinates unless --axis puts one elsewhere
or --no-axis leaves it out, and unless nothing in the figure is laid on the
coordinates: a phylogeny is not, so a stack of trees gets no ruler measuring a
window it is not drawn in, and a figure made only of --tree, --tanglegram and
--snps tracks takes no region at all, nor --axis, which would measure nothing
in it. An alignment, a table over time or over the sites of a gene, and a
read's signal are their own place: named nowhere, the figure is laid over all
of it, and its ruler counts columns, weeks, sites or samples rather than
bases, and stands where --axis does. With no place, --manhattan, --coverage,
--windows, --copy-number and --heatmap tracks are drawn across the whole
genome: every sequence they name, end to end, in the order chromosomes are
counted, each as long as the furthest any file reaches on it, or as long as a
bigWig says, and named underneath. A sequence a file names no row on is a gap
in its track, not a depth of nought, and a BAM, whose depth there is every
read it holds, needs a place. Several places, as karyon rpoB katG inhA
reads.bam genes.gff3, draw one panel each, one under the other or side by side
with --panel-columns, the same tracks over each and the key once after them; a
track with nothing in one of them says so there rather than refusing the
figure. Any track file may be - for standard input, and one track may take it.

TRACKS
    --coverage <FILE>    per-base signal: bedGraph, bigWig, samtools depth,
                         values, or the depth of a BAM's reads
    --copy-number <FILE> segmented copy number, a caller's segment table;
                         balanced sits at the copies the ploidy option gives,
                         or where the file's calls say: two for calls split
                         between two alleles, else the copies most of the
                         genome carries
    --dynseq <FILE>      per-base model attribution, bedGraph or bigWig, drawn
                         as the bases themselves; takes --with-sequence
    --junctions <FILE>   splice junctions as arcs weighted by the reads that
                         crossed them, an aligner's SJ.out.tab
    --sequence <FILE>    the reference bases, FASTA or 2bit
    --features <FILE>    genes and other intervals, BED, GFF3, GTF or bigBed;
                         a gene is drawn once, with the exons its transcripts
                         use over a line through its introns, and the ends
                         that do not code at half height
    --variants <FILE>    point calls, VCF or BCF, coloured by the consequence
                         an annotator wrote in ANN, BCSQ or VEP's CSQ, or else
                         by the shape of the call: substitution, insertion,
                         deletion
    --genotypes <FILE>   the call of each sample at each site of a VCF or BCF,
                         a row per sample: reference, heterozygous, alternate
                         or not called, at its position
    --windows <FILE>     a statistic in windows, bedGraph or bigWig
    --manhattan <FILE>   association statistics, a table of position and value;
                         a column headed P, pvalue or p_wald is drawn as -log10
    --recombination <FILE>
                         recombination rates along a chromosome, drawn as a line
                         in cM/Mb: a genetic map as HapMap or IMPUTE writes one,
                         or a bedGraph of rates
    --tree <FILE>        a phylogeny, Newick or NEXUS
    --msa <FILE>         a multiple sequence alignment, aligned FASTA
    --snps <FILE>        the variable sites of an alignment, aligned FASTA
    --ideogram <FILE>    cytogenetic bands, a cytoBand table
    --matrix <FILE>      a value per sample per site, a table
    --heatmap <FILE>     a value per sample per window along the sequence: a
                         depth, a copy number or a methylation level, as
                         bedtools unionbedg writes it, a sequence, a start and
                         an end, then a column per sample under a header that
                         names them. With no place, across the whole genome,
                         every sequence the table names end to end
    --pileup <FILE>      aligned reads, a BAM or SAM text; takes
                         --with-sequence, and colours what disagrees with it
    --synteny <FILE>     alignment ribbons between two sequences, PAF from
                         minimap2; the most-aligned target is drawn and named
    --dotplot <FILE>     the same PAF as a dot plot
    --orfs <FILE>        open reading frames in six frames, from the same FASTA
                         --sequence takes
    --logo <FILE>        a sequence logo counted from aligned FASTA
    --tanglegram <FILE>  two phylogenies face to face, Newick; this is the
                         left one and --against names the right
    --clades <FILE>      spans carried by named taxa painted onto a phylogeny,
                         GFF3 with a taxa attribute as Gubbins writes it; the
                         tree is named by --with-tree
    --loci <FILE>        gene neighbourhoods from several genomes, BED or GFF3
                         whose first column names the genome; what joins them
                         is named by --links
    --methylation <FILE> modified bases per strand, bedMethyl from modkit;
                         --modification says which one when a file holds several
    --structural <FILE>  structural calls as arcs between their breakpoints, a
                         VCF or BCF carrying symbolic alleles or SVTYPE
    --pairs <FILE>       pairs of places and a value between them: linkage as
                         PLINK writes it in a .ld table, contacts or loops as
                         BEDPE, a contact map as Juicer's .hic, or a table
                         headed pos1, pos2 and a value. Linkage and contacts
                         are a triangle under the axis, and a few pairs far
                         apart are arcs
    --split-reads <FILE> molecules that aligned in pieces, a BAM or SAM carrying
                         an SA tag; only primary alignments are read
    --bisulfite <FILE>   methylation one molecule at a time, a Bismark
                         methylation extractor file; --context says which
    --domains <FILE>     protein domains on an axis of residues, an
                         InterProScan table; --analysis says which
    --frequencies <FILE> how many of each group were seen at each time, out
                         of how many, drawn as frequencies: lineages over
                         weeks, or mutations over the passages of an
                         experiment. A table headed time (or week, day, year),
                         lineage (or mutation, group), count and total
    --phylodynamics <FILE>
                         an estimate over time with its interval, as a
                         skyline, a population size or a reproductive number:
                         a table headed time, estimate (or mean, median, or
                         the quantity, Ne, R, Rt) and lower and upper where
                         there is an interval; its axis and key are named
                         from those headers
    --selection <FILE>   a test of selection at each site of a gene, HyPhy's
                         FEL or MEME as CSV, or a table of site, alpha and beta
                         (or dS and dN, or omega) and a p-value or a posterior
    --squiggle <FILE>    the current of a nanopore read, a SLOW5 file as
                         slow5tools view writes it, or one number per sample;
                         --read says which read
    --axis               the coordinate ruler, put where this flag sits
    --codons             a ruler in codons over the coding sequence of the gene
                         the figure is placed on, or of the one gene that codes
                         in the place written, from its CDS in the annotation:
                         counted from the start codon, right to left on the
                         reverse strand, and translated where the figure has a
                         --sequence. A CDS split by introns is refused

TRACK OPTIONS, each describing the track before it, once
    --label <TEXT>       the name in the left gutter
    --against <FILE>     the right-hand tree of a tanglegram
    --with-sequence <FILE> the reference, FASTA or 2bit. A dynseq track draws
                         its letters from it and cannot do without one; a pileup
                         colours the bases that disagree with it, and draws
                         every read agreeing when it is not given
    --with-tree <FILE>   the phylogeny a clade track paints onto, Newick
    --ld <FILE>          the linkage of each variant of a scan with its lead, a
                         PLINK .ld table of the lead against its neighbours:
                         each point is coloured by its r² with the lead in
                         LocusZoom's five bins, from navy under 0.2 to red at
                         0.8 and over, and the lead is a purple diamond with
                         its name over it, from the scan or the table, or its
                         position
    --with-recombination <FILE>
                         a genetic map whose rate is laid over a scan as a
                         line, read off a scale on the right in cM/Mb, as
                         LocusZoom draws one
    --with-moves <FILE>  the basecaller's record of a nanopore read, SAM or
                         BAM as Dorado writes it with --emit-moves: its move
                         table puts each base it called over the stretch of
                         current it was called from
    --links <FILE>       the homologies between the rows of a locus track,
                         BLAST tabular, or two or three columns of names
    --identity <UNIT>    percent or fraction, for a homology file whose third
                         column could be either
    --modification <CODE> m, h, a or another modkit code, for a pileup that
                         counted more than one
    --context <NAME>     CpG, CHG or CHH, for an extractor file holding more
                         than one
    --analysis <NAME>    Pfam, PANTHER or another member database, for a
                         domain table holding more than one
    --read <NAME>        which read of a SLOW5 file holding several; the first
                         by default
    --resolution <BASES> the size of bin a .hic is drawn at, one of those it
                         holds, as 10000; by default the finest that cuts the
                         window into 250 bins or fewer. Its raw counts are
                         drawn, with no normalisation, and a cell it does not
                         list, a count of nought, is left blank
    --ploidy <COPIES>    where balanced sits on a copy number ladder, as in 2;
                         left out, the file's calls say where, and a file of
                         log ratios alone is refused, since it does not
    --sample <NAME[,N]>  which sample of a segment table holding several; after
                         --genotypes, which samples of the VCF to draw and in
                         what order, comma separated
    --traits <FILE>      a sample sheet drawn as strips beside the rows, for
                         the tracks that have rows: a header, names in column
                         one, one column per thing known about them. A tree
                         takes one too, as strips beside its tips or as rings
                         around them, and a folded clade shows what its tips
                         agree on and nothing where they differ
    --columns <A,B,C>    which columns of that sheet to draw, in this order;
                         every column of it by default
    --height <PX>        for the tracks that do not size themselves by rows
    --threshold <V|genome-wide>
                         the line a scan is read against, in the units the
                         file is in, so a p-value where it holds p-values;
                         genome-wide is -log10(5e-8), which is a
                         correction for a million tests and wrong wherever a
                         million were not run. On a phylogeny it is the least
                         support worth showing, and hides the weaker values
                         --support-style would otherwise draw. On an estimate
                         over time it is a dashed reference line, as 1 for a
                         reproductive number; on a selection test, the p-value
                         (0.05 by default) or posterior (0.9) a site needs;
                         on pairs, the least value a pair is drawn with; on
                         a table of counts, the frequency a lineage is
                         flagged at
    --projection <HOW>   rectangular, circular or unrooted, for a phylogeny.
                         A circle sizes itself so its tip labels clear each
                         other, up to the width of the figure, so a big tree
                         wants a wider one or fewer rows
    --color-by <KEY>     colour each branch of a phylogeny by one column of its
                         --traits sheet, or by an annotation the file carries.
                         A clade whose tips all agree takes that colour too, so
                         a lineage is a coloured clade; a key the tree does not
                         carry is refused with the keys it does
    --tip-color-by <KEY> colour each tip, a point and its name, by a column or
                         an annotation as --color-by reads one, in colours the
                         branches and the strips left while there are enough
    --support-style <HOW>
                         none, symbols, labels or both, for the support values
                         a phylogeny carries; support is always in the tooltips
                         and this is what makes it readable without hovering
    --support-from <KEY> the annotation a clade's support is kept under, as
                         posterior in a BEAST tree or prob in a MrBayes one
    --mutations <KEY>    the annotation each branch of a phylogeny keeps its
                         changes under, as an annotated Newick writes them:
                         A123T, S:D614G, or either with an nt: or aa: in front;
                         needs --carrying, which is what reads them
    --highlight <NAMES>  draw a band behind each named clade, comma separated
    --carrying <CHANGE>  mark everything at or below a branch where that change
                         happened, which is everything that carries it; needs
                         --mutations to say where the changes are, and colours
                         by the answer unless --color-by says otherwise
    --shape <HOW>        phylogram or cladogram, for a phylogeny: whether a
                         branch is as long as its length says or every branch
                         is one step, which is the shape to read a topology by
    --no-scale-bar       leave out the rule in the tree's own branch-length
                         units, which a phylogram draws by default. It is not
                         the coordinate ruler: that one measures the
                         region, and is left out of a figure holding nothing
                         but phylogenies
    --focus <NAME[,N]>   draw one clade of a phylogeny and nothing else, named
                         by its own label, by a tip inside it, or by two tips
                         it spans. A folded triangle says the pair it spans in
                         its tooltip, so what a figure calls a clade is what
                         opens it
    --compare-to <NAME>  the row every other row is read against, named as its
                         FASTA header names it. An alignment compares against
                         the consensus without it and a variable-site panel
                         against whichever record came first, which is not a
                         decision anyone made
    --no-counts          leave out the count printed beside each thing counted:
                         the differences per sample on a variable-site panel,
                         the reads over each junction arc. A count already too
                         wide for its arc was never drawn, so a zoomed out
                         figure does not change
    --min-reads <COUNT>  the fewest reads behind a methylation site or across a
                         junction for it to be drawn; how many were left out is
                         printed on the track
    --fade-by-mapq       draw a read at less than full strength the lower its
                         mapping quality, since a read that could have come
                         from anywhere should not look as solid as one that
                         could not. A faded read is drawn square, without the
                         arrowhead that says which way it ran, and its
                         mismatches stay at full strength
    --relative           read each sample of a heatmap against its own median,
                         so 1× is its usual value, drawn pale, with a loss in
                         one hue and a gain in the other: a sample sequenced
                         deeper is no longer a darker row from end to end, and
                         a deletion or a duplication is what stands out
    --growth <RISE>      flag a lineage whose frequency rose by at least this
                         since the time before, in points of frequency: 0.15
                         is from 20% to 35%
    --min-total <N>      the fewest samples a time of a table of counts needs
                         to be drawn; a time with fewer is a gap in the line
    --counts             draw a table of counts as counts of samples rather
                         than as frequencies
    --center <V>         read a heatmap either side of this value, a loss in
                         one hue and a gain in the other, as 0 for a log
                         ratio; --relative reads it either side of 1
    --row-height <PX>    how tall one row is, for the tracks that size
                         themselves by rows rather than by --height; each has
                         a minimum of its own and will not be drawn under it,
                         and a row too short for a name shrinks the name with it
    --max-rows <N|all>   how deep a pileup, alignment, variable-site panel,
                         stack of genotype rows or molecule grid is drawn
                         before it stops and counts the rest; 40 by default,
                         and all lifts it. A tree takes it too and answers
                         differently: it collapses the smallest clades until it
                         fits, so every tip is still on the figure inside a
                         triangle saying how many it holds, and it has no cap
                         unless one is asked for
    --no-names           leave out the name written on or beside each thing a
                         track draws, which is not the track's own name in the
                         gutter: that one is --label
    --isoforms           draw each transcript of an annotation on a row of its
                         own, named as the file names it, rather than each gene
                         once with every exon any of its transcripts uses
    --aggregate <HOW>    max, mean or min: the one value drawn for a pixel
                         that covers many bases. Without it, the profile runs
                         along the lowest value of a pixel holding several,
                         under a pale wash up to the highest, and the key
                         says so; a ring takes the max. Of a bigWig, also
                         which summary of a zoom level is drawn
    --style <HOW>        area, line or bars for coverage, steps or line for
                         windows, differences or all for an alignment, stacked
                         or line for frequencies, triangle or arcs for pairs,
                         and lollipop, point, count or tick for variants,
                         which where it is left out are lollipops while there
                         is room for their heads, then points or counts
    --log                a log scale, for coverage, for an estimate over time
                         and for the colours of pairs, as a contact map is read
    --max <V>            the top of the scale, pinned, so figures drawn apart
                         are read off one ceiling: of a coverage, a
                         recombination rate or a scan, as 100 for a depth; of
                         windows, with the bottom as far below the line; and
                         the value a matrix, a heatmap or pairs draw at full
                         colour, as 1 for an r². What runs past it is struck
                         along the edge, or dotted, and the end reads 100+
    --color <HEX>        as in '#d55e00', or a colour's name, as darkred, or
                         rgb(213,94,0); what is no colour is refused. After
                         calls, every call in it, each consequence keeping its
                         shape, of which there are four
    --genetic-code <N>   the NCBI translation table a codon ruler reads, as 2
                         for vertebrate mitochondria; by default the one the
                         annotation's CDS names, or 1, whose residues 11 shares
    --format <NAME>      bedgraph, depth or values for coverage, bed or gff3
                         for features and loci, when the file cannot be told
                         by looking at it

FIGURE OPTIONS
    --title <TEXT>
    --width <PX>         900 by default; one too narrow for the figure's margins,
                         names and tracks is raised to the narrowest that
                         holds them, and says so
    --theme <NAME>       light or dark
    --background <HEX>   the colour under the figure, as in '#fbfaff', for a
                         page or a slide of another colour than the theme's
    --no-axis            leave out the ruler
    --no-region-label    leave out the locus printed at the top right
    --no-legend          leave out the key to the colours a tree's branches and
                         the strips of a --traits sheet are painted in, and
                         to the bases where they are blocks too narrow for
                         their letters
    --same-scale         draw the tracks that measure the same thing on one
                         scale, as the depths of several samples, in every
                         panel, so the same height is the same value; a track
                         given --max keeps its own
    --panel-columns <N>  lay the panels of several places N to a row, in the
                         order the places are written, as 2 for two genes side
                         by side; one under the other by default
    --circular           the place, one whole sequence, drawn as a circle: each
                         track a ring, the first outermost, inside the ruler,
                         a breakend join a chord across the middle, and a key
                         under it naming each ring. Features, coverage,
                         windows, variants, structural calls and a FASTA's GC
                         skew are rings; the circle is as long as a FASTA, a
                         BAM, a VCF's ##contig or a GFF3's ##sequence-region
                         says, or a span written from 1. --width is its side
    --shade <PLACE[=NAME]>
                         shade a stretch across every track laid on the
                         coordinates, behind them, with its NAME at the head
                         of the column: a span, as chr1:1,001-2,000, one base,
                         as chr1:1,500, a gene the annotation names, or a span
                         with no sequence, as 120-180, on the figure's own
                         axis; the flag again for another
    --rename <FROM=TO>   read a sequence a file calls FROM as the figure's TO,
                         as --rename 1=NC_000962.3 for a PLINK table beside a
                         FASTA; several joined by commas, or the flag again
    --colors <COLUMN=VALUE:#HEX,...>
                         colours of your own for the values of a --traits
                         column, in its strips, its key and the branches
                         --color-by paints, as country=Peru:#e7298a; values
                         joined by commas, and the flag again for another
                         column. Every sheet of the figure takes them
    -o, --output <FILE>  the file the figure is written to, standard output by
                         default. A name ending in .pdf is written as PDF and
                         any other as SVG; one ending in .png, .eps, .gz or
                         another format is refused, and the message names a
                         tool that makes it from one of them. A PDF embeds the
                         Liberation faces its text is set in
    -h, --help
    -V, --version

COMMANDS, written as the first word
    karyon help <TOPIC>  the help on one topic: a track and only the options
                         it takes, as karyon help coverage; the track a format
                         is drawn as, as karyon help hic; or all of this, as
                         karyon help all
    karyon completions <SHELL>
                         a shell's script for tab completion: bash, zsh or
                         fish, each completing karyon's options, the words
                         they take and the names of files. Where each script
                         goes is on the guide's installation page
    karyon man           this help as a manual page, set in roff for man

    A gene or a sequence called help, completions or man is drawn when it is
    written after a file, as karyon genes.gff3 man: a command is the first
    word, and only the first.

COORDINATES
    BED, bedGraph and cytoBand are read 0-based and half-open. GFF3, VCF, SAM
    and samtools depth are read 1-based and inclusive. Both come out at the
    same place in the figure.

COMPRESSED AND BINARY FILES
    A file compressed with gzip or bgzip is read as the text inside it, and
    one compressed with bgzip and indexed by tabix, with calls.vcf.gz.csi or
    calls.vcf.gz.tbi beside it, a window at a time: its header and the rows
    over the region, for --variants, --genotypes, --coverage, --windows,
    --dynseq, --junctions, --manhattan, --heatmap and --features, and for
    --methylation given --modification. Rows outside the region are not read,
    so the figure is the whole file's wherever the whole file draws one, and
    an index older than its file is not trusted. A BAM is read by --coverage,
    --pileup and --split-reads, through the .csi or the .bai beside it,
    looked for in that order as samtools looks, so only the reads over the
    region are read. A BCF is read as the VCF bcftools view writes for it: by
    --variants and --genotypes through the .csi bcftools index writes beside
    it, so only the records over the region are read, and by --structural
    whole, as a VCF is; only --genotypes reads its samples' columns. A
    bigWig, a bigBed and a 2bit are read through the index each one holds, so
    only the blocks over the region are read: a bigWig by --coverage, from
    the summary it keeps at the scale it is drawn at, and by --windows and
    --dynseq; a bigBed by --features; and a 2bit by --sequence, --orfs and
    --with-sequence. A .hic is read by --pairs through the index it holds, at
    one resolution, its map of the sequence with itself over the region and
    no more. Each of these is told by its first bytes, and is named rather
    than piped, since it is read out of order; one compressed with gzip is
    refused with the gunzip -k that gives it back. CRAM, and cooler's .cool
    and .mcool, which are HDF5, are not read here; a track handed one says
    which command writes what it reads, and a pipe brings that in:

    samtools depth -a -r NC_000962.3:761000-763000 aln.cram \\
      | karyon NC_000962.3:761,000-763,000 --coverage - --label depth -o rpoB.svg

EXAMPLE
    karyon NC_000962.3:761,000-763,000 \\
      --coverage depth.bedgraph --label depth --aggregate min \\
      --sequence H37Rv.fa \\
      --features genes.gff3 --label annotation \\
      --variants calls.vcf --label variants \\
      --title 'rpoB locus' -o rpoB.svg
";

fn main() -> ExitCode {
    let stdout = io::stdout();
    let screen = Screen {
        figure: stdout.is_terminal(),
        said: io::stderr().is_terminal(),
        folder: PathBuf::new(),
    };
    match words(std::env::args_os().skip(1))
        .and_then(|args| run_on(&args, &mut stdout.lock(), &screen))
    {
        Ok(()) => ExitCode::SUCCESS,
        Err(message) => {
            eprintln!("karyon: {message}");
            ExitCode::FAILURE
        }
    }
}

/// What of the program's output a person is looking at, rather than a pipe, a
/// file or a script's log.
#[derive(Default)]
struct Screen {
    /// Standard output is a terminal, where the text of a figure is no use to
    /// anyone: thousands of characters of markup, for want of a `-o`. The
    /// figure goes to a file instead.
    figure: bool,
    /// Standard error is, so what was written is said. A script is told
    /// nothing it did not ask for.
    said: bool,
    /// Where a figure given no name is written.
    folder: PathBuf,
}

/// The words of the command line as text, or the first that is not UTF-8,
/// named.
///
/// The parser reads text, and `std::env::args` panics on a word that is not
/// one, so a label typed in Latin-1 or a file named in a legacy encoding was a
/// panic and exit 101 rather than a line saying which word it was. The word is
/// written as Rust writes it, with the bytes that are not UTF-8 as `\xE9`.
fn words(args: impl IntoIterator<Item = OsString>) -> Result<Vec<String>, String> {
    args.into_iter()
        .map(|word| {
            word.into_string().map_err(|word| {
                format!(
                    "{word:?} is not UTF-8, which karyon reads every word of its command line \
                     as; a file named so can be renamed, or linked to under a name that is"
                )
            })
        })
        .collect()
}

/// [`run_on`], for a script or a pipe, which is what a test is.
#[cfg(test)]
fn run(args: &[String], out: &mut dyn Write) -> Result<(), String> {
    run_on(args, out, &Screen::default())
}

/// Everything `main` does, with the errors still values, and what it prints
/// written to `out`, which is standard output.
fn run_on(args: &[String], out: &mut dyn Write, screen: &Screen) -> Result<(), String> {
    // Nothing at all is someone finding out what this is, and the answer is
    // the help rather than an error telling them to ask for it.
    if args.is_empty() {
        return standard_output(out, SHORT);
    }
    // Read through `Disk`, which takes compressed files out of their wrapper
    // and reads a BAM, and a bgzipped text file with a tabix index beside it,
    // a window at a time through its index.
    let mut disk = stack::Disk::default();
    let request = opened::request(args, &mut disk).map_err(|error| {
        // A file that is not there has nothing to say of a place, and is why.
        let mut named = opened::named_on(args).into_iter();
        let missing = || named.find_map(|name| no_file(&name));
        let missing = error.is_for_the_files().then(missing).flatten();
        missing.unwrap_or_else(|| error.to_string())
    })?;
    let invocation = match request {
        args::Request::Help => return standard_output(out, SHORT),
        args::Request::HelpOn(topic) => {
            let (pointer, help) = help_or_format(&topic)?;
            if let Some(pointer) = pointer {
                eprintln!("karyon: {pointer}");
            }
            return standard_output(out, &help);
        }
        args::Request::Version => {
            return standard_output(out, &format!("karyon {}\n", karyon::VERSION))
        }
        args::Request::Completions(shell) => {
            return standard_output(out, &completions::script(shell))
        }
        args::Request::Manual => return standard_output(out, &manual::page()),
        args::Request::Draw(invocation) => invocation,
        // Request is #[non_exhaustive] and this program is a crate of its own,
        // so it needs an arm for a request it was written without. Built with
        // the library it ships with, as it always is, nothing reaches it.
        _ => return Err("this build of karyon cannot answer that".to_string()),
    };

    let drawn = stack::build_files(&invocation, &mut disk, |_, _| None);
    let svg = drawn.map_err(|error| match &error {
        stack::BuildError::Open { path, cause, .. } if cause.kind() == io::ErrorKind::NotFound => {
            no_file(path).unwrap_or_else(|| error.to_string())
        }
        _ => error.to_string(),
    })?;
    // A figure drawn with something its reader should know is still a figure,
    // so what it says goes to standard error and the exit stays nought.
    for note in &disk.notes {
        eprintln!("karyon: {note}");
    }
    match &invocation.output {
        Some(path) if invocation.writes_pdf() => {
            let pdf = karyon::Pdf::from_svg(&svg)
                .ok_or_else(|| format!("{}: the figure has no size", path.display()))?;
            // The same rule as the notes above: the PDF is written, and what
            // it could not carry over from the SVG is said, not refused.
            for note in &pdf.notes {
                eprintln!("karyon: {}: {note}", path.display());
            }
            pdf.save(path).map_err(|error| unwritten(path, &error))?
        }
        Some(path) => fs::write(path, svg).map_err(|error| unwritten(path, &error))?,
        None if screen.figure => {
            let path = written_beside(&screen.folder, &name_for(&invocation), &svg)?;
            eprintln!(
                "karyon: wrote {}; -o names it, as -o fig.svg or -o fig.pdf",
                path.display()
            );
            return Ok(());
        }
        None => return standard_output(out, &svg),
    }
    if let Some(path) = invocation.output.as_ref().filter(|_| screen.said) {
        eprintln!("karyon: wrote {}", path.display());
    }
    Ok(())
}

/// What is said of a file that is not there, with the ones beside where it
/// would be that are called nearly the same. `None` for one that is.
fn no_file(name: &str) -> Option<String> {
    let path = Path::new(name);
    if path.exists() {
        return None;
    }
    let folder = path
        .parent()
        .filter(|folder| !folder.as_os_str().is_empty());
    if let Some(folder) = folder.filter(|folder| !folder.exists()) {
        return Some(format!(
            "there is no file {name}, nor a folder {}",
            folder.display()
        ));
    }
    let held: Vec<String> = fs::read_dir(folder.unwrap_or(Path::new(".")))
        .into_iter()
        .flatten()
        .filter_map(|entry| entry.ok()?.file_name().into_string().ok())
        .collect();
    let wanted = path.file_name()?.to_str()?;
    let near: Vec<String> = opened::nearly(&held, wanted)
        .into_iter()
        .map(|near| path.with_file_name(near).display().to_string())
        .collect();
    let near = match near.split_last() {
        None => String::new(),
        Some((one, [])) => format!("; did you mean {one}?"),
        Some((last, rest)) => format!("; did you mean {} or {last}?", rest.join(", ")),
    };
    Some(format!("there is no file {name}{near}"))
}

/// What a figure given no name is called: the place it is of, where the line
/// wrote one, or else its first file, with nothing in it a file name cannot
/// hold.
fn name_for(invocation: &args::Invocation) -> String {
    let place = match (&invocation.named, &invocation.region) {
        (Some(name), _) => Some(name.clone()),
        (None, Some(region)) => Some(region.to_string()),
        (None, None) => None,
    };
    let file = || {
        let files = invocation.files();
        let name = files.first()?.file_name()?.to_str()?;
        // `calls.vcf.gz` is `calls`, and `sample.1.bam` is `sample.1`.
        let name = name.strip_suffix(".gz").unwrap_or(name);
        let stem = name.rsplit_once('.').map_or(name, |(stem, _)| stem);
        Some(stem.to_string())
    };
    let name: String = place
        .or_else(file)
        .unwrap_or_default()
        .chars()
        .map(|c| match c {
            c if c.is_alphanumeric() || "-_.".contains(c) => c,
            _ => '_',
        })
        .take(80)
        .collect();
    let name = name.trim_matches(|c| c == '.' || c == '_' || c == '-');
    if name.is_empty() { "karyon" } else { name }.to_string()
}

/// Writes a figure given no name as `name.svg` in `folder`, or as
/// `name-2.svg` and so on where that is taken: a name nobody wrote is no leave
/// to write over a file somebody did.
fn written_beside(folder: &Path, name: &str, svg: &str) -> Result<PathBuf, String> {
    for at in 1..=999 {
        let file = match at {
            1 => format!("{name}.svg"),
            _ => format!("{name}-{at}.svg"),
        };
        let path = folder.join(file);
        match fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&path)
        {
            Ok(mut file) => {
                return file
                    .write_all(svg.as_bytes())
                    .map(|()| path.clone())
                    .map_err(|error| unwritten(&path, &error))
            }
            Err(error) if error.kind() == io::ErrorKind::AlreadyExists => {}
            Err(error) => {
                return Err(format!(
                    "{}; name the figure with -o, as -o fig.svg",
                    unwritten(&path, &error)
                ))
            }
        }
    }
    Err(format!(
        "{name}.svg is taken, and so are the names after it up to {name}-999.svg; name the \
         figure with -o, as -o fig.svg"
    ))
}

/// Why a figure could not be written to `path`: the folder it goes in where
/// that is what is missing, since "no such file" of a file about to be made
/// says nothing.
fn unwritten(path: &std::path::Path, error: &io::Error) -> String {
    match path.parent() {
        Some(folder) if !folder.as_os_str().is_empty() && !folder.exists() => format!(
            "{}: there is no folder {}; make it first",
            path.display(),
            folder.display()
        ),
        _ => format!("{}: {error}", path.display()),
    }
}

/// Writes `text` to `out`, standard output, and says why where it cannot.
///
/// Everything the program prints goes through here: a figure, a script, the
/// manual page, the help and the version are piped as often as not, as
/// `karyon help all | head` pipes them, and `print!` panics on a pipe whose
/// reader has gone. The help and the version were printed so, and died with a
/// panic and exit 101 where the figure said why in one line and exited 1.
fn standard_output(out: &mut dyn Write, text: &str) -> Result<(), String> {
    out.write_all(text.as_bytes())
        .and_then(|()| out.flush())
        .map_err(|error| format!("standard output: {error}"))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `run` with what it prints kept rather than written to standard output.
    fn ran(args: &[String]) -> Result<String, String> {
        let mut out = Vec::new();
        run(args, &mut out)?;
        Ok(String::from_utf8(out).expect("karyon prints UTF-8"))
    }

    /// A folder of its own for a test that writes one, gone when it is done.
    struct Folder(PathBuf);

    impl Folder {
        fn new(name: &str) -> Folder {
            let folder = std::env::temp_dir().join(format!("karyon-{name}-{}", std::process::id()));
            let _ = fs::remove_dir_all(&folder);
            fs::create_dir_all(&folder).unwrap();
            Folder(folder)
        }

        fn holding(self, name: &str, text: &str) -> Folder {
            fs::write(self.0.join(name), text).unwrap();
            self
        }

        fn path(&self, name: &str) -> String {
            self.0.join(name).display().to_string()
        }

        fn names(&self) -> Vec<String> {
            let mut names: Vec<String> = fs::read_dir(&self.0)
                .unwrap()
                .map(|entry| entry.unwrap().file_name().into_string().unwrap())
                .collect();
            names.sort();
            names
        }
    }

    impl Drop for Folder {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.0);
        }
    }

    const GENES: &str = "chr1\t.\tgene\t100\t900\t.\t+\t.\tID=g1;Name=one\n";

    /// On a terminal a figure given no name goes to a file, and the text of it
    /// does not go by on the screen; down a pipe it is what is printed.
    #[test]
    fn a_figure_given_no_name_is_a_file_on_a_terminal_and_text_down_a_pipe() {
        let folder = Folder::new("unnamed").holding("genes.gff3", GENES);
        let screen = Screen {
            figure: true,
            said: true,
            folder: folder.0.clone(),
        };
        let line = |place: &str| [place.to_string(), folder.path("genes.gff3")];
        let mut out = Vec::new();
        run_on(&line("chr1:1-1,000"), &mut out, &screen).unwrap();
        run_on(&line("one"), &mut out, &screen).unwrap();
        // A second is another file, since nobody said to write over the first.
        run_on(&line("one"), &mut out, &screen).unwrap();
        assert!(out.is_empty(), "{}", String::from_utf8_lossy(&out));
        assert_eq!(
            folder.names(),
            ["chr1_1-1000.svg", "genes.gff3", "one-2.svg", "one.svg"]
        );
        let written = fs::read_to_string(folder.path("one.svg")).unwrap();
        assert_eq!(ran(&line("one")).unwrap(), written);
        assert_eq!(folder.names().len(), 4, "a pipe writes no file");
    }

    #[test]
    fn a_figure_given_no_name_is_called_after_its_place_or_its_first_file() {
        for (line, name) in [
            ("one genes.gff3", "one"),
            ("chr1:1,000-2,000 genes.gff3", "chr1_1000-2000"),
            ("HLA-A*01:01 genes.gff3", "HLA-A_01_01"),
            ("data/tree.nwk", "tree"),
            ("sample.1.cov.bedgraph.gz", "sample.1.cov"),
            ("../..nwk", "karyon"),
        ] {
            let args: Vec<String> = line.split_whitespace().map(String::from).collect();
            let args::Request::Draw(invocation) = args::parse(&args).unwrap() else {
                panic!("{line}: not a figure");
            };
            assert_eq!(name_for(&invocation), name, "{line}");
        }
    }

    /// A file that is not there is named, with the one it may have been, in
    /// place of the system's `No such file or directory (os error 2)`, and
    /// before anything is said of a place the line does not write either.
    #[test]
    fn a_file_that_is_not_there_is_said_with_the_one_beside_it() {
        let folder = Folder::new("missing").holding("genes.gff3", GENES);
        let near = format!(
            "there is no file {}; did you mean {}?",
            folder.path("gene.gff3"),
            folder.path("genes.gff3")
        );
        for line in [vec!["one".to_string()], vec![]] {
            let mut line = line;
            line.push(folder.path("gene.gff3"));
            assert_eq!(ran(&line).unwrap_err(), near);
        }
        let far = [folder.path("reads.bam")];
        assert_eq!(
            ran(&far).unwrap_err(),
            format!("there is no file {}", far[0])
        );
        let nowhere = [folder.path("runs/genes.gff3")];
        assert_eq!(
            ran(&nowhere).unwrap_err(),
            format!(
                "there is no file {}, nor a folder {}",
                nowhere[0],
                folder.path("runs")
            )
        );
    }

    /// A line of files alone is drawn, over the sequence they name.
    #[test]
    fn a_line_with_no_place_draws_what_its_files_name() {
        let folder = Folder::new("placeless").holding("genes.gff3", GENES);
        let file = folder.path("genes.gff3");
        let alone = ran(std::slice::from_ref(&file)).unwrap();
        assert_eq!(alone, ran(&["chr1".to_string(), file]).unwrap());
        assert!(alone.starts_with("<svg"));
    }

    #[test]
    fn help_is_printed_rather_than_a_figure() {
        assert_eq!(ran(&["--help".to_string()]).unwrap(), SHORT);
    }

    /// Everything printed goes to one writer that says where it failed, as a
    /// figure always did. The help and the version went through `print!`,
    /// which panics on a pipe whose reader has gone, so `karyon --version |
    /// true` and `karyon help all | head -1` died with a panic and exit 101.
    #[test]
    fn a_pipe_whose_reader_has_gone_is_an_error_and_not_a_panic() {
        struct Gone;
        impl Write for Gone {
            fn write(&mut self, _: &[u8]) -> io::Result<usize> {
                Err(io::ErrorKind::BrokenPipe.into())
            }
            fn flush(&mut self) -> io::Result<()> {
                Ok(())
            }
        }
        for line in [
            "",
            "--help",
            "-V",
            "--version",
            "help",
            "help all",
            "help coverage",
            "help hic",
            "man",
            "completions zsh",
        ] {
            let words: Vec<String> = line.split_whitespace().map(String::from).collect();
            let error = run(&words, &mut Gone).expect_err(line);
            assert!(error.starts_with("standard output: "), "{line:?}: {error}");
        }
        assert_eq!(
            ran(&["-V".to_string()]).unwrap(),
            format!("karyon {}\n", karyon::VERSION)
        );
    }

    #[test]
    fn an_output_named_pdf_is_written_as_pdf_and_any_other_as_svg() {
        let folder = std::env::temp_dir().join(format!("karyon-pdf-{}", std::process::id()));
        fs::create_dir_all(&folder).unwrap();
        let fasta = folder.join("ref.fa");
        fs::write(&fasta, ">chr1\nACGTACGTACGTACGTACGT\n").unwrap();
        let draw = |name: &str| {
            let out = folder.join(name);
            let argv: Vec<String> = ["chr1:1-20", fasta.to_str().unwrap(), "-o"]
                .iter()
                .map(|word| word.to_string())
                .chain([out.display().to_string()])
                .collect();
            ran(&argv).unwrap();
            fs::read(out).unwrap()
        };
        for name in ["fig.pdf", "FIG.PDF"] {
            let pdf = draw(name);
            assert!(pdf.starts_with(b"%PDF-1.4\n"), "{name}");
            assert!(pdf.ends_with(b"%%EOF\n"), "{name}");
        }
        let svg = draw("fig.svg");
        assert!(svg.starts_with(b"<svg "));
        fs::remove_dir_all(&folder).unwrap();
    }

    /// A word that is not UTF-8, as a label typed in Latin-1 or a file named
    /// in a legacy encoding, is named in the refusal; `std::env::args`
    /// panicked on one, and the program died with exit 101.
    #[cfg(unix)]
    #[test]
    fn a_word_that_is_not_utf8_is_named_and_not_a_panic() {
        use std::os::unix::ffi::OsStringExt;
        let line = ["rpoB", "reads.bam", "--label"]
            .map(OsString::from)
            .into_iter()
            .chain([OsString::from_vec(b"caf\xe9".to_vec())]);
        let error = words(line).unwrap_err();
        assert!(error.starts_with(r#""caf\xE9" is not UTF-8"#), "{error}");
        assert_eq!(
            words(["rpoB", "caf\u{e9}"].map(OsString::from)).unwrap(),
            ["rpoB", "caf\u{e9}"]
        );
    }

    #[test]
    fn a_command_line_that_makes_no_sense_is_an_error_and_not_a_panic() {
        let error = ran(&["--nonsense".to_string()]).unwrap_err();
        assert!(error.contains("unknown flag"), "{error}");
    }

    /// Against the parser's own list rather than a copy of it, so a track
    /// wired up and left out of the help text is a failing test instead of a
    /// flag nobody can find.
    #[test]
    fn the_help_text_names_every_track_flag() {
        for kind in args::Kind::ALL {
            assert!(
                HELP.contains(kind.dashed()),
                "the help text does not mention {}",
                kind.dashed()
            );
        }
        // And the modifiers that name data rather than a setting: the unit a
        // column is in, and every flag that picks one of the several things a
        // file holds, taken from the parser rather than written out here.
        assert!(HELP.contains("--identity"), "--identity is undocumented");
        for kind in args::Kind::ALL {
            if let Some(flag) = kind.selector() {
                assert!(HELP.contains(flag), "{flag} is undocumented");
            }
        }
        // And every flag that carries a second file, which is not a track.
        for kind in args::Kind::ALL {
            if let Some(flag) = kind.second_flag() {
                assert!(HELP.contains(flag), "{flag} is undocumented");
            }
        }
    }

    /// Every flag the parser answers to, against the help text and the guide.
    ///
    /// The track flags above are taken from a list the parser exports, and the
    /// modifiers are not: they are match arms, and nothing but this reads them.
    /// So they are read here, out of the source, and both places that describe
    /// them are checked against the one place that implements them. Without
    /// this, `--projection` was added to the program and reached neither the
    /// help text nor the guide, and nothing said so.
    #[test]
    fn the_help_text_and_the_guide_name_every_flag_the_parser_answers_to() {
        const PARSER: &str = include_str!("../../cli/args.rs");
        const GUIDE: &str = include_str!("../../../docs/guide/cli.md");
        // A match arm on a flag, at the indentation the parse loop is written
        // at, so a flag named in a comment or a message is not mistaken for one
        // the parser answers to.
        //
        // Three shapes of arm: `"--label" =>`, `"-o" | "--output" =>`, and
        // `flag @ ("--against" | "--with-tree" | ...) =>`, which binds the
        // spelling for the one mechanism several flags share. Reading only the
        // first shape left the second and third out of this check, and so out
        // of the list a mistyped flag is matched against. The third is wrapped
        // onto a second line, `| "--with-moves") =>`, once it is wider than a
        // line, and the two lines are read as one.
        let mut flags: Vec<String> = Vec::new();
        let mut pending = String::new();
        for line in PARSER.lines() {
            let Some(rest) = line.strip_prefix("            ") else {
                pending.clear();
                continue;
            };
            let rest = match rest.strip_prefix("| ") {
                Some(more) if !pending.is_empty() => format!("{pending} | {more}"),
                _ => rest.strip_prefix("flag @ (").unwrap_or(rest).to_string(),
            };
            pending.clear();
            if !rest.starts_with("\"-") {
                continue;
            }
            let Some(arms) = rest.split(" =>").next() else {
                continue;
            };
            if arms.len() == rest.len() {
                // A pattern that goes on on the next line.
                pending = rest.clone();
                continue;
            }
            for piece in arms.trim_end_matches(')').split(" | ") {
                let flag = piece.trim().trim_matches('"').to_string();
                if flag.starts_with('-') && flag != "-" && !flags.contains(&flag) {
                    flags.push(flag);
                }
            }
        }
        assert!(
            flags.len() > 40,
            "only {} flags found; the parse loop has been rewritten and this no longer reads it",
            flags.len()
        );
        // The list a mistyped flag is matched against is the same list.
        let mut listed: Vec<&str> = args::FLAGS
            .iter()
            .copied()
            .filter(|flag| !matches!(*flag, "--help" | "--version"))
            .collect();
        let mut answered: Vec<&str> = flags.iter().map(String::as_str).collect();
        listed.sort_unstable();
        answered.sort_unstable();
        assert_eq!(listed, answered, "args::FLAGS and the parse loop disagree");
        for flag in &flags {
            assert!(names(HELP, flag), "{flag} is not in the help text");
            assert!(names(GUIDE, flag), "{flag} is not in docs/guide/cli.md");
        }
    }

    /// Whether `text` writes `flag` as a word of its own, and not only as the
    /// start of a longer one: `--max` is in `--max-rows`, and `--color` in
    /// `--color-by`, so a flag missing from the help was found inside its
    /// neighbour's name and the check passed.
    fn names(text: &str, flag: &str) -> bool {
        let part = |c: Option<char>| c.is_some_and(|c| c.is_ascii_alphanumeric() || c == '-');
        text.match_indices(flag).any(|(at, _)| {
            !part(text[..at].chars().next_back()) && !part(text[at + flag.len()..].chars().next())
        })
    }

    #[test]
    fn a_flag_is_named_as_a_word_and_not_inside_a_longer_one() {
        assert!(names("--max <V> the top", "--max"));
        assert!(names("`--max`, and", "--max"));
        assert!(!names("--max-rows <N>", "--max"));
        assert!(!names("--no-max", "--max"));
        assert!(names("--color-by KEY, or --color", "--color"));
    }

    /// Every option that takes a value takes one: given twice, to one track or
    /// to the figure, it is refused rather than the last one winning.
    ///
    /// Driven by the help text, so every option written there is checked, on
    /// a track the parser says takes it. `--highlight` is the one that adds to
    /// a list, so a second one is a second clade and not a contradiction.
    #[test]
    fn every_option_that_takes_a_value_refuses_a_second_one() {
        let mut checked = 0;
        for (flag, text) in entries(section("TRACK OPTIONS")) {
            let first = text.lines().next().unwrap_or_default();
            if flag == "--highlight" || !first.contains(" <") {
                continue;
            }
            let kind = args::Kind::ALL
                .iter()
                .copied()
                .find(|kind| takes(*kind, flag))
                .unwrap_or_else(|| panic!("no track takes {flag}"));
            let (_, value) = SAMPLES
                .iter()
                .find(|(name, _)| *name == flag)
                .unwrap_or_else(|| panic!("{flag} takes a value and has no sample"));
            let file = if kind.reads_nothing() { "" } else { "x.txt" };
            let line = format!(
                "chr1:1-10 {} {file} {flag} {value} {flag} {value}",
                kind.dashed()
            );
            let error = ran(&line
                .split_whitespace()
                .map(String::from)
                .collect::<Vec<_>>())
            .expect_err(&line);
            assert!(error.contains("given twice"), "{line}: {error}");
            checked += 1;
        }
        for (flag, value) in [
            ("--title", "a"),
            ("--width", "500"),
            ("--theme", "dark"),
            ("--background", "#fbfaff"),
            ("-o", "a.svg"),
        ] {
            let line = format!("chr1:1-10 {flag} {value} {flag} {value}");
            let error = ran(&line
                .split_whitespace()
                .map(String::from)
                .collect::<Vec<_>>())
            .expect_err(&line);
            assert!(error.contains("given twice"), "{line}: {error}");
            checked += 1;
        }
        assert!(checked > 30, "only {checked} options were checked");
    }

    /// The help a reader meets first, which has to fit where they meet it.
    /// A track's own help gives what that track does with an option, and
    /// only for an option the track takes. The tree's ran to seventy lines,
    /// through what a scan does with a threshold and a pileup with a cap.
    #[test]
    fn a_track_s_help_says_what_it_does_with_a_shared_option() {
        for kind in args::Kind::ALL {
            for (flag, _) in entries(section("TRACK OPTIONS")) {
                let Some(own) = said_for(kind, flag) else {
                    continue;
                };
                if !takes(kind, flag) {
                    continue;
                }
                assert!(
                    own.starts_with(&format!("    {flag}")),
                    "{}'s {flag} entry does not start with the flag",
                    kind.dashed()
                );
                for line in own.lines() {
                    assert!(line.chars().count() <= 80, "wider than a terminal: {line}");
                }
            }
        }
        let tree = help_on("tree").unwrap();
        for elsewhere in ["genome-wide", "pileup", "scan"] {
            assert!(
                !tree.contains(elsewhere),
                "the tree's help speaks of {elsewhere}"
            );
        }
        assert!(tree.lines().count() < 60, "{} lines", tree.lines().count());
        let scan = help_on("manhattan").unwrap();
        assert!(!scan.contains("phylogeny"), "{scan}");
        assert!(scan.contains("p = 5e-8"), "{scan}");
        // A --label of -log10 p printed the title twice, and the help did not
        // say the axis has one, nor that it is the header's.
        assert!(scan.contains("titled under"), "{scan}");
        assert!(scan.contains("-log10 p for"), "{scan}");
        assert!(scan.contains("p-values and LOG10P"), "{scan}");
        // `--max` is a top on one track, both ends on another and a colour on
        // a third, and each is told only its own.
        let windows = help_on("windows").unwrap();
        assert!(windows.contains("-2 to 2"), "{windows}");
        assert!(!windows.contains("full colour"), "{windows}");
        let pairs = help_on("pairs").unwrap();
        assert!(pairs.contains("an r² is read against 1"), "{pairs}");
        // A `.hic` lists no cell of nought, and the blank where one would be
        // read as a cell left undrawn.
        let flat = pairs.split_whitespace().collect::<Vec<_>>().join(" ");
        assert!(
            flat.contains("a cell it does not list, a count of nought, is left blank"),
            "{pairs}"
        );
        let heatmap = help_on("heatmap").unwrap();
        assert!(heatmap.contains("the loss keeps its own end"), "{heatmap}");
        let coverage = help_on("coverage").unwrap();
        assert!(coverage.contains("--max <V>"), "{coverage}");
        assert!(!coverage.contains("full colour"), "{coverage}");
        assert!(coverage.contains("the top label reads 100+"), "{coverage}");
        assert!(!scan.contains("100+"), "{scan}");
        assert!(heatmap.contains("the key reads 150+"), "{heatmap}");
        // Calls given a colour lose the consequences' colours, and say so.
        let variants = help_on("variants").unwrap();
        assert!(variants.contains("in place\n"), "{variants}");
        assert!(variants.contains("each keeps its shape"), "{variants}");
        // And says where the shapes run out, which is refused.
        assert!(variants.contains("five or more consequences in view are refused"));
    }

    /// A CRAM named on its own is taken for a depth and refused with the
    /// command that writes one, since reading it takes its codecs and a
    /// reference. The help said it was drawn.
    #[test]
    fn the_help_never_says_a_cram_named_on_its_own_is_drawn() {
        let said = HELP
            .split_once("is a track of the kind its name says:")
            .expect("the sentence on files named on their own")
            .1
            .split_once("a .gz is read")
            .expect("the end of that sentence")
            .0;
        assert!(said.contains("BAM draws its"), "{said}");
        assert!(!said.contains("CRAM"), "{said}");
        // And the help on a track lists every figure option, --shade and
        // --same-scale among them, which the line had left out.
        let coverage = help_on("coverage").unwrap();
        assert!(coverage.contains("--same-scale,"), "{coverage}");
        assert!(coverage.contains("--panel-columns,"), "{coverage}");
        assert!(!help_on("tree").unwrap().contains("--panel-columns"));
        assert!(coverage.contains("--shade,"), "{coverage}");
        // `--panel-columns` wherever the track is drawn over a place, its
        // own or one written, and `--shade` wherever it is laid on the
        // coordinates: an alignment's help left the first out, though two
        // panels of an alignment draw, and a tree's offered the second,
        // which a figure of trees refuses.
        for kind in args::Kind::ALL {
            let help = help_on(kind.flag()).unwrap();
            let columns = kind.needs_region() || kind.own_place();
            assert_eq!(help.contains("--panel-columns"), columns, "{help}");
            let shaded = !matches!(
                kind,
                args::Kind::Tree | args::Kind::Tanglegram | args::Kind::Snps | args::Kind::Ideogram
            );
            assert_eq!(help.contains("--shade"), shaded, "{help}");
        }
        for track in [
            "msa",
            "logo",
            "frequencies",
            "phylodynamics",
            "selection",
            "squiggle",
        ] {
            assert!(
                help_on(track).unwrap().contains("--panel-columns,"),
                "{track}"
            );
        }
        // And `--circular` where the track has a ring, and not where it is
        // refused.
        assert!(coverage.contains("--circular,"), "{coverage}");
        assert!(!help_on("tree").unwrap().contains("--circular"));
    }

    /// The short help names the tracks drawn across a genome with no place
    /// by their flags, the ones the parser spreads: a windows table read as
    /// a heatmap is a table too, and `a scan, bedGraph or segment table` was
    /// read as saying it would span the genome. And it says a BAM needs a
    /// place: `--coverage` files alone were said to span the genome, and a
    /// BAM, which is one, is refused without a place.
    #[test]
    fn the_short_help_names_the_tracks_that_need_no_place() {
        let flat = SHORT.split_whitespace().collect::<Vec<_>>().join(" ");
        let said = flat
            .split_once("the full command is printed;")
            .expect("the sentence on what needs no place")
            .1
            .split_once("span the genome")
            .expect("its end")
            .0;
        let said: Vec<&str> = said
            .split(|c: char| c.is_whitespace() || c == ',')
            .filter(|word| word.starts_with("--"))
            .collect();
        let spread: Vec<&str> = args::Kind::ALL
            .iter()
            .filter(|kind| kind.genome_wide())
            .map(|kind| kind.dashed())
            .collect();
        let mut sorted = said.clone();
        sorted.sort_unstable();
        let mut expected = spread.clone();
        expected.sort_unstable();
        assert_eq!(sorted, expected, "{said:?}");
        // What it says alone spans the genome does, and a BAM does not.
        let parsed = |line: &str| {
            let words: Vec<String> = line.split_whitespace().map(String::from).collect();
            args::parse(&words)
        };
        assert!(
            flat.contains("a bedGraph or bigWig of --coverage alone"),
            "{flat}"
        );
        for line in ["depth.bedgraph", "depth.bw", "--coverage depth.bw"] {
            match parsed(line) {
                Ok(args::Request::Draw(invocation)) => {
                    assert!(invocation.genome_wide(), "{line}")
                }
                other => panic!("{line}: {other:?}"),
            }
        }
        assert!(flat.contains("a BAM is its depth over a place"), "{flat}");
        for line in ["reads.bam", "--coverage reads.bam"] {
            assert!(parsed(line).is_err(), "{line}");
        }
        // And a heatmap, whose table has a bedGraph's first three columns,
        // is one of them, and says so in its own help.
        assert!(spread.contains(&"--heatmap"));
        let heatmap = help_on("heatmap").unwrap();
        assert!(
            heatmap.contains("With no place, across the whole"),
            "{heatmap}"
        );
    }

    /// A PDF named Helvetica and Courier and embedded neither, which a
    /// journal's font check flags, and `-o` said so with the Ghostscript line
    /// that embedded them. The faces are embedded now, so the help says that
    /// and leaves the workaround out.
    #[test]
    fn the_help_on_a_pdf_says_its_faces_are_embedded() {
        let (_, output) = entries(section("FIGURE OPTIONS"))
            .into_iter()
            .find(|(flag, _)| *flag == "-o")
            .expect("an entry for -o");
        let said = output.split_whitespace().collect::<Vec<_>>().join(" ");
        assert!(
            said.contains("A PDF embeds the Liberation faces its text is set in"),
            "{said}"
        );
        for gone in ["not embedded", "Helvetica", "pdfwrite"] {
            assert!(!said.contains(gone), "{gone}: {said}");
        }
        for line in output.lines() {
            assert!(line.chars().count() <= 80, "wider than a terminal: {line}");
        }
    }

    /// Calls are coloured by the consequence an annotator wrote, and `karyon
    /// help variants` said only `point calls, VCF or BCF`, so a reader after
    /// calls of one colour had nothing to say what colours them now.
    #[test]
    fn the_help_on_calls_says_what_colours_them() {
        let variants = help_on("variants").unwrap();
        assert!(
            variants.contains("coloured by the consequence"),
            "{variants}"
        );
        for field in ["ANN", "BCSQ", "CSQ"] {
            assert!(names(&variants, field), "{field}: {variants}");
        }
        assert!(variants.contains("--color <HEX>"), "{variants}");
    }

    /// What two readers looked for on the page they started from and found on
    /// another or nowhere. `--shade` was offered on the whole-genome page
    /// alone; the change that numbers the codons did not say its CDS comes from
    /// the annotation on the line, so `genes.gff3` was kept there by guesswork; and a page
    /// titled `Many samples in windows` was opened for sample sheets and was a
    /// heatmap with no word of where they are.
    #[test]
    fn the_pages_readers_start_on_offer_what_they_looked_for() {
        const READS: &str = include_str!("../../../docs/your-data/reads.md");
        const SAMPLES: &str = include_str!("../../../docs/your-data/samples.md");
        const NAV: &str = include_str!("../../../mkdocs.yml");
        // Each change is its command on one line and what to know of it under.
        let changes: Vec<&str> = READS
            .split_once("class=\"k-changes\"")
            .and_then(|(_, rest)| rest.split_once("</div>"))
            .expect("the reads page has a list of changes")
            .0
            .split("\n- ")
            .skip(1)
            .collect();
        assert!(
            changes.iter().any(|change| names(change, "--shade")),
            "the reads page offers no --shade"
        );
        let codons = changes
            .iter()
            .find(|change| names(change, "--codons"))
            .expect("a change numbers the codons");
        assert!(codons.contains("CDS in `genes.gff3`"), "{codons}");
        assert!(
            READS
                .split_whitespace()
                .collect::<Vec<_>>()
                .join(" ")
                .contains("`ANN`, `BCSQ` or `CSQ`"),
            "the calls' colour unexplained"
        );

        assert!(SAMPLES.contains("title: A heatmap of many samples"));
        assert!(SAMPLES.contains("# A heatmap of many samples"));
        assert!(SAMPLES.contains("(../guide/formats.md#the-sample-sheet)"));
        assert!(NAV.contains("- A heatmap of many samples: your-data/samples.md"));
    }

    #[test]
    fn the_short_help_fits_on_a_screen_and_names_every_track() {
        let lines: Vec<&str> = SHORT.lines().collect();
        assert!(lines.len() <= 40, "{} lines", lines.len());
        for line in &lines {
            assert!(line.chars().count() <= 80, "wider than a terminal: {line}");
        }
        for kind in args::Kind::ALL {
            let named = SHORT.split_whitespace().any(|word| word == kind.dashed());
            assert!(named, "the short help does not name {}", kind.dashed());
        }
        assert!(SHORT.contains("karyon help <track>"));
        assert!(SHORT.contains("karyon help all"));
        assert!(SHORT.contains("karyon completions bash|zsh|fish"));
        assert!(SHORT.contains("karyon man"));
    }

    /// Every command is written up in the help, which the scripts and the
    /// manual page are made from, and the entry on the scripts names every
    /// shell the parser writes one for.
    #[test]
    fn the_help_writes_up_every_command() {
        let commands = commands();
        let words: Vec<&str> = commands.iter().map(|(word, _)| *word).collect();
        assert_eq!(words, ["help", "completions", "man"]);
        for (word, entry) in &commands {
            let line = match *word {
                "help" => vec!["help".to_string(), "all".to_string()],
                "completions" => vec!["completions".to_string(), "zsh".to_string()],
                _ => vec![word.to_string()],
            };
            assert!(
                !matches!(args::parse(&line), Ok(args::Request::Draw(_)) | Err(_)),
                "{line:?}"
            );
            for line in entry.lines() {
                assert!(line.chars().count() <= 80, "wider than a terminal: {line}");
            }
        }
        for (_, shell) in args::Shell::ALL {
            assert!(names(&commands[1].1, shell), "{shell}");
        }
        let (names, value, said) = split_entry(&commands[1].1);
        assert_eq!(
            (names, value),
            (vec!["karyon", "completions"], Some("SHELL"))
        );
        assert!(said.starts_with("a shell's script for tab completion: bash"));
        let (names, value, _) = split_entry("    -o, --output <FILE>  the file");
        assert_eq!((names, value), (vec!["-o", "--output"], Some("FILE")));
    }

    /// A format's name is answered with the help on the track a file of it
    /// is, named on its own, after a line naming that track and the others
    /// that read one. `karyon help hic` was refused as no track, and the
    /// options a .hic takes were found under --pairs in `karyon help all`.
    #[test]
    fn the_help_on_a_format_is_its_track_s() {
        let (pointer, help) = help_or_format("hic").unwrap();
        assert_eq!(
            pointer.as_deref(),
            Some("a .hic named on its own is a --pairs track")
        );
        assert_eq!(help, help_on("pairs").unwrap());
        let (pointer, _) = help_or_format("bcf").unwrap();
        assert_eq!(
            pointer.as_deref(),
            Some(
                "a .bcf named on its own is a --variants track; --genotypes and --structural \
                 read one too"
            )
        );
        let (pointer, help) = help_or_format("genes.gtf.gz").unwrap();
        assert_eq!(
            pointer.as_deref(),
            Some("genes.gtf.gz named on its own is a --features track")
        );
        assert_eq!(help, help_on("features").unwrap());
        // A format karyon does not read is said to be so, with the command
        // that writes the text a track reads, before that track's help: `help
        // cram` said a .cram named on its own is a --coverage track, which
        // refuses one, as every track does.
        for (topic, said, track) in [
            (
                "cram",
                "a .cram is not read here: samtools depth -a -r REGION FILE.cram writes its \
                 depth as --coverage reads it, and samtools view -h FILE.cram REGION its reads \
                 as --pileup and --split-reads read them, each piped in as -",
                "coverage",
            ),
            (
                "aln.cram",
                "a .cram is not read here: samtools depth -a -r REGION aln.cram writes its \
                 depth as --coverage reads it, and samtools view -h aln.cram REGION its reads \
                 as --pileup and --split-reads read them, each piped in as -",
                "coverage",
            ),
            (
                ".cool",
                "a .cool is not read here, being cooler's HDF5: cooler dump --join -r REGION \
                 FILE.cool writes its contacts as the BEDPE --pairs reads, piped in as -",
                "pairs",
            ),
            (
                "contacts.mcool",
                "a .mcool is not read here, being cooler's HDF5: cooler ls contacts.mcool lists \
                 its resolutions, and cooler dump --join -r REGION \
                 contacts.mcool::/resolutions/N writes one of them as the BEDPE --pairs reads, \
                 piped in as -",
                "pairs",
            ),
        ] {
            let (pointer, help) = help_or_format(topic).unwrap();
            assert_eq!(pointer.as_deref(), Some(said), "{topic}");
            assert_eq!(help, help_on(track).unwrap(), "{topic}");
        }
        // Every extension a file named on its own is placed by, with its dot
        // or without, is its track's help and no more.
        for word in [
            "hic",
            "bw",
            "bigwig",
            "bb",
            "bigbed",
            "2bit",
            "bcf",
            "vcf",
            "cns",
            "seg",
            "gtf",
            "gff",
            "gff3",
            "bed",
            "bam",
            "sam",
            "paf",
            "slow5",
            "ld",
            "bedpe",
            "nwk",
            "newick",
            "nex",
            "fa",
            "fasta",
            "aln",
            "bedgraph",
            "bg",
            "depth",
            "bedmethyl",
            "assoc",
            "regenie",
        ] {
            let kind = args::Kind::for_file(&format!("x.{word}")).expect(word);
            for topic in [word.to_string(), format!(".{word}")] {
                let (pointer, help) = help_or_format(&topic).expect(word);
                assert!(
                    pointer.is_some_and(|line| line.contains(&format!(" {} track", kind.dashed()))),
                    "{topic}"
                );
                assert_eq!(help, help_on(kind.dashed()).unwrap(), "{topic}");
            }
        }
        // A track's own name is its help, with no line before it, though
        // msa and tree are extensions too; a word that is neither is
        // refused as it was.
        for track in ["msa", "tree", "pairs"] {
            assert_eq!(
                help_or_format(track).unwrap(),
                (None, help_on(track).unwrap())
            );
        }
        assert_eq!(
            help_or_format("hics").unwrap_err(),
            help_on("hics").unwrap_err()
        );
        assert!(help_or_format("").is_err());
        assert!(help_or_format(".").is_err());
    }

    /// Every track has help of its own, which points at a page of the guide
    /// that exists.
    #[test]
    fn every_track_has_help_and_a_page_of_the_guide() {
        let root = env!("CARGO_MANIFEST_DIR");
        for kind in args::Kind::ALL {
            let help = help_on(&kind.dashed()[2..]).expect("a track has help");
            assert!(
                help.starts_with(&format!("    {}", kind.dashed())),
                "{help}"
            );
            let (page, anchor) = guide_page(kind)
                .split_once("/#")
                .expect("a page and an anchor");
            let path = format!("{root}/docs/{page}.md");
            let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
            assert!(
                text.contains(&format!("{{ #{anchor} }}")),
                "{path} has no #{anchor}"
            );
            // With the dashes or without them, and after a track flag.
            assert_eq!(help_on(kind.dashed()).unwrap(), help);
        }
    }

    /// What the help on a track lists is what the parser takes after it: a
    /// few facts, each of which a hand-kept list could get wrong.
    #[test]
    fn the_help_on_a_track_lists_the_options_it_takes_and_no_others() {
        let options = |track: &str| -> Vec<String> {
            help_on(track)
                .unwrap()
                .lines()
                .skip(1)
                .filter_map(|line| line.strip_prefix("    --"))
                .map(|rest| format!("--{}", rest.split_whitespace().next().unwrap_or(rest)))
                .collect()
        };
        let coverage = options("coverage");
        for flag in [
            "--label",
            "--height",
            "--aggregate",
            "--style",
            "--log",
            "--format",
        ] {
            assert!(
                coverage.contains(&flag.to_string()),
                "coverage lacks {flag}"
            );
        }
        for flag in ["--ploidy", "--projection", "--row-height", "--traits"] {
            assert!(
                !coverage.contains(&flag.to_string()),
                "coverage lists {flag}"
            );
        }
        assert!(options("copy-number").contains(&"--ploidy".to_string()));
        assert!(options("tree").contains(&"--projection".to_string()));
        assert!(!options("tree").contains(&"--aggregate".to_string()));
        assert!(options("pileup").contains(&"--with-sequence".to_string()));
        // The codon ruler reads no file and takes its table, a name and a
        // colour, and nothing that sizes a band.
        let codons = options("codons");
        assert_eq!(
            codons,
            ["--label", "--color", "--genetic-code"],
            "{codons:?}"
        );
        assert!(!options("coverage").contains(&"--genetic-code".to_string()));
    }

    /// A sample that an option would refuse says nothing about which tracks
    /// take it, since the value is read before the track is looked at: every
    /// sample has to be one some track accepts.
    #[test]
    fn every_sample_is_a_value_its_option_accepts_somewhere() {
        for (flag, text) in entries(section("TRACK OPTIONS")) {
            if !text.lines().next().unwrap_or_default().contains(" <") {
                continue;
            }
            let (_, value) = SAMPLES
                .iter()
                .find(|(name, _)| *name == flag)
                .unwrap_or_else(|| panic!("{flag} takes a value and has no sample"));
            let accepted = args::Kind::ALL.iter().any(|kind| {
                let mut line = vec!["chr1:1-10".to_string(), kind.dashed().to_string()];
                if !kind.reads_nothing() {
                    line.push("x.txt".to_string());
                }
                line.extend([flag.to_string(), value.to_string()]);
                !matches!(
                    args::parse(&line),
                    Err(args::ArgError::WrongTrack { .. } | args::ArgError::BadValue { .. })
                )
            });
            assert!(accepted, "no track takes {flag} {value}");
        }
    }

    /// `--sample` is one name after `--copy-number` and a list after
    /// `--genotypes`, so each track's own help says which it is, rather than
    /// both reading the line that covers the two.
    #[test]
    fn sample_is_described_as_each_track_reads_it() {
        let genotypes = help_on("genotypes").unwrap();
        assert!(
            genotypes.contains("--sample <A,B,C>     which samples of the VCF to draw"),
            "{genotypes}"
        );
        assert!(!genotypes.contains("segment table"), "{genotypes}");
        let copies = help_on("copy-number").unwrap();
        assert!(
            copies.contains("--sample <NAME>      which sample of a segment table"),
            "{copies}"
        );
        assert!(!copies.contains("--genotypes"), "{copies}");
    }

    #[test]
    fn a_topic_that_is_no_track_says_which_one_was_meant() {
        let error = help_on("coverge").unwrap_err();
        assert!(error.contains("did you mean coverage?"), "{error}");
        let error = help_on("genes").unwrap_err();
        assert!(error.contains("karyon --help lists them"), "{error}");
        assert_eq!(help_on("all").unwrap(), HELP);
    }

    #[test]
    fn nothing_at_all_and_help_after_a_track_print_help_and_not_an_error() {
        assert!(ran(&[]).is_ok());
        let line: Vec<String> = "chr1:1-10 --coverage d.bg --help"
            .split_whitespace()
            .map(String::from)
            .collect();
        assert!(ran(&line).is_ok());
        assert!(ran(&["help".to_string(), "tree".to_string()]).is_ok());
        assert!(ran(&["help".to_string(), "nothing".to_string()]).is_err());
    }

    /// The same loop for the words `--style` takes, against the parser's own
    /// list. A style wired up and left out of the help is a value a reader has
    /// no way to discover.
    #[test]
    fn the_help_text_names_every_style() {
        // Against the --style entry rather than the whole text. "all" occurs
        // nine times in this help and "line" and "bars" occur elsewhere too,
        // so a search of the whole thing passes for a style that is wired up
        // and written nowhere, which is the one failure this test exists for.
        let entry = HELP
            .split_once("    --style <HOW>")
            .expect("the help text has no --style entry")
            .1
            .split_once("\n    --")
            .expect("the --style entry runs to the end of the help")
            .0;
        for (_, word) in args::Style::ALL {
            assert!(
                entry.contains(word),
                "the --style entry does not mention {word}"
            );
        }
    }

    /// A figure for a folder that is not there says which folder, and any
    /// other failure what the system said of it.
    #[test]
    fn a_figure_for_a_missing_folder_names_the_folder() {
        let missing = io::Error::from(io::ErrorKind::NotFound);
        let denied = io::Error::from(io::ErrorKind::PermissionDenied);
        let there = std::env::temp_dir().join("a.svg");
        assert_eq!(
            unwritten(std::path::Path::new("no/such/a.svg"), &missing),
            "no/such/a.svg: there is no folder no/such; make it first"
        );
        assert_eq!(
            unwritten(std::path::Path::new("a.svg"), &denied),
            format!("a.svg: {denied}")
        );
        assert_eq!(
            unwritten(&there, &denied),
            format!("{}: {denied}", there.display())
        );
    }

    /// The other direction, which closes the loop. `Kind::dashed` is
    /// exhaustive so the compiler keeps the spellings honest, but `Kind::ALL`
    /// is a list, and a list is the kind of thing that falls behind. Checking
    /// the help text against it and it against the help text makes the two a
    /// pair: a track wired into the parser and written up here but left out of
    /// the list fails, which is the way round the compiler cannot see.
    #[test]
    fn the_help_text_names_no_track_the_list_has_not_got() {
        let tracks = HELP
            .split_once("\nTRACKS\n")
            .expect("the help text has no TRACKS section")
            .1
            .split_once("\nTRACK OPTIONS")
            .expect("the TRACKS section has no end")
            .0;

        let known: Vec<&str> = args::Kind::ALL.iter().map(|k| k.dashed()).collect();
        // A second-path flag is named inside the track it belongs to, since
        // that is where a reader looks for it. Taken from the parser rather
        // than written out, so a third spelling does not have to be added here.
        // Both halves of it: the file a track cannot be drawn without, and the
        // one it will take and can do without. A pileup names the second kind.
        let seconds: Vec<&str> = args::Kind::ALL
            .iter()
            .filter_map(|kind| kind.second_flag())
            .chain(
                args::Kind::ALL
                    .iter()
                    .filter_map(|kind| kind.optional_second()),
            )
            .collect();
        let selectors: Vec<&str> = args::Kind::ALL
            .iter()
            .filter_map(|kind| kind.selector())
            .collect();
        let mut found = 0;
        for word in tracks.split_whitespace() {
            // A flag named mid sentence carries the sentence's punctuation, and
            // the flag is the word rather than the comma after it.
            let word = word.trim_end_matches([',', ';', '.']);
            if !word.starts_with("--") {
                continue;
            }
            found += 1;
            assert!(
                known.contains(&word) || seconds.contains(&word) || selectors.contains(&word),
                "{word} is documented as a track and is not in Kind::ALL"
            );
        }
        assert!(
            found >= known.len(),
            "the TRACKS section found only {found}"
        );
    }
}
