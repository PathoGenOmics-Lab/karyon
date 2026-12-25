//! What a set of files holds, and a command line that draws it.
//!
//! Someone with files and no command yet has them looked over: which track
//! each is, which sequences they name, which genes the annotation gives, and
//! one command line that draws them together. The command is an ordinary one,
//! and theirs to change from there.
//!
//! Two callers ask. The playground does it for the files a reader opens in the
//! page, through [`look_over`]. The `karyon` binary does it for a line that
//! names files and leaves out what the grammar needs, through [`completed`],
//! so that `karyon genes.gff3 calls.vcf` is a figure and says which command it
//! is.
//!
//! The track a file is comes from [`Kind::for_file`], the rule a shell follows
//! for a file named with no flag. A name that says nothing, `.tsv` or `.txt`,
//! is read as far as its header, which says what a table is wherever a table
//! has one; one that still says nothing is left out of the command and named,
//! for the reader to say.

use crate::cli::args::{self, Kind, Source};
use crate::cli::stack::Files;
use crate::read;

/// The most genes handed back, for a page to offer as places. A list longer
/// than this is one nobody scrolls, and any gene can still be typed.
const GENES: usize = 5_000;

/// The longest sequence a figure of reads opens on whole in a page. Past it
/// the depth of every read in the file is counted to draw the first figure, so
/// the first figure is of a gene instead.
pub const WHOLE_IN_A_PAGE: u64 = 1_000_000;

/// The same for a program reading from disk, which counts the reads of a
/// bacterium's chromosome in a second or two and of a human one in minutes.
pub const WHOLE_ON_DISK: u64 = 10_000_000;

/// What a file is to the command that draws it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Role {
    /// A track of the figure, drawn by this flag.
    Track(Kind),
    /// A sample sheet, joined onto a track by the names in its first column.
    Sheet,
    /// An index, read beside the file it indexes and never named.
    Index,
    /// Nothing its name or its first lines say.
    Unknown,
}

/// One file, looked over.
#[derive(Debug)]
struct Seen {
    name: String,
    role: Role,
    /// Whether the file says its track by its name alone, so the command
    /// names it with no flag in front, as a shell would be given it.
    alone: bool,
    /// The names its rows, tips or columns go by, for joining a tree or a
    /// sheet onto the track that has the same ones.
    members: Vec<String>,
}

/// A sequence the files name.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Sequence {
    name: String,
    /// As long as a file says, or as far as a row reaches.
    length: u64,
    /// The files that name it, each once.
    files: Vec<usize>,
}

/// What [`look_over`] finds.
#[derive(Debug, Default)]
pub struct Opened {
    seen: Vec<Seen>,
    sequences: Vec<Sequence>,
    genes: Vec<String>,
    /// The sequence or the gene the figure is of, where it needs one.
    place: Option<Chosen>,
    /// The tracks, each file with its flag where it needs one and what is
    /// joined onto it.
    tracks: Vec<String>,
    /// A `--rename` for each file that writes the figure's sequence with a
    /// `chr` more or less.
    renames: Vec<String>,
}

/// A place chosen for a line that names none.
#[derive(Debug, Clone)]
struct Chosen {
    /// The sequence it is on, by its index in [`Opened::sequences`].
    sequence: usize,
    /// The word that names it: the sequence's, or a gene's.
    word: String,
}

impl Opened {
    /// The command line that draws the files together, with no `karyon` in
    /// front: the place, where they need one, then a track a file. Empty where
    /// there is nothing to draw.
    #[must_use]
    pub fn command(&self) -> Vec<String> {
        let place = self.place.iter().map(|chosen| &chosen.word);
        place
            .chain(&self.tracks)
            .chain(&self.renames)
            .cloned()
            .collect()
    }

    /// The answer as lines of tab-separated words, each beginning with what
    /// it is: a `file` with its role and its flag, then every other flag that
    /// reads the same format; a `sequence` with its length; a `gene`; and a
    /// `word` of the command, in order. A file whose name alone says its track
    /// is `named`, and one that needs its flag in front a `track`.
    #[must_use]
    pub fn told(&self) -> String {
        let mut out = String::new();
        let mut line = |words: &[&str]| {
            let clean: Vec<String> = words
                .iter()
                .map(|word| word.replace(['\t', '\n', '\r'], " "))
                .collect();
            out.push_str(&clean.join("\t"));
            out.push('\n');
        };
        for seen in &self.seen {
            let (role, own) = match seen.role {
                Role::Track(kind) if seen.alone => ("named", kind.dashed()),
                Role::Track(kind) => ("track", kind.dashed()),
                Role::Sheet => ("sheet", "--traits"),
                Role::Index => ("index", ""),
                Role::Unknown => ("unknown", ""),
            };
            let mut words = vec!["file", seen.name.as_str(), role, own];
            if seen.role != Role::Index {
                words.extend(readers(seen).iter().map(|kind| kind.dashed()));
            }
            line(&words);
        }
        for sequence in &self.sequences {
            line(&["sequence", &sequence.name, &sequence.length.to_string()]);
        }
        for gene in &self.genes {
            line(&["gene", gene]);
        }
        for word in self.command() {
            line(&["word", &word]);
        }
        out
    }
}

/// The tracks that read a file, its own first: those that read its format
/// where its name says one, and every track that reads a table where it does
/// not.
fn readers(seen: &Seen) -> Vec<Kind> {
    let own = match seen.role {
        Role::Track(kind) => Some(kind),
        _ => None,
    };
    let mut kinds: Vec<Kind> = own.into_iter().collect();
    let named = Kind::for_file(&seen.name).is_some();
    for kind in Kind::ALL {
        let reads = if named {
            kind.could_read(&seen.name)
        } else {
            !kind.reads_nothing()
        };
        if reads && !kinds.contains(&kind) {
            kinds.push(kind);
        }
    }
    kinds
}

/// Looks files over, in the order they are named. A sequence longer than
/// `whole` is not opened on whole where one of them holds its reads.
///
/// ```
/// use karyon::cli::{opened, stack::Held};
///
/// let mut held = Held::new();
/// held.insert("genes.bed", "ctg1\t100\t900\tgeneA\nctg1\t1200\t1900\tgeneB\n");
/// held.insert("tree.nwk", "((s1,s2),s3);");
/// let names = ["genes.bed", "tree.nwk"].map(String::from);
/// let opened = opened::look_over(&mut held, &names, opened::WHOLE_ON_DISK);
/// assert_eq!(opened.command(), ["ctg1", "genes.bed", "tree.nwk"]);
/// ```
pub fn look_over(files: &mut dyn Files, names: &[String], whole: u64) -> Opened {
    let mut opened = Opened::default();
    // Read once each: a tree's text says whether a sheet's names are its tips.
    let mut firsts: Vec<Vec<u64>> = Vec::new();
    for (at, name) in names.iter().enumerate() {
        let (seen, called) = first_look(files, name, &mut opened, at);
        firsts.push(called);
        opened.seen.push(seen);
    }
    settle_sheets(&mut opened.seen);
    opened
        .sequences
        .sort_by_key(|held| std::cmp::Reverse(held.files.len()));
    let order;
    (order, opened.tracks) = tracks(&opened);
    if !opened.tracks.is_empty() {
        opened.place = place(&opened, files, &order, &firsts, whole);
    }
    opened.renames = renames(&opened);
    opened
}

/// Reads one file for what it is and what it names, and hands back where the
/// first of its calls are, if it is calls.
fn first_look(
    files: &mut dyn Files,
    name: &str,
    opened: &mut Opened,
    at: usize,
) -> (Seen, Vec<u64>) {
    let mut seen = Seen {
        name: name.to_string(),
        role: Role::Unknown,
        alone: false,
        members: Vec::new(),
    };
    if an_index(name) {
        seen.role = Role::Index;
        return (seen, Vec::new());
    }
    let source = Source::Path(name.into());
    let own = Kind::for_file(name);
    if let Some(kind) = own {
        seen.role = Role::Track(kind);
        seen.alone = true;
    }
    // A binary file says its sequences in its header or its index, and is
    // not read further.
    if let Ok(Some(held)) = files.sequences(&source) {
        for (sequence, length) in held {
            names_a_sequence(opened, &sequence, length, at);
        }
        return (seen, Vec::new());
    }
    let Ok(text) = files.text(&source) else {
        return (seen, Vec::new());
    };
    let told = by_its_text(&text);
    match (own, told) {
        (None, Some(role)) => seen.role = role,
        // A FASTA whose records are all one length is an alignment, which its
        // name does not say, and a VCF of several samples a cohort.
        (Some(Kind::Sequence), Some(role @ Role::Track(Kind::Msa))) => {
            seen.role = role;
            seen.alone = false;
        }
        _ => {}
    }
    let mut calls = Vec::new();
    match seen.role {
        Role::Track(Kind::Tree) => seen.members = tips(&text),
        Role::Track(Kind::Msa) => {
            seen.members = text
                .lines()
                .filter_map(|line| line.strip_prefix('>'))
                .filter_map(|line| line.split_whitespace().next())
                .map(str::to_string)
                .collect();
        }
        Role::Track(Kind::Heatmap) => {
            if let Some(header) = text.lines().next() {
                seen.members = split(header).into_iter().skip(3).collect();
            }
        }
        Role::Track(Kind::Variants) => {
            seen.members = samples(&text);
            stretches(Kind::Variants, &text, opened, at);
            calls = read::lines(&text)
                .filter_map(|(_, line)| line.split('\t').nth(1)?.parse().ok())
                .take(1)
                .collect();
        }
        Role::Track(Kind::Features) => {
            stretches(Kind::Features, &text, opened, at);
            genes(&text, &mut opened.genes);
        }
        Role::Track(kind) if laid_on_a_sequence(kind) => stretches(kind, &text, opened, at),
        Role::Sheet => {
            seen.members = text
                .lines()
                .skip(1)
                .filter_map(|line| split(line).into_iter().next())
                .collect();
        }
        _ => {}
    }
    (seen, calls)
}

/// Whether a name is an index's, which is read beside its file.
fn an_index(name: &str) -> bool {
    let lower = name.to_ascii_lowercase();
    [".bai", ".csi", ".tbi", ".fai", ".gzi", ".crai", ".idx"]
        .iter()
        .any(|ending| lower.ends_with(ending))
}

/// Whether a kind's rows begin with the sequence they are on, for the tables
/// whose first column is read for it.
fn laid_on_a_sequence(kind: Kind) -> bool {
    kind.needs_region() && !matches!(kind, Kind::Domains | Kind::Loci)
}

/// A line's words, on whatever separates them: tabs, commas or spaces.
fn split(line: &str) -> Vec<String> {
    let line = line.trim_start_matches('#').trim();
    let words: Vec<&str> = if line.contains('\t') {
        line.split('\t').collect()
    } else if line.contains(',') {
        line.split(',').collect()
    } else {
        line.split_whitespace().collect()
    };
    words
        .into_iter()
        .map(|word| word.trim().trim_matches('"').to_string())
        .collect()
}

/// What a file's first lines say it is, for a name that says nothing.
fn by_its_text(text: &str) -> Option<Role> {
    let text = text.trim_start_matches('\u{feff}');
    let start = text.trim_start();
    if start.starts_with('>') {
        let track = if aligned(start) {
            Kind::Msa
        } else {
            Kind::Sequence
        };
        return Some(Role::Track(track));
    }
    let lower = start
        .get(..start.len().min(64))
        .unwrap_or("")
        .to_ascii_lowercase();
    for (opening, kind) in [
        ("(", Kind::Tree),
        ("#nexus", Kind::Tree),
        ("##fileformat=vcf", Kind::Variants),
        ("##gff", Kind::Features),
        ("@hd\t", Kind::Pileup),
        ("@sq\t", Kind::Pileup),
        ("#slow5_version", Kind::Squiggle),
    ] {
        if lower.starts_with(opening) {
            return Some(Role::Track(kind));
        }
    }
    let mut rows = start.lines().filter(|line| !line.trim().is_empty());
    let header: Vec<String> = split(rows.next()?)
        .into_iter()
        .map(|word| word.to_ascii_lowercase())
        .collect();
    let row = rows.next().map(split).unwrap_or_default();
    by_its_header(&header, &row)
}

/// What a table's header says it is.
fn by_its_header(header: &[String], row: &[String]) -> Option<Role> {
    let has = |names: &[&str]| header.iter().any(|word| names.contains(&word.as_str()));
    let begins = |at: usize, names: &[&str]| {
        header
            .get(at)
            .is_some_and(|word| names.contains(&word.as_str()))
    };
    let number = |word: &String| word.parse::<f64>().is_ok();
    const CHROMOSOME: [&str; 7] = [
        "chrom",
        "chr",
        "chromosome",
        "seq",
        "sequence",
        "seqid",
        "contig",
    ];
    const TIME: [&str; 7] = [
        "week",
        "day",
        "month",
        "year",
        "time",
        "passage",
        "generation",
    ];
    let track = |kind| Some(Role::Track(kind));

    // A table with no header, whose second column is already a position.
    if header.len() >= 3 && !number(&header[0]) && header[1..3].iter().all(number) {
        return track(Kind::Coverage);
    }
    if has(&["pos1", "bp_a"]) && has(&["pos2", "bp_b"]) {
        return track(Kind::Pairs);
    }
    if header.iter().any(|word| word.contains("rate(cm/mb)")) {
        return track(Kind::Recombination);
    }
    if has(&["nmajor", "cn", "log2", "seg.mean"]) && (has(&["start", "startpos", "loc.start"])) {
        return track(Kind::CopyNumber);
    }
    if begins(0, &CHROMOSOME) && begins(1, &["start"]) && begins(2, &["end", "stop"]) {
        // Three columns and a value for each sample, or for one.
        return (header.len() > 3).then_some(Role::Track(Kind::Heatmap));
    }
    if begins(0, &TIME) || begins(1, &TIME) {
        if has(&["count", "n"]) && has(&["total"]) {
            return track(Kind::Frequencies);
        }
        if has(&["mean", "median", "estimate"]) || has(&["lower"]) && has(&["upper"]) {
            return track(Kind::Phylodynamics);
        }
    }
    const EVIDENCE: [&str; 12] = [
        "p",
        "pval",
        "p-value",
        "p_value",
        "pvalue",
        "p.value",
        "p_wald",
        "p_lrt",
        "p_bolt_lmm",
        "log10p",
        "neglog10p",
        "neg_log_10_p_value",
    ];
    if has(&["alpha", "omega", "dn/ds", "ds"]) && (has(&EVIDENCE) || has(&["posterior", "beta"])) {
        return track(Kind::Selection);
    }
    let position = has(&[
        "pos",
        "bp",
        "ps",
        "genpos",
        "position",
        "base_pair_location",
    ]);
    if position && has(&EVIDENCE) {
        return track(Kind::Manhattan);
    }
    // A header of words over a row that starts with a name, and none of the
    // tables above, is a sheet of what is known about each sample.
    let words = header.len() >= 2 && header.iter().all(|word| !number(word) && !word.is_empty());
    (words && row.len() == header.len() && !position).then_some(Role::Sheet)
}

/// Whether a FASTA's records are all as long as each other, and there are at
/// least two of them.
fn aligned(text: &str) -> bool {
    let mut lengths: Vec<usize> = Vec::new();
    for line in text.lines() {
        if line.starts_with('>') {
            lengths.push(0);
        } else if let Some(last) = lengths.last_mut() {
            *last += line.trim().len();
        }
    }
    lengths.len() > 1 && lengths[0] > 0 && lengths.iter().all(|length| *length == lengths[0])
}

/// The names a Newick or NEXUS tree gives its tips.
fn tips(text: &str) -> Vec<String> {
    crate::Tree::parse_newick(text).map_or_else(|_| Vec::new(), |tree| tree.leaf_names())
}

/// The samples a VCF's `#CHROM` line names.
fn samples(text: &str) -> Vec<String> {
    text.lines()
        .find(|line| line.starts_with("#CHROM"))
        .map(|line| line.split('\t').skip(9).map(str::to_string).collect())
        .unwrap_or_default()
}

/// Notes a sequence a file names, as long as the furthest anything says.
fn names_a_sequence(opened: &mut Opened, name: &str, length: u64, file: usize) {
    if name.is_empty() {
        return;
    }
    let held = opened.sequences.iter_mut().find(|held| held.name == name);
    match held {
        Some(held) => {
            held.length = held.length.max(length);
            if !held.files.contains(&file) {
                held.files.push(file);
            }
        }
        None => opened.sequences.push(Sequence {
            name: name.to_string(),
            length,
            files: vec![file],
        }),
    }
}

/// Notes the sequences a text file is on, as a track of `kind` reads them.
fn stretches(kind: Kind, text: &str, opened: &mut Opened, file: usize) {
    if text.starts_with('>') {
        let mut name = "";
        let mut length = 0;
        for line in text.lines() {
            if let Some(rest) = line.strip_prefix('>') {
                names_a_sequence(opened, name, length, file);
                name = rest.split_whitespace().next().unwrap_or("");
                length = 0;
            } else {
                length += line.trim().len() as u64;
            }
        }
        names_a_sequence(opened, name, length, file);
        return;
    }
    for (name, length) in crate::cli::stack::sequences_in(kind, text) {
        names_a_sequence(opened, &name, length, file);
    }
}

/// The genes an annotation names, each once, in the order of its rows: a
/// GFF3's `Name` or `gene`, a GTF's `gene_name` or `gene_id`, a BED's fourth
/// column.
fn genes(text: &str, genes: &mut Vec<String>) {
    let mut held: std::collections::BTreeSet<String> = genes.iter().cloned().collect();
    for (_, line) in read::lines(text) {
        if genes.len() >= GENES {
            return;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        let name = if cols.len() >= 9 {
            if !cols[2].contains("gene") {
                continue;
            }
            named_by(cols[8])
        } else {
            cols.get(3).map(|word| word.trim().to_string())
        };
        // A number is a value, as mosdepth writes a depth in a BED's fourth
        // column, and not what anyone calls a gene.
        let name =
            name.filter(|name| !name.is_empty() && name != "." && name.parse::<f64>().is_err());
        if let Some(name) = name {
            if held.insert(name.clone()) {
                genes.push(name);
            }
        }
    }
}

/// The name a gene's attributes give it, as GFF3 writes them or as GTF does.
fn named_by(attributes: &str) -> Option<String> {
    for key in ["Name", "gene", "gene_name", "locus_tag", "gene_id", "ID"] {
        for pair in attributes.split(';') {
            let pair = pair.trim();
            let value = pair
                .strip_prefix(key)
                .and_then(|rest| rest.strip_prefix('=').or_else(|| rest.strip_prefix(' ')));
            if let Some(value) = value {
                return Some(value.trim().trim_matches('"').to_string());
            }
        }
    }
    None
}

/// Whether two lists of names are of the same samples: half of the first are
/// in the second.
fn joins(sheet: &[String], track: &[String]) -> bool {
    let track: std::collections::BTreeSet<&str> = track.iter().map(String::as_str).collect();
    let shared = sheet
        .iter()
        .filter(|name| track.contains(name.as_str()))
        .count();
    shared > 0 && shared * 2 >= sheet.len().min(track.len())
}

/// A table of words is a sample sheet where another file has the samples it
/// names, and nothing this knows where none has.
fn settle_sheets(seen: &mut [Seen]) {
    for at in 0..seen.len() {
        if seen[at].role != Role::Sheet {
            continue;
        }
        let known = seen.iter().enumerate().any(|(other, track)| {
            other != at
                && matches!(track.role, Role::Track(_))
                && joins(&seen[at].members, &track.members)
        });
        if !known {
            seen[at].role = Role::Unknown;
        }
    }
}

/// Where a track goes in the stack: the scan or the depth over the genes, the
/// genes over the calls, and what is not on a sequence after them all.
fn rank(kind: Kind) -> usize {
    match kind {
        Kind::Ideogram => 0,
        Kind::Manhattan => 1,
        Kind::Coverage | Kind::Windows | Kind::Dynseq | Kind::Squiggle => 2,
        Kind::CopyNumber | Kind::Methylation | Kind::Junctions => 3,
        Kind::Pileup | Kind::SplitReads | Kind::Bisulfite => 4,
        Kind::Features => 5,
        Kind::Sequence => 6,
        Kind::Variants => 7,
        _ => 8,
    }
}

/// The files that are tracks, in the order they stack, and the words that draw
/// them.
fn tracks(opened: &Opened) -> (Vec<usize>, Vec<String>) {
    let mut order: Vec<usize> = (0..opened.seen.len())
        .filter(|at| matches!(opened.seen[*at].role, Role::Track(_)))
        .collect();
    let kind = |at: usize| match opened.seen[at].role {
        Role::Track(kind) => kind,
        _ => Kind::Axis,
    };
    order.sort_by_key(|at| rank(kind(*at)));

    // A tree is drawn beside the rows it orders rather than on its own, where
    // another file has its tips for rows.
    let mut beside: Vec<Option<usize>> = vec![None; opened.seen.len()];
    let trees: Vec<usize> = order
        .iter()
        .copied()
        .filter(|at| kind(*at) == Kind::Tree)
        .collect();
    for tree in trees {
        let rows = order.iter().copied().find(|at| {
            matches!(kind(*at), Kind::Msa | Kind::Heatmap | Kind::Variants)
                && beside[*at].is_none()
                && joins(&opened.seen[tree].members, &opened.seen[*at].members)
        });
        if let Some(rows) = rows {
            beside[rows] = Some(tree);
            order.retain(|at| *at != tree);
        }
    }

    let mut sheets: Vec<usize> = (0..opened.seen.len())
        .filter(|at| opened.seen[*at].role == Role::Sheet)
        .collect();
    let mut tracks: Vec<String> = Vec::new();
    for at in &order {
        let seen = &opened.seen[*at];
        let mut flag = (!seen.alone).then(|| kind(*at).dashed());
        // A cohort's samples are what a tree or a sheet of them is about.
        let sheet = sheets
            .iter()
            .position(|sheet| joins(&opened.seen[*sheet].members, &seen.members));
        if kind(*at) == Kind::Variants && (beside[*at].is_some() || sheet.is_some()) {
            flag = Some(Kind::Genotypes.dashed());
        }
        tracks.extend(flag.map(str::to_string));
        tracks.push(seen.name.clone());
        if let Some(tree) = beside[*at] {
            tracks.push("--with-tree".to_string());
            tracks.push(opened.seen[tree].name.clone());
        }
        if let Some(sheet) = sheet {
            let sheet = sheets.remove(sheet);
            tracks.push("--traits".to_string());
            tracks.push(opened.seen[sheet].name.clone());
        }
    }
    (order, tracks)
}

/// A file that writes the figure's sequence with a `chr` more or less is read
/// under the figure's name for it.
fn renames(opened: &Opened) -> Vec<String> {
    let bare = |name: &str| {
        let lower = name.to_ascii_lowercase();
        lower.strip_prefix("chr").unwrap_or(&lower).to_string()
    };
    let Some(place) = &opened.place else {
        return Vec::new();
    };
    let chosen = &opened.sequences[place.sequence].name;
    opened
        .sequences
        .iter()
        .filter(|other| other.name != *chosen && bare(&other.name) == bare(chosen))
        .flat_map(|other| ["--rename".to_string(), format!("{}={chosen}", other.name)])
        .collect()
}

/// The place a first figure is of, and the sequence it is on, or nothing where
/// the tracks need no place.
///
/// The sequence most of the files name, whole. A figure of reads along more of
/// one than `longest` is of a gene instead, where the files name any: the one
/// under the first call, or the annotation's first.
fn place(
    opened: &Opened,
    files: &mut dyn Files,
    order: &[usize],
    calls: &[Vec<u64>],
    longest: u64,
) -> Option<Chosen> {
    let binary = order.iter().any(|at| holds_reads(&opened.seen[*at].name));
    // The parser says whether these tracks go without a place. A BAM and a
    // BED of features are refused without one only once they are read.
    let goes_without = !binary && opened.genes.is_empty() && args::parse(&opened.tracks).is_ok();
    if opened.sequences.is_empty() || goes_without {
        return None;
    }
    let on = |word: String| Chosen { sequence: 0, word };
    let chosen = &opened.sequences[0];
    let whole = Some(on(chosen.name.clone()));
    if !binary || chosen.length <= longest || opened.genes.is_empty() {
        return whole;
    }
    let annotation = opened
        .seen
        .iter()
        .find(|seen| seen.role == Role::Track(Kind::Features))?;
    let source = Source::Path(annotation.name.as_str().into());
    let Ok(text) = files.text(&source) else {
        return whole;
    };
    let call = calls.iter().flatten().next().copied();
    let mut first: Option<String> = None;
    for gene in &opened.genes {
        let named = read::interval::named(&text, gene);
        let here = named
            .spans
            .iter()
            .find(|(sequence, _, _)| *sequence == chosen.name);
        let Some((_, start, end)) = here else {
            continue;
        };
        first = first.or_else(|| Some(gene.clone()));
        match call {
            Some(at) if *start < at && at <= *end => return Some(on(gene.clone())),
            Some(_) => {}
            None => break,
        }
    }
    first.map(on).or(whole)
}

/// A line that left out what the grammar needs, filled in from its files.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct Completed {
    /// The whole line, with no `karyon` in front, for [`args::parse`].
    pub args: Vec<String>,
    /// What to tell whoever wrote the line: that it was filled in, with the
    /// line that says so itself, and what else the files could be drawn over.
    pub said: Vec<String>,
}

/// Fills in a line [`args::parse`] refused with an error that
/// [`ArgError::is_for_the_files`](args::ArgError::is_for_the_files) says the
/// files can answer: the place it does not name, and what a table or an
/// alignment on it is.
///
/// A line of files and nothing else is read for what each of them is, so a
/// sample sheet goes beside the tree whose tips it names. One with options for
/// its tracks says what each file is already, and is given its place alone.
/// The place is the sequence most of the files name, drawn whole, which is the
/// only one there is for a genome of one chromosome.
///
/// `None` where the files do not say enough, and the refusal stands: a table
/// that could be anything, a line with no file, or the reads of a sequence too
/// long to count whole with no gene to draw instead.
///
/// ```
/// use karyon::cli::{args, opened, stack::Held};
///
/// let mut held = Held::new();
/// held.insert("tree.nwk", "((s1,s2),s3);");
/// held.insert("sheet.tsv", "sample\tsite\ns1\tnorth\ns2\tsouth\ns3\tnorth\n");
/// let line = ["tree.nwk", "sheet.tsv"].map(String::from);
/// assert!(args::parse(&line).unwrap_err().is_for_the_files());
///
/// let completed = opened::completed(&line, &mut held).unwrap();
/// assert_eq!(completed.args, ["tree.nwk", "--traits", "sheet.tsv"]);
/// ```
#[must_use]
pub fn completed(line: &[String], files: &mut dyn Files) -> Option<Completed> {
    let words = args::split_equals(line).ok()?;
    let plain = Line::of(&words);
    let names = named_on(&words);
    // A page reads the files as this does and takes longer over each.
    let longest = if cfg!(target_family = "wasm") {
        WHOLE_IN_A_PAGE
    } else {
        WHOLE_ON_DISK
    };
    let opened = look_over(files, &names, longest);
    let unread = |seen: &Seen| seen.role == Role::Unknown;
    let (places, mut tracks, options) = match plain {
        Some(plain) => {
            if opened.seen.iter().any(unread) {
                return None;
            }
            // As they were written, unless one of them is joined onto another
            // or is not the track its name says, which is the order the
            // stack was asked for in.
            let sorted = |words: &[String]| {
                let mut words = words.to_vec();
                words.sort();
                words
            };
            let tracks = if sorted(&opened.tracks) == sorted(&plain.files) {
                plain.files
            } else {
                opened.tracks.clone()
            };
            (plain.places, tracks, plain.options)
        }
        None => (Vec::new(), words.clone(), Vec::new()),
    };
    if tracks.is_empty() {
        return None;
    }
    let mut said = Vec::new();
    let mut args = places;
    let mut placed = None;
    let mut whole_line = args.clone();
    whole_line.extend(tracks.iter().chain(&options).cloned());
    // The grammar lets some lines go without a place that their files do not,
    // as a BED of genes, which could have been one of depths. Those are looked
    // over as needing one.
    if args.is_empty() && (opened.place.is_some() || args::parse(&whole_line).is_err()) {
        let first = |sequence: &Sequence| Chosen {
            sequence: 0,
            word: sequence.name.clone(),
        };
        let place = opened
            .place
            .clone()
            .or_else(|| opened.sequences.first().map(first))?;
        let sequence = &opened.sequences[place.sequence];
        let whole = place.word == sequence.name;
        if whole && sequence.length > longest && names.iter().any(|name| holds_reads(name)) {
            return None;
        }
        placed = Some((sequence, whole));
        args.push(place.word.clone());
        tracks.extend(opened.renames.iter().cloned());
    }
    args.extend(tracks);
    args.extend(options);
    if args == words {
        return None;
    }
    let command = args.iter().map(|word| quoted(word)).collect::<Vec<_>>();
    let command = format!("karyon {}", command.join(" "));
    said.push(match &placed {
        Some((sequence, true)) => {
            format!(
                "no place is written, so all of {} is drawn: {command}",
                sequence.name
            )
        }
        Some((sequence, false)) => format!(
            "no place is written, and {} is too long to count its reads whole, so one gene is \
             drawn: {command}",
            sequence.name
        ),
        None => format!("read as {command}"),
    });
    if let Some((sequence, _)) = placed {
        let renamed = |name: &str| {
            opened
                .renames
                .iter()
                .any(|rename| rename.strip_suffix(&format!("={}", sequence.name)) == Some(name))
        };
        let others: Vec<String> = opened
            .sequences
            .iter()
            .map(|other| other.name.clone())
            .filter(|other| *other != sequence.name && !renamed(other))
            .collect();
        if !others.is_empty() {
            said.push(format!(
                "the files also name {}; write another sequence, or a gene, where {} is to \
                 draw it",
                crate::cli::stack::listed_names(&others),
                args[0]
            ));
        }
    }
    Some(Completed { args, said })
}

/// [`args::parse`], with what the line left out filled in from its files.
///
/// What the command line draws, on a terminal and on a page: a line that says
/// everything is read as it stands and its files are not opened, and one that
/// [`completed`] can fill in is, and says so through [`Files::note`].
///
/// # Errors
///
/// What [`args::parse`] refuses the line with, where the files do not answer
/// it.
pub fn request(line: &[String], files: &mut dyn Files) -> Result<args::Request, args::ArgError> {
    // A BED could be a depth in windows, which goes without a place, and only
    // its rows say it is genes, which do not.
    let unsaid = |invocation: &args::Invocation| {
        let bed = |path: &&std::path::Path| {
            let name = path.to_string_lossy().to_ascii_lowercase();
            name.strip_suffix(".gz").unwrap_or(&name).ends_with(".bed")
        };
        invocation.region.is_none()
            && invocation.named.is_none()
            && invocation.files().iter().any(bed)
    };
    let refused = match args::parse(line) {
        Ok(args::Request::Draw(invocation)) if unsaid(&invocation) => {
            Ok(args::Request::Draw(invocation))
        }
        Err(error) if error.is_for_the_files() => Err(error),
        settled => return settled,
    };
    let Some(completed) = completed(line, files) else {
        return refused;
    };
    let Ok(request) = args::parse(&completed.args) else {
        return refused;
    };
    for said in &completed.said {
        files.note(said);
    }
    Ok(request)
}

/// The three of `names` a word was most likely meant for: within two edits, or
/// the same letters in another case, or, for a file, the same name with its
/// ending or a `.gz` left off, closest first.
#[must_use]
pub fn nearly(names: &[String], word: &str) -> Vec<String> {
    let stem = |name: &str| {
        let lower = name.to_ascii_lowercase();
        let lower = lower.strip_suffix(".gz").unwrap_or(&lower);
        let stem = lower.rsplit_once('.').map_or(lower, |(stem, _)| stem);
        stem.to_string()
    };
    let mut near = crate::cli::stack::near_names(names, word);
    for name in names {
        let read = Kind::for_file(name).is_some() || args::looks_like_a_file(name);
        if near.len() < 3 && read && stem(name) == stem(word) && !near.contains(name) {
            near.push(name.clone());
        }
    }
    near
}

/// The files a line names that could complete it, each once and with no index
/// among them, for a caller with no disk to fetch before it asks
/// [`completed`].
#[must_use]
pub fn named_on(line: &[String]) -> Vec<String> {
    let words = args::split_equals(line).unwrap_or_default();
    let mut names: Vec<String> = match Line::of(&words) {
        Some(plain) => plain.files,
        // The grammar reads such a line once it has a place, any place.
        None => {
            let placed: Vec<String> = std::iter::once("chr1:1-2".to_string())
                .chain(words)
                .collect();
            match args::parse(&placed) {
                Ok(args::Request::Draw(invocation)) => invocation
                    .tracks
                    .iter()
                    .filter(|track| track.kind.needs_region())
                    .filter_map(|track| match &track.source {
                        Some(Source::Path(path)) => Some(path.display().to_string()),
                        _ => None,
                    })
                    .collect(),
                _ => Vec::new(),
            }
        }
    };
    let mut held = std::collections::BTreeSet::new();
    names.retain(|name| held.insert(name.clone()));
    names
}

/// A line of files, places and options of the whole figure, and no option of
/// any one track.
struct Line {
    places: Vec<String>,
    files: Vec<String>,
    options: Vec<String>,
}

impl Line {
    fn of(words: &[String]) -> Option<Line> {
        let mut line = Line {
            places: Vec::new(),
            files: Vec::new(),
            options: Vec::new(),
        };
        let mut rest = words.iter();
        while let Some(word) = rest.next() {
            match word.as_str() {
                "--title" | "--width" | "--theme" | "--background" | "-o" | "--output" => {
                    line.options.push(word.clone());
                    line.options.push(rest.next()?.clone());
                }
                "--no-axis" | "--no-region-label" | "--no-legend" | "--same-scale"
                | "--circular" => line.options.push(word.clone()),
                flag if flag.starts_with('-') => return None,
                index if an_index(index) => {}
                file if Kind::for_file(file).is_some() || args::looks_like_a_file(file) => {
                    line.files.push(word.clone());
                }
                _ => line.places.push(word.clone()),
            }
        }
        (!line.files.is_empty()).then_some(line)
    }
}

/// Whether a file's name is a BAM's or a CRAM's.
fn holds_reads(name: &str) -> bool {
    let lower = name.to_ascii_lowercase();
    lower.ends_with(".bam") || lower.ends_with(".cram")
}

/// A word as a shell takes it, in quotes where it holds anything a shell would
/// read for itself.
fn quoted(word: &str) -> String {
    let plain = |c: char| c.is_alphanumeric() || "_./:,=+@%-".contains(c);
    if !word.is_empty() && word.chars().all(plain) {
        word.to_string()
    } else {
        format!("'{}'", word.replace('\'', "'\\''"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cli::stack::Held;

    /// Looks over example files of the documentation, under the names given.
    fn over(names: &[&str]) -> (Opened, Held) {
        let docs = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("docs/data");
        let mut held = Held::new();
        for name in names {
            held.insert(*name, std::fs::read(docs.join(name)).unwrap());
        }
        let names: Vec<String> = names.iter().map(|name| name.to_string()).collect();
        let opened = look_over(&mut held, &names, WHOLE_IN_A_PAGE);
        (opened, held)
    }

    /// The command written for example files, which draws.
    fn written(names: &[&str]) -> String {
        let (opened, mut held) = over(names);
        let args::Request::Draw(invocation) = args::parse(&opened.command())
            .unwrap_or_else(|error| panic!("{names:?}: {:?}: {error}", opened.command()))
        else {
            panic!("{names:?}: not a figure");
        };
        let drawn = crate::cli::stack::build_files(&invocation, &mut held, |_, _| None);
        if let Err(error) = drawn {
            panic!("{names:?}: {:?}: {error}", opened.command());
        }
        opened.command().join(" ")
    }

    /// Every example file the site has, opened as a reader would, is drawn by
    /// the command written for it, and by the track it holds.
    #[test]
    fn the_files_a_reader_opens_are_drawn_by_the_command_written_for_them() {
        for (names, command) in [
            (
                &["calls.vcf.gz", "genes.gff3", "reads.bam", "reads.bam.bai"][..],
                "rpoB reads.bam genes.gff3 calls.vcf.gz",
            ),
            (&["gwas.assoc"], "gwas.assoc"),
            (&["trait.assoc", "tumour.cns"], "trait.assoc tumour.cns"),
            (
                &["samples.tsv", "tree.nwk"],
                "tree.nwk --traits samples.tsv",
            ),
            (
                &["tree.nwk", "aln.fasta", "samples.tsv"],
                "--msa aln.fasta --with-tree tree.nwk --traits samples.tsv",
            ),
            (&["assemblies.paf"], "asm1_chr1 assemblies.paf"),
            (
                &["sampleA.bedgraph", "sampleB.bedgraph"],
                "sampleA.bedgraph sampleB.bedgraph",
            ),
            (
                &["tree.nwk", "depths.tsv"],
                "--heatmap depths.tsv --with-tree tree.nwk",
            ),
            (
                &[
                    "genes.gff3",
                    "cohort.vcf.gz",
                    "cohort.vcf.gz.tbi",
                    "tree.nwk",
                ],
                "NC_000962.3 genes.gff3 --genotypes cohort.vcf.gz --with-tree tree.nwk",
            ),
            (&["linkage.ld"], "NC_000962.3 linkage.ld"),
            (&["lineages.tsv"], "--frequencies lineages.tsv"),
            (
                &["reproduction.tsv", "lineages.tsv"],
                "--phylodynamics reproduction.tsv --frequencies lineages.tsv",
            ),
            (&["fel.csv"], "--selection fel.csv"),
            (&["reads.slow5"], "reads.slow5"),
            (&["pEX1.gff3", "pEX1.fa"], "pEX1 pEX1.gff3 pEX1.fa"),
        ] {
            assert_eq!(written(names), command, "{names:?}");
        }
    }

    /// A table its name and its header say nothing of is left out of the
    /// command, and every track that reads a table is offered for it.
    #[test]
    fn a_table_that_says_nothing_is_left_for_the_reader_to_say() {
        let mut held = Held::new();
        held.insert("notes.txt", "one line of prose\n");
        held.insert("depth.bg", "c1\t0\t100\t5\n");
        let names = ["notes.txt", "depth.bg"].map(String::from);
        let opened = look_over(&mut held, &names, WHOLE_IN_A_PAGE);
        assert_eq!(opened.command(), ["depth.bg"]);
        let told = opened.told();
        assert!(told.starts_with("file\tnotes.txt\tunknown\t\t"), "{told}");
        assert!(told.contains("--manhattan"), "{told}");
        assert!(told.contains("file\tdepth.bg\tnamed\t--coverage\t"));
        assert!(told.contains("sequence\tc1\t100\n"));
        assert!(told.ends_with("word\tdepth.bg\n"));
        // A sheet no other file has the samples of is one of those too.
        let (alone, _) = over(&["samples.tsv"]);
        assert!(alone.command().is_empty());
        assert!(alone.told().starts_with("file\tsamples.tsv\tunknown\t"));
    }

    /// Two files that write one chromosome two ways are drawn under one name.
    #[test]
    fn a_chr_more_or_less_is_renamed() {
        let mut held = Held::new();
        held.insert(
            "a.bed",
            "chr2\t10\t90\tgeneA\nchr2\t100\t400\tgeneB\n".to_string(),
        );
        held.insert("b.bed", "2\t10\t60\tgeneC\n".to_string());
        held.insert("c.bed", "chr2\t10\t60\tgeneD\n".to_string());
        let names = ["a.bed", "b.bed", "c.bed"].map(String::from);
        let opened = look_over(&mut held, &names, WHOLE_IN_A_PAGE);
        assert_eq!(
            opened.command(),
            ["chr2", "a.bed", "b.bed", "c.bed", "--rename", "2=chr2"]
        );
        assert_eq!(opened.genes, ["geneA", "geneB", "geneC", "geneD"]);
    }

    /// A BED of depths, as mosdepth writes one, is a signal and goes without a
    /// place, and its depths are not offered as genes.
    #[test]
    fn a_bed_of_depths_names_no_genes() {
        let mut held = Held::new();
        held.insert(
            "s.regions.bed",
            "c1\t0\t100\t5.2\nc1\t100\t200\t7\nc2\t0\t90\t6\n".to_string(),
        );
        let opened = look_over(&mut held, &["s.regions.bed".to_string()], WHOLE_IN_A_PAGE);
        assert_eq!(opened.command(), ["s.regions.bed"]);
        assert!(opened.genes.is_empty());
        assert_eq!(opened.sequences.len(), 2);
    }

    /// Nothing opened is nothing to draw, rather than a stop.
    #[test]
    fn no_files_and_empty_files_are_no_command() {
        let mut held = Held::new();
        assert!(look_over(&mut held, &[], WHOLE_IN_A_PAGE)
            .command()
            .is_empty());
        held.insert("empty.tsv", "");
        held.insert("empty.vcf", "");
        let names = ["empty.tsv", "empty.vcf"].map(String::from);
        let opened = look_over(&mut held, &names, WHOLE_IN_A_PAGE);
        assert_eq!(opened.command(), ["empty.vcf"]);
    }

    /// Files with nothing in them but what a line is filled in from.
    fn written_down(files: &[(&str, &str)]) -> Held {
        let mut held = Held::new();
        for (name, text) in files {
            held.insert(*name, *text);
        }
        held
    }

    fn words(line: &str) -> Vec<String> {
        line.split_whitespace().map(String::from).collect()
    }

    const GENES_GFF: &str = "chr1\t.\tgene\t100\t900\t.\t+\t.\tID=g1;Name=one\n\
                             chr1\t.\tgene\t1200\t1900\t.\t-\t.\tID=g2;Name=two\n";
    const CALLS: &str = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=5000>\n\
                         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t300\t.\tA\tG\t.\t.\t.\n";

    /// A line that says too little is filled in from its files, each part of
    /// it as the files say, and what the reader wrote is kept.
    #[test]
    fn a_line_that_leaves_something_out_is_filled_in_from_its_files() {
        let files = [
            ("genes.gff3", GENES_GFF),
            ("calls.vcf", CALLS),
            ("bare.vcf", &CALLS.replace("chr1", "1")),
            ("tree.nwk", "((s1:1,s2:1):1,s3:2);"),
            ("aln.fa", ">s1\nACGT\n>s2\nACGA\n>s3\nACTA\n"),
            (
                "samples.tsv",
                "sample\tsite\ns1\tnorth\ns2\tsouth\ns3\tnorth\n",
            ),
            ("genes.bed", "chr1\t100\t900\tone\nchr1\t1200\t1900\ttwo\n"),
        ];
        for (line, filled) in [
            ("genes.gff3", "chr1 genes.gff3"),
            ("genes.bed", "chr1 genes.bed"),
            // In the order they were written.
            ("calls.vcf genes.gff3", "chr1 calls.vcf genes.gff3"),
            (
                "genes.gff3 calls.vcf -o fig.svg --width 700",
                "chr1 genes.gff3 calls.vcf -o fig.svg --width 700",
            ),
            (
                "genes.gff3 bare.vcf",
                "chr1 genes.gff3 bare.vcf --rename 1=chr1",
            ),
            // With options of its own, a track is left as it was asked for.
            (
                "calls.vcf --style tick genes.gff3 --color #aa3355",
                "chr1 calls.vcf --style tick genes.gff3 --color #aa3355",
            ),
            ("tree.nwk samples.tsv", "tree.nwk --traits samples.tsv"),
            ("samples.tsv tree.nwk", "tree.nwk --traits samples.tsv"),
            ("aln.fa", "--msa aln.fa"),
            ("aln.fa tree.nwk", "--msa aln.fa --with-tree tree.nwk"),
            ("--circular calls.vcf", "chr1 calls.vcf --circular"),
        ] {
            let mut held = written_down(&files);
            let completed = completed(&words(line), &mut held)
                .unwrap_or_else(|| panic!("{line}: nothing filled in"));
            assert_eq!(completed.args.join(" "), filled, "{line}");
            assert!(
                completed.said[0].contains("karyon "),
                "{line}: {:?}",
                completed.said
            );
            // And the page fetches every file the figure reads.
            let named = named_on(&words(line));
            for file in words(line).iter().filter(|word| held.contains(word)) {
                assert!(named.contains(file), "{line}: {file} not in {named:?}");
            }
            // The two are one: what is asked for is what is filled in.
            let args::Request::Draw(asked) = request(&words(line), &mut held).unwrap() else {
                panic!("{line}: not a figure");
            };
            let args::Request::Draw(written) = args::parse(&completed.args).unwrap() else {
                panic!("{filled}: not a figure");
            };
            let mut other = written_down(&files);
            let mut draw =
                |invocation| crate::cli::stack::build_files(invocation, &mut other, |_, _| None);
            assert_eq!(draw(&asked).unwrap(), draw(&written).unwrap(), "{line}");
            assert_eq!(held.notes, completed.said, "{line}");
        }
    }

    /// The sequence a line is filled in with is the one its rows are on, in
    /// whichever column the format keeps it, and not a read's name or a
    /// position; a table that names none borrows it from the files that do.
    #[test]
    fn the_place_is_a_sequence_and_not_what_the_first_column_holds() {
        const READ: &str = "\t60\t20M\t*\t0\t0\tACGTACGTACGTACGTACGT\t*\n";
        let mapped = format!("@SQ\tSN:chrZ\tLN:5000\nr1\t0\tchrZ\t100{READ}");
        let files = [
            ("mapped.sam", mapped.as_str()),
            ("nowhere.sam", "r1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\n"),
            ("pairs.tsv", "pos1\tpos2\tscore\n150\t700\t0.8\n"),
            ("map.txt", "position\tCOMBINED_rate(cM/Mb)\tcM\n150\t2\t0\n"),
            ("genes.gff3", GENES_GFF),
        ];
        for (line, filled) in [
            ("mapped.sam", "chrZ mapped.sam"),
            ("pairs.tsv genes.gff3", "chr1 genes.gff3 --pairs pairs.tsv"),
            (
                "map.txt genes.gff3",
                "chr1 genes.gff3 --recombination map.txt",
            ),
        ] {
            let mut held = written_down(&files);
            let completed = completed(&words(line), &mut held)
                .unwrap_or_else(|| panic!("{line}: nothing filled in"));
            assert_eq!(completed.args.join(" "), filled, "{line}");
        }
        for line in ["nowhere.sam", "pairs.tsv", "map.txt"] {
            let mut held = written_down(&files);
            assert!(completed(&words(line), &mut held).is_none(), "{line}");
        }
    }

    /// A line that says it all is left alone, and one whose files do not
    /// settle it is refused as it was, with nothing said of a guess.
    #[test]
    fn a_line_its_files_do_not_settle_is_refused_as_it_was() {
        let files = [
            ("genes.gff3", GENES_GFF),
            ("depth.bed", "chr1\t0\t100\t5\nchr1\t100\t200\t8\n"),
            ("table.tsv", "a\tb\n1\tx\n2\ty\n"),
            ("empty.gff3", ""),
        ];
        for line in ["chr1 genes.gff3", "chr1:1-2000 genes.gff3", "depth.bed"] {
            let mut held = written_down(&files);
            assert!(request(&words(line), &mut held).is_ok(), "{line}");
            assert_eq!(held.notes, Vec::<String>::new(), "{line}");
        }
        for line in [
            "table.tsv",
            "genes.gff3 table.tsv",
            "empty.gff3",
            "gone.gff3",
        ] {
            let mut held = written_down(&files);
            let refused = args::parse(&words(line)).unwrap_err();
            let error = request(&words(line), &mut held).unwrap_err();
            assert_eq!(error.to_string(), refused.to_string(), "{line}");
            assert_eq!(held.notes, Vec::<String>::new(), "{line}");
        }
    }

    /// Of files that name several sequences the one most of them name is
    /// drawn, and the others are said, with where to write one.
    #[test]
    fn the_sequences_left_out_are_named() {
        let two = format!("{GENES_GFF}pA\t.\tgene\t10\t90\t.\t+\t.\tID=g3;Name=three\n");
        let mut held = written_down(&[("genes.gff3", &two), ("calls.vcf", CALLS)]);
        let completed = completed(&words("genes.gff3 calls.vcf"), &mut held).unwrap();
        assert_eq!(completed.args[0], "chr1");
        assert_eq!(
            completed.said,
            [
                "no place is written, so all of chr1 is drawn: karyon chr1 genes.gff3 calls.vcf",
                "the files also name pA; write another sequence, or a gene, where chr1 is to \
                 draw it",
            ]
        );
    }

    /// The command said can be pasted: a word a shell would take apart is
    /// quoted.
    #[test]
    fn a_line_is_said_as_a_shell_reads_it() {
        let mut held = written_down(&[("my genes.gff3", GENES_GFF)]);
        let line = ["my genes.gff3", "--title", "it's one"].map(String::from);
        let completed = completed(&line, &mut held).unwrap();
        assert!(
            completed.said[0].ends_with(r"karyon chr1 'my genes.gff3' --title 'it'\''s one'"),
            "{:?}",
            completed.said
        );
    }

    #[test]
    fn a_file_written_nearly_right_is_found() {
        let held = words("genes.gff3 calls.vcf.gz reads.bam notes.txt");
        for (word, near) in [
            ("gens.gff3", "genes.gff3"),
            ("genes.gff", "genes.gff3"),
            ("Genes.GFF3", "genes.gff3"),
            ("calls.vcf", "calls.vcf.gz"),
            ("calls.bcf", "calls.vcf.gz"),
            ("reads.sam", "reads.bam"),
        ] {
            assert_eq!(nearly(&held, word), [near], "{word}");
        }
        assert!(nearly(&held, "cohort.vcf").is_empty());
    }
}
