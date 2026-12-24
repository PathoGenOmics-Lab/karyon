//! What a set of files a reader opens holds, and a command line that draws it.
//!
//! A reader who opens their own files in the page has the files and not the
//! command: the command is what they came to learn. So the page looks the
//! files over first: which track each is, which sequences they name, which
//! genes the annotation gives, and one command line that draws them together.
//! The command is an ordinary one, in the box above the figure, and is theirs
//! to change from there.
//!
//! The track a file is comes from [`Kind::for_file`], the rule a shell follows
//! for a file named with no flag. A name that says nothing, `.tsv` or `.txt`,
//! is read as far as its header, which says what a table is wherever a table
//! has one; one that still says nothing is left out of the command and named,
//! for the reader to say.

use karyon::cli::args::{self, Kind, Source};
use karyon::cli::stack::Files;
use karyon::read;

/// The most genes handed back, for a page to offer as places. A list longer
/// than this is one nobody scrolls, and any gene can still be typed.
const GENES: usize = 5_000;

/// The longest sequence a figure of reads opens on whole. Past it the depth of
/// every read in the file is counted to draw the first figure, and nothing the
/// size of a gene can be seen in it, so the first figure is of a gene instead.
const WHOLE: u64 = 1_000_000;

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
#[derive(Default)]
pub struct Opened {
    seen: Vec<Seen>,
    sequences: Vec<Sequence>,
    genes: Vec<String>,
    command: Vec<String>,
}

impl Opened {
    /// The answer as lines of tab-separated words, each beginning with what
    /// it is: a `file` with its role and its flag, then every other flag that
    /// reads the same format; a `sequence` with its length; a `gene`; and a
    /// `word` of the command, in order. A file whose name alone says its track
    /// is `named`, and one that needs its flag in front a `track`.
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
        for word in &self.command {
            line(&["word", word]);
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

/// Looks a reader's files over, in the order they were opened.
pub fn look_over(files: &mut dyn Files, names: &[String]) -> Opened {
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
    opened.command = command(&opened, files, &firsts);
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
            stretches(&text, opened, at);
            calls = read::lines(&text)
                .filter_map(|(_, line)| line.split('\t').nth(1)?.parse().ok())
                .take(1)
                .collect();
        }
        Role::Track(Kind::Features) => {
            stretches(&text, opened, at);
            genes(&text, &mut opened.genes);
        }
        Role::Track(kind) if laid_on_a_sequence(kind) => stretches(&text, opened, at),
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
    karyon::Tree::parse_newick(text).map_or_else(|_| Vec::new(), |tree| tree.leaf_names())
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

/// Notes the sequences a text file is on: the ones its header or its records
/// give the length of, and the ones its rows begin with, as far as they reach.
fn stretches(text: &str, opened: &mut Opened, file: usize) {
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
    // The sequence a scan's rows are on is under whichever heading says so.
    let mut column = 0;
    let mut reached: Vec<(String, u64)> = Vec::new();
    for (index, (_, line)) in read::lines(text).enumerate() {
        let cols = read::columns(line);
        let numbers = |from: usize| {
            cols.iter()
                .skip(from)
                .take(2)
                .filter_map(|word| word.trim().parse::<u64>().ok())
                .max()
        };
        if index == 0 {
            if let Some(at) = cols.iter().position(|word| {
                matches!(
                    word.trim_start_matches('#').to_ascii_lowercase().as_str(),
                    "chr" | "chrom" | "chromosome" | "chr_a" | "#chrom"
                )
            }) {
                column = at;
                continue;
            }
        }
        let Some(name) = cols.get(column).map(|word| word.trim()) else {
            continue;
        };
        // A GFF's coordinates are its fourth and fifth columns, every other
        // table's come straight after the sequence.
        let Some(end) = numbers(column + 1).or_else(|| numbers(3)) else {
            continue;
        };
        match reached.iter_mut().find(|(held, _)| held == name) {
            Some((_, reach)) => *reach = (*reach).max(end),
            None => reached.push((name.to_string(), end)),
        }
    }
    for (name, end) in reached {
        names_a_sequence(opened, &name, end, file);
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

/// The command line that draws the files together: the place, where they need
/// one, then a track a file.
fn command(opened: &Opened, files: &mut dyn Files, calls: &[Vec<u64>]) -> Vec<String> {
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
    if tracks.is_empty() {
        return tracks;
    }

    let Some(place) = place(opened, files, &order, calls, &tracks) else {
        return tracks;
    };
    // A file that writes the same chromosome with a `chr` more or less is
    // read under the figure's name for it.
    let bare = |name: &str| {
        let lower = name.to_ascii_lowercase();
        lower.strip_prefix("chr").unwrap_or(&lower).to_string()
    };
    let chosen = &opened.sequences[place.0];
    let mut words = vec![place.1];
    words.append(&mut tracks);
    for other in &opened.sequences {
        if other.name != chosen.name && bare(&other.name) == bare(&chosen.name) {
            words.push("--rename".to_string());
            words.push(format!("{}={}", other.name, chosen.name));
        }
    }
    words
}

/// The place a first figure is of, and the sequence it is on, or nothing where
/// the tracks need no place.
///
/// The sequence most of the files name, whole. A figure of reads along more of
/// one than [`WHOLE`] is of a gene instead, where the files name any: the one
/// under the first call, or the annotation's first.
fn place(
    opened: &Opened,
    files: &mut dyn Files,
    order: &[usize],
    calls: &[Vec<u64>],
    tracks: &[String],
) -> Option<(usize, String)> {
    let reads = |at: &usize| {
        let lower = opened.seen[*at].name.to_ascii_lowercase();
        lower.ends_with(".bam") || lower.ends_with(".cram")
    };
    let binary = order.iter().any(reads);
    // The parser says whether these tracks go without a place. A BAM and a
    // BED of features are refused without one only once they are read.
    let goes_without = !binary && opened.genes.is_empty() && args::parse(tracks).is_ok();
    if opened.sequences.is_empty() || goes_without {
        return None;
    }
    let chosen = &opened.sequences[0];
    let whole = Some((0, chosen.name.clone()));
    if !binary || chosen.length <= WHOLE || opened.genes.is_empty() {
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
            Some(at) if *start < at && at <= *end => return Some((0, gene.clone())),
            Some(_) => {}
            None => break,
        }
    }
    first.map(|gene| (0, gene)).or(whole)
}

#[cfg(test)]
mod tests {
    use super::*;
    use karyon::cli::stack::Held;

    /// Looks over example files of the documentation, under the names given.
    fn over(names: &[&str]) -> (Opened, Held) {
        let docs = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../docs/data");
        let mut held = Held::new();
        for name in names {
            held.insert(*name, std::fs::read(docs.join(name)).unwrap());
        }
        let names: Vec<String> = names.iter().map(|name| name.to_string()).collect();
        let opened = look_over(&mut held, &names);
        (opened, held)
    }

    /// The command written for example files, which draws.
    fn written(names: &[&str]) -> String {
        let (opened, mut held) = over(names);
        let args::Request::Draw(invocation) = args::parse(&opened.command)
            .unwrap_or_else(|error| panic!("{names:?}: {:?}: {error}", opened.command))
        else {
            panic!("{names:?}: not a figure");
        };
        let drawn = karyon::cli::stack::build_files(&invocation, &mut held, |_, _| None);
        if let Err(error) = drawn {
            panic!("{names:?}: {:?}: {error}", opened.command);
        }
        opened.command.join(" ")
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
        let opened = look_over(&mut held, &names);
        assert_eq!(opened.command, ["depth.bg"]);
        let told = opened.told();
        assert!(told.starts_with("file\tnotes.txt\tunknown\t\t"), "{told}");
        assert!(told.contains("--manhattan"), "{told}");
        assert!(told.contains("file\tdepth.bg\tnamed\t--coverage\t"));
        assert!(told.contains("sequence\tc1\t100\n"));
        assert!(told.ends_with("word\tdepth.bg\n"));
        // A sheet no other file has the samples of is one of those too.
        let (alone, _) = over(&["samples.tsv"]);
        assert!(alone.command.is_empty());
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
        let opened = look_over(&mut held, &names);
        assert_eq!(
            opened.command,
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
        let opened = look_over(&mut held, &["s.regions.bed".to_string()]);
        assert_eq!(opened.command, ["s.regions.bed"]);
        assert!(opened.genes.is_empty());
        assert_eq!(opened.sequences.len(), 2);
    }

    /// Nothing opened is nothing to draw, rather than a stop.
    #[test]
    fn no_files_and_empty_files_are_no_command() {
        let mut held = Held::new();
        assert!(look_over(&mut held, &[]).command.is_empty());
        held.insert("empty.tsv", "");
        held.insert("empty.vcf", "");
        let names = ["empty.tsv", "empty.vcf"].map(String::from);
        let opened = look_over(&mut held, &names);
        assert_eq!(opened.command, ["empty.vcf"]);
    }
}
