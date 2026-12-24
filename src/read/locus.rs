//! Gene neighbourhoods from several genomes, and what joins one to the next.
//!
//! Two files, because they are two different things. The genes are intervals
//! and come from the same BED or GFF3 anything else does; the homologies are a
//! search result and come from whatever ran the search. [`loci`] reads the
//! first and [`links`] the second, and [`links`] needs the output of [`loci`]
//! because of what a [`Homology`] is.
//!
//! # Column one names the row rather than selecting it
//!
//! This is the one place an interval file is read differently from everywhere
//! else in this directory. [`features`](super::interval::features) takes column
//! one as the sequence and drops every row that is not the one being drawn.
//! Here every row is drawn and column one says which genome it belongs to, so
//! the file is the concatenation an ordinary shell produces:
//!
//! ```text
//! cat H37Rv.bed CDC1551.bed Erdman.bed > loci.bed
//! ```
//!
//! Rows keep their file order and so do the genomes, because the track draws
//! the rows in the order it is given them and a homology names its row by
//! number. Sorting anything after this reader has run silently re-points every
//! ribbon on the figure.
//!
//! Coordinates are whatever the interval format says: BED 0-based half-open and
//! passed straight through, GFF3 1-based inclusive and moved back one at the
//! start. Loci from different genomes share the figure's one axis, so their
//! coordinates are compared as they arrive; [`Locus::offset`] is how a row is
//! lined up with its neighbour, and that is a decision about the figure rather
//! than about the file, so it is not made here.
//!
//! # A homology names genes and the track counts them
//!
//! [`Homology`] refers to genes by their position in a [`Locus`], and every
//! file that produces homologies names them instead. Somebody has to do that
//! join, and doing it wrongly is close to undetectable: a name that resolved to
//! the wrong gene draws a well formed ribbon with a confident label, and a name
//! that resolved to nothing at all draws no ribbon and *removes the unmatched
//! outline from the gene at the other end*, so the figure claims a match it
//! cannot show.
//!
//! So the join is here, it is exact, and every way it can fail is counted
//! rather than resolved. A name that is not a gene is listed in
//! [`Links::unjoined`] and its row is dropped without a [`Homology`] being
//! built at all. A name that is more than one gene stops the read, because
//! there is no answer to which one was meant.
//!
//! # Nothing joined is the loudest wrong answer this crate can draw
//!
//! [`LocusTrack::mark_unmatched`](crate::LocusTrack::mark_unmatched) is on by
//! default and outlines every gene no homology reaches, which is right: the
//! finding in a comparison of gene neighbourhoods is what is missing. A links
//! file whose names did not join therefore produces a figure in which *every
//! gene in every genome* carries the heaviest mark the track owns, and that
//! reads as a discovery rather than as a mistake.
//!
//! The names in a search result come from the FASTA it was run against, and the
//! names in an annotation come from its ninth column, and those are routinely
//! not the same strings: `lcl|NC_000962.3_cds_NP_215181.1_667` against `rpoB`.
//! A GFF3 or a GTF gives a gene several names over its several rows, and a
//! protein FASTA is headed by the ones on the CDS, so [`Loci::links`] takes any
//! of them; what is in none of them does not join.
//! The join rate is the one fact the figure has no way to show, which is why
//! [`Links::unjoined`] exists and why a caller is expected to refuse on it.

use std::collections::{BTreeMap, BTreeSet};

use crate::{Feature, Homology, Locus, Region};

use super::interval::{bed, flavour, gff3, neighbourhood, Columns, Flavour};
use super::{columns, lines, number, split_lines, Format, ReadError};

/// The loci a file holds, and what it held that is not in them.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct Loci {
    /// One locus per distinct name in column one, in first-seen order.
    pub loci: Vec<Locus>,
    /// Genes in the file, before any filter. A GFF3 or GTF gene is one however
    /// many rows write it.
    pub records: usize,
    /// Genes that touch no base of the window.
    pub off_region: usize,
    /// What else each gene of each locus goes by, from every row that writes
    /// it, for [`Loci::links`].
    names: Vec<Vec<Vec<String>>>,
    /// Genomes of the file with no gene in the window, which are no locus
    /// here, in first-seen order.
    pub left_out: Vec<String>,
    /// The genes that touch no base of the window.
    outside: Outside,
}

impl Loci {
    /// Reads homologies as [`links`] does, joining them by any name a gene
    /// goes by in the file these loci came from.
    ///
    /// A gene is drawn under one name, and its other rows may give it more: its
    /// locus tag, the ID of its CDS, which is what an annotator heads the
    /// protein with in the FASTA a search was run on. The name drawn comes
    /// first, so another gene's ID never takes a homology from the gene the
    /// figure shows under that word.
    ///
    /// ```
    /// use karyon::read::locus::loci;
    /// use karyon::Region;
    ///
    /// let genes = "##gff-version 3\n\
    ///              A\t.\tgene\t101\t900\t.\t+\t.\tID=A_1_gene;Name=dnaA\n\
    ///              A\t.\tCDS\t101\t900\t.\t+\t0\tID=A_1;Parent=A_1_gene\n\
    ///              B\t.\tCDS\t101\t900\t.\t+\t0\tID=B_1\n";
    /// let found = loci(genes, &Region::parse("locus:1-1000")?, None)?;
    /// assert_eq!(found.loci[0].genes.len(), 1);
    /// assert_eq!(found.links("A_1\tB_1\t98.5\n", None)?.links.len(), 1);
    /// assert_eq!(found.links("dnaA\tB_1\t98.5\n", None)?.links.len(), 1);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// What [`links`] refuses.
    pub fn links(&self, text: &str, identity: Option<Identity>) -> Result<Links, ReadError> {
        join(
            text,
            &index(&self.loci, &self.names),
            &self.outside,
            identity,
        )
    }
}

/// The homologies a file holds, and every row that did not become one.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct Links {
    /// The links, both ends resolved, in the order the pairs were first seen.
    pub links: Vec<Homology>,
    /// Rows in the file, comments and headers already gone.
    pub records: usize,
    /// Genes in the window that a homology joins to a gene of a neighbouring
    /// locus outside it, each by its locus and its place there.
    ///
    /// They have a counterpart and no ribbon to show it, which drawn with
    /// nothing said is a gene the other genome has not.
    /// [`LocusTrack::matched_outside`](crate::LocusTrack::matched_outside)
    /// takes them.
    pub outside: Vec<(usize, usize)>,
    /// Rows naming two genes of the file, one or both outside the window.
    pub off_region: usize,
    /// Names the file has no gene by, de-duplicated, in first-seen order.
    ///
    /// The count that decides whether the figure means anything. A links file
    /// against the wrong names joins nothing, and nothing joined draws as every
    /// gene in every genome being unique to it.
    pub unjoined: Vec<String>,
    /// Rows whose two genes were in the same locus.
    pub self_hits: usize,
    /// Rows joining two loci that are not next to each other in the stack.
    pub not_adjacent: usize,
    /// Rows folded onto a pair already seen.
    pub merged: usize,
}

/// Whether an identity column is a percentage or a fraction.
///
/// The tools disagree and the file does not say. BLAST and DIAMOND write
/// column three as a percentage from 0 to 100; some others write the same
/// column as a fraction from 0 to 1. Guessed wrongly in one direction every
/// ribbon becomes a perfect match, and in the other every ribbon becomes the
/// palest shade on the ramp, and neither fails.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Identity {
    /// 0 to 100, as BLAST and DIAMOND write it.
    Percent,
    /// 0 to 1.
    Fraction,
}

impl Identity {
    /// Parses a unit name, as `--identity` spells it.
    #[must_use]
    pub fn parse(word: &str) -> Option<Identity> {
        Some(match word {
            "percent" | "percentage" => Identity::Percent,
            "fraction" | "proportion" => Identity::Fraction,
            _ => return None,
        })
    }

    /// The largest value this unit allows.
    fn ceiling(self) -> f64 {
        match self {
            Identity::Percent => 100.0,
            Identity::Fraction => 1.0,
        }
    }
}

/// Reads gene neighbourhoods, one row per distinct name in column one.
///
/// BED is 0-based half-open and passes straight through; GFF3 is 1-based
/// inclusive and its start comes back one lower. The two are told apart the
/// same way [`features`](super::interval::features) tells them apart, and
/// `format` overrules the guess.
///
/// Column one names the genome rather than selecting it, which is the one place
/// this reader differs from every other interval reader here.
///
/// A gene of a GFF3 or a GTF comes back once, put together from its gene row,
/// its transcripts, its exons and its CDS as
/// [`features`](super::interval::features) puts one together, within each
/// genome. A gene under an operon is a gene of its own and the operon is not.
/// The sequence some annotators write under a `##FASTA` line is passed over, up
/// to the next file where several were joined into one.
///
/// # Errors
///
/// Returns the first row that will not parse, on its line. A file that parses
/// and holds nothing inside the window is not an error: [`Loci::records`] and
/// [`Loci::off_region`] say which of the two happened.
pub fn loci(text: &str, region: &Region, format: Option<Format>) -> Result<Loci, ReadError> {
    let flavour = flavour(text, format);
    let mut found = Loci {
        loci: Vec::new(),
        records: 0,
        off_region: 0,
        names: Vec::new(),
        left_out: Vec::new(),
        outside: Outside::default(),
    };
    let sequence = match flavour {
        Flavour::Bed => Vec::new(),
        Flavour::Gff3 => sequence_lines(text),
    };
    // The rows of each genome, in the order the genomes were first seen, which
    // is the order they stack.
    let mut genomes: Vec<(&str, Vec<Columns<'_>>)> = Vec::new();
    let mut places: BTreeMap<&str, usize> = BTreeMap::new();
    for (at, line) in lines(text) {
        let cols = columns(line);
        if cols.is_empty() || sequence.iter().any(|lines| lines.contains(&at)) {
            continue;
        }
        // Read here as well as where the genes are put together, so that the
        // row refused is the first broken one of the file and not the first of
        // the first genome that has one.
        if flavour == Flavour::Gff3 {
            let _ = gff3(&cols, at)?;
        }
        let place = *places.entry(cols[0]).or_insert_with(|| {
            genomes.push((cols[0], Vec::new()));
            genomes.len() - 1
        });
        genomes[place].1.push((at, cols));
    }

    for (place, (name, rows)) in genomes.into_iter().enumerate() {
        let genes: Vec<(Feature, Vec<String>)> = match flavour {
            Flavour::Bed => rows
                .iter()
                .map(|(at, cols)| Ok((bed(cols, *at)?, Vec::new())))
                .collect::<Result<_, ReadError>>()?,
            Flavour::Gff3 => neighbourhood(&rows)?,
        };
        let read = genes.len();
        let (genes, beyond): (Vec<_>, Vec<_>) = genes
            .into_iter()
            .partition(|(gene, _)| gene.end > region.start() && gene.start < region.end());
        for (gene, others) in beyond {
            for name in gene.name.into_iter().chain(others) {
                found.outside.names.entry(name).or_default().insert(place);
            }
        }
        let (genes, names): (Vec<Feature>, Vec<Vec<String>>) = genes.into_iter().unzip();
        found.records += read;
        found.off_region += read - genes.len();
        if !genes.is_empty() {
            found.loci.push(Locus::new(name, genes));
            found.names.push(names);
            found.outside.places.push(place);
        } else if read > 0 {
            found.left_out.push(name.to_string());
        }
    }
    Ok(found)
}

/// The lines of a GFF3 that are sequence and not annotation.
///
/// Prokka and Bakta write the contigs under a `##FASTA` line at the end, and
/// the format allows a bare `>` line to open the same section. Where several
/// files were joined into one, the next one's first directive ends it.
fn sequence_lines(text: &str) -> Vec<std::ops::Range<usize>> {
    let mut found = Vec::new();
    let mut from = None;
    let mut last = 0;
    for (index, line) in split_lines(text).enumerate() {
        last = index + 1;
        let opens = line.starts_with('>') || line.starts_with("##FASTA");
        if opens && from.is_none() {
            from = Some(last);
        } else if !opens && line.starts_with("##") {
            found.extend(from.take().map(|from| from..last));
        }
    }
    found.extend(from.map(|from| from..last + 1));
    found
}

/// Reads homologies and joins their names to the genes `loci` holds.
///
/// Takes BLAST tabular output (`-outfmt 6`, and `-outfmt 7`, whose extra lines
/// are comments), which DIAMOND and others write too: query name, subject name,
/// identity, then nine more columns this reader does not need. A three column
/// `query subject identity` file and a two column `query subject` file are read
/// as well, the second with every identity unstated.
///
/// No coordinate is read. A [`Homology`] holds none: it names two genes, and
/// where those genes are is already in `loci`.
///
/// `identity` says whether column three is a percentage or a fraction. Left as
/// `None` it is worked out from the values, and refused where they cannot say.
///
/// # Errors
///
/// Returns a row that will not parse, an identity outside its own unit, an
/// identity column that could be either unit, or a name that more than one gene
/// answers to. A row that names a gene nobody has is not an error: it is
/// counted in [`Links::unjoined`], and the caller decides what a low join rate
/// means.
///
/// A gene here goes by the name it is drawn under and no other.
/// [`Loci::links`] knows the rest of what the file calls it.
pub fn links(text: &str, loci: &[Locus], identity: Option<Identity>) -> Result<Links, ReadError> {
    join(text, &index(loci, &[]), &Outside::default(), identity)
}

/// The homologies of a file whose names are looked up in `index`, and in
/// `outside` where they are not there.
fn join(
    text: &str,
    index: &Index,
    outside: &Outside,
    identity: Option<Identity>,
) -> Result<Links, ReadError> {
    let rows = rows(text)?;

    let unit = match identity {
        Some(unit) => Some(unit),
        None => infer(&rows)?,
    };

    let mut found = Links {
        links: Vec::new(),
        records: rows.len(),
        outside: Vec::new(),
        off_region: 0,
        unjoined: Vec::new(),
        self_hits: 0,
        not_adjacent: 0,
        merged: 0,
    };
    let mut missing: BTreeSet<String> = BTreeSet::new();
    let mut made: BTreeSet<(usize, usize, usize)> = BTreeSet::new();
    let mut beyond: BTreeSet<(usize, usize)> = BTreeSet::new();

    for row in &rows {
        let ends = (
            gene(index, &row.query, row.line)?,
            gene(index, &row.subject, row.line)?,
        );
        let (Some(query), Some(subject)) = ends else {
            // Both names are the file's, and the window left one out or both.
            let known =
                |end: Option<_>, name: &str| end.is_some() || outside.names.contains_key(name);
            if known(ends.0, &row.query) && known(ends.1, &row.subject) {
                found.off_region += 1;
                let half = match ends {
                    (Some(gene), None) => Some((gene, &row.subject)),
                    (None, Some(gene)) => Some((gene, &row.query)),
                    _ => None,
                };
                if let Some((gene, other)) = half {
                    if outside.beside(gene.0, other) {
                        beyond.insert(gene);
                    }
                }
                continue;
            }
            // Listed rather than resolved. A name pointed at gene nought draws
            // a ribbon into the leftmost gene and strips its outline, and there
            // is nothing on the figure to say the ribbon was invented.
            for name in [&row.query, &row.subject] {
                if !index.contains_key(name)
                    && !outside.names.contains_key(name)
                    && missing.insert(name.clone())
                {
                    found.unjoined.push(name.clone());
                }
            }
            continue;
        };

        if query.0 == subject.0 {
            // A search run against everything reports every gene against
            // itself, and a paralogue pair inside one genome looks the same.
            // Neither is a link between two rows, and the track has no way to
            // draw one that stays inside a row.
            found.self_hits += 1;
            continue;
        }
        if query.0.abs_diff(subject.0) != 1 {
            // A ribbon is between neighbouring rows, so a hit two genomes apart
            // has nowhere to go. Drawn at `row = min` it would name the wrong
            // genome in its own tooltip.
            found.not_adjacent += 1;
            continue;
        }

        // Which of the two is the upper row is the file's business and not the
        // figure's, so a reciprocal pair folds onto one key here.
        let (upper, lower) = if query.0 < subject.0 {
            (query, subject)
        } else {
            (subject, query)
        };
        let key = (upper.0, upper.1, lower.1);
        if !made.insert(key) {
            // Several rows for one pair: the fragments of one alignment, or the
            // same pair reported from both ends. Left in, they paint the same
            // ribbon several times and the last one drawn is the one seen, so
            // the identity on the page is an artefact of the file's order.
            found.merged += 1;
            continue;
        }

        found.links.push(match row.identity {
            Some(value) => Homology::new(key.0, key.1, key.2, scale(value, unit, row.line)?),
            None => Homology::unstated(key.0, key.1, key.2),
        });
    }

    found.outside = beyond.into_iter().collect();
    Ok(found)
}

/// One row of a homology file, before anything is joined.
#[derive(Debug)]
struct Row {
    query: String,
    subject: String,
    identity: Option<f64>,
    line: usize,
}

/// Every name a gene goes by, and which gene that is: its row and its place in
/// the row, or `None` for a name two genes go by.
type Index = BTreeMap<String, Option<(usize, usize)>>;

/// The genes of a file a window leaves out.
#[derive(Debug, Clone, PartialEq, Default)]
struct Outside {
    /// Every name of each, and the genomes it is a gene of, by their place in
    /// the file.
    names: BTreeMap<String, BTreeSet<usize>>,
    /// The place in the file of the genome of each locus drawn.
    places: Vec<usize>,
}

impl Outside {
    /// Whether the gene left out that `name` names is in a genome next to the
    /// one of locus `row`: in the stack as it is drawn, or as it would be with
    /// the genomes that have no gene in the window.
    fn beside(&self, row: usize, name: &str) -> bool {
        let next = |a: usize, b: usize| a.abs_diff(b) == 1;
        let own = self.places.get(row);
        self.names.get(name).into_iter().flatten().any(|other| {
            own.is_some_and(|own| next(*own, *other))
                || self
                    .places
                    .iter()
                    .position(|place| place == other)
                    .is_some_and(|drawn| next(drawn, row))
        })
    }
}

/// The gene a homology means by `name`, or `None` where no gene goes by it.
///
/// A name that is two genes is refused rather than resolved: the figure draws
/// two genes with the same name identically, so nothing on it could show which
/// one a ribbon meant. It is refused where a homology uses it and not before,
/// since every genome of a family has a gene of the same name, and a file that
/// joins them by their locus tags has said which it means.
fn gene(index: &Index, name: &str, line: usize) -> Result<Option<(usize, usize)>, ReadError> {
    match index.get(name) {
        None => Ok(None),
        Some(Some(gene)) => Ok(Some(*gene)),
        Some(None) => Err(ReadError::at(
            line,
            format!(
                "{name:?} names more than one gene, so a homology naming it does not say which"
            ),
        )),
    }
}

/// Looks every gene of `loci` up by the name it is drawn under, and then by
/// what `others` calls it, gene for gene, where nothing is drawn under that.
fn index(loci: &[Locus], others: &[Vec<Vec<String>>]) -> Index {
    let mut index = Index::new();
    for (row, locus) in loci.iter().enumerate() {
        for (at, gene) in locus.genes.iter().enumerate() {
            // A gene with no name cannot be named by a homology file, and an
            // empty name is not a name: left in the index it would answer to a
            // blank field and match whatever came first.
            let Some(name) = gene
                .name
                .as_deref()
                .map(str::trim)
                .filter(|n| !n.is_empty())
            else {
                continue;
            };
            index
                .entry(name.to_string())
                .and_modify(|gene| *gene = None)
                .or_insert(Some((row, at)));
        }
    }
    let mut second = Index::new();
    for (row, genes) in others.iter().enumerate() {
        for (at, names) in genes.iter().enumerate() {
            for name in names.iter().filter(|name| !index.contains_key(*name)) {
                second
                    .entry(name.clone())
                    .and_modify(|gene| *gene = None)
                    .or_insert(Some((row, at)));
            }
        }
    }
    index.extend(second);
    index
}

/// The rows of a homology file, with the identity column still in its own unit.
fn rows(text: &str) -> Result<Vec<Row>, ReadError> {
    let mut rows = Vec::new();
    for (at, line) in lines(text) {
        let cols = columns(line);
        // Twelve is BLAST tabular. Three is a pair and a number, two is a pair.
        // Anything between them is a file that is not one of those, and reading
        // column three of it as an identity is how a length becomes 100%.
        let identity = match cols.len() {
            2 => None,
            3 => Some(cols[2]),
            n if n >= 12 => Some(cols[2]),
            n => {
                return Err(ReadError::at(
                    at,
                    format!(
                        "a homology row is 2 or 3 columns, or the 12 of BLAST tabular, and this one has {n}"
                    ),
                ))
            }
        };
        let identity = match identity {
            // A search that had nothing to say writes it several ways, and all
            // of them mean the same thing: no number was reported.
            Some(word) if matches!(word.trim(), "" | "." | "NA" | "na" | "N/A" | "*") => None,
            Some(word) => {
                let value: f64 = number(word, "identity", at)?;
                if !value.is_finite() {
                    return Err(ReadError::at(
                        at,
                        format!("identity {word:?} is not a number a search reported"),
                    ));
                }
                Some(value)
            }
            None => None,
        };
        rows.push(Row {
            query: cols[0].to_string(),
            subject: cols[1].to_string(),
            identity,
            line: at,
        });
    }
    Ok(rows)
}

/// Works out whether an identity column is a percentage, or refuses to.
///
/// A value above one can only be a percentage. A file whose values are all at
/// or below one could be either, since 0.95 is a fraction and 0.95% is a
/// number a search can report, so it is refused by name rather than guessed at.
fn infer(rows: &[Row]) -> Result<Option<Identity>, ReadError> {
    let stated: Vec<f64> = rows.iter().filter_map(|row| row.identity).collect();
    if stated.is_empty() {
        return Ok(None);
    }
    if stated.iter().any(|value| *value > 1.0) {
        return Ok(Some(Identity::Percent));
    }
    Err(ReadError::whole(
        "every identity in this file is at or below 1, which is a fraction or a very small \
         percentage, so --identity has to say which",
    ))
}

/// Turns an identity into the fraction a [`Homology`] takes.
fn scale(value: f64, unit: Option<Identity>, line: usize) -> Result<f64, ReadError> {
    // `unit` is `None` only where no row stated an identity, and this is
    // reached from a row that did.
    let unit = unit.unwrap_or(Identity::Fraction);
    let ceiling = unit.ceiling();
    if value < 0.0 || value > ceiling {
        return Err(ReadError::at(
            line,
            format!("identity {value} is outside 0 to {ceiling}"),
        ));
    }
    Ok(value / ceiling)
}

#[cfg(test)]
mod tests {
    use super::*;

    const BED: &str = "\
H37Rv\t0\t1200\tespA\t0\t+
H37Rv\t1300\t2100\tespC\t0\t+
H37Rv\t2200\t3000\tespD\t0\t-
CDC1551\t0\t1200\tespA2\t0\t+
CDC1551\t2200\t3000\tespD2\t0\t-
";

    fn window() -> Region {
        Region::new("ESX-1", 0, 3_000).unwrap()
    }

    fn read() -> Vec<Locus> {
        loci(BED, &window(), None).unwrap().loci
    }

    #[test]
    fn column_one_names_the_row_rather_than_selecting_it() {
        // Every other interval reader here drops a row whose first column is
        // not the sequence being drawn. This one draws them all and takes that
        // column as the name of the genome.
        let found = loci(BED, &window(), None).unwrap();
        assert_eq!(found.loci.len(), 2);
        assert_eq!(found.loci[0].name, "H37Rv");
        assert_eq!(found.loci[1].name, "CDC1551");
        assert_eq!(found.loci[0].genes.len(), 3);
        assert_eq!(found.loci[1].genes.len(), 2);
        assert_eq!(found.records, 5);
    }

    /// A gene whose homologue the window leaves out has one, and is told apart
    /// from a gene with none: they were the same to the figure, which outlined
    /// both as unmatched.
    #[test]
    fn a_homology_to_a_gene_outside_the_window_is_not_a_missing_one() {
        let bed = "A\t100\t900\ta1\nA\t1000\t1900\ta2\nA\t2000\t2900\ta3\n\
                   B\t100\t900\tb1\nB\t5000\t5900\tb2\n\
                   C\t7000\t7900\tc1\nC\t8000\t8900\tc2\n\
                   D\t100\t900\td1\n";
        let hits = "a1\tb1\na2\tb2\nb1\tc1\nd1\tc2\na3\td1x\na1\tc2\n";
        let over = |start, end| {
            let window = Region::new("x", start, end).unwrap();
            let found = loci(bed, &window, None).unwrap();
            let joined = found.links(hits, None).unwrap();
            (found.left_out, joined)
        };
        // All of it: nothing is outside, and only a3 is without a homologue.
        let (left_out, whole) = over(0, 9_000);
        assert!(left_out.is_empty() && whole.outside.is_empty());
        assert_eq!((whole.links.len(), whole.off_region), (4, 0));
        assert_eq!(whole.unjoined, ["d1x"]);
        // The start: b2 is outside, C has no row, and the genes next to it in
        // the file match genes of it. a1 and c2 are two genomes apart.
        let (left_out, start) = over(0, 3_000);
        assert_eq!(left_out, ["C"]);
        assert_eq!(start.links, [Homology::unstated(0, 0, 0)]);
        assert_eq!(start.outside, [(0, 1), (1, 0), (2, 0)]);
        assert_eq!(start.off_region, 4);
        assert_eq!(start.unjoined, ["d1x"], "a name of the file is not unknown");
        // A window none of whose genes is linked is still of a file that joins.
        let (_, middle) = over(5_000, 6_000);
        assert_eq!((middle.links.len(), middle.outside), (0, vec![(0, 0)]));
    }

    #[test]
    fn rows_and_genomes_keep_their_file_order_because_a_link_names_a_row_by_number() {
        let reversed = "\
Zed\t0\t100\tg1\t0\t+
Alpha\t0\t100\tg2\t0\t+
";
        let found = loci(reversed, &window(), None).unwrap();
        assert_eq!(found.loci[0].name, "Zed", "the rows were sorted");
        assert_eq!(found.loci[1].name, "Alpha");
    }

    #[test]
    fn a_bed_passes_its_coordinates_through_and_a_gff3_moves_its_start() {
        let bed = loci("g\t100\t200\tx\n", &window(), None).unwrap();
        assert_eq!(
            (bed.loci[0].genes[0].start, bed.loci[0].genes[0].end),
            (100, 200)
        );

        let gff = "##gff-version 3\ng\t.\tgene\t100\t200\t.\t+\t.\tName=x\n";
        let found = loci(gff, &window(), None).unwrap();
        assert_eq!(
            (found.loci[0].genes[0].start, found.loci[0].genes[0].end),
            (99, 200),
            "the same two numbers in the other convention are one base apart"
        );
    }

    #[test]
    fn genes_outside_the_window_are_counted_rather_than_dropped_in_silence() {
        let found = loci(BED, &Region::new("ESX-1", 2_500, 3_000).unwrap(), None).unwrap();
        assert_eq!(found.records, 5);
        assert_eq!(found.off_region, 3);
        assert_eq!(found.loci.len(), 2);
    }

    #[test]
    fn a_file_with_nothing_in_it_is_no_loci_rather_than_an_error() {
        let found = loci("# nothing here\n", &window(), None).unwrap();
        assert!(found.loci.is_empty());
        assert_eq!(found.records, 0);
    }

    #[test]
    fn a_gene_written_over_its_transcripts_exons_and_cds_is_one_gene() {
        // Every row was a gene of its own: each gene lay under a copy of itself
        // that no homology reached, so all of them were outlined as unmatched,
        // and the four rows of a GTF gene were four genes of one name, which
        // the homologies were refused for.
        let gff = "##gff-version 3
A\t.\tregion\t1\t9000\t.\t+\t.\tID=A
A\t.\tgene\t300\t2022\t.\t+\t.\tID=a1;Name=espA
A\t.\tCDS\t300\t2022\t.\t+\t0\tID=cds-a1;Parent=a1
A\t.\tgene\t2100\t2900\t.\t-\t.\tID=a2;Name=espC
A\t.\tmRNA\t2100\t2900\t.\t-\t.\tID=a2.t;Parent=a2
A\t.\texon\t2100\t2900\t.\t-\t.\tParent=a2.t
A\t.\tCDS\t2100\t2900\t.\t-\t0\tID=cds-a2;Parent=a2.t
B\t.\tCDS\t300\t2022\t.\t+\t0\tID=b1
";
        let found = loci(gff, &window(), None).unwrap();
        let genes = |row: usize| -> Vec<(Option<&str>, u64, u64)> {
            found.loci[row]
                .genes
                .iter()
                .map(|gene| (gene.name.as_deref(), gene.start, gene.end))
                .collect()
        };
        assert_eq!(
            genes(0),
            [(Some("espA"), 299, 2022), (Some("espC"), 2099, 2900)]
        );
        assert_eq!(genes(1), [(Some("b1"), 299, 2022)]);
        assert_eq!((found.records, found.off_region), (3, 0));

        let gtf = |genome: &str, id: &str, name: &str| {
            ["gene", "transcript", "exon", "CDS"]
                .map(|kind| {
                    format!(
                        "{genome}\tsrc\t{kind}\t300\t2022\t.\t+\t.\tgene_id \"{id}\"; \
                         transcript_id \"{id}.1\"; gene_name \"{name}\";\n"
                    )
                })
                .concat()
        };
        let text = gtf("A", "a1", "eccA1") + &gtf("B", "b1", "eccA1b");
        let found = loci(&text, &window(), None).unwrap();
        assert_eq!(found.records, 2);
        let joined = found.links("eccA1\teccA1b\t99.0\n", None).unwrap();
        assert_eq!(joined.links, [Homology::new(0, 0, 0, 0.99)]);
    }

    #[test]
    fn a_gene_under_an_operon_is_still_a_gene_of_its_neighbourhood() {
        let gff = "##gff-version 3
A\t.\toperon\t100\t900\t.\t+\t.\tID=op
A\t.\tgene\t100\t400\t.\t+\t.\tID=g1;Parent=op
A\t.\tCDS\t100\t400\t.\t+\t0\tID=c1;Parent=g1
A\t.\tgene\t500\t900\t.\t+\t.\tID=g2;Parent=op
";
        let found = loci(gff, &window(), None).unwrap();
        let names: Vec<_> = found.loci[0]
            .genes
            .iter()
            .filter_map(|gene| gene.name.as_deref())
            .collect();
        assert_eq!(names, ["g1", "g2"]);
    }

    #[test]
    fn a_coding_sequence_written_in_pieces_is_one_gene_from_the_first_to_the_last() {
        let gff = "##gff-version 3
A\t.\tCDS\t100\t400\t.\t+\t0\tID=c1
A\t.\tCDS\t400\t900\t.\t+\t0\tID=c1
";
        let found = loci(gff, &window(), None).unwrap();
        let genes = &found.loci[0].genes;
        assert_eq!(genes.len(), 1);
        assert_eq!((genes[0].start, genes[0].end), (99, 900));
    }

    #[test]
    fn the_contigs_an_annotator_writes_after_its_rows_are_passed_over() {
        // Prokka and Bakta end their GFF3 with the sequence, and a file made of
        // two of them has one in the middle, which stopped the read.
        let one = |genome: &str| {
            format!(
                "##gff-version 3\n{genome}\t.\tCDS\t100\t400\t.\t+\t0\tID={genome}_1\n\
                 ##FASTA\n>{genome} some contig\nACGTACGT\nACGT\n"
            )
        };
        let found = loci(&(one("A") + &one("B")), &window(), None).unwrap();
        assert_eq!(found.loci.len(), 2);
        assert_eq!(found.records, 2);
        // A row that is broken outside the sequence still stops it, on its line.
        let broken = one("A") + "##gff-version 3\nB\t.\tCDS\tx\t400\n";
        assert_eq!(loci(&broken, &window(), None).unwrap_err().line, 8);
    }

    // -----------------------------------------------------------------------
    // The join
    // -----------------------------------------------------------------------

    #[test]
    fn a_homology_may_call_a_gene_by_any_name_its_rows_give_it() {
        // Annotators head a protein with the ID of its CDS or its locus tag and
        // name the gene row otherwise, so a search run over the proteins names
        // neither gene as the figure does.
        let gff = "##gff-version 3
A\t.\tgene\t100\t400\t.\t+\t.\tID=A_1_gene;Name=dnaA
A\t.\tCDS\t100\t400\t.\t+\t0\tID=A_1;Parent=A_1_gene;locus_tag=A_0001
A\t.\tgene\t500\t900\t.\t+\t.\tID=g2;Name=A_1
B\t.\tgene\t100\t400\t.\t+\t.\tID=B_1_gene;Name=dnaA
B\t.\tCDS\t100\t400\t.\t+\t0\tID=B_1;Parent=B_1_gene;locus_tag=B_0001
";
        let found = loci(gff, &window(), None).unwrap();
        let joined = found.links("A_0001\tB_1\t98.0\n", None).unwrap();
        assert_eq!(joined.links, [Homology::new(0, 0, 0, 0.98)]);
        // The word a gene is drawn under is that gene, whatever else has it.
        let joined = found.links("A_1\tB_1\t98.0\n", None).unwrap();
        assert_eq!(joined.links, [Homology::new(0, 1, 0, 0.98)]);
        // Two genes of one name are refused where a row uses the name, and the
        // row is named; they are no reason to refuse a file that never does.
        let error = found.links("A_1\tB_1\t98\ndnaA\tdnaA\t98\n", None);
        let error = error.unwrap_err();
        assert_eq!(error.line, 2);
        assert!(error.reason.contains("more than one gene"), "{error}");
    }

    #[test]
    fn a_percent_identity_is_divided_by_a_hundred() {
        // Left as it was written it goes through Homology::new, which clamps,
        // so 78.4 and 99.9 both become a perfect match and nothing fails.
        let text = "espA\tespA2\t78.4\t100\t0\t0\t1\t100\t1\t100\t1e-50\t150\n";
        let found = links(text, &read(), None).unwrap();
        assert_eq!(found.links.len(), 1);
        assert_eq!(found.links[0].identity, Some(0.784));
    }

    #[test]
    fn an_identity_column_that_could_be_either_unit_stops_the_read_and_names_the_flag() {
        let text = "espA\tespA2\t0.98\n";
        let error = links(text, &read(), None).unwrap_err();
        assert!(error.reason.contains("--identity"), "{error}");

        // Told which it is, the same file reads.
        let found = links(text, &read(), Some(Identity::Fraction)).unwrap();
        assert_eq!(found.links[0].identity, Some(0.98));
        // And read as a percentage it is a different number, not an error.
        let found = links(text, &read(), Some(Identity::Percent)).unwrap();
        assert_eq!(found.links[0].identity, Some(0.0098));
    }

    #[test]
    fn an_identity_outside_its_unit_is_refused_and_not_clamped() {
        let text = "espA\tespA2\t140.0\n";
        let error = links(text, &read(), Some(Identity::Percent)).unwrap_err();
        assert!(error.reason.contains("outside 0 to 100"), "{error}");

        let text = "espA\tespA2\t1.4\n";
        let error = links(text, &read(), Some(Identity::Fraction)).unwrap_err();
        assert!(error.reason.contains("outside 0 to 1"), "{error}");
    }

    #[test]
    fn an_identity_nobody_stated_is_unstated_and_not_a_zero() {
        // A zero is the palest ribbon on the ramp, which is a weak match, which
        // is a claim about two genes nobody compared.
        for word in [".", "NA", "*", ""] {
            let text = format!("espA\tespA2\t{word}\n");
            let found = links(&text, &read(), None).unwrap();
            assert_eq!(found.links[0].identity, None, "{word:?}");
        }
        // And a bare pair file is every link unstated.
        let found = links("espA\tespA2\n", &read(), None).unwrap();
        assert_eq!(found.links[0].identity, None);
    }

    #[test]
    fn a_name_no_locus_has_is_listed_rather_than_resolved_to_a_gene() {
        // The failure this reader exists to stop. Resolved to index nought it
        // draws a ribbon into espA with a confident label and takes espA's
        // unmatched outline off, and nothing on the figure says so.
        let text = "lcl|NC_000962.3_cds_667\tespA2\t98.0\n";
        let found = links(text, &read(), None).unwrap();
        assert!(
            found.links.is_empty(),
            "a name that is not a gene was joined"
        );
        assert_eq!(found.unjoined, vec!["lcl|NC_000962.3_cds_667".to_string()]);
        assert_eq!(found.records, 1);
    }

    #[test]
    fn the_join_is_exact_so_a_name_that_only_looks_right_is_listed() {
        for name in ["ESPA", "espA ", " espA", "espa"] {
            let text = format!("{name}\tespA2\t98.0\n");
            let found = links(&text, &read(), None).unwrap();
            assert!(
                found.links.is_empty() && !found.unjoined.is_empty(),
                "{name:?} joined when it is not the gene's name"
            );
        }
    }

    #[test]
    fn a_name_that_is_more_than_one_gene_stops_the_read_and_says_which() {
        let twice = "\
A\t0\t100\tsame\t0\t+
B\t0\t100\tsame\t0\t+
";
        let loci = loci(twice, &window(), None).unwrap().loci;
        let error = links("same\tsame\t98.0\n", &loci, None).unwrap_err();
        assert!(error.reason.contains("more than one gene"), "{error}");
    }

    #[test]
    fn a_gene_with_no_name_is_kept_and_drawn_and_cannot_be_joined() {
        let unnamed = "A\t0\t100\nB\t0\t100\tg\t0\t+\n";
        let found = loci(unnamed, &window(), None).unwrap();
        assert_eq!(found.loci[0].genes.len(), 1);
        assert_eq!(found.loci[0].genes[0].name, None);
        // Two unnamed genes are not one name that is two genes, so the read
        // does not stop; they simply cannot be named by a homology file.
        let both = "A\t0\t100\nB\t0\t100\n";
        let loci = loci(both, &window(), None).unwrap().loci;
        assert!(links("x\ty\n", &loci, None).is_ok());
    }

    #[test]
    fn a_hit_between_two_genes_of_one_locus_is_counted_and_not_drawn() {
        // An all-against-all search reports every gene against itself, and a
        // paralogue pair inside one genome looks exactly the same.
        let text = "espA\tespA\t100.0\nespA\tespC\t72.0\n";
        let found = links(text, &read(), None).unwrap();
        assert!(found.links.is_empty());
        assert_eq!(found.self_hits, 2);
        // And counted as what they are. A hit inside one genome and a hit
        // across two rows that are not neighbours are different mistakes with
        // the same outcome, and only one of them means the rows are in the
        // wrong order, so a reader told the wrong one looks in the wrong place.
        assert_eq!(
            found.not_adjacent, 0,
            "a hit inside one row was blamed on the order of the rows"
        );
    }

    #[test]
    fn a_hit_between_loci_that_are_not_neighbours_is_counted_and_not_drawn() {
        let three = "\
A\t0\t100\ta1\t0\t+
B\t0\t100\tb1\t0\t+
C\t0\t100\tc1\t0\t+
";
        let loci = loci(three, &window(), None).unwrap().loci;
        let found = links("a1\tc1\t98.0\n", &loci, None).unwrap();
        assert!(found.links.is_empty(), "a ribbon skipped a row");
        assert_eq!(found.not_adjacent, 1);
    }

    #[test]
    fn a_reciprocal_pair_becomes_one_link_whichever_way_round_it_is_written() {
        // Two rows painting one ribbon means the last drawn is the one seen, so
        // the identity on the page would follow the file's order.
        let forward = links("espA\tespA2\t95.0\nespA2\tespA\t75.0\n", &read(), None).unwrap();
        let backward = links("espA2\tespA\t95.0\nespA\tespA2\t75.0\n", &read(), None).unwrap();
        assert_eq!(forward.links.len(), 1);
        assert_eq!(backward.links.len(), 1);
        assert_eq!(forward.merged, 1);
        // The first row of a pair is the one kept, and both files put the
        // same pair first, so both say 95 and neither says 75.
        assert_eq!(forward.links[0].identity, Some(0.95));
        assert_eq!(backward.links[0].identity, Some(0.95));
        assert_eq!(forward.links[0].row, backward.links[0].row);
        assert_eq!(forward.links[0].from, backward.links[0].from);
        assert_eq!(forward.links[0].to, backward.links[0].to);
    }

    #[test]
    fn several_hsps_of_one_pair_become_one_link() {
        let text = "\
espA\tespA2\t98.0\t400\t0\t0\t1\t400\t1\t400\t1e-99\t700
espA\tespA2\t91.0\t120\t0\t0\t500\t620\t500\t620\t1e-30\t200
espA\tespA2\t88.0\t90\t0\t0\t700\t790\t700\t790\t1e-20\t150
";
        let found = links(text, &read(), None).unwrap();
        assert_eq!(found.links.len(), 1);
        assert_eq!(found.merged, 2);
        assert_eq!(found.records, 3);
        assert_eq!(found.links[0].identity, Some(0.98));
    }

    #[test]
    fn a_links_file_carries_no_coordinate_and_this_reader_reads_none() {
        // A Homology names two genes and holds no span, so the eight coordinate
        // columns of BLAST tabular must not reach the figure by any route.
        let one = "espA\tespA2\t98.0\t400\t0\t0\t1\t400\t1\t400\t1e-99\t700\n";
        let other = "espA\tespA2\t98.0\t400\t0\t0\t9\t99\t2\t7\t1e-99\t700\n";
        assert_eq!(
            links(one, &read(), None).unwrap(),
            links(other, &read(), None).unwrap()
        );
    }

    #[test]
    fn the_comment_lines_of_outfmt_seven_read_the_same_as_outfmt_six() {
        let seven = "\
# BLASTN 2.16.0+
# Query: espA
# 1 hits found
espA\tespA2\t98.0\t400\t0\t0\t1\t400\t1\t400\t1e-99\t700
";
        let six = "espA\tespA2\t98.0\t400\t0\t0\t1\t400\t1\t400\t1e-99\t700\n";
        assert_eq!(
            links(seven, &read(), None).unwrap(),
            links(six, &read(), None).unwrap()
        );
    }

    #[test]
    fn a_row_that_is_not_a_homology_row_stops_the_read_and_says_which() {
        let five = "espA\tespA2\t98.0\t400\t0\n";
        let error = links(five, &read(), None).unwrap_err();
        assert_eq!(error.line, 1);
        assert!(error.reason.contains("2 or 3 columns"), "{error}");
    }

    #[test]
    fn a_link_resolved_at_both_ends_names_the_genes_it_meant() {
        let text = "espD\tespD2\t99.1\n";
        let found = links(text, &read(), Some(Identity::Percent)).unwrap();
        // espD is gene 2 of row 0, espD2 is gene 1 of row 1.
        assert_eq!(found.links[0].row, 0);
        assert_eq!(found.links[0].from, 2);
        assert_eq!(found.links[0].to, 1);
        assert!(found.unjoined.is_empty());
        assert_eq!(found.self_hits, 0);
        assert_eq!(found.not_adjacent, 0);

        // And the track agrees: the genes it joined are the ones no longer
        // outlined as having nothing to match.
        let track = crate::LocusTrack::new(read()).links(found.links);
        assert_eq!(track.unmatched(0), vec![0, 1]);
        assert_eq!(track.unmatched(1), vec![0]);
    }
}
