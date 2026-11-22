//! Readers for the formats a genomics shell already produces.
//!
//! Nearly every format here is line based text, which a reader takes with
//! nothing but the standard library, and that is what keeps the dependency
//! count at zero. The binary ones read here are read the same way, with
//! nothing added: [`bam`] reads a BAM a window at a time, [`bgzf`] the blocked
//! gzip that a BAM and a bgzipped text file are written in, from any place an
//! index points to, and [`index`] the BAI, TBI and CSI indexes that say which
//! places those are. [`tabix`] hands over a bgzipped text file a window at a
//! time through its index, as the header and the rows over the window, which
//! every reader of text takes as it takes the whole file. [`bigwig`],
//! [`bigbed`] and [`twobit`] read UCSC's own formats a window at a time
//! through the index each one holds, and hand the window over as what the
//! text readers take or a track is built from: a bigWig's values as spans, a
//! bigBed's rows as BED, and a 2bit's bases. [`bcf`] reads a BCF the same
//! way, through the CSI beside it, and hands its records over as the VCF text
//! `bcftools view` prints for them, which the readers of calls take as they
//! take a VCF. [`hic`] reads Juicer's `.hic` through the indexes it holds, the
//! cells of one sequence's map with itself over a window at one resolution, as
//! the pairs a contact map is drawn from. CRAM comes in through a pipe, as
//! `samtools view` already writes exactly what these readers take.
//!
//! # Text in, values out, and no path anywhere
//!
//! Every reader of text here takes a `&str` and returns the vector a track is
//! built from, and every reader of a binary file takes anything that reads and
//! seeks, or an index's bytes. None of them opens a file, which is deliberate:
//! the caller decides where the bytes came from, so a path, standard input, an
//! HTTP response and a string in a test are all the same to a reader, and
//! nothing in this crate needs permission to read a disk.
//!
//! ```
//! use karyon::{plot, read};
//!
//! let bed = "chr1\t1000\t1500\tgeneA\t0\t+\n";
//! let region = karyon::Region::parse("chr1:1-2,000")?;
//! let features = read::interval::features(bed, &region, None)?;
//!
//! let svg = plot("chr1:1-2,000")?.add_features(features).to_svg();
//! assert!(svg.contains("geneA"));
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # The one place the convention is not uniform
//!
//! Everywhere else in the project a position is 0-based and half-open. Here it
//! is whatever the specification of the file says, and a reader that takes it
//! for the other one is out by a base and quiet about it, so every reader
//! states which convention it is reading and every one has a test in `audit`
//! that pins a known position.
//!
//! That is also what `tests/properties.rs` checks without picking the
//! position: the same interval written as BED and as GFF3 has to come back as
//! the same pair of numbers, whichever base it starts on.
//!
//! # Which formats count from one
//!
//! Half-open and 0-based, passed straight through: BED, bedGraph, cytoBand,
//! and the bigBed and bigWig they are packed into. A `.hic`'s bins are counted
//! from nought, each the half-open stretch from its number times the
//! resolution.
//!
//! None at all, a sequence starting at its own first base: FASTA and 2bit.
//!
//! Inclusive and 1-based, so one is taken off the start on the way in: GFF3,
//! VCF, SAM and the output of `samtools depth`.
//!
//! Stored 0-based and written out 1-based, as the VCF it stands for, which
//! is then read as a VCF is: BCF.
//!
//! # Silence is for rows that were never ours
//!
//! A whole file is handed over and one locus is asked for, so a row naming
//! another sequence and a row outside the window are the ordinary case and go
//! past without a word. A row that will not parse is the other kind. It says
//! the file is not what the flag claimed it was, and reading on would hand
//! someone a figure with data missing from it and nothing said, so the read
//! stops there and the [`ReadError`] carries the line it stopped on.

pub mod align;
pub mod align_pairs;
#[cfg(test)]
mod audit;
pub mod bam;
mod bbi;
pub mod bcf;
pub mod bgzf;
pub mod bigbed;
pub mod bigwig;
pub mod bisulfite;
mod bytes;
pub mod clade;
pub mod date;
pub mod domain;
pub mod dynseq;
pub mod gzip;
pub mod hic;
pub mod index;
pub mod interval;
pub mod junction;
pub mod locus;
pub mod methyl;
pub mod pairs;
pub mod point;
pub mod recombination;
pub mod segments;
pub mod seq;
pub mod series;
pub mod sheet;
pub mod signal;
pub mod split;
pub mod structural;
pub mod tabix;
pub mod table;
pub mod twobit;

use std::fmt;

/// How a file should be read, when the shape of it is not enough to tell.
///
/// Several of these formats are four columns of text that differ only in what
/// the columns mean, and two of them count from different places. Guessing
/// between them is how a signal ends up drawn one base to the left of where it
/// was measured, so where the shape is ambiguous the reader is told rather
/// than left to work it out.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Format {
    /// `chrom start end value`, 0-based half-open.
    BedGraph,
    /// `chrom pos depth`, the 1-based output of `samtools depth`.
    Depth,
    /// One value per line, starting at the left edge of the region.
    Values,
    /// `chrom start end [name] [score] [strand]`, 0-based half-open.
    Bed,
    /// Nine columns, 1-based inclusive, attributes in the ninth.
    Gff3,
}

impl Format {
    /// Parses a format name, as `--format` spells it.
    ///
    /// The aliases are the ones the files themselves come labelled with: `bg`
    /// for bedGraph, and `gtf` for GFF3, which is close enough in the columns
    /// these readers use.
    #[must_use]
    pub fn parse(word: &str) -> Option<Format> {
        Some(match word {
            "bedgraph" | "bg" => Format::BedGraph,
            "depth" => Format::Depth,
            "values" => Format::Values,
            "bed" => Format::Bed,
            "gff3" | "gff" | "gtf" => Format::Gff3,
            _ => return None,
        })
    }
}

/// What went wrong while reading, and where.
#[derive(Debug)]
#[non_exhaustive]
pub struct ReadError {
    /// The line number, counting from one, or zero for a whole file problem.
    pub line: usize,
    /// What was wrong with it.
    pub reason: String,
}

impl ReadError {
    /// An error on a numbered line.
    pub fn at(line: usize, reason: impl Into<String>) -> Self {
        ReadError {
            line,
            reason: reason.into(),
        }
    }

    /// An error about the file as a whole.
    pub fn whole(reason: impl Into<String>) -> Self {
        ReadError {
            line: 0,
            reason: reason.into(),
        }
    }
}

impl fmt::Display for ReadError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.line == 0 {
            write!(f, "{}", self.reason)
        } else {
            write!(f, "line {}: {}", self.line, self.reason)
        }
    }
}

impl std::error::Error for ReadError {}

/// The lines worth looking at, numbered from one.
///
/// Blank lines and the comment and header lines every one of these formats
/// carries are dropped: `#` for BED, GFF3, VCF and SAM headers, `@` for the
/// SAM header proper, and the `track` and `browser` lines a UCSC file starts
/// with.
///
/// A UCSC header has to carry a `key=value` to be taken as one, because a
/// sequence may be called `track`, and in a space separated file its rows are
/// otherwise indistinguishable from the header and disappear without a word.
/// A `browser` line carries none, `browser position chr19:49302001-49304701`
/// or `browser hide all`, and is told from a row of a sequence called
/// `browser` by its second word, a word where such a row has a position, and
/// by its spaces.
///
/// A UTF-8 byte order mark at the very start of the text is dropped. It is a
/// mark on the file rather than the first character of the first field, and
/// tooling on Windows and spreadsheet exports write one, so leaving it in would
/// glue it to the first field of the first row and lose that row silently.
///
/// A line ends at a newline, at a carriage return and a newline, as Windows
/// ends one, or at a carriage return on its own, as classic Mac OS did and
/// Excel for Mac still does.
pub fn lines(text: &str) -> impl Iterator<Item = (usize, &str)> {
    // The mark carries no newline, so the numbering is unchanged by this.
    split_lines(text.strip_prefix('\u{feff}').unwrap_or(text))
        .enumerate()
        .map(|(index, line)| (index + 1, line))
        .filter(|(_, line)| {
            let line = line.trim();
            let keyed =
                (line.starts_with("track ") || line.starts_with("browser ")) && line.contains('=');
            let ucsc = keyed || browser_line(line);
            !line.is_empty() && !line.starts_with('#') && !line.starts_with('@') && !ucsc
        })
}

/// The header of a table that names its columns on its first line, and the
/// number of the line it is on, or `None` for a text with no line worth
/// looking at.
///
/// It is the first line [`lines`] keeps, or a line above that one behind a
/// `#`, with the `#` taken off, as QIIME writes `#SampleID`, PLINK 2 `#IID`
/// and R or pandas a header commented out. [`lines`] passes over every line
/// behind a `#` as a comment, so such a header was dropped and the first row
/// of the table read as its column names. A line behind a `#` is the header
/// only where the `#` is against its first name and it has as many columns as
/// the first line kept, split the same way, so a comment above a header,
/// `# exported 2026-11-01`, is still a comment. The rows are the lines
/// [`lines`] keeps after it.
pub(crate) fn header(text: &str) -> Option<(usize, &str)> {
    let (at, first) = lines(text).next()?;
    let width = columns(first).len();
    let tabbed = first.contains('\t');
    let hashed = split_lines(text.strip_prefix('\u{feff}').unwrap_or(text))
        .enumerate()
        .take(at - 1)
        .find_map(|(index, line)| {
            let head = line.strip_prefix('#')?;
            let against = head
                .chars()
                .next()
                .is_some_and(|c| !c.is_whitespace() && c != '#');
            (against && head.contains('\t') == tabbed && columns(head).len() == width)
                .then_some((index + 1, head))
        });
    Some(hashed.unwrap_or((at, first)))
}

/// Whether `line` is one of the `browser` lines a UCSC custom track opens
/// with, which say where the browser opens and how it draws its own tracks.
///
/// None of them carries a `key=value`, so every one was read as a row: UCSC's
/// own example of a bedGraph, which opens with four, was refused as a file
/// of three columns. Its second word is a word, `position`, `hide`, `pack`,
/// where a row of a sequence called `browser` has a position, as in a BED, a
/// bedGraph, a VCF or a SAM file; and it is written with spaces, so a GFF3 or
/// GTF row of such a sequence, which puts a word second, keeps its tabs and
/// stays a row.
fn browser_line(line: &str) -> bool {
    let mut words = line.split_whitespace();
    words.next() == Some("browser")
        && words
            .next()
            .is_some_and(|word| word.parse::<u64>().is_err())
        && !line.contains('\t')
}

/// Every line of `text`, as written, with its ending taken off: a newline, a
/// carriage return and a newline, as Windows ends one, or a carriage return
/// on its own, as classic Mac OS did and Excel for Mac still does when it
/// saves a CSV or text file.
///
/// A file whose lines end in a carriage return alone was one line to a split
/// on newlines, so a BED of four genes drew the first of them and glued the
/// other three into its columns, and a reader that ignores the columns past
/// the ones it reads said nothing. A final line ending adds no line, as
/// [`str::lines`] reads one.
pub(crate) fn split_lines(text: &str) -> SplitLines<'_> {
    // Whether a carriage return ends a line on its own anywhere is asked once
    // of the whole text, so a file with none is split at its newlines alone,
    // a search for one byte. Asked of each line, it made reading a depth file
    // of five million lines a tenth slower.
    let lone = text.contains('\r')
        && text
            .match_indices('\r')
            .any(|(at, _)| !text[at + 1..].starts_with('\n'));
    SplitLines {
        rest: (!text.is_empty()).then_some(text),
        lone,
    }
}

/// The lines of a text, as [`split_lines`] splits them.
pub(crate) struct SplitLines<'t> {
    /// What is left to split, or `None` once nothing is.
    rest: Option<&'t str>,
    /// Whether a carriage return on its own ends a line somewhere in it.
    lone: bool,
}

impl<'t> Iterator for SplitLines<'t> {
    type Item = &'t str;

    fn next(&mut self) -> Option<&'t str> {
        let text = self.rest?;
        let found = if self.lone {
            text.find(['\n', '\r'])
        } else {
            text.find('\n')
        };
        let Some(at) = found else {
            self.rest = None;
            return Some(text);
        };
        let ending = if text[at..].starts_with("\r\n") { 2 } else { 1 };
        let after = &text[at + ending..];
        self.rest = (!after.is_empty()).then_some(after);
        let line = &text[..at];
        Some(line.strip_suffix('\r').unwrap_or(line))
    }
}

/// Splits on tabs, falling back to whitespace when there is not one.
///
/// Every format here is tab separated on paper, and space separated in about
/// half the files that exist.
#[must_use]
pub fn columns(line: &str) -> Vec<&str> {
    if line.contains('\t') {
        line.split('\t').collect()
    } else {
        line.split_whitespace().collect()
    }
}

/// Splits on tabs, else on commas, else on runs of whitespace, and takes off
/// the quotes R puts round a field.
///
/// For the tables a statistics package writes rather than a genomics tool:
/// R and HyPhy write commas, and most command lines tabs.
pub(crate) fn fields(line: &str) -> Vec<&str> {
    let split: Vec<&str> = if line.contains('\t') {
        line.split('\t').collect()
    } else if line.contains(',') {
        line.split(',').collect()
    } else {
        line.split_whitespace().collect()
    };
    split
        .into_iter()
        .map(|field| field.trim().trim_matches('"'))
        .collect()
}

/// Parses a coordinate, saying which column failed rather than just failing.
///
/// # Errors
///
/// Returns a [`ReadError`] on `line` naming `what` and quoting `value` when
/// `value` does not parse as a `T`.
pub fn number<T: std::str::FromStr>(value: &str, what: &str, line: usize) -> Result<T, ReadError> {
    value
        .parse::<T>()
        .map_err(|_| ReadError::at(line, format!("{what} is not a number: {value:?}")))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn comments_headers_and_blank_lines_are_not_data() {
        let text = "\
#comment
track name=x

@HD\tVN:1.6
browser position=chr1
chr1\t10\t20\t5
";
        let kept: Vec<&str> = lines(text).map(|(_, line)| line).collect();
        assert_eq!(kept, vec!["chr1\t10\t20\t5"]);
    }

    #[test]
    fn a_sequence_called_track_keeps_its_rows() {
        // A UCSC header carries a key=value. A row of a sequence named `track`
        // in a space separated file does not, and used to disappear.
        let kept: Vec<&str> = lines("track 99 100 x\nbrowser 5 6 y\n")
            .map(|(_, line)| line)
            .collect();
        assert_eq!(kept, vec!["track 99 100 x", "browser 5 6 y"]);
    }

    /// UCSC's own example of a bedGraph opens with four `browser` lines, none
    /// of which carries a `key=value`, and every one was read as a row: the
    /// file was refused as three columns where a bedGraph has four.
    #[test]
    fn a_ucsc_browser_line_is_a_header_and_not_a_row() {
        let text = "\
browser position chr19:49302001-49304701
browser hide all
browser pack refGene encodeRegions
browser full altGraph
#\tcomment line
track type=bedGraph name=\"BedGraph Format\" visibility=full color=200,100,0
chr19 49302000 49302300 -1.0
chr19 49302300 49302600 -0.75
";
        let kept: Vec<(usize, &str)> = lines(text).collect();
        assert_eq!(
            kept,
            [
                (7, "chr19 49302000 49302300 -1.0"),
                (8, "chr19 49302300 49302600 -0.75")
            ]
        );
        let region = crate::Region::new("chr19", 49_302_000, 49_304_701).unwrap();
        let spans = signal::spans(text, &region, None).unwrap();
        assert_eq!(spans.len(), 2, "{spans:?}");
        // A GFF3 row of a sequence called `browser` puts a word second, as a
        // browser line does, and keeps its tabs.
        let row = "browser\tsrc\tgene\t101\t300\t.\t+\t.\tID=g1";
        assert_eq!(lines(row).count(), 1);
    }

    #[test]
    fn a_byte_order_mark_does_not_swallow_the_first_row() {
        // A BED written by tooling that stamps a UTF-8 BOM on the file. The
        // mark used to stay glued to the first field, so `chr1` on line 1 read
        // as a different sequence and geneA was dropped without a word.
        let text = "\u{feff}chr1\t100\t200\tgeneA\nchr1\t300\t400\tgeneB\n";
        let kept: Vec<(usize, &str)> = lines(text).collect();
        assert_eq!(
            kept,
            vec![(1, "chr1\t100\t200\tgeneA"), (2, "chr1\t300\t400\tgeneB"),]
        );
        assert_eq!(columns(kept[0].1)[0], "chr1");
    }

    #[test]
    fn the_line_number_counts_the_lines_that_were_skipped() {
        let text = "#one\n\nchr1\t10\t20\t5\n";
        let (number, _) = lines(text).next().unwrap();
        assert_eq!(number, 3);
    }

    /// A file saved by classic Mac OS, or as text by Excel for Mac, ends each
    /// line in a carriage return alone. It was one line, so a BED of four
    /// genes drew the first and glued the rest into its columns.
    #[test]
    fn a_carriage_return_on_its_own_ends_a_line() {
        let text = "chr1\t100\t300\tgeneA\r#note\r\rchr1\t500\t800\tgeneB\r";
        let kept: Vec<(usize, &str)> = lines(text).collect();
        assert_eq!(
            kept,
            vec![(1, "chr1\t100\t300\tgeneA"), (4, "chr1\t500\t800\tgeneB")]
        );
        // Windows' ending is one ending, not a line and a blank one, and a
        // last ending adds no line, as `str::lines` reads them.
        let windows: Vec<&str> = split_lines("a\r\nb\r\n\r\nc").collect();
        assert_eq!(windows, ["a", "b", "", "c"]);
        let ended: Vec<&str> = split_lines("a\nb\n").collect();
        assert_eq!(ended, ["a", "b"]);
        assert_eq!(split_lines("").count(), 0);
        let features = interval::features(
            "chr1\t100\t300\tgeneA\t0\t+\rchr1\t500\t800\tgeneB\t0\t-\r",
            &crate::Region::new("chr1", 0, 2_000).unwrap(),
            None,
        )
        .unwrap();
        assert_eq!(features.len(), 2);
    }

    #[test]
    fn a_space_separated_file_still_reads() {
        assert_eq!(columns("chr1 10 20"), vec!["chr1", "10", "20"]);
        assert_eq!(columns("chr1\t10\t20"), vec!["chr1", "10", "20"]);
    }

    #[test]
    fn a_tab_file_with_spaces_in_a_field_keeps_the_field_whole() {
        assert_eq!(
            columns("chr1\t10\t20\tsome name"),
            vec!["chr1", "10", "20", "some name"]
        );
    }
}
