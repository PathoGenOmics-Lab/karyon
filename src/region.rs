//! Genomic intervals and the coordinate convention used throughout the crate.
//!
//! A [`Region`] is a sequence name and a span, and it is the first thing a
//! figure is built from. Its one invariant is that the span is never empty:
//! both constructors refuse `end <= start`, because the [`Scale`](crate::Scale)
//! divides by the length and every track downstream is written as though there
//! is at least one position on screen.
//!
//! # Where the 1-based dialect stops
//!
//! At the constructor, in both directions, and nowhere after it. Everything
//! downstream is 0-based and half-open, the ruler included: the axis track does
//! not do the arithmetic for its tick labels, it asks
//! [`Region::display_start`] and [`Region::display_end`]. Keeping both halves
//! of the conversion in one file is what makes the off-by-one answerable rather
//! than a matter of opinion, and the test at the foot of it holds the two
//! together: the locus a figure prints in its corner parses back to the region
//! it came from.
//!
//! # The sequence name is never looked up
//!
//! Nothing resolves it and nothing compares it against a FASTA or a BAM. It is
//! printed in the corner of the figure, and that is the whole of its job, which
//! is what lets a region stand for any axis a track can be laid along:
//! `alignment:1-320` counts columns of an alignment, a raw current trace is
//! counted in samples, and [`Genome::region`](crate::Genome::region) hands back
//! one region called `genome` covering an assembly laid end to end. A region is
//! a coordinate system with a label on it, and the label is for the reader.

use std::fmt;

use crate::error::Error;

/// A genomic interval on one sequence.
///
/// # Coordinates
///
/// Internally a region is **0-based, half-open**, the BED convention: the first
/// base of a sequence is `0`, and `end` is one past the last included base. This
/// is the convention every constructor and accessor of this crate uses, unless
/// its documentation says otherwise.
///
/// Two places speak the other dialect, because that is what a user reads on
/// screen: [`Region::parse`] accepts the **1-based inclusive** locus strings
/// that samtools, IGV and the GFF/VCF formats use, and [`Display`](fmt::Display)
/// prints them back in that same form. So `Region::parse("chr1:101-200")`
/// yields `start = 100`, `end = 200`, a 100 bp region, and prints again as
/// `chr1:101-200`.
///
/// ```
/// use karyon::Region;
///
/// let region = Region::parse("NC_000962.3:761,100-761,200").unwrap();
/// assert_eq!(region.start(), 761_099); // 0-based
/// assert_eq!(region.end(), 761_200); // exclusive
/// assert_eq!(region.len(), 101);
/// assert_eq!(region.to_string(), "NC_000962.3:761100-761200");
/// ```
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct Region {
    seq: String,
    start: u64,
    end: u64,
}

impl Region {
    /// Builds a region from 0-based half-open coordinates.
    ///
    /// # Errors
    ///
    /// Returns [`Error::EmptyRegion`] when `end <= start`. A figure needs at
    /// least one base to draw.
    pub fn new(seq: impl Into<String>, start: u64, end: u64) -> Result<Self, Error> {
        if end <= start {
            return Err(Error::EmptyRegion { start, end });
        }
        Ok(Region {
            seq: seq.into(),
            start,
            end,
        })
    }

    /// The first `length` positions of `seq`, or the first one alone where
    /// `length` is nought, so never empty and with no `Result` to unwrap.
    ///
    /// For the axes the crate lays out itself: a genome laid end to end, the
    /// columns of an alignment, the bases around a ring, a key's one-base
    /// window. Each was [`Region::new`] from nought to at least one with an
    /// `expect` on it, which could not fire and still made every public
    /// function around it one that may panic.
    pub(crate) fn of_length(seq: impl Into<String>, length: u64) -> Region {
        Region {
            seq: seq.into(),
            start: 0,
            end: length.max(1),
        }
    }

    /// Parses a `seq:start-end` locus string in the 1-based inclusive
    /// convention used by samtools and IGV.
    ///
    /// Thousands separators (`,` and `_`) are accepted and ignored, and so are
    /// thousands, millions and billions of bases written with a letter, as
    /// samtools reads them: `chr1:761k-763k` is `chr1:761,000-763,000`, and
    /// `chr1:1.5M-2M` is `chr1:1,500,000-2,000,000`. The sequence name may
    /// itself contain colons: the split happens at the last colon.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidLocus`] when the string has no colon, no dash in
    /// the coordinate part, non-numeric coordinates, a start below 1, or an end
    /// before the start.
    pub fn parse(locus: &str) -> Result<Self, Error> {
        let invalid = |reason: &'static str| Error::InvalidLocus {
            input: locus.to_string(),
            reason,
        };

        let (seq, span) = locus
            .rsplit_once(':')
            .ok_or_else(|| invalid("expected seq:start-end"))?;
        if seq.is_empty() {
            return Err(invalid("sequence name is empty"));
        }
        // `100..200` is how a GenBank record and several browsers write a span.
        let (start, end) = span
            .split_once("..")
            .or_else(|| span.split_once('-'))
            .ok_or_else(|| invalid("expected start-end after the colon"))?;

        let number = |raw: &str| -> Result<u64, Error> {
            if raw
                .chars()
                .all(|c| matches!(c, ',' | '_') || c.is_whitespace())
            {
                return Err(invalid("missing coordinate"));
            }
            position(raw).ok_or_else(|| invalid("coordinates must be non-negative integers"))
        };

        let start = number(start)?;
        let end = number(end)?;
        if start == 0 {
            return Err(invalid("1-based coordinates start at 1, not 0"));
        }
        if end < start {
            return Err(invalid("end is before start"));
        }
        // 1-based inclusive to 0-based half-open.
        Region::new(seq, start - 1, end)
    }

    /// Name of the sequence this region sits on.
    pub fn seq(&self) -> &str {
        &self.seq
    }

    /// First base of the region, 0-based.
    pub fn start(&self) -> u64 {
        self.start
    }

    /// One past the last base of the region.
    pub fn end(&self) -> u64 {
        self.end
    }

    /// Length of the region in bases. Always at least 1.
    pub fn len(&self) -> u64 {
        self.end - self.start
    }

    /// Always `false`: a region cannot be constructed empty.
    ///
    /// Present only because clippy asks for it next to [`Region::len`].
    pub fn is_empty(&self) -> bool {
        false
    }

    /// Whether a 0-based position falls inside the region.
    pub fn contains(&self, pos: u64) -> bool {
        pos >= self.start && pos < self.end
    }

    /// First base of the region as it is shown to users, 1-based.
    pub fn display_start(&self) -> u64 {
        self.start.saturating_add(1)
    }

    /// Last base of the region as it is shown to users, 1-based inclusive.
    pub fn display_end(&self) -> u64 {
        self.end
    }
}

impl fmt::Display for Region {
    /// Prints the 1-based inclusive locus string, the form [`Region::parse`]
    /// reads back.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{}:{}-{}",
            self.seq,
            self.display_start(),
            self.display_end()
        )
    }
}

/// A position as a reader writes one: digits, with `,` and `_` between the
/// thousands or not, and `k`, `M` or `G`, in either case and with `b` after it
/// or not, for as many thousands, millions or billions. `None` for anything
/// else, a part of a base among it.
///
/// Worked out in whole numbers: a decimal fraction such as `16.3M` is not one a
/// float holds, and the base it names would hang on how it was rounded.
pub(crate) fn position(raw: &str) -> Option<u64> {
    let cleaned: String = raw
        .chars()
        .filter(|c| !matches!(c, ',' | '_') && !c.is_whitespace())
        .collect();
    let digits = |text: &str| text.bytes().all(|byte| byte.is_ascii_digit());
    let lower = cleaned.to_ascii_lowercase();
    let short = lower.strip_suffix('b').unwrap_or(&lower);
    let places = match short.bytes().last()? {
        b'k' => 3,
        b'm' => 6,
        b'g' => 9,
        _ => return digits(&cleaned).then(|| cleaned.parse().ok()).flatten(),
    };
    let written = &short[..short.len() - 1];
    let (whole, part) = written.split_once('.').unwrap_or((written, ""));
    let part = part.trim_end_matches('0');
    if whole.is_empty() || !digits(whole) || !digits(part) || part.len() > places {
        return None;
    }
    // Moving the point is writing the digits after it and then the noughts.
    format!("{whole}{part:0<places$}").parse().ok()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn new_rejects_empty_and_inverted_regions() {
        assert_eq!(
            Region::new("chr1", 100, 100),
            Err(Error::EmptyRegion {
                start: 100,
                end: 100
            })
        );
        assert!(Region::new("chr1", 100, 99).is_err());
        assert!(Region::new("chr1", 100, 101).is_ok());
    }

    #[test]
    fn parse_converts_from_one_based_inclusive() {
        let r = Region::parse("chr1:1-10").unwrap();
        assert_eq!(r.start(), 0);
        assert_eq!(r.end(), 10);
        assert_eq!(r.len(), 10);
    }

    #[test]
    fn parse_accepts_thousands_separators() {
        let a = Region::parse("chr1:1,000-2,000").unwrap();
        let b = Region::parse("chr1:1_000-2_000").unwrap();
        assert_eq!(a, b);
        assert_eq!(a.start(), 999);
        assert_eq!(a.end(), 2000);
    }

    #[test]
    fn parse_reads_thousands_and_millions_written_with_a_letter() {
        for (written, start, end) in [
            ("chr1:761k-763k", 760_999, 763_000),
            ("chr1:1.5M-2M", 1_499_999, 2_000_000),
            ("chr1:16.3mb-16.31Mb", 16_299_999, 16_310_000),
            ("chr1:1-0.25K", 0, 250),
            ("chr1:1,000k-1G", 999_999, 1_000_000_000),
            ("chr1:7.50k-7600", 7_499, 7_600),
        ] {
            let region = Region::parse(written).unwrap();
            assert_eq!((region.start(), region.end()), (start, end), "{written}");
        }
        // Part of a base, a point with no letter, a letter with no number, and
        // more bases than there are numbers for.
        for wrong in [
            "chr1:1.0005k-2k",
            "chr1:1.5-20",
            "chr1:k-2k",
            "chr1:.5k-2k",
            "chr1:1.5.2k-2k",
            "chr1:1kk-2k",
            "chr1:1b-20b",
            "chr1:1k-99999999999999G",
            "chr1:2k-1k",
            "chr1:+1k-2k",
        ] {
            assert!(Region::parse(wrong).is_err(), "{wrong}");
        }
    }

    #[test]
    fn parse_reads_a_span_written_with_two_points() {
        for written in ["chr1:1,000..2,000", "chr1:1k..2k", "chr1:1000 .. 2000"] {
            let region = Region::parse(written).unwrap();
            assert_eq!(
                region,
                Region::parse("chr1:1000-2000").unwrap(),
                "{written}"
            );
        }
        for wrong in ["chr1:..20", "chr1:10..", "chr1:1..2..3", "chr1:1...20"] {
            assert!(Region::parse(wrong).is_err(), "{wrong}");
        }
    }

    #[test]
    fn parse_splits_at_the_last_colon() {
        let r = Region::parse("gi|123|ref|NC_1.1:5-8").unwrap();
        assert_eq!(r.seq(), "gi|123|ref|NC_1.1");
        assert_eq!(r.start(), 4);
    }

    #[test]
    fn parse_rejects_malformed_input() {
        for bad in [
            "chr1",
            "chr1:100",
            ":100-200",
            "chr1:0-200",
            "chr1:200-100",
            "chr1:a-b",
            "chr1:-200",
        ] {
            assert!(Region::parse(bad).is_err(), "{bad} should not parse");
        }
    }

    #[test]
    fn display_round_trips_through_parse() {
        let r = Region::parse("NC_000962.3:761100-761200").unwrap();
        assert_eq!(Region::parse(&r.to_string()).unwrap(), r);
    }

    #[test]
    fn contains_respects_the_half_open_end() {
        let r = Region::new("chr1", 10, 20).unwrap();
        assert!(r.contains(10));
        assert!(r.contains(19));
        assert!(!r.contains(20));
        assert!(!r.contains(9));
    }
}
