//! Pairs of places and a value between them: linkage, contacts, epistasis.
//!
//! Three shapes, told apart by their first line.
//!
//! PLINK's `--r2` table, `CHR_A BP_A SNP_A CHR_B BP_B SNP_B R2`, its columns
//! found by those names, so `--r` and `D'` tables read too, and PLINK 2's
//! `.vcor`, `#CHROM_A POS_A ID_A CHROM_B POS_B ID_B UNPHASED_R2`, its header
//! behind a `#`. The positions are 1-based, as PLINK writes them.
//!
//! BEDPE, six columns of two stretches, `chrom1 start1 end1 chrom2 start2
//! end2`, 0-based and half-open as BED is, as `cooler dump --join` writes a
//! contact map and loop callers write their loops. The value is the first
//! number after the six, a count or a score, and a pair with none is drawn at
//! one.
//!
//! A table of your own, its columns found by what its header calls them:
//! two positions (`pos1` and `pos2`, `site_a` and `site_b`...), a value (`r2`,
//! `score`, `count`...) and, where there is one, a sequence. Positions there
//! count from one. Without a header, three columns are two positions and a
//! value.

use crate::region::Region;
use crate::track::pairs::Pair;

use super::{fields, lines, number, ReadError};

/// The names a column of first positions goes by.
const FIRST: &[&str] = &[
    "pos1",
    "pos_1",
    "pos_a",
    "posa",
    "position1",
    "site1",
    "site_1",
    "site_a",
    "bp_a",
    "i",
    "first",
    "start1",
];
/// The names a column of second positions goes by.
const SECOND: &[&str] = &[
    "pos2",
    "pos_2",
    "pos_b",
    "posb",
    "position2",
    "site2",
    "site_2",
    "site_b",
    "bp_b",
    "j",
    "second",
    "start2",
];
/// The names a column of values goes by.
const VALUE: &[&str] = &[
    "r2",
    "r^2",
    "r²",
    "unphased_r2",
    "phased_r2",
    "r",
    "unphased_r",
    "phased_r",
    "dp",
    "d'",
    "value",
    "score",
    "count",
    "weight",
    "strength",
    "mi",
    "correlation",
    "frequency",
    "contacts",
];
/// The names a column of sequences goes by.
const SEQUENCE: &[&str] = &[
    "chr_a",
    "chrom_a",
    "chrom",
    "chr",
    "chromosome",
    "seqname",
    "sequence",
    "chrom1",
];

/// The column whose header is one of `names`, compared without case.
fn column(header: &[&str], names: &[&str]) -> Option<usize> {
    header.iter().position(|field| {
        names
            .iter()
            .any(|name| field.trim().eq_ignore_ascii_case(name))
    })
}

/// Whether a column of values called `name` is a correlation, which runs
/// from nought to one whatever the data: r², r, D', as PLINK names them, and
/// `UNPHASED_R2`, `PHASED_R2` and their `R`, as PLINK 2 does.
#[must_use]
pub fn is_correlation(name: &str) -> bool {
    [
        "r2",
        "r^2",
        "r²",
        "unphased_r2",
        "phased_r2",
        "r",
        "unphased_r",
        "phased_r",
        "dp",
        "d'",
    ]
    .iter()
    .any(|known| name.trim().eq_ignore_ascii_case(known))
}

/// The header of a table that writes it behind a `#`, as PLINK 2's `.vcor`
/// does, `#CHROM_A POS_A ID_A CHROM_B POS_B ID_B UNPHASED_R2`, with the `#`
/// taken off, and the line it is on.
///
/// [`lines`] passes over a line starting with `#` as a comment, so the first
/// row of numbers was read as the header and refused as a position that is
/// not a number. A line behind a `#` is the header only where it is the first
/// line that is not a `##` and names two columns of positions; anywhere else
/// it stays a comment.
fn hashed_header(text: &str) -> Option<(usize, &str)> {
    let (line, head) = super::split_lines(text.strip_prefix('\u{feff}').unwrap_or(text))
        .enumerate()
        .map(|(index, line)| (index + 1, line))
        .find(|(_, line)| !line.trim().is_empty() && !line.starts_with("##"))?;
    let head = head.trim_start().strip_prefix('#')?;
    let names = fields(head.trim());
    (column(&names, FIRST).is_some() && column(&names, SECOND).is_some()).then_some((line, head))
}

/// The names PLINK gives the places of its pairs, as `(position, name)` with
/// the position 0-based, from the `SNP_A` and `SNP_B` columns beside `BP_A`
/// and `BP_B`. Empty for a table with no such columns, which names nothing.
///
/// A table of linkage with a lead, as `--ld-snp` writes one, names the lead
/// on every row, and a scan whose own table names no variant can still call
/// its lead by name.
#[must_use]
pub fn names(text: &str) -> Vec<(u64, String)> {
    let mut rows = lines(text);
    // A header behind a `#` is not among the rows, and any other is the
    // first of them.
    let Some((_, first)) = hashed_header(text).or_else(|| rows.next()) else {
        return Vec::new();
    };
    let head = fields(first.trim());
    let sides = [
        (
            column(&head, &["bp_a", "pos_a"]),
            column(&head, &["snp_a", "id_a"]),
        ),
        (
            column(&head, &["bp_b", "pos_b"]),
            column(&head, &["snp_b", "id_b"]),
        ),
    ];
    let mut out: std::collections::BTreeMap<u64, String> = std::collections::BTreeMap::new();
    for (_, row) in rows {
        let cells = fields(row.trim());
        for (at, name) in sides {
            let (Some(at), Some(name)) = (at, name) else {
                continue;
            };
            let position = cells
                .get(at)
                .and_then(|field| field.trim().parse::<u64>().ok());
            let (Some(position), Some(name)) = (position.filter(|p| *p > 0), cells.get(name))
            else {
                continue;
            };
            out.entry(position - 1)
                .or_insert_with(|| name.trim().to_string());
        }
    }
    out.into_iter().collect()
}

/// Whether the first column names the sequence each pair is on: BEDPE, and a
/// table whose header says so. One of positions alone names none.
pub(crate) fn names_a_sequence(text: &str) -> bool {
    let hashed = hashed_header(text);
    let Some((_, first)) = hashed.or_else(|| lines(text).next()) else {
        return false;
    };
    let head = fields(first.trim());
    let numeric = |field: &str| field.trim().parse::<f64>().is_ok();
    let bedpe = head.len() >= 6 && [1, 2, 4, 5].iter().all(|at| numeric(head[*at]));
    bedpe || column(&head, SEQUENCE) == Some(0)
}

/// Reads the pairs with both places on the region's sequence, and what the
/// header calls their values, where it names them.
///
/// A pair with one place on another sequence is left out, as is any pair on
/// another sequence: a contact map of a whole genome is handed over to draw
/// one chromosome. A value that is empty, `.`, `NA` or `nan` is a pair with no
/// answer, kept and not drawn.
///
/// # Errors
///
/// A header that names no two columns of positions, and the first row on the
/// region's sequence whose position is not a number or is nought, or whose
/// value is not a number and none of the spellings of nothing. In BEDPE, the
/// first row with fewer than six columns, and the first on the region's
/// sequence whose start or end is not a number.
pub fn pairs(text: &str, region: &Region) -> Result<(Vec<Pair>, Option<String>), ReadError> {
    found(text, region).map(|found| (found.pairs, found.measured))
}

/// The pairs [`pairs`] reads, and the ones in the window it leaves out.
pub(crate) struct Found {
    /// The pairs with both places on the region's sequence.
    pub(crate) pairs: Vec<Pair>,
    /// What the header calls their values.
    pub(crate) measured: Option<String>,
    /// How many pairs have one place in the window and the other on another
    /// sequence, which no axis of this one can show.
    pub(crate) elsewhere: usize,
    /// The other sequences those are on, each once, in the order met.
    pub(crate) joined: Vec<String>,
}

impl Found {
    /// Counts a pair one place of which, from `start` to `end`, 0-based and
    /// half-open, is on the region's sequence and the other on `other`. A
    /// place that is no number is one in no window, since the row is not one
    /// of the sequence's own, whose positions are checked.
    fn leave_out(&mut self, region: &Region, place: Option<(u64, u64)>, other: &str) {
        if !place.is_some_and(|(start, end)| start < region.end() && end > region.start()) {
            return;
        }
        self.elsewhere += 1;
        if !self.joined.iter().any(|known| known == other) {
            self.joined.push(other.to_string());
        }
    }
}

/// [`pairs`], with what it leaves out counted.
pub(crate) fn found(text: &str, region: &Region) -> Result<Found, ReadError> {
    let mut found = Found {
        pairs: Vec::new(),
        measured: None,
        elsewhere: 0,
        joined: Vec::new(),
    };
    let mut rows = lines(text).peekable();
    let hashed = hashed_header(text);
    let Some((first_line, first)) = hashed.or_else(|| rows.peek().copied()) else {
        return Ok(found);
    };
    let head = fields(first.trim());
    let numeric = |field: &str| field.trim().parse::<f64>().is_ok();
    let bedpe = head.len() >= 6
        && numeric(head[1])
        && numeric(head[2])
        && numeric(head[4])
        && numeric(head[5]);
    if bedpe {
        bedpe_pairs(rows, region, &mut found)?;
        return Ok(found);
    }
    let has_header = !head.iter().take(2).all(|field| numeric(field));
    let (at_first, at_second, at_value, at_sequence) = if has_header {
        // A header behind a `#` was passed over as a comment already.
        if hashed.is_none() {
            rows.next();
        }
        let (Some(a), Some(b)) = (column(&head, FIRST), column(&head, SECOND)) else {
            return Err(ReadError::at(
                first_line,
                format!(
                    "no two columns of positions: they are found by their header, as \
                     pos1 and pos2, BP_A and BP_B or site_a and site_b, and this header is {}",
                    head.join(" ")
                ),
            ));
        };
        let value = column(&head, VALUE);
        (a, b, value, column(&head, SEQUENCE))
    } else {
        (0, 1, Some(2), None)
    };
    // PLINK names the second place's sequence apart from the first's, and a
    // table with one column of sequences means both places by it.
    let at_second_sequence = has_header
        .then(|| column(&head, &["chr_b", "chrom_b", "chrom2"]))
        .flatten()
        .or(at_sequence);
    for (line, row) in rows {
        let cells = fields(row.trim());
        let field = |at: usize| cells.get(at).copied().unwrap_or_default().trim();
        let on_sequence = |at: Option<usize>| at.map_or(true, |at| field(at) == region.seq());
        let (first, second) = (on_sequence(at_sequence), on_sequence(at_second_sequence));
        if first != second {
            let (here, there) = if first {
                (at_first, at_second_sequence)
            } else {
                (at_second, at_sequence)
            };
            let base = field(here).parse::<u64>().ok().filter(|base| *base > 0);
            found.leave_out(
                region,
                base.map(|base| (base - 1, base)),
                there.map_or("", field),
            );
        }
        if !first || !second {
            continue;
        }
        let a: u64 = number(field(at_first), "the first position", line)?;
        let b: u64 = number(field(at_second), "the second position", line)?;
        if a == 0 || b == 0 {
            return Err(ReadError::at(
                line,
                "a position of 0: positions in this table count from 1",
            ));
        }
        let value = match at_value {
            Some(at) => value(field(at), line)?,
            None => 1.0,
        };
        found.pairs.push(Pair::new(a - 1, b - 1, value));
    }
    found.measured = at_value
        .filter(|_| has_header)
        .map(|at| head[at].trim().to_string());
    Ok(found)
}

/// Reads BEDPE rows: two stretches, 0-based and half-open, and a value.
fn bedpe_pairs<'a>(
    rows: impl Iterator<Item = (usize, &'a str)>,
    region: &Region,
    found: &mut Found,
) -> Result<(), ReadError> {
    for (line, row) in rows {
        let fields = fields(row.trim());
        if fields.len() < 6 {
            return Err(ReadError::at(
                line,
                format!(
                    "{} columns, and a BEDPE row is two stretches of three",
                    fields.len()
                ),
            ));
        }
        let (one, other) = (fields[0].trim(), fields[3].trim());
        if one != region.seq() || other != region.seq() {
            let place = |index: usize| {
                let edge = |index: usize| fields[index].trim().parse::<u64>().ok();
                edge(index).zip(edge(index + 1))
            };
            if one == region.seq() {
                found.leave_out(region, place(1), other);
            } else if other == region.seq() {
                found.leave_out(region, place(4), one);
            }
            continue;
        }
        let at = |index: usize, what: &str| number::<u64>(fields[index].trim(), what, line);
        let first = (at(1, "the first start")?, at(2, "the first end")?);
        let second = (at(4, "the second start")?, at(5, "the second end")?);
        let value = fields[6..]
            .iter()
            .find_map(|field| field.trim().parse::<f64>().ok())
            .unwrap_or(1.0);
        found.pairs.push(Pair::spans(first, second, value));
    }
    Ok(())
}

/// A value, where the spellings of nothing are a pair with no answer.
fn value(field: &str, line: usize) -> Result<f64, ReadError> {
    if field.is_empty()
        || field == "."
        || field.eq_ignore_ascii_case("na")
        || field.eq_ignore_ascii_case("nan")
    {
        return Ok(f64::NAN);
    }
    number(field, "the value", line)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn region(locus: &str) -> Region {
        Region::parse(locus).unwrap()
    }

    /// PLINK names both places of a pair, and a lead is named on every row.
    #[test]
    fn plink_names_the_places_of_its_pairs() {
        let ld = " CHR_A BP_A SNP_A CHR_B BP_B SNP_B R2\n\
                   1 754400 rs42 1 655400 rs7 0.05\n1 754400 rs42 1 657600 rs8 0.05\n";
        let named = names(ld);
        assert_eq!(
            named,
            vec![
                (655_399, "rs7".to_string()),
                (657_599, "rs8".to_string()),
                (754_399, "rs42".to_string())
            ]
        );
        assert!(names("pos1 pos2 score\n10 20 1\n").is_empty());
    }

    #[test]
    fn plink_writes_linkage_with_its_own_names_and_counts_from_one() {
        let ld =
            " CHR_A         BP_A        SNP_A  CHR_B         BP_B        SNP_B           R2 \n\
                  \x20    1         1001         rs1      1         1401         rs2     0.923 \n\
                  \x20    1         1001         rs1      2         1401         rs9     0.5 \n";
        let (read, named) = pairs(ld, &region("1:1-5,000")).unwrap();
        assert_eq!(read, vec![Pair::new(1000, 1400, 0.923)]);
        assert!(is_correlation(&named.unwrap()));
    }

    /// PLINK 2 writes its table of linkage with its header behind a `#`,
    /// which was passed over as a comment, so its first row was read as the
    /// header and refused as `the value is not a number: "rs1"`.
    #[test]
    fn plink_2_writes_its_linkage_with_a_header_behind_a_hash() {
        let vcor = "#CHROM_A\tPOS_A\tID_A\tCHROM_B\tPOS_B\tID_B\tUNPHASED_R2\n\
                    1\t100\trs1\t1\t200\trs2\t0.8\n\
                    1\t100\trs1\t1\t300\trs3\t0.3\n\
                    2\t100\trs9\t2\t300\trs8\t0.9\n";
        let (read, named) = pairs(vcor, &region("1:1-400")).unwrap();
        assert_eq!(read, vec![Pair::new(99, 199, 0.8), Pair::new(99, 299, 0.3)]);
        assert_eq!(named.as_deref(), Some("UNPHASED_R2"));
        assert!(is_correlation("UNPHASED_R2") && is_correlation("PHASED_R"));
        assert_eq!(
            names(vcor),
            [
                (99, "rs1".to_string()),
                (199, "rs2".to_string()),
                (299, "rs3".to_string())
            ]
        );
        // Above a table that names no positions, a line behind a `#` is a
        // comment still.
        let (read, _) = pairs(
            "# linkage\npos1\tpos2\tr2\n100\t200\t0.5\n",
            &region("1:1-400"),
        )
        .unwrap();
        assert_eq!(read, vec![Pair::new(99, 199, 0.5)]);
    }

    #[test]
    fn bedpe_is_two_stretches_as_bed_writes_them() {
        let contacts = "chr2\t0\t10000\tchr2\t20000\t30000\t57\n\
                        chr2\t0\t10000\tchr3\t0\t10000\t9\n\
                        chr2\t10000\t20000\tchr2\t10000\t20000\tloop\t12.5\n";
        let (read, _) = pairs(contacts, &region("chr2:1-40,000")).unwrap();
        assert_eq!(
            read,
            vec![
                Pair::spans((0, 10_000), (20_000, 30_000), 57.0),
                Pair::spans((10_000, 20_000), (10_000, 20_000), 12.5),
            ]
        );
    }

    #[test]
    fn a_table_of_your_own_is_read_by_its_header_or_as_three_columns() {
        let table = "site_a,site_b,score\n10,250,0.8\n10,40,NA\n";
        let (read, named) = pairs(table, &region("gene:1-300")).unwrap();
        assert_eq!(named.as_deref(), Some("score"));
        assert_eq!(read[0], Pair::new(9, 249, 0.8));
        assert!(read[1].value.is_nan(), "NA is no answer, not zero");
        let (bare, _) = pairs("10\t250\t0.8\n", &region("gene:1-300")).unwrap();
        assert_eq!(bare, vec![Pair::new(9, 249, 0.8)]);
        let error = pairs("left\tright\tscore\n1\t2\t3\n", &region("gene:1-300")).unwrap_err();
        assert!(error.reason.contains("pos1 and pos2"), "{}", error.reason);
    }
}
