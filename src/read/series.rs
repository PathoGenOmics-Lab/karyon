//! Tables whose rows are not places on a sequence: counts over time, an
//! estimate over time, a test at each site of a gene, and the current of a
//! nanopore read.
//!
//! Each is its own axis. A week, a codon or a sample is a whole unit counted
//! from one, and a figure of one of these is drawn over the units the file
//! holds rather than over a region of a genome. Every reader here gives each
//! row the coordinate one less than the number it is written as, so the ruler,
//! which numbers from one, prints the number the file wrote. A time with a
//! fraction, as a skyline in decimal years has, is the one exception: such a
//! table is a continuous time from nought, read to a thousandth of its unit.
//!
//! # Read by their headers
//!
//! The tools that write these tables do not agree on a column order, and most
//! of them agree on names, so each column is found by what its header calls
//! it, without regard to case: `week` or `time`, `lineage` or `mutation`,
//! `mean` or `estimate`, `alpha` and `beta` as HyPhy writes the rates. Tabs,
//! commas and runs of spaces all separate columns, since R writes commas and
//! most command lines tabs.

use crate::read::{fields, lines, ReadError};
use crate::track::phylodynamics::PhylodynamicPoint;
use crate::track::selection::SelectionSite;
use crate::track::squiggle::Move;
use crate::track::surveillance::SurveillanceObservation;

/// The names a column of times goes by.
const TIME: &[&str] = &[
    "time",
    "week",
    "day",
    "month",
    "year",
    "date",
    "t",
    "t_end",
    "passage",
    "generation",
];

/// The column whose header is one of `names`, compared without case.
fn column(header: &[&str], names: &[&str]) -> Option<usize> {
    header
        .iter()
        .position(|field| names.iter().any(|name| field.eq_ignore_ascii_case(name)))
}

/// A column the table has to have, or the error naming what it could be
/// called and what the header does call its columns.
fn needed(line: usize, header: &[&str], what: &str, names: &[&str]) -> Result<usize, ReadError> {
    column(header, names).ok_or_else(|| {
        ReadError::at(
            line,
            format!(
                "no column of {what}: it is found by its header, as {}, and this header is {}",
                names
                    .iter()
                    .take(4)
                    .map(|name| format!("`{name}`"))
                    .collect::<Vec<_>>()
                    .join(", "),
                header.join(" ")
            ),
        )
    })
}

/// The decimals a time with a fraction of its unit is read to: a thousandth.
///
/// A table of whole weeks or years is read as whole units counted from one,
/// and a table whose times have fractions, as a skyline in decimal years does,
/// is read as a continuous time to a thousandth of its unit.
pub const DECIMALS: u32 = 3;

/// Whether any time in a table of counts or of estimates has a fraction, so
/// the table is read to [`DECIMALS`] rather than in whole units.
///
/// A table whose header names no time, or whose times do not read as numbers,
/// has none; reading it says what is wrong with it.
#[must_use]
pub fn fractional_times(text: &str) -> bool {
    let mut rows = lines(text);
    let Some((_, head)) = rows.next() else {
        return false;
    };
    let Some(at) = column(&fields(head), TIME) else {
        return false;
    };
    rows.any(|(_, row)| {
        fields(row)
            .get(at)
            .and_then(|field| field.parse::<f64>().ok())
            .is_some_and(|time| time.is_finite() && time.fract() != 0.0)
    })
}

/// A time, as the coordinate it is drawn at.
///
/// With no `decimals`, a whole unit counted from one: week 1 is coordinate 0,
/// which the ruler prints as 1, and a fraction of a unit is refused. With
/// decimals, a continuous time from nought, at a thousandth of its unit: year
/// 2015.25 is coordinate 2,015,250, which a ruler told the same decimals
/// prints as 2015.25.
fn time(value: &str, line: usize, decimals: u32) -> Result<u64, ReadError> {
    let number = value
        .parse::<f64>()
        .ok()
        .filter(|number| number.is_finite());
    match number {
        Some(number) if number < 0.0 => Err(ReadError::at(
            line,
            format!("a time of {value}: times run forward, from nought or from a start"),
        )),
        Some(number) if decimals > 0 => Ok((number * 10f64.powi(decimals as i32)).round() as u64),
        Some(number) if number.fract() != 0.0 => Err(ReadError::at(
            line,
            format!("a time of {value}, a fraction of a unit, in a table read in whole units"),
        )),
        // A whole number under one, the fractions being refused above: nought.
        Some(number) if number < 1.0 => Err(ReadError::at(
            line,
            "a time of 0: whole units are counted from 1, as week 1, day 1 or a year",
        )),
        Some(number) => Ok(number as u64 - 1),
        // A date is the usual time that is not a number, and says so by
        // its separators.
        None if value.contains(['-', '/']) => Err(ReadError::at(
            line,
            format!(
                "a time of {value:?}: times are numbers, as week 12, day 340 or year \
                 2015.25; count dates from a start, as days or weeks since the first sample"
            ),
        )),
        None => Err(ReadError::at(
            line,
            format!("a time of {value:?}, which is not a number"),
        )),
    }
}

/// A number in a column that has to hold one.
fn value(field: &str, what: &str, line: usize) -> Result<f64, ReadError> {
    field
        .parse::<f64>()
        .ok()
        .filter(|number| number.is_finite())
        .ok_or_else(|| ReadError::at(line, format!("{what} is not a number: {field:?}")))
}

/// A number in a column that may be empty or `NA`.
fn optional(field: Option<&str>, what: &str, line: usize) -> Result<Option<f64>, ReadError> {
    match field {
        None => Ok(None),
        Some(field) if field.is_empty() || field.eq_ignore_ascii_case("na") => Ok(None),
        Some(field) => value(field, what, line).map(Some),
    }
}

/// How many of each group were seen at each time, out of how many: the
/// lineages of a surveillance programme, or the reads carrying each mutation
/// in each sample of an evolving population.
///
/// The columns are a time (`week`, `day`, `time`...), a group (`lineage`,
/// `mutation`, `variant`...), a count (`count`, `n`, `alt`...) and the total
/// it is out of (`total`, `depth`...). Returns the rows and the name the time
/// column goes by, which is what the ruler under them counts.
///
/// `decimals` is nought for whole units counted from one, or [`DECIMALS`] for
/// a table [`fractional_times`] finds fractions in, which is then read as a
/// continuous time from nought.
///
/// # Errors
///
/// An empty table, a header with no column of times, groups, counts or totals,
/// and a header with no row under it. And the first row whose count or total is
/// not a whole number of nought or more, whose count is above its total, or
/// whose time is not a number, is below nought, or, where `decimals` is nought,
/// is a fraction or nought.
pub fn counts(
    text: &str,
    decimals: u32,
) -> Result<(Vec<SurveillanceObservation>, String), ReadError> {
    let mut rows = lines(text);
    let (line, head) = rows
        .next()
        .ok_or_else(|| ReadError::whole("an empty table: a header and a row per count"))?;
    let header = fields(head);
    let at = needed(line, &header, "times", TIME)?;
    let group = needed(
        line,
        &header,
        "groups",
        &[
            "lineage", "mutation", "variant", "group", "clade", "genotype", "allele", "name",
        ],
    )?;
    let count = needed(
        line,
        &header,
        "counts",
        &[
            "count", "n", "alt", "observed", "reads", "cases", "carriers",
        ],
    )?;
    let total = needed(
        line,
        &header,
        "totals",
        &[
            "total",
            "depth",
            "denominator",
            "sequenced",
            "samples",
            "all",
        ],
    )?;
    let unit = header[at].to_ascii_lowercase();
    let mut out = Vec::new();
    for (line, row) in rows {
        let row = fields(row);
        let field = |index: usize| row.get(index).copied().unwrap_or_default();
        let seen = value(field(count), "the count", line)?;
        let of = value(field(total), "the total", line)?;
        if seen < 0.0 || of < 0.0 || seen.fract() != 0.0 || of.fract() != 0.0 {
            return Err(ReadError::at(
                line,
                format!("a count and a total are whole numbers of nought or more: {seen} of {of}"),
            ));
        }
        if seen > of {
            return Err(ReadError::at(
                line,
                format!("a count of {seen} out of a total of {of}"),
            ));
        }
        out.push(SurveillanceObservation::new(
            time(field(at), line, decimals)?,
            field(group),
            seen as u64,
            of as u64,
        ));
    }
    if out.is_empty() {
        return Err(ReadError::whole("a header and no row under it"));
    }
    Ok((out, unit))
}

/// The columns of a table of estimates: its time, its estimate, and the two
/// ends of its interval where it has them.
struct EstimateColumns {
    time: usize,
    estimate: usize,
    lower: Option<usize>,
    upper: Option<usize>,
}

impl EstimateColumns {
    /// Finds them in `header`, or names the one a table has to have and
    /// does not.
    fn of(line: usize, header: &[&str]) -> Result<EstimateColumns, ReadError> {
        Ok(EstimateColumns {
            time: needed(line, header, "times", TIME)?,
            estimate: needed(
                line,
                header,
                "estimates",
                &[
                    "estimate",
                    "mean",
                    "median",
                    "value",
                    "ne",
                    "r",
                    "rt",
                    "re",
                    "mean(r)",
                    "median(r)",
                ],
            )?,
            lower: column(
                header,
                &[
                    "lower",
                    "lower95",
                    "hpd_lower",
                    "lower_hpd",
                    "low",
                    "quantile.0.025(r)",
                    "quantile 0.025(r)",
                    "q2.5",
                ],
            ),
            upper: column(
                header,
                &[
                    "upper",
                    "upper95",
                    "hpd_upper",
                    "upper_hpd",
                    "high",
                    "quantile.0.975(r)",
                    "quantile 0.975(r)",
                    "q97.5",
                ],
            ),
        })
    }
}

/// An estimate at each time with the interval around it, as a skyline, an
/// effective population size or a reproductive number is written.
///
/// The columns are a time, an estimate (`estimate`, `mean`, `median`, or the
/// quantity itself, `Ne`, `R`, `Rt`, `Re`...) and, where the file has them,
/// the two ends of its interval (`lower` and `upper`, or the quantiles
/// EpiEstim writes). Returns the points and the name of the time column.
/// `decimals` is as for [`counts`]. [`estimate_names`] says what the columns
/// hold.
///
/// # Errors
///
/// An empty table, a header with no column of times or of estimates, and a
/// header with no row under it. And the first row whose time does not read, as
/// [`counts`] reads one, or whose estimate, or either end of its interval, is
/// not a number.
pub fn estimates(text: &str, decimals: u32) -> Result<(Vec<PhylodynamicPoint>, String), ReadError> {
    let mut rows = lines(text);
    let (line, head) = rows
        .next()
        .ok_or_else(|| ReadError::whole("an empty table: a header and a row per time"))?;
    let header = fields(head);
    let EstimateColumns {
        time: at,
        estimate,
        lower,
        upper,
    } = EstimateColumns::of(line, &header)?;
    let unit = header[at].to_ascii_lowercase();
    let mut out = Vec::new();
    for (line, row) in rows {
        let row = fields(row);
        let field = |index: usize| row.get(index).copied().unwrap_or_default();
        let mut point = PhylodynamicPoint::new(
            time(field(at), line, decimals)?,
            value(field(estimate), "the estimate", line)?,
        );
        let low = optional(lower.map(field), "the lower end", line)?;
        let high = optional(upper.map(field), "the upper end", line)?;
        if let (Some(low), Some(high)) = (low, high) {
            point = point.interval(low, high);
        }
        out.push(point);
    }
    if out.is_empty() {
        return Err(ReadError::whole("a header and no row under it"));
    }
    Ok((out, unit))
}

/// What a table of estimates says its columns hold, as its header names
/// them, for a figure to say what it draws.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct EstimateNames {
    /// What is estimated, where the header names it: `R` under EpiEstim's
    /// `Mean(R)`, `Ne` under a column called `Ne`. Otherwise the estimate's
    /// header as written, `mean`, since a table of a mean and its interval
    /// does not say a mean of what, and any name put there would be a guess.
    pub quantity: String,
    /// What the line is: the statistic the header names, `mean` or `median`,
    /// or `estimate` where it names the quantity alone.
    pub estimate: String,
    /// What the interval is, where the table has one: `95% HPD` where its
    /// columns say so, `2.5% to 97.5%` for the quantiles EpiEstim writes,
    /// `95% interval` for `lower95` and `upper95`, and otherwise the two
    /// columns' names, `lower to upper`.
    pub interval: Option<String>,
}

/// What the columns [`estimates`] reads hold, by their header.
///
/// # Errors
///
/// What [`estimates`] refuses in a header: no column of times or of
/// estimates.
///
/// ```
/// use karyon::read::series::estimate_names;
///
/// let epiestim = "t_start\tt_end\tMean(R)\tStd(R)\tQuantile.0.025(R)\tQuantile.0.975(R)\n";
/// let named = estimate_names(epiestim)?;
/// assert_eq!(named.quantity, "R");
/// assert_eq!(named.estimate, "mean");
/// assert_eq!(named.interval.as_deref(), Some("2.5% to 97.5%"));
/// # Ok::<(), karyon::read::ReadError>(())
/// ```
pub fn estimate_names(text: &str) -> Result<EstimateNames, ReadError> {
    let (line, head) = lines(text)
        .next()
        .ok_or_else(|| ReadError::whole("an empty table: a header and a row per time"))?;
    let header = fields(head);
    let columns = EstimateColumns::of(line, &header)?;
    let written = header[columns.estimate].trim();
    let statistics = ["estimate", "mean", "median", "value"];
    // EpiEstim's `Mean(R)` is a statistic of a quantity.
    let (quantity, estimate) = match written
        .strip_suffix(')')
        .and_then(|inner| inner.split_once('('))
    {
        Some((statistic, quantity)) if !quantity.trim().is_empty() => (
            quantity.trim().to_string(),
            statistic.trim().to_ascii_lowercase(),
        ),
        _ if statistics
            .iter()
            .any(|word| written.eq_ignore_ascii_case(word)) =>
        {
            (written.to_string(), written.to_ascii_lowercase())
        }
        _ => (written.to_string(), "estimate".to_string()),
    };
    let interval = columns
        .lower
        .zip(columns.upper)
        .map(|(lower, upper)| interval_named(header[lower].trim(), header[upper].trim()));
    Ok(EstimateNames {
        quantity,
        estimate,
        interval,
    })
}

/// What an interval between the columns `lower` and `upper` is, as their
/// names say it.
fn interval_named(lower: &str, upper: &str) -> String {
    let both = format!("{lower} {upper}").to_ascii_lowercase();
    if both.contains("hpd") {
        return if both.contains("95") {
            "95% HPD"
        } else {
            "HPD"
        }
        .to_string();
    }
    if (both.contains("0.025") && both.contains("0.975"))
        || (both.contains("q2.5") && both.contains("q97.5"))
    {
        return "2.5% to 97.5%".to_string();
    }
    if both.contains("95") {
        return "95% interval".to_string();
    }
    format!("{lower} to {upper}")
}

/// A test of selection at each site of a gene, as HyPhy's FEL and MEME, a
/// PAML site model or a table of your own write it.
///
/// A site column (`site`, `codon`...) where there is one, else the rows in
/// order from site 1. The rates as `alpha` and `beta` (or `dS` and `dN`), or
/// their ratio as `omega`; the evidence as a `p-value` or a `posterior`; and
/// MEME's `beta-`, `beta+` and `p+` where they are there. MEME's own table
/// writes no `beta`, only its two classes, and is read from `alpha` and them:
/// each site keeps `alpha` as its [`synonymous_rate`] and has no ratio of its
/// own, since the model gives none.
///
/// [`synonymous_rate`]: SelectionSite::synonymous_rate
///
/// # Errors
///
/// An empty table, a header that names no rates, as `alpha` and `beta`, `dS`
/// and `dN`, `omega`, or `alpha` with MEME's `beta-`, `beta+` and `p+`, and a
/// header with no row under it. And the first row whose site is not a whole
/// number from one, or whose rates, p-value, posterior or MEME columns hold
/// something that is not a number.
pub fn selection(text: &str) -> Result<Vec<SelectionSite>, ReadError> {
    let mut rows = lines(text);
    let (line, head) = rows
        .next()
        .ok_or_else(|| ReadError::whole("an empty table: a header and a row per site"))?;
    let header = fields(head);
    let site = column(&header, &["site", "codon", "pos", "position"]);
    let synonymous = column(&header, &["alpha", "ds", "syn", "synonymous"]);
    let nonsynonymous = column(&header, &["beta", "dn", "nonsyn", "nonsynonymous"]);
    let omega = column(&header, &["omega", "dn/ds", "w"]);
    let p_value = column(&header, &["p-value", "pvalue", "p", "p value"]);
    let posterior = column(
        &header,
        &[
            "posterior",
            "prob",
            "pr(w>1)",
            "posterior probability",
            "beb",
        ],
    );
    let (minus, plus, weight) = (
        column(&header, &["beta-"]),
        column(&header, &["beta+"]),
        column(&header, &["p+"]),
    );
    // MEME writes `alpha` and its two classes, and no `beta`.
    let episodic = minus.is_some() && plus.is_some() && weight.is_some();
    if (synonymous.is_none() || nonsynonymous.is_none())
        && omega.is_none()
        && !(synonymous.is_some() && episodic)
    {
        return Err(ReadError::at(
            line,
            format!(
                "no rates: a site is read as `alpha` and `beta`, `dS` and `dN`, their ratio \
                 `omega`, or `alpha` with MEME's `beta-`, `beta+` and `p+`, and this header \
                 is {}",
                header.join(" ")
            ),
        ));
    }
    let mut out = Vec::new();
    for (index, (line, row)) in rows.enumerate() {
        let row = fields(row);
        let field = |at: usize| row.get(at).copied();
        let number = match site {
            Some(at) => field(at)
                .unwrap_or_default()
                .parse::<u64>()
                .ok()
                .filter(|site| *site > 0)
                .ok_or_else(|| {
                    ReadError::at(
                        line,
                        "a site is a whole number from 1, as HyPhy counts them",
                    )
                })?,
            None => index as u64 + 1,
        };
        let mut tested = SelectionSite::new(number - 1);
        match (synonymous, nonsynonymous) {
            (Some(s), Some(n)) => {
                let s = optional(field(s), "the synonymous rate", line)?;
                let n = optional(field(n), "the nonsynonymous rate", line)?;
                if let (Some(s), Some(n)) = (s, n) {
                    tested = tested.rates(s, n);
                }
            }
            (Some(s), None) if omega.is_none() => {
                if let Some(s) = optional(field(s), "the synonymous rate", line)? {
                    tested = tested.synonymous_rate(s);
                }
            }
            _ => {
                if let Some(omega) = optional(omega.and_then(field), "omega", line)? {
                    tested = tested.rates(1.0, omega);
                }
            }
        }
        if let Some(p) = optional(p_value.and_then(field), "the p-value", line)? {
            tested = tested.p_value(p);
        }
        if let Some(p) = optional(posterior.and_then(field), "the posterior", line)? {
            tested = tested.posterior(p);
        }
        if let (Some(minus), Some(plus), Some(weight)) = (
            optional(minus.and_then(field), "beta-", line)?,
            optional(plus.and_then(field), "beta+", line)?,
            optional(weight.and_then(field), "p+", line)?,
        ) {
            tested = tested.episodic_rates(minus, plus, weight);
        }
        out.push(tested);
    }
    if out.is_empty() {
        return Err(ReadError::whole("a header and no row under it"));
    }
    Ok(out)
}

/// The current of one nanopore read, as [`squiggle`] reads it.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct Signal {
    /// The samples, in picoamperes, in the order they were measured.
    pub samples: Vec<f64>,
    /// The read they belong to, or `signal` for a column of numbers.
    pub read: String,
    /// How many reads the file holds, this one among them.
    pub reads: usize,
    /// Whether the read has a name of its own, as a SLOW5 read has, rather
    /// than being a column of plain numbers called `signal`.
    pub named: bool,
}

/// The current of one nanopore read, in picoamperes, and what it is called.
///
/// A SLOW5 file as `slow5tools view` writes it, its raw signal put into
/// picoamperes with the read's own digitisation, offset and range; the read
/// named `read`, or the first. Or plain numbers, one sample after another,
/// which are taken as picoamperes already.
///
/// # Errors
///
/// A column of plain numbers with a sample that is not a number, or with no
/// sample at all. A SLOW5 file with no `#read_id` header, no `read_id` or
/// `raw_signal` column, a raw sample that is not a number, no read in it, or no
/// read called `read`.
pub fn squiggle(text: &str, read: Option<&str>) -> Result<Signal, ReadError> {
    // This reader splits its own lines rather than going through `lines`,
    // which drops a byte order mark, so it drops one too. Left on, the mark
    // made `#slow5_version` a row, and the file "a raw sample is not a
    // number" on line 1.
    let text = text.strip_prefix('\u{feff}').unwrap_or(text);
    let slow5 = super::split_lines(text)
        .any(|line| line.starts_with("#read_id") || line.starts_with("#slow5_version"));
    if !slow5 {
        let mut signal = Vec::new();
        for (line, row) in lines(text) {
            for field in fields(row) {
                if !field.is_empty() {
                    signal.push(value(field, "a sample of the signal", line)?);
                }
            }
        }
        if signal.is_empty() {
            return Err(ReadError::whole(
                "no samples: a number per sample of the signal",
            ));
        }
        return Ok(Signal {
            samples: signal,
            read: "signal".to_string(),
            reads: 1,
            named: false,
        });
    }
    let header_line = super::split_lines(text)
        .find(|line| line.starts_with("#read_id"))
        .ok_or_else(|| ReadError::whole("a SLOW5 file with no #read_id header"))?;
    let header: Vec<&str> = header_line.trim_start_matches('#').split('\t').collect();
    let at = |name: &str| header.iter().position(|field| *field == name);
    let (Some(id), Some(raw)) = (at("read_id"), at("raw_signal")) else {
        return Err(ReadError::whole(
            "a SLOW5 header with no read_id or no raw_signal column",
        ));
    };
    let (digitisation, offset, range) = (at("digitisation"), at("offset"), at("range"));
    let rows = || {
        super::split_lines(text).enumerate().filter(|(_, line)| {
            !line.starts_with('#') && !line.starts_with('@') && !line.trim().is_empty()
        })
    };
    let name_of = |line: &str| line.split('\t').nth(id).unwrap_or_default().to_string();
    let reads = rows().count();
    for (index, line) in rows() {
        let row: Vec<&str> = line.split('\t').collect();
        let name = row.get(id).copied().unwrap_or_default();
        if read.is_some_and(|wanted| wanted != name) {
            continue;
        }
        let number = |at: Option<usize>, fallback: f64| {
            at.and_then(|at| row.get(at))
                .and_then(|field| field.parse::<f64>().ok())
                .unwrap_or(fallback)
        };
        let (scale, shift) = match (digitisation, range) {
            (Some(_), Some(_)) => {
                let steps = number(digitisation, 1.0);
                (number(range, steps) / steps, number(offset, 0.0))
            }
            _ => (1.0, 0.0),
        };
        let mut signal = Vec::new();
        for sample in row.get(raw).copied().unwrap_or_default().split(',') {
            let raw: f64 = sample.trim().parse().map_err(|_| {
                ReadError::at(
                    index + 1,
                    format!("a raw sample is not a number: {sample:?}"),
                )
            })?;
            signal.push((raw + shift) * scale);
        }
        return Ok(Signal {
            samples: signal,
            read: name.to_string(),
            reads,
            named: true,
        });
    }
    Err(ReadError::whole(match read {
        Some(wanted) => {
            let names: Vec<String> = rows().take(3).map(|(_, line)| name_of(line)).collect();
            let more = if reads > names.len() {
                format!(" and {} more", reads - names.len())
            } else {
                String::new()
            };
            format!(
                "no read called {wanted}; the file holds {}{more}",
                names.join(", ")
            )
        }
        None => "a SLOW5 file with no read in it".to_string(),
    }))
}

/// The bases a basecaller called from a read's signal, each at the sample
/// its stretch of current starts at, from the move table Dorado writes with
/// `--emit-moves`.
///
/// A SAM record's `mv:B:c` tag holds the stride, and then a flag for each
/// stride of samples, 1 where a new base begins; `ts:i` is how many samples
/// were trimmed from the start of the signal before the first stride. A read
/// Dorado split out of a longer one names that read in `pi:Z`, and says in
/// `sp:i` where its stretch of the signal starts. The record read is the
/// primary one called `read`, or else one whose parent it is; with no name,
/// as for a signal of plain numbers, the file has to hold one record and no
/// more. A record on the reverse strand holds its bases reverse
/// complemented, and they are turned back into the order the signal was
/// read in.
///
/// # Errors
///
/// No primary record called `read` or naming it as its parent, and, with no
/// name, a file that does not hold one primary record and no more. And a record
/// with no `mv:B` move table, a table whose stride is not a number above nought
/// or whose moves are not 0 or 1, a hard clipped record, and a table that
/// starts more or fewer bases than the record holds.
pub fn moves(sam: &str, read: Option<&str>) -> Result<Vec<Move>, ReadError> {
    struct Found<'a> {
        line: usize,
        fields: Vec<&'a str>,
    }
    // Its own lines again, so the mark `lines` drops is dropped here.
    let sam = sam.strip_prefix('\u{feff}').unwrap_or(sam);
    let records: Vec<Found<'_>> = super::split_lines(sam)
        .enumerate()
        .filter(|(_, line)| !line.starts_with('@') && !line.trim().is_empty())
        .map(|(index, line)| Found {
            line: index + 1,
            fields: line.split('\t').collect(),
        })
        .filter(|found| {
            // Secondary and supplementary records repeat part of a read.
            let flag: u16 = found
                .fields
                .get(1)
                .and_then(|flag| flag.parse().ok())
                .unwrap_or(0);
            flag & 0x900 == 0
        })
        .collect();
    let tag = |found: &Found<'_>, name: &str| -> Option<String> {
        found
            .fields
            .iter()
            .skip(11)
            .find_map(|field| field.strip_prefix(name).map(str::to_string))
    };
    let (record, offset) = match read {
        Some(read) => {
            let own = records
                .iter()
                .find(|found| found.fields.first() == Some(&read));
            let child = || {
                records
                    .iter()
                    .find(|found| tag(found, "pi:Z:").as_deref() == Some(read))
            };
            match own {
                Some(found) => (found, 0),
                None => {
                    let Some(found) = child() else {
                        let names: Vec<&str> = records
                            .iter()
                            .take(3)
                            .filter_map(|found| found.fields.first().copied())
                            .collect();
                        return Err(ReadError::whole(if names.is_empty() {
                            "no read in it".to_string()
                        } else {
                            format!(
                                "no read called {read}; it holds {}{}",
                                names.join(", "),
                                if records.len() > names.len() {
                                    format!(" and {} more", records.len() - names.len())
                                } else {
                                    String::new()
                                }
                            )
                        }));
                    };
                    let start = tag(found, "sp:i:")
                        .and_then(|start| start.parse::<usize>().ok())
                        .unwrap_or(0);
                    (found, start)
                }
            }
        }
        None => match records.as_slice() {
            [only] => (only, 0),
            _ => {
                return Err(ReadError::whole(format!(
                    "{} reads, and a signal of plain numbers names none of them: give \
                     the signal as SLOW5, whose read is found by its name",
                    records.len()
                )))
            }
        },
    };
    let line = record.line;
    let Some(table) = tag(record, "mv:B:") else {
        return Err(ReadError::at(
            line,
            "no move table: Dorado writes one, as mv:B:c, with --emit-moves",
        ));
    };
    let mut values = table.split(',').skip(1);
    let stride: usize = values
        .next()
        .and_then(|stride| stride.trim().parse().ok())
        .filter(|stride| *stride > 0)
        .ok_or_else(|| ReadError::at(line, "a move table starts with its stride, above nought"))?;
    let trimmed = tag(record, "ts:i:")
        .and_then(|trimmed| trimmed.parse::<usize>().ok())
        .unwrap_or(0);
    let flag: u16 = record
        .fields
        .get(1)
        .and_then(|flag| flag.parse().ok())
        .unwrap_or(0);
    if record
        .fields
        .get(5)
        .is_some_and(|cigar| cigar.contains('H'))
    {
        return Err(ReadError::at(
            line,
            "a hard clipped record holds only some of the read's bases, and the move \
             table is for all of them",
        ));
    }
    let mut bases: Vec<u8> = record
        .fields
        .get(9)
        .map(|seq| seq.as_bytes().to_vec())
        .unwrap_or_default();
    if flag & 0x10 != 0 {
        bases.reverse();
        for base in &mut bases {
            *base = match base.to_ascii_uppercase() {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                other => other,
            };
        }
    }
    let mut out = Vec::with_capacity(bases.len());
    for (step, moved) in values.enumerate() {
        match moved.trim() {
            "0" => {}
            "1" => {
                let Some(&base) = bases.get(out.len()) else {
                    return Err(ReadError::at(
                        line,
                        format!(
                            "the move table starts more bases than the {} the read has",
                            bases.len()
                        ),
                    ));
                };
                out.push(Move {
                    sample: offset + trimmed + step * stride,
                    base,
                });
            }
            other => {
                return Err(ReadError::at(
                    line,
                    format!("a move is 0 or 1, not {other:?}"),
                ))
            }
        }
    }
    if out.len() != bases.len() {
        return Err(ReadError::at(
            line,
            format!(
                "the move table starts {} bases and the read has {}",
                out.len(),
                bases.len()
            ),
        ));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Dorado's move table: a base where a stride starts with a 1, after the
    /// samples trimmed off the start, in the order the signal was read.
    #[test]
    fn a_move_table_puts_each_base_where_its_stretch_of_current_starts() {
        let sam = "@HD\tVN:1.6\n\
                   r1\t4\t*\t0\t0\t*\t*\t0\t0\tACG\t*\tmv:B:c,5,1,0,1,1,0\tts:i:10\n\
                   r2\t4\t*\t0\t0\t*\t*\t0\t0\tTT\t*\tmv:B:c,5,1,1\n";
        let read = moves(sam, Some("r1")).unwrap();
        let placed: Vec<(usize, u8)> = read.iter().map(|m| (m.sample, m.base)).collect();
        assert_eq!(placed, vec![(10, b'A'), (20, b'C'), (25, b'G')]);
        // On the reverse strand the record holds the bases turned round.
        let reverse = "r1\t16\tchr1\t100\t60\t3M\t*\t0\t0\tCGT\t*\tmv:B:c,5,1,1,1\n";
        let turned: Vec<u8> = moves(reverse, Some("r1"))
            .unwrap()
            .iter()
            .map(|m| m.base)
            .collect();
        assert_eq!(turned, b"ACG".to_vec());
        // A read split out of r0 starts where the parent's signal says.
        let split =
            "r0_1\t4\t*\t0\t0\t*\t*\t0\t0\tAC\t*\tmv:B:c,4,1,1\tts:i:2\tpi:Z:r0\tsp:i:500\n";
        let child = moves(split, Some("r0")).unwrap();
        assert_eq!(child[0].sample, 502);
        assert_eq!(child[1].sample, 506);
        // A column of plain numbers names no read, and one record is its own.
        assert_eq!(moves(split, None).unwrap().len(), 2);
        assert!(moves(sam, None).unwrap_err().reason.contains("2 reads"));
    }

    /// What cannot be read as a move table says what it is, and the reads a
    /// file holds where the one wanted is not among them.
    #[test]
    fn a_move_table_that_does_not_fit_its_read_is_refused() {
        let reason = |sam: &str| moves(sam, Some("r1")).unwrap_err().reason;
        assert!(reason("r1\t4\t*\t0\t0\t*\t*\t0\t0\tAC\t*\n").contains("--emit-moves"));
        assert!(reason("r1\t4\t*\t0\t0\t*\t*\t0\t0\tACG\t*\tmv:B:c,5,1,1\n")
            .contains("starts 2 bases and the read has 3"));
        assert!(reason("r1\t4\t*\t0\t0\t*\t*\t0\t0\tA\t*\tmv:B:c,5,1,1\n").contains("more bases"));
        assert!(
            reason("r1\t0\tc\t1\t60\t2H2M\t*\t0\t0\tAC\t*\tmv:B:c,5,1,1\n")
                .contains("hard clipped")
        );
        assert!(reason("r2\t4\t*\t0\t0\t*\t*\t0\t0\tAC\t*\tmv:B:c,5,1,1\n")
            .contains("no read called r1; it holds r2"));
        // A secondary record repeats part of a read and is not the read.
        assert!(
            reason("r1\t256\tc\t1\t0\t2M\t*\t0\t0\tAC\t*\tmv:B:c,5,1,1\n")
                .contains("no read in it")
        );
    }

    #[test]
    fn counts_are_found_by_their_headers_and_numbered_as_written() {
        let text = "week,lineage,count,total\n1,BA.2,30,100\n2,BA.2,55,110\n2,BA.5,40,110\n";
        let (rows, unit) = counts(text, 0).unwrap();
        assert_eq!(unit, "week");
        assert_eq!(rows.len(), 3);
        // Week 1 is coordinate 0, which the ruler prints as 1.
        assert_eq!(rows[0].time, 0);
        assert_eq!(rows[2].lineage, "BA.5");
        let error = counts("week\tlineage\tcount\n1\tA\t3\n", 0).unwrap_err();
        assert!(error.reason.contains("totals"), "{}", error.reason);
        let error = counts("week\tlineage\tcount\ttotal\n1.5\tA\t3\t9\n", 0).unwrap_err();
        assert!(
            error.reason.contains("a fraction of a unit"),
            "{}",
            error.reason
        );
        let error = counts("week\tlineage\tcount\ttotal\n1\tA\t12\t9\n", 0).unwrap_err();
        assert!(error.reason.contains("out of a total"), "{}", error.reason);
    }

    #[test]
    fn epiestim_is_read_as_r_writes_it_and_a_date_is_told_what_to_do() {
        // EpiEstim's estimate_R table through write.csv, quotes and all.
        let text = "\"t_start\",\"t_end\",\"Mean(R)\",\"Std(R)\",\"Quantile.0.025(R)\",\
                    \"Median(R)\",\"Quantile.0.975(R)\"\n2,8,1.4,0.2,1.1,1.39,1.8\n";
        let (points, unit) = estimates(text, 0).unwrap();
        assert_eq!(unit, "t_end");
        assert_eq!(points[0].time, 7);
        assert_eq!(points[0].bounds(), Some((1.1, 1.8)));
        let error = counts("date,lineage,count,total\n2024-03-01,A,3,9\n", 0).unwrap_err();
        assert!(
            error.reason.contains("days or weeks since"),
            "{}",
            error.reason
        );
    }

    /// A skyline in decimal years is a continuous time, read to a thousandth
    /// of a year from nought: the present of a tree dated backwards is 0.
    #[test]
    fn a_table_with_fractions_is_a_continuous_time() {
        let skyline = "time\tmedian\tlower\tupper\n0\t120\t80\t190\n2.5\t90\t60\t140\n\
                       10.1234\t40\t20\t75\n";
        assert!(fractional_times(skyline));
        assert!(!fractional_times("week\tmean\n1\t1.2\n2\t1.4\n"));
        let (points, _) = estimates(skyline, DECIMALS).unwrap();
        let times: Vec<u64> = points.iter().map(|point| point.time).collect();
        // Rounded to a thousandth, and nought is a time like any other.
        assert_eq!(times, [0, 2_500, 10_123]);
        let error = estimates("time\tmean\n-1\t2\n", DECIMALS).unwrap_err();
        assert!(error.reason.contains("run forward"), "{}", error.reason);
        // Whole units stay whole units, counted from one.
        let (points, _) = estimates("week\tmean\n1\t1.2\n", 0).unwrap();
        assert_eq!(points[0].time, 0);
    }

    #[test]
    fn estimates_take_the_interval_where_the_file_has_one() {
        let text = "year\tmean\tlower\tupper\n2015\t120\t80\t190\n2016\t150\tNA\tNA\n";
        let (points, unit) = estimates(text, 0).unwrap();
        assert_eq!(unit, "year");
        assert_eq!(points[0].time, 2014);
        assert_eq!(points.len(), 2);
    }

    /// What is estimated is the quantity the header names, or the
    /// estimate's own header where it names none, and the interval is what
    /// its columns say it is.
    #[test]
    fn an_estimate_and_its_interval_are_named_as_the_header_names_them() {
        let named = |header: &str| {
            let found = estimate_names(&format!("{header}\n")).unwrap();
            (found.quantity, found.estimate, found.interval)
        };
        let some = |text: &str| Some(text.to_string());
        // A mean and its interval, with no word of what it is a mean of.
        assert_eq!(
            named("week\tmean\tlower\tupper"),
            ("mean".into(), "mean".into(), some("lower to upper"))
        );
        // EpiEstim names the quantity inside each statistic.
        assert_eq!(
            named("t_start,t_end,Mean(R),Std(R),Quantile.0.025(R),Median(R),Quantile.0.975(R)"),
            ("R".into(), "mean".into(), some("2.5% to 97.5%"))
        );
        // A skyline exported from Tracer, upper before lower.
        assert_eq!(
            named("time\tmedian\tupper\tlower"),
            ("median".into(), "median".into(), some("lower to upper"))
        );
        assert_eq!(
            named("year\tNe\thpd_lower_95\thpd_upper_95"),
            ("Ne".into(), "estimate".into(), None),
            "columns no reader takes for an interval are none"
        );
        assert_eq!(
            named("year\tNe\tlower_hpd\tupper_hpd"),
            ("Ne".into(), "estimate".into(), some("HPD"))
        );
        assert_eq!(
            named("date\tRt\tlower95\tupper95"),
            ("Rt".into(), "estimate".into(), some("95% interval"))
        );
        assert_eq!(named("week\tR"), ("R".into(), "estimate".into(), None));
        // A header with no estimate is refused as the reader refuses it.
        assert!(estimate_names("week\tcount\n").is_err());
    }

    #[test]
    fn a_site_is_read_as_hyphy_writes_it() {
        let fel = "alpha,beta,alpha=beta,LRT,p-value\n1,0.2,0.6,3.1,0.08\n0.5,2.5,1.5,6.2,0.01\n";
        let sites = selection(fel).unwrap();
        assert_eq!(sites.len(), 2);
        assert_eq!(sites[1].pos, 1);
        let error = selection("site\tp-value\n1\t0.2\n").unwrap_err();
        assert!(error.reason.contains("no rates"), "{}", error.reason);
    }

    /// MEME's table writes `alpha` and its two classes, `beta-` and `beta+`
    /// weighted by `p-` and `p+`, and no `beta`, and it was refused as a
    /// header of no rates, though the help names MEME among what it reads.
    #[test]
    fn a_meme_table_is_read_from_alpha_and_its_two_classes() {
        let meme = "alpha,beta-,p-,beta+,p+,LRT,p-value,# branches under selection,\
                    Total branch length,MEME LogL,FEL LogL,Variation p\n\
                    1.2,0.3,0.9,5.0,0.1,4.5,0.04,1,0.5,-100,-102,0.1\n\
                    0.8,0.4,1.0,0.4,0.0,0.0,1.0,0,0.5,-90,-90,1\n";
        let sites = selection(meme).unwrap();
        assert_eq!(sites.len(), 2);
        assert_eq!(sites[0].p(), Some(0.04));
        // No ratio of its own, which the model does not give.
        assert_eq!(sites[0].omega(), None);
        // The classes are drawn against alpha, and every one of them can be.
        let track = crate::SelectionTrack::new(sites);
        assert_eq!(track.undrawable_rate_class_count(), 0);
        let svg = crate::Figure::new(crate::Region::new("site", 0, 2).unwrap())
            .push(track)
            .to_svg();
        assert!(
            svg.contains("position 1 | dS 1.2 | p 0.04 | beta- 0.3; beta+ 5"),
            "{svg}"
        );
        assert!(svg.contains(">no ω</text>"), "{svg}");
    }

    #[test]
    fn a_squiggle_is_plain_numbers_or_a_slow5_read_in_picoamperes() {
        let plain = squiggle("80.5\n81\n79.2 90\n", None).unwrap();
        assert_eq!((plain.samples.len(), plain.read.as_str()), (4, "signal"));
        let slow5 = "#slow5_version\t0.2.0\n#num_read_groups\t1\n\
                     #read_id\tread_group\tdigitisation\toffset\trange\tsampling_rate\tlen_raw_signal\traw_signal\n\
                     r1\t0\t2048\t10\t1024\t4000\t3\t100,110,120\n\
                     r2\t0\t2048\t10\t1024\t4000\t2\t200,210\n";
        let second = squiggle(slow5, Some("r2")).unwrap();
        assert_eq!((second.read.as_str(), second.reads), ("r2", 2));
        // (raw + offset) * range / digitisation: (200 + 10) * 1024 / 2048.
        assert_eq!(second.samples, [105.0, 110.0]);
        assert_eq!(squiggle(slow5, None).unwrap().read, "r1");
        let error = squiggle(slow5, Some("r9")).unwrap_err();
        assert!(error.reason.contains("r1, r2"), "{}", error.reason);
    }

    /// A SLOW5 file and a move table split their own lines, so the byte order
    /// mark that `lines` drops for every other reader is theirs to drop. On,
    /// it turned the first header into a row.
    #[test]
    fn a_slow5_file_after_a_byte_order_mark_reads_its_first_read() {
        let slow5 = "#slow5_version\t0.2.0\n#num_read_groups\t1\n\
                     #read_id\tread_group\tdigitisation\toffset\trange\tsampling_rate\tlen_raw_signal\traw_signal\n\
                     r1\t0\t2048\t10\t1024\t4000\t3\t100,110,120\n";
        let marked = format!("\u{feff}{slow5}");
        assert_eq!(
            squiggle(&marked, None).unwrap(),
            squiggle(slow5, None).unwrap()
        );
        let plain = "80.5\n81\n";
        assert_eq!(
            squiggle(&format!("\u{feff}{plain}"), None).unwrap(),
            squiggle(plain, None).unwrap()
        );
        let sam = "@HD\tVN:1.6\n\
                   r1\t4\t*\t0\t0\t*\t*\t0\t0\tACG\t*\tmv:B:c,5,1,0,1,1,0\tts:i:10\n";
        // Asked for no read by name, the file has to hold one, and the
        // header under a mark was a second.
        assert_eq!(
            moves(&format!("\u{feff}{sam}"), None).unwrap(),
            moves(sam, None).unwrap()
        );
    }
}
