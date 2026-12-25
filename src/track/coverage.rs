//! Per-base quantitative signal: read depth, GC content, mappability.
//!
//! Dense values from a start position are what [`CoverageTrack::new`] takes;
//! scattered points come in through [`CoverageTrack::from_pairs`], and spans
//! as a bedGraph states them through [`CoverageTrack::from_spans`]. The profile
//! is drawn upwards from the floor of the band, so the quantity has to be one
//! whose zero is the bottom in fact and not by convention: a signed or centred
//! statistic belongs in [`WindowTrack`](crate::WindowTrack).
//!
//! # What a pixel column throws away
//!
//! A region wider than the figure has more bases than columns, so each column
//! stands for the bases beneath it, and one number cannot stand for all of
//! them. A maximum keeps a single base spike at a megabase and cannot show a
//! hole: across a whole genome a pixel spans half a megabase, and a stretch of
//! no depth that fills most of one column was drawn at the depth of the bases
//! beside it, sixty, over a copy-number track saying no copies. A minimum
//! shows the hole and hides the spike, and a mean shows neither.
//!
//! So by default a column that holds more than one value draws the two ends
//! of what it holds, as genome browsers draw whiskers: the profile, its line
//! and the fill under it, runs along the lowest value under each column, and
//! a pale wash of the same colour stands on it up to the highest. A dropout
//! is then the line falling to the floor under a wash that stays high, and a
//! spike is a pale column over the line. Where a column holds one value
//! nothing is added, so where every column does, as at a few bases a pixel
//! or more, the profile is the one it always was. [`Track::key`] names the
//! profile and the wash wherever a column is drawn this way.
//! [`CoverageTrack::aggregate`] asks for one number a column instead, the
//! most, the mean or the least, and draws that alone.
//!
//! A column with nothing under it at all is skipped rather than drawn at
//! zero, so a gap in the input stays a gap in the profile. A value of nought
//! is not a gap: where every base in view holds one the profile runs along the
//! floor, with the `0` it stands at beside it.
//!
//! # The ceiling moves unless it is pinned
//!
//! Left alone, the top of the band is the largest value on screen, so the
//! profile fills the band whatever the depth is. [`CoverageTrack::max`] fixes
//! the top and is taken literally; an automatic ceiling is lifted by six per
//! cent instead, so the tallest point reads as a peak rather than as something
//! that ran out of room. [`CoverageTrack::log_scale`] is the other way to make
//! a wide range fit into one band.

use crate::region::Region;
use crate::scale::Scale;
use crate::style::{legible_ticks, Emphasis, QuantitativeAxis};
use crate::svg::{num, text_width, Anchor};
use crate::theme::{mix, Theme};
use crate::track::window::Window;
use crate::track::{unbroken, DrawContext, Extent, Rect, Track};

/// How a coverage track is drawn.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum CoverageStyle {
    /// Filled area under the profile. The default, and the one that survives
    /// being printed small.
    Area,
    /// Outline only, for overlaying several samples.
    Line,
    /// One bar per pixel column, closest to what a genome browser shows.
    Bars,
}

/// How values are combined into one when one pixel covers many bases.
///
/// A [`CoverageTrack`] given none draws the lowest and the highest value of
/// each such pixel instead; see [`CoverageTrack::aggregate`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Aggregate {
    /// Highest value in the column. Keeps narrow spikes visible, which is
    /// usually what you want when hunting for duplications, and for the same
    /// reason hides a dropout narrower than a column: the covered bases beside
    /// it still set the column's height. [`Aggregate::Min`] is the one that
    /// shows it.
    Max,
    /// Mean of the column. Truer to the overall level, hides single-base
    /// spikes.
    Mean,
    /// Lowest value in the column. The one to use when looking for dropouts
    /// that a mean would smooth away.
    Min,
}

/// A quantitative signal sampled once per base.
///
/// Values are kept from a start position as runs of bases holding one value,
/// so a stretch of one depth costs one entry however long it is. When a pixel
/// covers more than one base the column is drawn from the lowest and the
/// highest value under it, or reduced to one with [`Aggregate`] where one is
/// asked for; the SVG therefore holds a few points per pixel at most however
/// wide the region is.
///
/// ```
/// use karyon::{CoverageTrack, Figure, Region};
///
/// let depth: Vec<f64> = (0..1000).map(|i| 30.0 + (i % 17) as f64).collect();
/// let svg = Figure::new(Region::parse("chr1:1-1000").unwrap())
///     .push(CoverageTrack::new(0, depth).label("depth"))
///     .to_svg();
/// assert!(svg.contains("depth"));
/// ```
#[derive(Debug, Clone)]
#[must_use = "a track draws nothing until it is pushed into a figure"]
pub struct CoverageTrack {
    start: u64,
    /// The values as runs of bases holding one value, each ending where the
    /// next begins, the first beginning at `start`. A value per base was a
    /// double for every base of the region: two gigabytes to draw a whole
    /// chromosome from a bedGraph of a few thousand windows.
    runs: Vec<Run>,
    label: Option<String>,
    height: f64,
    color: Option<String>,
    style: CoverageStyle,
    /// The one value a column of many bases is reduced to, or `None` to draw
    /// the lowest and the highest under it.
    aggregate: Option<Aggregate>,
    /// The least of the values each run summarises, where the runs hold the
    /// most of them rather than the values: a bigWig's zoom level, whose bins
    /// keep both. The least of the runs alone is the least of those most,
    /// which is not low enough to show a stretch of none.
    floor: Option<Box<CoverageTrack>>,
    max: Option<f64>,
    /// The most of the values the runs summarise, where they summarise them
    /// rather than hold them, which the automatic ceiling reaches as though
    /// it were in view.
    reach: Option<f64>,
    log_scale: bool,
    fill_opacity: Option<f64>,
    show_max: bool,
    axis: QuantitativeAxis,
    title: Option<String>,
    /// What the figure writes under the band.
    footnotes: Vec<String>,
}

impl CoverageTrack {
    /// A track whose `values[i]` describes base `start + i`, 0-based.
    ///
    /// Values need not cover the whole region: anything outside is not
    /// drawn, and non-finite values are treated as missing.
    pub fn new(start: u64, values: impl Into<Vec<f64>>) -> Self {
        let mut runs = Vec::new();
        let mut at = start;
        for value in values.into() {
            at = at.saturating_add(1);
            push_run(&mut runs, at, value);
        }
        CoverageTrack {
            start,
            runs,
            label: None,
            height: 60.0,
            color: None,
            style: CoverageStyle::Area,
            aggregate: None,
            floor: None,
            max: None,
            reach: None,
            log_scale: false,
            fill_opacity: None,
            show_max: true,
            axis: QuantitativeAxis::new(),
            title: None,
            footnotes: Vec::new(),
        }
    }

    /// A track built from sparse `(position, value)` pairs.
    ///
    /// Positions are 0-based. The profile spans `region`, and memory follows
    /// the changes of value in it rather than its length. Pairs outside the
    /// region are ignored, and positions not listed stay at zero.
    pub fn from_pairs(region: &Region, pairs: impl IntoIterator<Item = (u64, f64)>) -> Self {
        Self::from_spans(
            region,
            pairs.into_iter().map(|(pos, value)| (pos, pos + 1, value)),
        )
    }

    /// A profile from half-open `(start, end, value)` spans over `region`.
    ///
    /// What a bedGraph states, taken as it states it. A row covering a hundred
    /// thousand bases is one span here and not a hundred thousand pairs, which
    /// is the difference between a kilobyte of input costing a kilobyte and it
    /// costing six gigabytes.
    ///
    /// A base no span covers stays at nought, the same as
    /// [`CoverageTrack::from_pairs`], because that is what a depth of nought
    /// means and what a bedGraph leaves out.
    pub fn from_spans(region: &Region, spans: impl IntoIterator<Item = (u64, u64, f64)>) -> Self {
        let mut track = CoverageTrack::new(region.start(), Vec::new());
        if region.end() > region.start() {
            track.runs.push(Run {
                end: region.end(),
                value: 0.0,
            });
        }
        for (start, end, value) in spans {
            track.paint(start, end, value);
        }
        track
    }

    /// A profile of nought from base `start` on, with no end, for a reader
    /// that learns how far its rows reach only once it has read them all: a
    /// bedGraph laid across a whole genome, whose sequences are as long as the
    /// furthest row of any file names on them. Painted as it is read, and cut
    /// to length by [`CoverageTrack::end_to_end`].
    pub(crate) fn unbounded(start: u64) -> Self {
        let mut track = CoverageTrack::new(start, Vec::new());
        track.runs.push(Run {
            end: u64::MAX,
            value: 0.0,
        });
        track
    }

    /// One profile across several sequences laid end to end with no gap, as
    /// [`Genome`](crate::Genome) lays them: each part `length` bases of the
    /// shared axis, read from its own base nought, and cut where it ends.
    ///
    /// A part of `None` is a sequence the file never names, missing over all
    /// of it rather than nought, so it is a gap in the profile and not a
    /// stretch of no depth: a bedGraph says nothing of a sequence it has no
    /// row on, and drawn as nought, every sequence one sample's file left out
    /// read as lost. A base a part holds no value for, before its first span
    /// or past its last, is nought, as a bedGraph leaves out a depth of
    /// nought.
    pub(crate) fn end_to_end(
        parts: impl IntoIterator<Item = (Option<CoverageTrack>, u64)>,
    ) -> Self {
        let mut runs: Vec<Run> = Vec::new();
        let mut at = 0u64;
        for (part, length) in parts {
            let end = at.saturating_add(length);
            match part {
                Some(part) => {
                    let mut reached = 0u64;
                    for (from, to, value) in part.overlapping(0, length) {
                        if from > reached {
                            push_run(&mut runs, at.saturating_add(from), 0.0);
                        }
                        push_run(&mut runs, at.saturating_add(to), value);
                        reached = to;
                    }
                    if reached < length {
                        push_run(&mut runs, end, 0.0);
                    }
                }
                None => push_run(&mut runs, end, f64::NAN),
            }
            at = end;
        }
        let mut track = CoverageTrack::new(0, Vec::new());
        track.runs = runs;
        track
    }

    /// Writes `value` over the bases from `start` up to `end`, clamped to what
    /// this track covers.
    ///
    /// This is what [`CoverageTrack::from_spans`] does to each span in turn,
    /// separated out so a reader can hand over one span at a time and never
    /// hold the whole list. `samtools depth` writes a line per base, and over
    /// ten million bases collecting them first cost 231 MB for a track of 76.
    pub(crate) fn paint(&mut self, start: u64, end: u64, value: f64) {
        let (lo, hi) = (start.max(self.start), end.min(self.end()));
        if lo >= hi {
            return;
        }
        // A file in order paints inside the last run, the stretch it has not
        // reached yet, so that run is split where it lies, with no search and
        // nothing allocated. `samtools depth` paints ten million bases this
        // way, and a search for each one made that figure almost twice as
        // slow as the value per base these runs replaced.
        let tail = self.runs.len() - 1;
        let tail_start = self.run_start(tail);
        if lo >= tail_start {
            let Run { end, value: under } = self.runs[tail];
            self.runs.pop();
            if tail_start < lo {
                push_run(&mut self.runs, lo, under);
            }
            push_run(&mut self.runs, hi, value);
            if hi < end {
                push_run(&mut self.runs, end, under);
            }
            return;
        }
        // Anywhere else, the run holding `lo` and the run holding the base
        // before `hi` are replaced by what the span leaves of them.
        let first = self.runs.partition_point(|run| run.end <= lo);
        let last = self.runs.partition_point(|run| run.end < hi);
        let mut replacement = Vec::with_capacity(3);
        let before = self.run_start(first);
        if before < lo {
            replacement.push(Run {
                end: lo,
                value: self.runs[first].value,
            });
        }
        replacement.push(Run { end: hi, value });
        if hi < self.runs[last].end {
            replacement.push(Run {
                end: self.runs[last].end,
                value: self.runs[last].value,
            });
        }
        self.runs.splice(first..=last, replacement);
        // Runs of one value either side of the new one become one.
        let from = first.saturating_sub(1);
        let mut index = from;
        while index + 1 < self.runs.len() && index <= from + 3 {
            if same(self.runs[index].value, self.runs[index + 1].value) {
                self.runs[index].end = self.runs[index + 1].end;
                self.runs.remove(index + 1);
            } else {
                index += 1;
            }
        }
    }

    /// The value at a 0-based position, or `None` outside what this track holds.
    ///
    /// A track laid over a region holds a value for every base of it, so a
    /// `Some(0.0)` here is a nought the file stated or a base it left out, and
    /// `None` is a position this track does not reach at all.
    pub fn at(&self, pos: u64) -> Option<f64> {
        if pos < self.start {
            return None;
        }
        let index = self.runs.partition_point(|run| run.end <= pos);
        self.runs.get(index).map(|run| run.value)
    }

    /// One past the last base this track holds a value for.
    fn end(&self) -> u64 {
        self.runs.last().map_or(self.start, |run| run.end)
    }

    /// Where run `index` begins, which is where the one before it ends.
    fn run_start(&self, index: usize) -> u64 {
        match index {
            0 => self.start,
            _ => self.runs[index - 1].end,
        }
    }

    /// The runs over `[lo, hi)`, each cut to the part inside, as
    /// `(from, to, value)`.
    fn overlapping(&self, lo: u64, hi: u64) -> impl Iterator<Item = (u64, u64, f64)> + '_ {
        let first = self.runs.partition_point(|run| run.end <= lo);
        (first..self.runs.len()).map_while(move |index| {
            let from = self.run_start(index);
            (from < hi).then(|| {
                let run = self.runs[index];
                (from.max(lo), run.end.min(hi), run.value)
            })
        })
    }

    /// Sets the text shown in the left gutter.
    pub fn label(mut self, label: impl Into<String>) -> Self {
        self.label = Some(label.into());
        self
    }

    /// Sets the band height in pixels.
    pub fn height(mut self, height: f64) -> Self {
        self.height = height.max(1.0);
        self
    }

    /// Overrides the colour, which defaults to the theme accent.
    pub fn color(mut self, color: impl Into<String>) -> Self {
        self.color = Some(color.into());
        self
    }

    /// What the value axis measures, written under the track's name, such
    /// as `cM/Mb` for a recombination rate.
    pub fn axis_title(mut self, title: impl Into<String>) -> Self {
        self.title = Some(title.into());
        self
    }

    /// Adds a sentence the figure writes under the band, for what a reader
    /// of the figure has to know to read the profile right: a recombination
    /// rate drawn flat because the whole window lies inside one interval of
    /// its map. See [`Track::footnotes`].
    pub fn footnote(mut self, sentence: impl Into<String>) -> Self {
        self.footnotes.push(sentence.into());
        self
    }

    /// Chooses area, line or bars.
    pub fn style(mut self, style: CoverageStyle) -> Self {
        self.style = style;
        self
    }

    /// Draws one value a pixel column of many bases, the one `aggregate`
    /// takes of the bases under it.
    ///
    /// Left alone, the profile of a column holding more than one value runs
    /// along the lowest of them, with a pale wash above it up to the highest,
    /// so neither a dropout nor a spike narrower than a column is lost. One
    /// value a column is lighter to read and loses one of the two:
    /// [`Aggregate::Max`] the dropout, [`Aggregate::Min`] the spike.
    pub fn aggregate(mut self, aggregate: Aggregate) -> Self {
        self.aggregate = Some(aggregate);
        self
    }

    /// The least of the values under each run, for runs painted with the
    /// most of them: a bigWig read from a zoom level, whose bins keep both.
    /// A column drawn as a spread then reaches down to the least of its
    /// bins, as the values as written would take it. `floor` holds a value
    /// for the bases this track does, painted as this track is.
    pub(crate) fn floored(mut self, floor: CoverageTrack) -> Self {
        self.floor = Some(Box::new(floor));
        self
    }

    /// Pins the top of the y axis, instead of taking the visible maximum.
    ///
    /// Pin it when comparing samples side by side, or the eye will read two
    /// different scales as the same one.
    pub fn max(mut self, max: f64) -> Self {
        self.max = Some(max);
        self.axis.max = Some(max);
        self
    }

    /// Lifts the automatic ceiling to `value` at least, as though a value
    /// that high were in view, for runs painted with summaries of the values
    /// rather than the values: a bigWig read from a zoom level and drawn by
    /// each bin's mean or least is scaled to the most of the values under
    /// it, as the values as written would scale it. A pinned ceiling still
    /// wins, and a value that is not finite is none.
    pub(crate) fn reaching(mut self, value: f64) -> Self {
        self.reach = value.is_finite().then_some(value);
        self
    }

    /// Uses a shared quantitative-axis contract for range, ticks, units and
    /// reference lines.
    pub fn axis(mut self, axis: QuantitativeAxis) -> Self {
        self.max = axis.max;
        self.axis = axis;
        self
    }

    /// Plots `log10(1 + value)` so that a 1000x depth range fits in one band.
    ///
    /// The axis label still reports the value in the original units.
    pub fn log_scale(mut self, enabled: bool) -> Self {
        self.log_scale = enabled;
        self
    }

    /// Sets the fill opacity, between 0 and 1.
    ///
    /// Left alone, each style picks what suits it: an area is a wash under a
    /// drawn line, so it fills at a fifth and lets whatever is behind it show
    /// through, while bars are the mark itself and stay solid. The wash a
    /// column drawn as a spread has above its lowest value is a quarter of
    /// the colour whatever this is.
    pub fn fill_opacity(mut self, opacity: f64) -> Self {
        self.fill_opacity = Some(opacity.clamp(0.0, 1.0));
        self
    }

    /// Shows or hides the small maximum-value annotation.
    pub fn show_max(mut self, show: bool) -> Self {
        self.show_max = show;
        self
    }

    /// Largest finite value inside `region`, or `None` when nothing overlaps.
    /// A track painted with summaries of its values counts the most of the
    /// values it was told they summarise as in view.
    pub fn visible_max(&self, region: &Region) -> Option<f64> {
        let (lo, hi) = self.visible_slice(region)?;
        self.overlapping(lo, hi)
            .map(|(_, _, value)| value)
            .chain(self.reach)
            .filter(|v| v.is_finite())
            .fold(None, |acc: Option<f64>, v| {
                Some(acc.map_or(v, |a| a.max(v)))
            })
    }

    /// A profile with no value anywhere over `region`, for spans painted onto
    /// it where a base no span covers is no answer rather than nought: a
    /// window a file of windows leaves out, which is not a window of nought.
    pub(crate) fn blank(region: &Region) -> Self {
        let mut track = CoverageTrack::new(region.start(), Vec::new());
        if region.end() > region.start() {
            track.runs.push(Run {
                end: region.end(),
                value: f64::NAN,
            });
        }
        track
    }

    /// Everything this track holds, cut into `bins` equal stretches and each
    /// reduced by its [`Aggregate`] to one window, as a pixel column is.
    ///
    /// For a drawing with no columns to reduce into, a ring above all, which
    /// draws a sector for each window it is handed. A stretch with no value
    /// in it gives no window, and neighbouring stretches of one value give
    /// one window between them: a bedGraph of a few hundred windows cut into
    /// a thousand stretches comes back as the few hundred it was. Fewer bases
    /// than `bins` give a window a base.
    pub(crate) fn binned(&self, bins: usize) -> Vec<Window> {
        let (start, end) = (self.start, self.end());
        let length = end.saturating_sub(start);
        let bins = (bins.max(1) as u64).min(length.max(1));
        let edge =
            |bin: u64| start + (u128::from(length) * u128::from(bin) / u128::from(bins)) as u64;
        let mut windows: Vec<Window> = Vec::new();
        for bin in 0..bins {
            let (lo, hi) = (edge(bin), edge(bin + 1));
            let Some(value) = self.sample(lo as f64, hi as f64) else {
                continue;
            };
            match windows.last_mut() {
                Some(last) if last.end == lo && last.value == value => last.end = hi,
                _ => windows.push(Window::new(lo, hi, value)),
            }
        }
        windows
    }

    /// The stretch of positions this track holds that `region` overlaps.
    fn visible_slice(&self, region: &Region) -> Option<(u64, u64)> {
        let end = self.end();
        if region.end() <= self.start || region.start() >= end {
            return None;
        }
        let lo = region.start().max(self.start);
        let hi = region.end().min(end);
        (hi > lo).then_some((lo, hi))
    }

    /// The whole bases a stretch from `lo` to `hi` touches, cut to what this
    /// track holds, or `None` where it touches none.
    ///
    /// An end a hair past a whole base is taken to be on it: a pixel's edge
    /// worked out in floating point lands a millionth of a base either side
    /// of the base it falls on, and taken at its word it took in a base of
    /// the column beside it.
    fn bases(&self, lo: f64, hi: f64) -> Option<(u64, u64)> {
        const SLACK: f64 = 1e-6;
        let origin = self.start as f64;
        let first = (lo - origin + SLACK).floor().max(0.0);
        let last = (hi - origin - SLACK)
            .ceil()
            .min((self.end() - self.start) as f64);
        (last > first).then(|| (self.start + first as u64, self.start + last as u64))
    }

    /// Reduces the bases in `[lo, hi)` to the single value a pixel shows:
    /// what the track's [`Aggregate`] takes of them, the most where it was
    /// given none.
    fn sample(&self, lo: f64, hi: f64) -> Option<f64> {
        let (from, to) = self.bases(lo, hi)?;
        let aggregate = self.aggregate.unwrap_or(Aggregate::Max);
        let mut count = 0u64;
        let mut acc = match aggregate {
            Aggregate::Max => f64::NEG_INFINITY,
            Aggregate::Min => f64::INFINITY,
            Aggregate::Mean => 0.0,
        };
        for (run_from, run_to, value) in self.overlapping(from, to) {
            if !value.is_finite() {
                continue;
            }
            // Every base of the run counts once, as it did one at a time.
            let bases = run_to - run_from;
            count += bases;
            acc = match aggregate {
                Aggregate::Max => acc.max(value),
                Aggregate::Min => acc.min(value),
                Aggregate::Mean => acc + value * bases as f64,
            };
        }
        if count == 0 {
            return None;
        }
        Some(match aggregate {
            Aggregate::Mean => acc / count as f64,
            _ => acc,
        })
    }

    /// The lowest and the highest value under the bases in `[lo, hi)`, or
    /// `None` where none of them holds one: a floor of summaries, where the
    /// track has one, answers for the lowest.
    fn spread(&self, lo: f64, hi: f64) -> Option<(f64, f64)> {
        let (from, to) = self.bases(lo, hi)?;
        let ends = |track: &CoverageTrack| {
            track
                .overlapping(from, to)
                .map(|(_, _, value)| value)
                .filter(|value| value.is_finite())
                .fold(None, |ends: Option<(f64, f64)>, value| {
                    Some(ends.map_or((value, value), |(low, high)| {
                        (low.min(value), high.max(value))
                    }))
                })
        };
        let (low, high) = ends(self)?;
        let least = self
            .floor
            .as_deref()
            .and_then(ends)
            .map_or(low, |(least, _)| least.min(low));
        Some((least, high))
    }

    /// What each pixel column of a band `width` pixels wide over `region` is
    /// drawn from, and how far apart the columns are: the lowest and the
    /// highest value under it where the track draws the spread, and the one
    /// value its [`Aggregate`] takes twice over where it was given one.
    /// `None` for a column with nothing under it.
    ///
    /// Worked out from the region and the width alone, so the key a figure
    /// asks for at its zoom and the band it draws agree on every column.
    fn columns(&self, region: &Region, width: f64) -> (Vec<Option<(f64, f64)>>, f64) {
        let (count, step) = column_grid(width);
        let (start, span) = (region.start() as f64, region.len() as f64);
        let width = width.max(1.0);
        let at = |x: f64| start + x / width * span;
        let held = (0..count)
            .map(|column| {
                let (lo, hi) = (at(column as f64 * step), at((column + 1) as f64 * step));
                match self.aggregate {
                    Some(_) => self.sample(lo, hi).map(|value| (value, value)),
                    None => self.spread(lo, hi),
                }
            })
            .collect();
        (held, step)
    }

    /// Whether the band over `region`, `width` pixels wide, is drawn as a
    /// spread: no [`Aggregate`] was asked for, a pixel holds more than one
    /// base, and some column holds more than one value.
    ///
    /// A pixel of less than a base holds the two bases either side of an
    /// edge between them, and is no pooling of many: drawn as a spread,
    /// every edge at a few pixels a base was a sliver of pale ink.
    fn spreads(&self, region: &Region, width: f64, columns: &[Option<(f64, f64)>]) -> bool {
        self.aggregate.is_none()
            && region.len() as f64 > width
            && columns.iter().flatten().any(|(low, high)| low < high)
    }

    fn transform(&self, value: f64) -> f64 {
        if self.log_scale {
            (1.0 + value.max(0.0)).log10()
        } else {
            value
        }
    }
}

/// A stretch of bases holding one value, from where the run before it ends to
/// `end`.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Run {
    end: u64,
    value: f64,
}

/// Whether two values are one: the same bits, so two missing values are one
/// value and a nought is not a missing one.
fn same(a: f64, b: f64) -> bool {
    a.to_bits() == b.to_bits()
}

/// Adds a run ending at `end`, joined to the one before it where it holds the
/// same value.
fn push_run(runs: &mut Vec<Run>, end: u64, value: f64) {
    match runs.last_mut() {
        Some(last) if same(last.value, value) => last.end = end,
        _ => runs.push(Run { end, value }),
    }
}

/// How many samples a band of `width` pixels is reduced to, and how far apart.
///
/// One per pixel column, which is what the profile is drawn from, up to a
/// ceiling. A width is a number a caller supplies, and turning it straight
/// into a column count turned a large finite width into an allocation that
/// aborted the render: `1e30` pixels is not an image, but it is a `f64` a
/// builder will accept. Past the ceiling the samples are spread over the whole
/// band instead of stopping part way across it, so the profile still spans the
/// band it was given. Below it the step is exactly one pixel and nothing about
/// the drawing changes.
fn column_grid(width: f64) -> (usize, f64) {
    const MAX_COLUMNS: usize = 100_000;
    let wanted = width.max(1.0).ceil();
    // A NaN width casts to zero, so the floor is applied after the cast too.
    let columns = (wanted as usize).clamp(1, MAX_COLUMNS);
    let step = (wanted / columns as f64).max(1.0);
    (columns, step)
}

/// The opacity of the wash from a column's lowest value up to its highest:
/// pale beside the profile's line, and dark enough against the page to see
/// a spike or a dropout in.
const PALE: f64 = 0.25;

/// A closed path through `points`, as an SVG path's `d`.
fn outline(points: &[(f64, f64)]) -> String {
    let mut d = String::new();
    for (index, (x, y)) in points.iter().enumerate() {
        d.push_str(if index == 0 { "M" } else { " L" });
        d.push_str(&num(*x));
        d.push(' ');
        d.push_str(&num(*y));
    }
    if !d.is_empty() {
        d.push('Z');
    }
    d
}

impl Track for CoverageTrack {
    fn noun(&self) -> &str {
        "a coverage profile"
    }

    /// What a spread is drawn with, where a column over `region` is drawn as
    /// one: the profile, swatched as the track draws it, for the lowest value
    /// in a pixel, and the pale wash above it for the highest. Nothing where
    /// every column is one value, which the profile says by itself.
    fn key(
        &self,
        region: &Region,
        px_per_bp: f64,
        theme: &Theme,
    ) -> Option<crate::track::legend::Legend> {
        // The width the figure lays the band out at, to the millionth of a
        // pixel: worked back from its pixels a base, it came out a hair over
        // and took a column more than the band draws.
        let width = (region.len() as f64 * px_per_bp * 1e6).round() / 1e6;
        if !width.is_finite() {
            return None;
        }
        let (columns, _) = self.columns(region, width);
        if !self.spreads(region, width, &columns) {
            return None;
        }
        let color = self.color.clone().unwrap_or_else(|| theme.accent.clone());
        // The wash as it lands on the page, which a swatch of the colour with
        // no opacity has to be mixed to; a colour that is not one the mix
        // reads stays itself.
        let ink = |share: f64| mix(&color, theme.surface(), 1.0 - share);
        let lowest = "lowest value in a pixel";
        let key = crate::track::legend::Legend::new();
        let key = match self.style {
            CoverageStyle::Area => key.area(lowest, &color),
            CoverageStyle::Line => key.line(lowest, &color),
            CoverageStyle::Bars => key.key(lowest, ink(self.fill_opacity.unwrap_or(1.0))),
        };
        Some(key.key("highest value in a pixel", ink(PALE)))
    }

    fn axis_title(&self) -> Option<&str> {
        self.show_max.then_some(self.title.as_deref()).flatten()
    }

    fn footnotes(&self, _region: &Region, _px_per_bp: f64, _theme: &Theme) -> Vec<String> {
        self.footnotes.clone()
    }

    fn height(&self, _scale: &Scale) -> f64 {
        self.height
    }

    fn label(&self) -> Option<&str> {
        self.label.as_deref()
    }

    fn y_axis_width(&self, theme: &Theme) -> f64 {
        // Room for the widest label this track could print. The data it holds
        // bounds every region it can be shown over, so the ends it would
        // round to over all of it bound the labels over any part of it.
        let whole = self
            .runs
            .iter()
            .map(|run| run.value)
            .chain(self.reach)
            .filter(|v| v.is_finite())
            .fold(None, |acc: Option<f64>, v| {
                Some(acc.map_or(v, |a| a.max(v)))
            });
        self.axis_room(theme, whole)
    }

    fn y_axis_width_over(&self, theme: &Theme, _low: f64, high: f64) -> f64 {
        self.axis_room(theme, Some(high))
    }

    /// Its depth, its units and its kind of scale: two profiles read off one
    /// ceiling are the same quantity drawn the same way.
    fn extent(&self, region: &Region) -> Option<Extent> {
        if self.max.is_some() || self.axis.max.is_some() {
            return None;
        }
        let high = self.visible_max(region)?;
        let mut measure = String::from("coverage");
        if let Some(title) = &self.title {
            measure.push_str(" in ");
            measure.push_str(title);
        }
        if self.log_scale {
            measure.push_str(", log");
        }
        Some(Extent::new(measure, 0.0, high))
    }

    fn draw(&self, ctx: &mut DrawContext<'_>) {
        let band = ctx.band;
        let color = self
            .color
            .clone()
            .unwrap_or_else(|| ctx.theme.accent.clone());

        let baseline = band.bottom();
        // Half a stroke inside the band. A one pixel rule centred on the clip
        // edge keeps only half its ink and renders at half the weight of the
        // ceiling rule drawn with identical parameters, which AxisTrack
        // already worked around with the same half pixel.
        ctx.svg.line(
            band.x,
            baseline - 0.5,
            band.right(),
            baseline - 0.5,
            &ctx.theme.rule,
            ctx.theme.tokens.hairline,
        );

        // A pin first, then the ceiling a figure of several shares, then the
        // largest value in view. A shared ceiling is rounded as a free one is,
        // so every profile reading it rounds it to the same top.
        let pinned = self.axis.max.or(self.max);
        let data_ceiling = pinned
            .or(ctx.extent.map(|(_, high)| high))
            .or_else(|| self.visible_max(ctx.region))
            .filter(|m| m.is_finite() && *m >= 0.0);
        let (floor, ceiling, visual_ceiling) = match data_ceiling {
            Some(most) if most > 0.0 => self.ends(most),
            // Nought in every base in view is a measurement, a stretch lost
            // or never read, and is drawn as one: the profile along the floor
            // and the floor labelled. The band was left as empty as it is
            // where nothing was measured. There is no top to label, since no
            // value set one.
            Some(_) if pinned.is_none() => self.flat(),
            _ => return,
        };
        let transformed_floor = self.transform(floor);
        let span = self.transform(visual_ceiling) - transformed_floor;
        if span <= 0.0 {
            return;
        }
        let y_of = |value: f64| {
            baseline - ((self.transform(value) - transformed_floor) / span).clamp(0.0, 1.0) * band.h
        };

        let (columns, step) = self.columns(ctx.region, band.w);
        let spread = self.spreads(ctx.region, band.w, &columns);
        // Each column's x and the heights of its lowest and highest value,
        // which are one height but where the column is drawn as a spread.
        let mut placed: Vec<Option<(f64, f64, f64)>> = Vec::with_capacity(columns.len());
        // The columns a pinned ceiling cut short, as runs of x.
        let mut cut: Vec<(f64, f64)> = Vec::new();
        for (column, held) in columns.iter().enumerate() {
            let x = band.x + column as f64 * step;
            let Some((low, high)) = *held else {
                placed.push(None);
                continue;
            };
            if high > visual_ceiling {
                match cut.last_mut() {
                    Some((_, to)) if (*to - x).abs() < 1e-9 => *to = x + step,
                    _ => cut.push((x, x + step)),
                }
            }
            placed.push(Some((x, y_of(low), y_of(high))));
        }

        // The gridlines go under the profile: drawn after it, each ruled a
        // line through the fill, and through the outline where that dips.
        let clipped = !cut.is_empty();
        if self.show_max {
            self.draw_grid(ctx, floor, ceiling, visual_ceiling, clipped);
        }

        // The profile runs along the one value of each column, or along the
        // lowest of a column drawn as a spread, with a pale wash from there
        // up to its highest: the track looks as it always does, and only a
        // column that pools values that differ adds anything to it.
        let edge = |(x, low, high): (f64, f64, f64)| (x, if spread { low } else { high });
        if self.style == CoverageStyle::Bars {
            for (x, low, high) in placed.iter().flatten() {
                let (_, y) = edge((*x, *low, *high));
                ctx.svg.rect_opacity(
                    *x,
                    y,
                    step,
                    baseline - y,
                    &color,
                    self.fill_opacity.unwrap_or(1.0),
                );
                if spread && high < low {
                    ctx.svg
                        .rect_opacity(*x, *high, step, low - high, &color, PALE);
                }
            }
        } else {
            // The profile is drawn once per unbroken run of columns. A column
            // with nothing under it is a gap, and drawn as one line the
            // profile ran straight across it, from the last value before the
            // gap to the first one after, at a depth nothing measured.
            for mut held in unbroken(placed.iter().copied()) {
                // A column standing alone between two gaps still holds a
                // value, and a line needs two ends, so it is drawn across its
                // own width rather than dropped.
                if let [(x, low, high)] = held[..] {
                    held.push((x + step, low, high));
                }
                // The wash from the lowest value of each column up to its
                // highest, behind the profile and through the same columns,
                // so its foot is the profile's line.
                if spread && held.iter().any(|(_, low, high)| high < low) {
                    let tops = held.iter().map(|(x, _, high)| (*x, *high));
                    let feet = held.iter().rev().map(|(x, low, _)| (*x, *low));
                    let around: Vec<(f64, f64)> = tops.chain(feet).collect();
                    ctx.svg.path(&outline(&around), &color, PALE);
                }
                let run: Vec<(f64, f64)> = held.into_iter().map(edge).collect();
                if self.style == CoverageStyle::Area {
                    let mut d = String::with_capacity(run.len() * 14);
                    d.push('M');
                    d.push_str(&num(run[0].0));
                    d.push(' ');
                    d.push_str(&num(baseline));
                    for (x, y) in &run {
                        d.push_str(" L");
                        d.push_str(&num(*x));
                        d.push(' ');
                        d.push_str(&num(*y));
                    }
                    let last = run[run.len() - 1].0;
                    d.push_str(" L");
                    d.push_str(&num(last));
                    d.push(' ');
                    d.push_str(&num(baseline));
                    d.push('Z');
                    // A fade under a drawn line, rather than a saturated block.
                    // The line is what carries the shape; the fill only says
                    // which side of it is under the curve, and it is strongest
                    // up against the line and gone by the baseline, which is
                    // where there is least to say. An opacity asked for is a
                    // flat wash of exactly that, since whoever asked for it
                    // wanted that number.
                    match self.fill_opacity {
                        Some(opacity) => ctx.svg.path(&d, &color, opacity),
                        None => {
                            let top = (ctx.theme.tokens.area_opacity * 3.0).min(1.0);
                            let paint = ctx.svg.fade_down(&color, top, 0.03);
                            ctx.svg.path(&d, &paint, 1.0);
                        }
                    }
                }
                ctx.svg
                    .polyline(&run, &color, ctx.theme.tokens.stroke * 1.25);
            }
        }

        // A pinned ceiling below the data draws the data flat at it, which
        // reads as a plateau that was measured: peaks of 45 under a pin of 30
        // were a flat top, and the outline just stopped. A stroke in the
        // alert colour along the top of every column cut short says the
        // profile went on, and the top label says by how much it may have.
        let rule = ctx.theme.tokens.stroke * 1.25;
        for (from, to) in cut {
            ctx.svg.line(
                from,
                band.y + rule / 2.0,
                to,
                band.y + rule / 2.0,
                ctx.theme.color(1),
                rule,
            );
        }

        if self.show_max {
            self.draw_axis(ctx, floor, ceiling, visual_ceiling, clipped);
        }
    }
}

impl CoverageTrack {
    /// The room the value axis takes when its labels run up to `ceiling`, or
    /// to the pinned maximum, which wins.
    fn axis_room(&self, theme: &Theme, ceiling: Option<f64>) -> f64 {
        if !self.show_max {
            return 0.0;
        }
        let size = theme.font_size - 1.0;
        let widest = match self
            .axis
            .max
            .or(self.max)
            .or(ceiling)
            .filter(|m| m.is_finite() && *m > 0.0)
        {
            Some(ceiling) => {
                let (floor, ceiling, _) = self.ends(ceiling);
                self.tick_labels(floor, ceiling, self.runs_past_pin())
                    .iter()
                    .map(|label| text_width(label, size))
                    .fold(0.0f64, f64::max)
            }
            None => {
                let (floor, ceiling, _) = self.flat();
                self.tick_labels(floor, ceiling, false)
                    .iter()
                    .map(|label| text_width(label, size))
                    .fold(0.0f64, f64::max)
            }
        };
        widest + 8.0
    }

    /// What [`CoverageTrack::ends`] is where every value in view is nought: a
    /// band one unit tall, with its floor the only value on its scale.
    fn flat(&self) -> (f64, f64, f64) {
        let (floor, _, visual_ceiling) = self.ends(1.0);
        (floor, floor, visual_ceiling)
    }

    /// The floor, the labelled ceiling and the ceiling the band is scaled to.
    ///
    /// A free ceiling is rounded up to a value worth labelling, which is also
    /// the headroom that keeps the tallest point a peak rather than something
    /// that ran out of band. A pinned maximum is taken literally, because that
    /// is the whole reason for pinning one.
    fn ends(&self, data_ceiling: f64) -> (f64, f64, f64) {
        let (floor, ceiling) = self.axis.resolve(0.0, data_ceiling);
        let pinned = self.axis.max.is_some() || self.max.is_some();
        if pinned {
            return (floor, ceiling, ceiling);
        }
        if self.log_scale {
            return (floor, ceiling, floor + (ceiling - floor) * 1.06);
        }
        let (floor, rounded) = self.axis.nice(floor, ceiling);
        (floor, rounded, rounded)
    }

    /// Where the value axis puts its ticks.
    ///
    /// A log scale spends its height on the small values, so round linear
    /// steps would pile up at the top; it is ticked at powers of ten instead.
    /// Where the data runs past a pinned ceiling, `clipped`, the ceiling is
    /// a tick too, the one that says so: the round steps under a pin of 33
    /// stopped at 30, and the `+` went nowhere.
    fn tick_values(&self, floor: f64, ceiling: f64, clipped: bool) -> Vec<f64> {
        if !self.log_scale {
            let mut values = self.axis.values(floor, ceiling);
            if clipped && values.last().is_some_and(|last| *last < ceiling) {
                values.push(ceiling);
            }
            return values;
        }
        let mut values = vec![floor.max(0.0)];
        let mut power = 1.0;
        while power < ceiling * 0.8 {
            if power > floor {
                values.push(power);
            }
            power *= 10.0;
        }
        if ceiling > floor {
            values.push(ceiling);
        }
        values
    }

    /// The labels of [`CoverageTrack::tick_values`], the one at a pinned
    /// ceiling the data runs past written `30+` when `clipped`: the profile
    /// is drawn at it there and is not as high as it reached.
    fn tick_labels(&self, floor: f64, ceiling: f64, clipped: bool) -> Vec<String> {
        let values = self.tick_values(floor, ceiling, clipped);
        let mut labels = self.axis.labels(&values);
        if clipped && values.last() == Some(&ceiling) {
            if let Some(last) = labels.last_mut() {
                last.push('+');
            }
        }
        if self.log_scale {
            if let Some(last) = labels.last_mut() {
                last.push_str(" log");
            }
        }
        labels
    }

    /// Whether the data runs past a pinned ceiling anywhere, which is what
    /// the axis strip has to have room for the `+` of.
    fn runs_past_pin(&self) -> bool {
        let Some(pin) = self.axis.max.or(self.max) else {
            return false;
        };
        self.runs
            .iter()
            .map(|run| run.value)
            .chain(self.reach)
            .any(|value| value.is_finite() && value > pin)
    }

    /// Where a value stands in `band`, on a scale from `floor` to
    /// `visual_ceiling`.
    fn y_of(&self, band: Rect, floor: f64, visual_ceiling: f64) -> impl Fn(f64) -> f64 + '_ {
        let floor = self.transform(floor);
        let span = self.transform(visual_ceiling) - floor;
        move |value| band.bottom() - ((self.transform(value) - floor) / span) * band.h
    }

    /// Draws a hairline across the plot at each value the axis labels.
    ///
    /// Round values from nought to the rounded ceiling, as many as the band
    /// has room to label. A coverage track is read for its shape and its order
    /// of magnitude, so a short band is left with its two ends rather than a
    /// ladder of gridlines that would be more ink than the profile it is
    /// measuring.
    fn draw_grid(
        &self,
        ctx: &mut DrawContext<'_>,
        floor: f64,
        ceiling: f64,
        visual_ceiling: f64,
        clipped: bool,
    ) {
        let band = ctx.band;
        let y_of = self.y_of(band, floor, visual_ceiling);
        let all = self.tick_values(floor, ceiling, clipped);
        for value in legible_ticks(&all, &y_of, ctx.theme.font_size - 1.0) {
            if value <= floor {
                continue;
            }
            let y = y_of(value);
            ctx.svg.line(
                band.x,
                y,
                band.right(),
                y,
                &ctx.theme.rule,
                ctx.theme.tokens.hairline,
            );
        }
    }

    /// Draws the reference lines over the profile, and the value axis in the
    /// strip the figure reserved for it.
    fn draw_axis(
        &self,
        ctx: &mut DrawContext<'_>,
        floor: f64,
        ceiling: f64,
        visual_ceiling: f64,
        clipped: bool,
    ) {
        let band = ctx.band;
        let size = ctx.theme.font_size - 1.0;
        let baseline = band.bottom();
        let y_of = self.y_of(band, floor, visual_ceiling);
        let all = self.tick_values(floor, ceiling, clipped);
        let labels = self.tick_labels(floor, ceiling, clipped);
        let shown = legible_ticks(&all, &y_of, size);

        for reference in &self.axis.references {
            if !reference.value.is_finite() || reference.value < floor || reference.value > ceiling
            {
                continue;
            }
            let y = y_of(reference.value);
            let style = ctx.theme.mark_style(reference.emphasis);
            let ink = if reference.emphasis == Emphasis::Alert {
                ctx.theme.color(1)
            } else {
                &ctx.theme.muted
            };
            ctx.svg.line_pattern(
                band.x,
                y,
                band.right(),
                y,
                ink,
                style.stroke_width,
                reference.pattern,
            );
        }

        if ctx.axis.w <= 0.0 {
            return;
        }
        let right = ctx.axis.right() - 4.0;
        for (value, label) in all.iter().zip(&labels) {
            if !shown.contains(value) {
                continue;
            }
            let y = y_of(*value);
            ctx.svg.text(
                right,
                (y + size * 0.35).max(band.y + size * 0.78).min(baseline),
                label,
                &ctx.theme.muted,
                size,
                Anchor::End,
            );
        }
        for reference in &self.axis.references {
            let Some(label) = reference.label.as_deref() else {
                continue;
            };
            if reference.value >= floor && reference.value <= ceiling {
                ctx.svg.text(
                    band.x + ctx.theme.tokens.label_gap,
                    (y_of(reference.value) - ctx.theme.tokens.row_gap).max(band.y + size),
                    label,
                    &ctx.theme.foreground,
                    size,
                    Anchor::Start,
                );
            }
        }
    }
}

/// Compact label for the top of the y axis.
///
/// A depth of 72.04 is labelled `72`, not `72.0`: the extra digit is noise from
/// however the values were computed, and it reads as precision the data does
/// not have.
#[cfg(test)]
fn format_value(value: f64) -> String {
    if value >= 1_000_000.0 {
        format!("{}M", crate::svg::text_rounded(value / 1e6, 1))
    } else if value >= 1_000.0 {
        format!("{}k", crate::svg::text_rounded(value / 1e3, 1))
    } else {
        crate::svg::text_rounded(value, 1)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn region() -> Region {
        Region::new("chr1", 0, 100).unwrap()
    }

    #[test]
    fn sample_takes_the_maximum_of_a_binned_column() {
        let track = CoverageTrack::new(0, vec![1.0, 9.0, 2.0, 3.0]);
        assert_eq!(track.sample(0.0, 4.0), Some(9.0));
    }

    #[test]
    fn sample_can_average_or_take_the_minimum() {
        let values = vec![1.0, 9.0, 2.0, 4.0];
        let mean = CoverageTrack::new(0, values.clone()).aggregate(Aggregate::Mean);
        assert_eq!(mean.sample(0.0, 4.0), Some(4.0));
        let min = CoverageTrack::new(0, values).aggregate(Aggregate::Min);
        assert_eq!(min.sample(0.0, 4.0), Some(1.0));
    }

    #[test]
    fn sample_returns_one_base_when_zoomed_past_single_base_resolution() {
        let track = CoverageTrack::new(10, vec![5.0, 6.0, 7.0]);
        assert_eq!(track.sample(11.2, 11.6), Some(6.0));
    }

    #[test]
    fn sample_outside_the_data_is_missing_rather_than_zero() {
        let track = CoverageTrack::new(10, vec![5.0, 6.0]);
        assert_eq!(track.sample(0.0, 5.0), None);
        assert_eq!(track.sample(50.0, 60.0), None);
    }

    #[test]
    fn a_blank_profile_cut_into_bins_has_windows_only_where_it_was_painted() {
        let region = Region::new("c", 0, 1_000).unwrap();
        let mut track = CoverageTrack::blank(&region).aggregate(Aggregate::Mean);
        track.paint(100, 200, 4.0);
        track.paint(150, 250, -2.0);
        let windows: Vec<(u64, u64, f64)> = track
            .binned(10)
            .iter()
            .map(|window| (window.start, window.end, window.value))
            .collect();
        // Half of the second stretch is 4 and half -2, a mean of 1; the
        // third has 50 bases of -2 and 50 of nothing, which is no answer
        // rather than nought, so its mean is -2, and the rest have none.
        assert_eq!(windows, [(100, 200, 1.0), (200, 300, -2.0)]);
        let from_zero = CoverageTrack::from_spans(&region, [(100, 200, 4.0)]).binned(10);
        assert_eq!(from_zero.len(), 3, "{from_zero:?}");
        assert_eq!(from_zero[0], Window::new(0, 100, 0.0));
    }

    #[test]
    fn non_finite_values_are_ignored_not_propagated() {
        let track = CoverageTrack::new(0, vec![f64::NAN, 4.0, f64::INFINITY]);
        assert_eq!(track.sample(0.0, 3.0), Some(4.0));
        assert_eq!(track.visible_max(&region()), Some(4.0));
    }

    #[test]
    fn a_fully_missing_column_has_no_maximum() {
        let track = CoverageTrack::new(0, vec![f64::NAN, f64::NAN]);
        assert_eq!(track.sample(0.0, 2.0), None);
        assert_eq!(track.visible_max(&region()), None);
    }

    /// Runs painted with summaries of the values, as a zoomed bigWig's bins
    /// drawn by their means are, scale to the most of the values they were
    /// told, and to nothing that is not a number. A pinned ceiling wins.
    #[test]
    fn a_track_of_summaries_reaches_the_most_it_was_told() {
        let means = CoverageTrack::new(0, vec![1.0, 2.0, 0.0]);
        assert_eq!(means.visible_max(&region()), Some(2.0));
        let told = means.clone().reaching(9.5);
        assert_eq!(told.visible_max(&region()), Some(9.5));
        assert_eq!(told.extent(&region()).map(|extent| extent.high), Some(9.5));
        let lower = means.clone().reaching(1.0);
        assert_eq!(lower.visible_max(&region()), Some(2.0));
        let nan = means.clone().reaching(f64::NAN);
        assert_eq!(nan.visible_max(&region()), Some(2.0));
        assert!(told.max(4.0).extent(&region()).is_none());
        // Nothing in view still has nothing to scale.
        let elsewhere = Region::new("chr1", 5000, 6000).unwrap();
        assert_eq!(means.reaching(9.5).visible_max(&elsewhere), None);
    }

    #[test]
    fn visible_max_only_looks_inside_the_region() {
        let track = CoverageTrack::new(0, vec![1.0, 2.0, 100.0, 3.0]);
        let window = Region::new("chr1", 0, 2).unwrap();
        assert_eq!(track.visible_max(&window), Some(2.0));
    }

    /// A window of nought is drawn as the measurement it is. It was left with
    /// nothing in it but the rule under it, so a deleted region looked like a
    /// track that had failed to draw.
    #[test]
    fn a_depth_of_nought_everywhere_is_drawn_along_the_floor() {
        let window = Region::new("chr1", 0, 40).unwrap();
        let drawn = |track: CoverageTrack| {
            crate::figure::Figure::new(window.clone())
                .push(track)
                .to_svg()
        };
        let zero = || CoverageTrack::new(0, vec![0.0; 40]);
        for (track, label) in [
            (zero(), ">0</text>"),
            (zero().log_scale(true), ">0 log</text>"),
            (zero().axis(QuantitativeAxis::new().unit("x")), ">0x</text>"),
        ] {
            let svg = drawn(track);
            let points = svg.split("<polyline points=\"").nth(1).expect("a profile");
            let heights: Vec<&str> = points
                .split('"')
                .next()
                .unwrap()
                .split(' ')
                .filter_map(|point| point.split(',').nth(1))
                .collect();
            assert!(heights.len() >= 2, "{svg}");
            assert!(heights.iter().all(|y| *y == heights[0]), "{heights:?}");
            assert_eq!(svg.matches(label).count(), 1, "{label} in {svg}");
        }
        // Nothing measured is still nothing drawn, and a pin still wins.
        let nothing = drawn(CoverageTrack::new(0, vec![f64::NAN; 40]));
        assert!(!nothing.contains("<polyline"), "{nothing}");
        assert!(!nothing.contains(">0</text>"), "{nothing}");
        let pinned = drawn(zero().max(30.0));
        assert!(pinned.contains(">30</text>"), "{pinned}");
    }

    #[test]
    fn data_disjoint_from_the_region_has_no_visible_slice() {
        let track = CoverageTrack::new(1000, vec![1.0, 2.0]);
        assert_eq!(track.visible_slice(&region()), None);
        assert_eq!(track.visible_max(&region()), None);
    }

    #[test]
    fn from_pairs_places_values_at_their_positions() {
        let window = Region::new("chr1", 100, 105).unwrap();
        let track = CoverageTrack::from_pairs(&window, [(101, 7.0), (104, 3.0), (900, 99.0)]);
        let values: Vec<f64> = (100..105).map(|pos| track.at(pos).unwrap()).collect();
        assert_eq!(values, vec![0.0, 7.0, 0.0, 0.0, 3.0]);
        assert_eq!(track.visible_max(&window), Some(7.0));
    }

    /// Spans painted in order, as a file writes them, or in any order at all,
    /// leave every base holding what a value per base would, and no two
    /// neighbouring runs holding one value.
    #[test]
    fn painting_spans_leaves_what_a_value_per_base_would() {
        let window = Region::new("chr1", 100, 400).unwrap();
        // A generator of its own, since the crate takes no dependencies.
        let mut seed = 0x2545_f491_4f6c_dd1d_u64;
        let mut next = |below: u64| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed % below
        };
        for round in 0..200 {
            let mut track = CoverageTrack::from_spans(&window, std::iter::empty());
            let mut expected = [0.0f64; 300];
            let mut reached = 90;
            for _ in 0..40 {
                let (start, end) = if round % 2 == 0 {
                    let start = reached + next(4);
                    reached = start + 1 + next(12);
                    (start, reached)
                } else {
                    let start = 90 + next(330);
                    (start, start + 1 + next(60))
                };
                let value = [0.0, 1.0, 2.0, f64::NAN][next(4) as usize];
                track.paint(start, end, value);
                for pos in start.max(100)..end.min(400) {
                    expected[(pos - 100) as usize] = value;
                }
            }
            for pos in 100..400 {
                let (held, wanted) = (track.at(pos).unwrap(), expected[(pos - 100) as usize]);
                assert!(
                    same(held, wanted),
                    "round {round}, base {pos}: {held} for {wanted}"
                );
            }
            assert_eq!(track.end(), 400, "round {round}");
            assert!(
                track
                    .runs
                    .windows(2)
                    .all(|pair| pair[0].end < pair[1].end && !same(pair[0].value, pair[1].value)),
                "round {round}: {:?}",
                track.runs
            );
        }
    }

    #[test]
    fn log_scale_compresses_the_range() {
        let track = CoverageTrack::new(0, vec![0.0]).log_scale(true);
        assert!((track.transform(9.0) - 1.0).abs() < 1e-12);
        assert_eq!(track.transform(0.0), 0.0);
    }

    #[test]
    fn the_axis_labels_a_round_ceiling_and_the_floor() {
        use crate::figure::Figure;
        let depth: Vec<f64> = (0..500).map(|i| (i % 87) as f64).collect();
        let svg = Figure::new(Region::parse("chr1:1-500").unwrap())
            .show_region_label(false)
            .push(CoverageTrack::new(0, depth).label("depth"))
            .to_svg();
        assert!(svg.contains(">100</text>"), "the ceiling rounds up to 100");
        assert!(svg.contains(">50</text>"), "with a round step under it");
        assert!(svg.contains(">0</text>"), "and the floor is labelled");
        assert!(!svg.contains(">86</text>"), "not the tallest sample");
    }

    #[test]
    fn the_shared_axis_draws_formatted_ticks_and_labelled_reference_lines() {
        use crate::style::{AxisFormat, ReferenceLine};
        let axis = QuantitativeAxis::new()
            .range(10.0, 30.0)
            .ticks(3)
            .unit("x")
            .format(AxisFormat::Fixed(1))
            .reference(ReferenceLine::new(20.0).label("target"));
        let svg = crate::Figure::new(region())
            .show_region_label(false)
            .push(CoverageTrack::new(0, vec![20.0; 100]).axis(axis))
            .to_svg();
        assert!(svg.contains(">30.0x</text>"), "the unit on the top tick");
        assert!(svg.contains(">10.0</text>"), "and nowhere else");
        assert!(!svg.contains(">10.0x</text>"), "not repeated on every tick");
        assert!(svg.contains(">target</text>"));
        assert!(svg.contains("stroke-dasharray"));
    }

    /// The gridlines were drawn after the profile, so each ruled a line
    /// through the fill. They go under everything the values draw, whatever
    /// the style and also where a column pools values that differ, and only a
    /// reference line, which is there to be read against, goes over.
    #[test]
    fn the_gridlines_are_under_the_profile_and_a_reference_line_is_over_it() {
        use crate::figure::Figure;
        use crate::style::ReferenceLine;
        let theme = Theme::light();
        // Ten bases to a pixel and values that differ, so columns are spreads.
        let depth: Vec<f64> = (0..8_000).map(|at| f64::from(at % 7) * 5.0).collect();
        for style in [
            CoverageStyle::Area,
            CoverageStyle::Line,
            CoverageStyle::Bars,
        ] {
            for bases in [100, 8_000] {
                let axis = QuantitativeAxis::new().reference(ReferenceLine::new(12.0));
                let svg = Figure::new(Region::new("chr1", 0, bases).unwrap())
                    .show_region_label(false)
                    .push(
                        CoverageTrack::new(0, depth.clone())
                            .color("#123456")
                            .style(style)
                            .axis(axis),
                    )
                    .to_svg();
                let rules: Vec<usize> = svg
                    .match_indices("<line ")
                    .filter(|(at, _)| {
                        let tag = svg[*at..].split('>').next().unwrap();
                        tag.contains(&format!("stroke=\"{}\"", theme.rule))
                    })
                    .map(|(at, _)| at)
                    .collect();
                assert!(rules.len() > 2, "{style:?}, {bases}: a ladder of rules");
                // The fade of an area is defined ahead of what it fills, and
                // the key under the band is drawn in the colour as well.
                let drawn = svg.rfind("<clipPath").unwrap();
                let first = drawn
                    + ["fill=\"#123456\"", "stroke=\"#123456\"", "fill=\"url(#"]
                        .iter()
                        .filter_map(|ink| svg[drawn..].find(ink))
                        .min()
                        .expect("a profile in its colour");
                let last = *rules.last().unwrap();
                assert!(last < first, "{style:?}, {bases}: a rule over the profile");
                let reference = svg.find("stroke-dasharray").expect("a reference line");
                assert!(reference > first, "{style:?}, {bases}: under the profile");
            }
        }
    }

    /// A pin below the data draws the peaks flat at it, which reads as a
    /// plateau that was measured: peaks of 45 under a pin of 30 were a flat
    /// top with nothing to say so. The columns it cut short are struck along
    /// the top in the alert colour and the top label is `30+`; a pin above
    /// the data, or a window short of the peak, says neither.
    #[test]
    fn a_pin_below_the_data_marks_where_it_cut_and_says_so_at_the_top() {
        use crate::figure::Figure;
        let theme = Theme::light();
        let mut depth = vec![5.0; 500];
        for value in &mut depth[200..260] {
            *value = 45.0;
        }
        let drawn = |pin: f64, region: &str| {
            Figure::new(Region::parse(region).unwrap())
                .show_region_label(false)
                .push(CoverageTrack::new(0, depth.clone()).max(pin).label("d"))
                .to_svg()
        };
        let struck = |svg: &str| -> Vec<(f64, f64)> {
            svg.split("<line ")
                .filter(|line| line.contains(&format!("stroke=\"{}\"", theme.color(1))))
                .map(|line| {
                    let at = |key: &str| -> f64 {
                        line.split(&format!("{key}=\""))
                            .nth(1)
                            .unwrap()
                            .split('"')
                            .next()
                            .unwrap()
                            .parse()
                            .unwrap()
                    };
                    (at("x1"), at("x2"))
                })
                .collect()
        };
        let cut = drawn(30.0, "chr1:1-500");
        assert!(cut.contains(">30+</text>"), "{cut}");
        // A pin that is not a round tick is labelled itself: the ticks under
        // 33 stopped at 30, and nothing said the profile went past.
        for pin in [33.0, 37.0, 42.0, 7.3] {
            let svg = drawn(pin, "chr1:1-500");
            assert!(svg.contains(&format!(">{pin}+</text>")), "{pin}: {svg}");
            assert_eq!(svg.matches("+</text>").count(), 1, "{pin}: {svg}");
        }
        let lines = struck(&cut);
        assert_eq!(lines.len(), 1, "{cut}");
        // Over the 60 bases past the pin, a little under an eighth of the
        // band, and nowhere else.
        let (from, to) = lines[0];
        let clip = cut.split("<clipPath").nth(1).unwrap();
        let width: f64 = clip
            .split("width=\"")
            .nth(1)
            .unwrap()
            .split('"')
            .next()
            .unwrap()
            .parse()
            .unwrap();
        assert!(
            ((to - from) / width - 60.0 / 500.0).abs() < 0.01,
            "{from} to {to} of {width}"
        );

        for (svg, why) in [
            (drawn(50.0, "chr1:1-500"), "a pin above the data"),
            (drawn(30.0, "chr1:1-150"), "a window short of the peak"),
        ] {
            assert!(!svg.contains("+</text>"), "{why}: {svg}");
            assert!(struck(&svg).is_empty(), "{why}: {svg}");
        }
    }

    #[test]
    fn a_pinned_maximum_is_what_the_axis_says() {
        use crate::figure::Figure;
        let svg = Figure::new(Region::parse("chr1:1-500").unwrap())
            .show_region_label(false)
            .push(CoverageTrack::new(0, vec![10.0; 500]).max(250.0).label("d"))
            .to_svg();
        assert!(svg.contains(">250</text>"));
        assert!(!svg.contains(">10</text>"));
    }

    #[test]
    fn value_labels_shorten_large_numbers() {
        assert_eq!(format_value(42.0), "42");
        assert_eq!(format_value(1500.0), "1.5k");
        assert_eq!(format_value(2_500_000.0), "2.5M");
        assert_eq!(format_value(0.5), "0.5");
    }

    #[test]
    fn value_labels_drop_a_decimal_that_rounds_to_zero() {
        assert_eq!(format_value(72.04), "72");
        assert_eq!(format_value(72.44), "72.4");
        assert_eq!(format_value(2_000_400.0), "2M");
    }

    #[test]
    fn data_starting_at_the_top_of_the_coordinate_range_is_off_screen_not_a_panic() {
        use crate::figure::Figure;
        // `start + values.len()` used to be computed before the disjointness
        // test below it, so a track at u64::MAX aborted the render.
        let track = CoverageTrack::new(u64::MAX, vec![7.0]);
        assert_eq!(track.visible_slice(&region()), None);
        assert_eq!(track.visible_max(&region()), None);
        let svg = Figure::new(region()).push(track).to_svg();
        assert!(svg.contains("</svg>"));
    }

    #[test]
    fn a_band_wider_than_any_image_is_still_sampled_across_its_whole_width() {
        // One sample per pixel up to the ceiling; past it the samples are
        // spread over the band rather than turned into an allocation. 1e30
        // pixels used to abort with a capacity overflow.
        assert_eq!(column_grid(800.4), (801, 1.0));
        assert_eq!(column_grid(0.0), (1, 1.0));
        let (columns, step) = column_grid(1e30);
        assert_eq!(columns, 100_000);
        assert!((columns as f64 * step - 1e30).abs() <= 1e15);
    }

    #[test]
    fn a_figure_a_thousand_times_wider_than_any_screen_still_renders() {
        use crate::figure::Figure;
        let svg = Figure::new(Region::new("chr1", 0, 1000).unwrap())
            .width(1e30)
            .push(CoverageTrack::new(0, vec![1.0, 2.0, 3.0]))
            .to_svg();
        assert!(svg.contains("</svg>"));
    }

    /// A depth over three hundred bases whose middle hundred were never
    /// measured.
    fn holed() -> Vec<f64> {
        (0..300)
            .map(|i| {
                if (100..200).contains(&i) {
                    f64::NAN
                } else {
                    20.0
                }
            })
            .collect()
    }

    /// `track` alone in a figure over `region`, as a document.
    fn drawn(region: Region, track: CoverageTrack) -> String {
        crate::Figure::new(region)
            .show_region_label(false)
            .push(track)
            .to_svg()
    }

    /// The vertices of every filled area in a document, one list per area.
    fn areas(svg: &str) -> Vec<Vec<(f64, f64)>> {
        svg.split("<path d=\"")
            .skip(1)
            .filter_map(|rest| rest.split('"').next())
            .map(|d| {
                let numbers: Vec<f64> = d
                    .replace(['M', 'L', 'Z'], " ")
                    .split_whitespace()
                    .filter_map(|piece| piece.parse().ok())
                    .collect();
                numbers
                    .chunks_exact(2)
                    .map(|pair| (pair[0], pair[1]))
                    .collect()
            })
            .collect()
    }

    /// Fails on the first pair of neighbouring vertices more than a pixel
    /// column apart. Each vertex of the profile is a column, so a profile that
    /// stays with the data never steps further than that.
    fn assert_no_column_skipped(shapes: &[Vec<(f64, f64)>]) {
        for shape in shapes {
            for pair in shape.windows(2) {
                assert!(
                    pair[1].0 - pair[0].0 <= 1.0 + 1e-9,
                    "{:?} is joined to {:?}, {} pixels on, over columns that hold nothing",
                    pair[0],
                    pair[1],
                    pair[1].0 - pair[0].0
                );
            }
        }
    }

    #[test]
    fn a_stretch_of_missing_values_is_a_gap_in_the_line() {
        // The hundred bases in the middle have no value, and the line used to
        // run straight from the last column before them to the first one
        // after, drawing a depth across the whole stretch that nothing
        // measured.
        let svg = drawn(
            Region::new("chr1", 0, 300).unwrap(),
            CoverageTrack::new(0, holed()).style(CoverageStyle::Line),
        );
        let lines = crate::track::polylines(&svg);
        assert_no_column_skipped(&lines);
        assert_eq!(lines.len(), 2, "one line either side of the gap");
    }

    #[test]
    fn a_stretch_of_missing_values_is_a_gap_in_the_area() {
        // The fill has the same edge as the line on top of it, so it bridged
        // the same stretch, and filled everything under the bridge as well.
        let svg = drawn(
            Region::new("chr1", 0, 300).unwrap(),
            CoverageTrack::new(0, holed()).style(CoverageStyle::Area),
        );
        let fills = areas(&svg);
        assert_no_column_skipped(&fills);
        assert_eq!(fills.len(), 2, "one area either side of the gap");
        let lines = crate::track::polylines(&svg);
        assert_no_column_skipped(&lines);
        assert_eq!(lines.len(), 2, "and one edge on each");
    }

    #[test]
    fn a_column_standing_alone_is_drawn_rather_than_dropped() {
        // One base in a megabase, so one pixel column holds a value and every
        // other column holds nothing. A line needs two ends, and the one value
        // on screen used to be drawn as no line at all, in both styles, which
        // is a band that says there is nothing there.
        let region = Region::new("chr1", 0, 1_000_000).unwrap();
        for style in [CoverageStyle::Line, CoverageStyle::Area] {
            let svg = drawn(
                region.clone(),
                CoverageTrack::new(500_000, vec![20.0]).style(style),
            );
            let lines = crate::track::polylines(&svg);
            assert_eq!(lines.len(), 1, "{style:?} draws the one value on screen");
            assert!(
                (lines[0][1].0 - lines[0][0].0 - 1.0).abs() < 1e-9,
                "across its own column: {:?}",
                lines[0]
            );
            if style == CoverageStyle::Area {
                assert_eq!(areas(&svg).len(), 1, "and fills under it");
            }
        }
    }

    /// Sixty over ten thousand bases but for five of nought: a deletion
    /// narrower than a pixel at ten thousand bases over a band of eight
    /// hundred, as a stretch of no copies is at a whole genome.
    fn deleted() -> Vec<f64> {
        (0..10_000)
            .map(|i| {
                if (5_003..5_008).contains(&i) {
                    0.0
                } else {
                    60.0
                }
            })
            .collect()
    }

    /// The paths of a document, each its vertices and the opacity it is
    /// filled at, one where none is written.
    fn filled(svg: &str) -> Vec<(Vec<(f64, f64)>, f64)> {
        let opacities = svg.split("<path d=\"").skip(1).map(|rest| {
            let tag = rest.split("/>").next().unwrap_or_default();
            tag.split("fill-opacity=\"")
                .nth(1)
                .and_then(|value| value.split('"').next())
                .map_or(1.0, |value| value.parse().unwrap())
        });
        areas(svg).into_iter().zip(opacities).collect()
    }

    /// `svg` with every element filled at the opacity of a spread's wash
    /// taken out of it.
    fn unwashed(svg: &str) -> String {
        let mark = format!(" fill-opacity=\"{PALE}\"/>");
        let mut out = String::new();
        let mut rest = svg;
        while let Some(end) = rest.find(&mark) {
            let start = rest[..end].rfind('<').unwrap();
            out.push_str(&rest[..start]);
            rest = &rest[end + mark.len()..];
        }
        out.push_str(rest);
        out
    }

    /// A dropout narrower than a pixel is drawn as the profile's line falling
    /// to the floor, under a pale wash that stays at the depth beside it. The
    /// most of a column, which drew it until now, drew sixty there, and so
    /// does one value a column asked for by name. Nothing else moves: the
    /// figure is the one the least of each column draws, with the wash on it.
    #[test]
    fn a_column_holding_a_dropout_is_its_lowest_under_a_wash_up_to_its_highest() {
        let region = Region::new("chr1", 0, 10_000).unwrap();
        let track = CoverageTrack::new(0, deleted());
        let (columns, _) = track.columns(&region, 800.0);
        assert!(columns.contains(&Some((0.0, 60.0))), "{columns:?}");
        assert!(track.spreads(&region, 800.0, &columns));
        let most = track.clone().aggregate(Aggregate::Max);
        let (one, _) = most.columns(&region, 800.0);
        assert!(one.iter().flatten().all(|ends| *ends == (60.0, 60.0)));
        assert!(!most.spreads(&region, 800.0, &one));

        let svg = drawn(region.clone(), track.clone());
        let paths = filled(&svg);
        assert_eq!(paths.len(), 2, "the wash and the area: {svg}");
        assert_eq!(paths[0].1, PALE, "{svg}");
        // The area closes along the floor, where its line falls at the
        // dropout.
        let floor = paths[1].0[0].1;
        let lines = crate::track::polylines(&svg);
        assert_eq!(lines.len(), 1, "{svg}");
        assert!(lines[0].iter().any(|(_, y)| *y == floor), "{lines:?}");
        let least = drawn(region.clone(), track.aggregate(Aggregate::Min));
        assert_eq!(unwashed(&svg), least);
        // One value a column draws the line it drew, at sixty throughout.
        let flat = drawn(region, most);
        assert!(
            !flat.contains(&format!("fill-opacity=\"{PALE}\"")),
            "{flat}"
        );
        let lines = crate::track::polylines(&flat);
        assert_eq!(lines.len(), 1);
        assert!(
            lines[0].iter().all(|(_, y)| *y == lines[0][0].1),
            "{lines:?}"
        );
    }

    /// The key names the profile and the wash where a column is drawn as a
    /// spread, as the figure asks at its zoom, and only there: not over one
    /// value a column asked for, and not at a few pixels a base, where no
    /// column pools anything.
    #[test]
    fn the_key_names_the_profile_and_the_wash_only_where_a_spread_is_drawn() {
        use crate::track::legend::LegendItem;
        let labels = |figure: crate::Figure| -> Vec<String> {
            figure
                .key()
                .items()
                .iter()
                .filter_map(|item| match item {
                    LegendItem::Key { label, .. } => Some(label.clone()),
                    LegendItem::Ramp { .. } | LegendItem::Steps { .. } => None,
                })
                .collect()
        };
        let wide = Region::new("chr1", 0, 10_000).unwrap();
        let spread = crate::Figure::new(wide.clone()).push(CoverageTrack::new(0, deleted()));
        assert_eq!(
            labels(spread),
            ["lowest value in a pixel", "highest value in a pixel"]
        );
        let one = crate::Figure::new(wide)
            .push(CoverageTrack::new(0, deleted()).aggregate(Aggregate::Min));
        assert!(labels(one).is_empty());
        let near = Region::new("chr1", 4_950, 5_100).unwrap();
        let bases = crate::Figure::new(near).push(CoverageTrack::new(0, deleted()));
        assert!(labels(bases).is_empty());
    }

    /// Where every column holds one value, or is the two bases either side
    /// of an edge between them, the profile is the one it was before any
    /// spread was drawn: the same document as the most of each column draws.
    #[test]
    fn a_profile_of_a_value_a_pixel_is_drawn_as_it_always_was() {
        let varied: Vec<f64> = (0..300).map(|i| (i % 7) as f64 * 3.0).collect();
        let region = Region::new("chr1", 0, 300).unwrap();
        for style in [
            CoverageStyle::Area,
            CoverageStyle::Line,
            CoverageStyle::Bars,
        ] {
            let left = CoverageTrack::new(0, varied.clone()).style(style);
            let most = left.clone().aggregate(Aggregate::Max);
            assert_eq!(
                drawn(region.clone(), left),
                drawn(region.clone(), most),
                "{style:?}"
            );
        }
        // And a stretch of one value, pooled many bases a pixel.
        let flat = Region::new("chr1", 0, 10_000).unwrap();
        let track = CoverageTrack::new(0, vec![30.0; 10_000]);
        assert_eq!(
            drawn(flat.clone(), track.clone()),
            drawn(flat, track.aggregate(Aggregate::Max))
        );
    }

    /// A line runs along the lowest value under a pale band up to the
    /// highest, and a bar stands to the lowest under a pale bar, each the
    /// figure the least of each column draws with the wash on it.
    #[test]
    fn a_line_and_bars_draw_a_spread_in_their_own_way() {
        let region = Region::new("chr1", 0, 10_000).unwrap();
        let line = drawn(
            region.clone(),
            CoverageTrack::new(0, deleted()).style(CoverageStyle::Line),
        );
        let lines = crate::track::polylines(&line);
        assert_eq!(lines.len(), 1, "{line}");
        let lowest = lines[0].iter().map(|(_, y)| *y).fold(f64::MIN, f64::max);
        let pale = filled(&line);
        assert_eq!(pale.len(), 1, "{line}");
        assert_eq!(pale[0].1, PALE);
        // The line falls to the floor of the band at the dropout, where the
        // band above it stays at sixty.
        assert!(pale[0].0.iter().any(|(_, y)| *y == lowest), "{line}");
        let least = |style| {
            drawn(
                region.clone(),
                CoverageTrack::new(0, deleted())
                    .style(style)
                    .aggregate(Aggregate::Min),
            )
        };
        assert_eq!(unwashed(&line), least(CoverageStyle::Line));
        let bars = drawn(
            region.clone(),
            CoverageTrack::new(0, deleted()).style(CoverageStyle::Bars),
        );
        assert!(bars.contains(&format!("fill-opacity=\"{PALE}\"")), "{bars}");
        assert_eq!(unwashed(&bars), least(CoverageStyle::Bars));
    }

    /// A floor of summaries answers for the lowest value of a column, as
    /// the least of a bigWig's bins does where its runs are their most.
    #[test]
    fn a_floor_of_summaries_answers_for_the_lowest_value() {
        let most = CoverageTrack::new(0, vec![5.0, 7.0, 5.0, 6.0]);
        assert_eq!(most.spread(0.0, 4.0), Some((5.0, 7.0)));
        let floored = most.floored(CoverageTrack::new(0, vec![1.0, 2.0, 0.5, 4.0]));
        assert_eq!(floored.spread(0.0, 4.0), Some((0.5, 7.0)));
        assert_eq!(floored.spread(1.0, 2.0), Some((2.0, 7.0)));
    }

    /// Profiles laid end to end, each cut to its sequence's length: a
    /// sequence with no profile is missing over all of it, and a base a
    /// profile holds nothing for, past its last span, is nought.
    #[test]
    fn profiles_end_to_end_keep_a_sequence_with_none_missing() {
        let mut first = CoverageTrack::unbounded(0);
        first.paint(10, 20, 5.0);
        first.paint(20, 30, 7.0);
        let mut third = CoverageTrack::unbounded(0);
        third.paint(0, 40, 3.0);
        let joined = CoverageTrack::end_to_end([(Some(first), 50), (None, 100), (Some(third), 40)]);
        assert_eq!(joined.at(0), Some(0.0));
        assert_eq!(joined.at(15), Some(5.0));
        assert_eq!(joined.at(29), Some(7.0));
        // Past its last span the first sequence is nought, to its length.
        assert_eq!(joined.at(49), Some(0.0));
        // The second, which no span names, is missing, not nought.
        assert!(joined.at(50).is_some_and(f64::is_nan));
        assert!(joined.at(149).is_some_and(f64::is_nan));
        assert_eq!(joined.at(150), Some(3.0));
        assert_eq!(joined.at(189), Some(3.0));
        assert_eq!(joined.at(190), None);
        // A missing stretch is a gap in the drawing, and no nought is drawn.
        let svg = drawn(Region::new("genome", 0, 190).unwrap(), joined);
        let lines = crate::track::polylines(&svg);
        assert_eq!(lines.len(), 2, "one line either side of the gap: {svg}");
        // An unbounded profile reaches as far as anything was painted.
        let mut open = CoverageTrack::unbounded(0);
        open.paint(5, 8, 1.0);
        assert_eq!(open.at(1 << 40), Some(0.0));
    }
}
