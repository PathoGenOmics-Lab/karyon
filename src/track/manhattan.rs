//! Association statistics along the sequence: the Manhattan plot.
//!
//! One point per test, height by significance, and a line where significance
//! starts. The plot is named for the skyline that appears when a real signal
//! stacks a run of neighbouring markers into a tower, and it is read as a
//! texture rather than as a set of markers.
//!
//! # A tower is only a tower against a crowd
//!
//! Which settles the drawing. Points are small by default, and a point above
//! the threshold is given a ring rather than a larger disc: the ring keeps it
//! findable where the crowd is densest without swallowing the neighbours it has
//! to be seen against. The hits go on after every miss, and every ring before
//! any hit, so a tower of hits is one solid shape with one ring round its edge
//! rather than a stack of rings each cutting into the hit beneath it.
//!
//! # What a pixel holds
//!
//! A scan is usually far denser than the page: a hundred thousand tests over a
//! megabase put more than a hundred on every pixel column. A point drawn over
//! one of its own shape and colour on the same pixel is the same ink twice, so
//! each pixel keeps one point of each look, and the document grows with the
//! figure rather than with the scan. The point kept is the last one drawn
//! there, the one that was on top, and every point left out is less than a
//! pixel away, in each direction, from one of its own look that is drawn.
//!
//! # Where significance starts is not decided here
//!
//! [`ManhattanTrack::threshold`] takes a number from the caller,
//! [`ManhattanTrack::significant`] returns nothing at all until it has one, and
//! no point is coloured as a hit without it. What is being plotted is the
//! caller's too: [`Association::from_p_value`] converts a p-value into the
//! conventional `-log10(p)`, but a test statistic or a Bayes factor plots the
//! same way and only [`ManhattanTrack::unit`] tells the axis which of them it
//! is showing.

use std::collections::{BTreeMap, BTreeSet};

use crate::region::Region;
use crate::scale::Scale;
use crate::style::{cut_ticks, legible_ticks, Emphasis, LinePattern, QuantitativeAxis, Symbol};
use crate::svg::Anchor;
use crate::theme::{mix, Theme};
use crate::track::{DrawContext, Extent, Track};

/// One tested position and what the test said about it.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct Association {
    /// Position, 0-based.
    pub pos: u64,
    /// The plotted statistic, conventionally `-log10(p)`.
    pub value: f64,
}

impl Association {
    /// A point at a 0-based position.
    #[must_use]
    pub fn new(pos: u64, value: f64) -> Self {
        Association { pos, value }
    }

    /// A point from a p-value, converted to `-log10(p)`.
    ///
    /// A p-value of zero has no logarithm, so it is floored at the smallest
    /// positive double rather than becoming infinity. Anything at that floor is
    /// already far above any threshold you would draw.
    ///
    /// A value that is no p-value, one outside nought to one or not a number
    /// at all, comes back with no value, which [`ManhattanTrack`] leaves out.
    /// Converted, a negative one was floored too and drew the strongest hit a
    /// scan can show, at 307.65, a NaN was a test at p = 1 on the baseline,
    /// and a 2 was drawn under it.
    ///
    /// ```
    /// use karyon::Association;
    ///
    /// assert!((Association::from_p_value(100, 1e-8).value - 8.0).abs() < 1e-12);
    /// assert!(Association::from_p_value(100, -9.0).value.is_nan());
    /// assert!(Association::from_p_value(100, f64::NAN).value.is_nan());
    /// ```
    #[must_use]
    pub fn from_p_value(pos: u64, p: f64) -> Self {
        let value = if (0.0..=1.0).contains(&p) {
            -p.max(f64::MIN_POSITIVE).log10()
        } else {
            f64::NAN
        };
        Association { pos, value }
    }
}

/// How a scan coloured by its linkage with a lead variant paints an r².
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
pub enum LinkageColors {
    /// Five bins in LocusZoom's colours, which is how a regional plot is
    /// read: r² under 0.2 navy, to 0.4 light blue, to 0.6 green, to 0.8
    /// orange, and 0.8 or more red, a variant with no r² a neutral grey and
    /// the lead a purple diamond. The colours are LocusZoom's on both themes:
    /// each stands at 4:1 or more against the dark page, the light blue, the
    /// green and the orange at 2.1 to 2.5 against the white one, as in
    /// LocusZoom's own plots, and a reader who knows the plot reads red as
    /// travelling with the lead on either.
    #[default]
    LocusZoom,
    /// One ramp, from a grey where linkage is weak to the theme's accent where
    /// it is strong, a variant with no r² an open ring and the lead a diamond
    /// in the palette's second colour. For a reader who wants the r² itself
    /// rather than its bin.
    Ramp,
}

/// LocusZoom's colours for its five bins of r², low to high, each with the
/// least r² it holds.
const LOCUSZOOM: [(f64, &str); 5] = [
    (0.0, "#357ebd"),
    (0.2, "#46b8da"),
    (0.4, "#5cb85c"),
    (0.6, "#eea236"),
    (0.8, "#d43f3a"),
];

/// The words a key gives each of the five bins, in their order.
const LOCUSZOOM_BINS: [&str; 5] = ["< 0.2", "0.2–0.4", "0.4–0.6", "0.6–0.8", "≥ 0.8"];

/// LocusZoom's purple for the lead variant, which none of the five bins is
/// near.
const LOCUSZOOM_LEAD: &str = "#9632b8";

/// A grey of no hue for a variant with no r², which none of the five bins is
/// near either and which neither page mistakes for its own ink.
const LOCUSZOOM_UNKNOWN: &str = "#aaaaaa";

/// Points scored by significance, with a threshold line.
///
/// The x axis is genomic, so this draws one chromosome or one region of one.
/// A genome-wide plot that lays every chromosome end to end is a different
/// coordinate system, and this crate does not pretend otherwise: give it a
/// region spanning the sequence you are testing.
///
/// Each pixel keeps one point of each look however many tests land on it, so
/// the SVG grows with the figure rather than with the scan (see
/// [the module](crate::track::manhattan)).
///
/// ```
/// use karyon::{Association, Figure, ManhattanTrack, Region};
///
/// let hits = vec![
///     Association::from_p_value(1_000, 0.4),
///     Association::from_p_value(2_000, 3e-9),
/// ];
///
/// let svg = Figure::new(Region::new("chr1", 0, 3_000).unwrap())
///     .push(ManhattanTrack::new(hits).genome_wide_threshold().label("GWAS"))
///     .to_svg();
/// assert!(svg.contains("<circle"));
/// ```
#[derive(Debug, Clone)]
#[must_use = "a track draws nothing until it is pushed into a figure"]
pub struct ManhattanTrack {
    points: Vec<Association>,
    label: Option<String>,
    height: f64,
    radius: f64,
    max: Option<f64>,
    threshold: Option<f64>,
    threshold_label: Option<String>,
    /// The p-value [`ManhattanTrack::p_value_threshold`] put the line at, as
    /// the line says it where no label was asked for.
    threshold_p: Option<String>,
    color: Option<String>,
    significant_color: Option<String>,
    unit: String,
    title: Option<String>,
    show_scale: bool,
    bands: Vec<u64>,
    axis: QuantitativeAxis,
    lead: Option<u64>,
    lead_name: Option<String>,
    linkage: BTreeMap<u64, f64>,
    linkage_colors: LinkageColors,
    recombination: Vec<(u64, u64, f64)>,
    /// What the figure writes under the band.
    footnotes: Vec<String>,
}

impl ManhattanTrack {
    /// A track holding `points`.
    pub fn new(points: impl Into<Vec<Association>>) -> Self {
        ManhattanTrack {
            points: points.into(),
            label: None,
            height: 90.0,
            radius: 2.2,
            max: None,
            threshold: None,
            threshold_label: None,
            threshold_p: None,
            color: None,
            significant_color: None,
            unit: String::new(),
            title: None,
            show_scale: true,
            bands: Vec::new(),
            axis: QuantitativeAxis::new(),
            lead: None,
            lead_name: None,
            linkage: BTreeMap::new(),
            linkage_colors: LinkageColors::default(),
            recombination: Vec::new(),
            footnotes: Vec::new(),
        }
    }

    /// Adds a sentence the figure writes under the band, for what a reader
    /// of the figure has to know to read the scan right: the recombination
    /// rate under it drawn flat because the whole window lies inside one
    /// interval of its map. See [`Track::footnotes`].
    pub fn footnote(mut self, sentence: impl Into<String>) -> Self {
        self.footnotes.push(sentence.into());
        self
    }

    /// Colours every point by its linkage with a lead variant, as a
    /// LocusZoom plot does: `linkage` is the r² of each 0-based position with
    /// the lead at `lead`.
    ///
    /// A peak is a tower of variants inherited with one another, and which of
    /// them travel with the lead is what says whether a second tower beside it
    /// is the same signal or another one. The r² are drawn in LocusZoom's five
    /// bins unless [`ManhattanTrack::linkage_colors`] asks for a ramp. The
    /// lead is a diamond with its position over it, and a point whose linkage
    /// is not known is drawn apart, in a colour no r² is given.
    pub fn linkage(mut self, lead: u64, linkage: impl IntoIterator<Item = (u64, f64)>) -> Self {
        self.lead = Some(lead);
        self.linkage = linkage
            .into_iter()
            .filter(|(_, r2)| r2.is_finite())
            .map(|(pos, r2)| (pos, r2.clamp(0.0, 1.0)))
            .collect();
        self
    }

    /// Chooses how the r² of each point with the lead are painted: LocusZoom's
    /// five bins, the default, or one ramp.
    ///
    /// ```
    /// use karyon::{Association, Figure, LinkageColors, ManhattanTrack, Region};
    ///
    /// let scan = vec![Association::new(1_000, 3.0), Association::new(2_000, 9.0)];
    /// let binned = ManhattanTrack::new(scan.clone()).linkage(2_000, [(1_000, 0.9)]);
    /// let ramped = binned.clone().linkage_colors(LinkageColors::Ramp);
    /// let draw = |track| Figure::new(Region::new("chr1", 0, 3_000).unwrap()).push(track).to_svg();
    /// assert!(draw(binned).contains("#d43f3a"));
    /// assert!(!draw(ramped).contains("#d43f3a"));
    /// ```
    pub fn linkage_colors(mut self, colors: LinkageColors) -> Self {
        self.linkage_colors = colors;
        self
    }

    /// Names the lead variant, as `rs12345`, over its diamond and in the key,
    /// where its position was written: a reader looks a variant up by its
    /// name. An empty name leaves the position.
    pub fn lead_name(mut self, name: impl Into<String>) -> Self {
        let name = name.into();
        self.lead_name = (!name.trim().is_empty()).then_some(name);
        self
    }

    /// Lays a recombination rate over the scan, as LocusZoom does, read off a
    /// scale of its own on the right: `rates` are 0-based half-open `(start,
    /// end, cM/Mb)` spans, as
    /// [`read::recombination::rates`](crate::read::recombination::rates)
    /// reads a genetic map.
    ///
    /// A peak ends where the haplotypes it rides on break up, at a hotspot, so
    /// the two are read together, and in a band of its own below the scan the
    /// line was a track's height away from the points it explains. A span
    /// with no length or a rate that is not a number of nought or more is
    /// left out, and a gap between two spans is a gap in the line.
    pub fn recombination(mut self, rates: impl Into<Vec<(u64, u64, f64)>>) -> Self {
        let mut rates: Vec<(u64, u64, f64)> = rates
            .into()
            .into_iter()
            .filter(|(start, end, rate)| end > start && rate.is_finite() && *rate >= 0.0)
            .collect();
        rates.sort_by_key(|(start, _, _)| *start);
        self.recombination = rates;
        self
    }

    /// The scale the recombination rate is read off, from nought to a round
    /// value over the highest rate, or `None` where there is no rate.
    fn rate_scale(&self) -> Option<(QuantitativeAxis, f64)> {
        let highest = self
            .recombination
            .iter()
            .map(|(_, _, rate)| *rate)
            .fold(None, |most: Option<f64>, rate| {
                Some(most.map_or(rate, |most| most.max(rate)))
            })?;
        let axis = QuantitativeAxis::new();
        let (_, top) = axis.nice(0.0, highest.max(1.0));
        Some((axis, top))
    }

    /// The colour the recombination rate is drawn in: the palette's third,
    /// since a hit is the second and the points coloured by their linkage
    /// take the accent at the end of the ramp, and lightened, since it is
    /// read behind them. A line, where every linkage colour is a point.
    fn rate_color(theme: &Theme) -> String {
        mix(theme.color(2), theme.surface(), 0.2)
    }

    /// What the lead is called: its name, or its position as the ruler
    /// counts it.
    fn lead_text(&self, lead: u64) -> String {
        self.lead_name
            .clone()
            .unwrap_or_else(|| crate::track::axis::group_thousands(lead.saturating_add(1)))
    }

    /// How many tests drawn over `region` the linkage gives no r² with the
    /// lead for, the lead aside.
    fn without_linkage(&self, region: &crate::region::Region) -> usize {
        let Some(lead) = self.lead else {
            return 0;
        };
        self.points
            .iter()
            .filter(|point| region.contains(point.pos) && point.value.is_finite())
            .filter(|point| point.pos != lead && !self.linkage.contains_key(&point.pos))
            .count()
    }

    /// The colour of an r²: its bin's, or on the ramp grey where it is weak
    /// and the accent where it is strong.
    fn linkage_color(&self, r2: f64, theme: &Theme) -> String {
        match self.linkage_colors {
            LinkageColors::LocusZoom => LOCUSZOOM[Self::bin(r2)].1.to_string(),
            LinkageColors::Ramp => Self::ramp_color(r2, theme),
        }
    }

    /// The bin of LocusZoom's five an r² falls in.
    fn bin(r2: f64) -> usize {
        LOCUSZOOM
            .iter()
            .rposition(|(least, _)| r2 >= *least)
            .unwrap_or(0)
    }

    /// The colour of an r² on the ramp.
    fn ramp_color(r2: f64, theme: &Theme) -> String {
        let weak = mix(&theme.muted, theme.surface(), 0.55);
        mix(&weak, &theme.accent, r2.clamp(0.0, 1.0))
    }

    /// The colour the lead's diamond is drawn in.
    fn lead_color(&self, theme: &Theme) -> String {
        match self.linkage_colors {
            LinkageColors::LocusZoom => LOCUSZOOM_LEAD.to_string(),
            LinkageColors::Ramp => theme.color(1).to_string(),
        }
    }

    /// Sets the text shown in the left gutter.
    pub fn label(mut self, label: impl Into<String>) -> Self {
        self.label = Some(label.into());
        self
    }

    /// Sets the band height in pixels.
    pub fn height(mut self, height: f64) -> Self {
        self.height = height.max(8.0);
        self
    }

    /// Alternates the point colour at each of these positions.
    ///
    /// For a figure whose axis is several sequences laid end to end: hand it
    /// [`Genome::boundaries`](crate::Genome::boundaries) and the chromosomes
    /// come out in alternating shades, which is the only thing telling a
    /// reader of a genome-wide plot where one ends and the next begins. A
    /// point past the last boundary keeps the last shade.
    pub fn bands(mut self, boundaries: impl Into<Vec<u64>>) -> Self {
        self.bands = boundaries.into();
        self.bands.sort_unstable();
        self
    }

    /// Which band a position falls in, counting from zero.
    pub fn band_of(&self, position: u64) -> usize {
        self.bands
            .iter()
            .rposition(|start| *start <= position)
            .unwrap_or(0)
    }

    /// Sets the radius of a point.
    ///
    /// Points are small on purpose: a Manhattan plot is read as a texture with
    /// towers in it, and a marker big enough to admire individually turns the
    /// texture into a smear.
    pub fn radius(mut self, radius: f64) -> Self {
        self.radius = radius.max(0.3);
        self
    }

    /// Pins the top of the y axis.
    pub fn max(mut self, max: f64) -> Self {
        self.max = Some(max);
        self.axis.max = Some(max);
        self
    }

    /// Uses a shared quantitative-axis contract for range, ticks, units and
    /// reference lines.
    pub fn axis(mut self, axis: QuantitativeAxis) -> Self {
        self.max = axis.max;
        self.unit = axis.unit.clone();
        self.axis = axis;
        self
    }

    /// Draws a horizontal line at `value` and colours what rises above it.
    ///
    /// The line is labelled with its value, as the axis writes its numbers;
    /// [`ManhattanTrack::threshold_label`] says something else, whether it is
    /// written before this or after.
    pub fn threshold(mut self, value: f64) -> Self {
        self.threshold = Some(value);
        self.threshold_p = None;
        self
    }

    /// Draws the line at the p-value `p`, on a track whose points are
    /// `-log10 p`, and labels it with the p-value, as `p = 1e-5`, unless
    /// [`ManhattanTrack::threshold_label`] says something else.
    ///
    /// A `p` outside nought to one is no p-value, and draws no line.
    pub fn p_value_threshold(mut self, p: f64) -> Self {
        if p > 0.0 && p <= 1.0 {
            self = self.threshold(-p.log10());
            self.threshold_p = Some(format!("p = {}", p_text(p)));
        }
        self
    }

    /// The usual genome-wide threshold, p = 5e-8, drawn at `-log10(5e-8)`,
    /// about 7.3.
    ///
    /// It is a Bonferroni correction for a million independent tests, which is
    /// the convention in human GWAS and frequently the wrong number everywhere
    /// else: what it should be follows from how many independent tests were
    /// really run, and a shorter genome or stronger linkage leaves far fewer
    /// than a million. Set your own if you know it.
    pub fn genome_wide_threshold(self) -> Self {
        self.p_value_threshold(5e-8)
    }

    /// Sets the words written on the threshold line, in place of its value
    /// or its p-value; an empty string writes none.
    ///
    /// It counts the same written before the threshold or after it. Setting
    /// the threshold cleared it, so the label written first was dropped and
    /// the line said its value.
    pub fn threshold_label(mut self, label: impl Into<String>) -> Self {
        self.threshold_label = Some(label.into());
        self
    }

    /// What the value axis measures, written under the track's name, such as
    /// `-log10 p`.
    pub fn axis_title(mut self, title: impl Into<String>) -> Self {
        self.title = Some(title.into());
        self
    }

    /// Sets the colour of points below the threshold.
    pub fn color(mut self, color: impl Into<String>) -> Self {
        self.color = Some(color.into());
        self
    }

    /// Sets the colour of points above it.
    pub fn significant_color(mut self, color: impl Into<String>) -> Self {
        self.significant_color = Some(color.into());
        self
    }

    /// Sets a unit suffix for the top tick's label.
    ///
    /// What the axis measures, such as `-log10 p`, is a title rather than a
    /// unit, and reads as one under the track's name:
    /// [`ManhattanTrack::axis_title`].
    pub fn unit(mut self, unit: impl Into<String>) -> Self {
        self.unit = unit.into();
        self.axis.unit = self.unit.clone();
        self
    }

    /// Draws or hides the value axis.
    pub fn show_scale(mut self, show: bool) -> Self {
        self.show_scale = show;
        self
    }

    /// The points in the track.
    pub fn points(&self) -> &[Association] {
        &self.points
    }

    /// Points at or above the threshold, in input order.
    ///
    /// Empty when no threshold was set, since without one no point is
    /// significant and calling some of them so would be an invention.
    #[must_use]
    pub fn significant(&self) -> Vec<Association> {
        let Some(threshold) = self.threshold else {
            return Vec::new();
        };
        self.points
            .iter()
            .filter(|p| p.value.is_finite() && p.value >= threshold)
            .copied()
            .collect()
    }

    /// Top of the axis: the pinned maximum, or the tallest point with a little
    /// headroom, or the threshold when every point is under it.
    fn ceiling(&self) -> f64 {
        if let Some(max) = self.axis.max.or(self.max) {
            return max.max(1e-9);
        }
        let tallest = self
            .points
            .iter()
            .map(|p| p.value)
            .filter(|v| v.is_finite())
            .fold(0.0f64, f64::max);
        let with_threshold = self.threshold.map_or(tallest, |t| tallest.max(t));
        (with_threshold * 1.08).max(1e-9)
    }

    /// The floor and ceiling points are plotted against, with a free ceiling
    /// rounded up to a value worth labelling.
    ///
    /// The rounding is the headroom, so it starts from the tallest point and
    /// the threshold themselves rather than from the ceiling [`Self::ceiling`]
    /// has already padded: padding and then rounding stacked the two, and an
    /// association peaking at ten was drawn against fifteen.
    fn range(&self) -> (f64, f64) {
        if self.axis.max.or(self.max).is_some() {
            return self.axis.resolve(0.0, self.ceiling());
        }
        self.range_to(self.tallest())
    }

    /// The floor and ceiling when the tallest point, or the threshold, is at
    /// `tallest`: the scale of this scan alone, or the one several share.
    fn range_to(&self, tallest: f64) -> (f64, f64) {
        let (floor, ceiling) = self.axis.resolve(0.0, tallest.max(1e-9));
        self.axis.nice(floor, ceiling)
    }

    /// The tallest point, or the threshold if that is higher.
    fn tallest(&self) -> f64 {
        let tallest = self
            .points
            .iter()
            .map(|p| p.value)
            .filter(|v| v.is_finite())
            .fold(0.0f64, f64::max);
        self.threshold.map_or(tallest, |t| tallest.max(t))
    }
}

impl Track for ManhattanTrack {
    fn noun(&self) -> &str {
        "an association scan"
    }

    fn height(&self, _scale: &Scale) -> f64 {
        self.height
    }

    fn label(&self) -> Option<&str> {
        self.label.as_deref()
    }

    fn axis_title(&self) -> Option<&str> {
        (self.show_scale && !self.points.is_empty())
            .then_some(self.title.as_deref())
            .flatten()
    }

    fn footnotes(
        &self,
        _region: &crate::region::Region,
        _px_per_bp: f64,
        _theme: &Theme,
    ) -> Vec<String> {
        self.footnotes.clone()
    }

    /// How many variants in view the linkage gives no r² for, where the
    /// points are coloured by it: a linkage file cut to a window narrower
    /// than the scan's leaves the rest of the scan open rings.
    fn notes(
        &self,
        region: &crate::region::Region,
        _px_per_bp: f64,
        _theme: &Theme,
    ) -> Vec<String> {
        let mut notes = self
            .threshold_out_of_reach()
            .into_iter()
            .collect::<Vec<_>>();
        let unknown = self.without_linkage(region);
        let Some(lead) = self.lead.filter(|_| unknown > 0) else {
            return notes;
        };
        let drawn = self
            .points
            .iter()
            .filter(|point| region.contains(point.pos) && point.value.is_finite())
            .filter(|point| point.pos != lead)
            .count();
        let group = crate::track::axis::group_thousands;
        let drawn_as = match self.linkage_colors {
            LinkageColors::LocusZoom => "grey",
            LinkageColors::Ramp => "as open rings",
        };
        notes.push(format!(
            "{} of {} variants in view have no r² with {}, and are drawn {drawn_as}",
            group(unknown as u64),
            group(drawn as u64),
            self.lead_text(lead)
        ));
        notes
    }

    /// The ramp of linkage with the lead, and the lead itself, where the
    /// points are coloured by it.
    fn key(
        &self,
        region: &crate::region::Region,
        _px_per_bp: f64,
        theme: &Theme,
    ) -> Option<crate::track::legend::Legend> {
        let rate = (!self.recombination.is_empty()).then(|| {
            crate::track::legend::Legend::new().line(
                format!("recombination, {RATE_UNIT}"),
                Self::rate_color(theme),
            )
        });
        let Some(lead) = self.lead else {
            return rate;
        };
        let title = format!("r² with {}", self.lead_text(lead));
        let key = match self.linkage_colors {
            // The five bins, low to high, each as the point it colours.
            LinkageColors::LocusZoom => crate::track::legend::Legend::new().steps(
                title,
                LOCUSZOOM
                    .iter()
                    .zip(LOCUSZOOM_BINS)
                    .map(|((_, color), values)| (*color, values)),
                crate::track::legend::Marker::Dot,
            ),
            LinkageColors::Ramp => crate::track::legend::Legend::new().ramp(
                title,
                Self::ramp_color(0.0, theme),
                Self::ramp_color(1.0, theme),
                "0",
                "1",
            ),
        };
        // The diamond is keyed where one is drawn: a lead the scan did not
        // test, or one outside the window, has none.
        let drawn = region.contains(lead)
            && self
                .points
                .iter()
                .any(|point| point.pos == lead && point.value.is_finite());
        let key = if drawn {
            key.symbol("lead variant", self.lead_color(theme), Symbol::Diamond)
        } else {
            key
        };
        let unknown = self.without_linkage(region);
        let key = if unknown > 0 {
            let said = format!(
                "no r² ({})",
                crate::track::axis::group_thousands(unknown as u64)
            );
            match self.linkage_colors {
                LinkageColors::LocusZoom => key.dot(said, LOCUSZOOM_UNKNOWN),
                LinkageColors::Ramp => key.marked(
                    said,
                    theme.muted.clone(),
                    crate::track::legend::Marker::Ring,
                ),
            }
        } else {
            key
        };
        Some(match rate {
            Some(rate) => key.and(&rate),
            None => key,
        })
    }

    /// Room for the labels of the axis, the `+` of a pinned top the scan
    /// runs past among them wherever it does, so a zoom that leaves the
    /// peak out keeps the same strip.
    fn y_axis_width(&self, theme: &Theme) -> f64 {
        if !self.show_scale || self.points.is_empty() {
            return 0.0;
        }
        let (floor, ceiling) = self.range();
        let past = self
            .points
            .iter()
            .any(|point| point.value.is_finite() && point.value > ceiling);
        let (_, labels) = cut_ticks(
            &self.axis,
            self.axis.values(floor, ceiling),
            (floor, ceiling),
            (false, past),
        );
        let size = theme.font_size - 1.0;
        labels
            .iter()
            .map(|label| crate::svg::text_width(label, size))
            .fold(0.0f64, f64::max)
            + 8.0
    }

    fn y_axis_width_over(&self, theme: &Theme, _low: f64, high: f64) -> f64 {
        if !self.show_scale || self.points.is_empty() {
            return 0.0;
        }
        let (floor, ceiling) = self.range_to(high);
        self.axis.label_room(floor, ceiling, theme.font_size - 1.0) + 8.0
    }

    /// Its statistic, by the title of its axis: two scans of p-values read
    /// off one ceiling, and a scan of p-values never off the scale of a
    /// statistic drawn as it stands.
    fn extent(&self, _region: &Region) -> Option<Extent> {
        if self.axis.max.or(self.max).is_some() || self.points.is_empty() {
            return None;
        }
        let mut measure = String::from("association");
        if let Some(title) = &self.title {
            measure.push_str(" in ");
            measure.push_str(title);
        }
        Some(Extent::new(measure, 0.0, self.tallest()))
    }

    /// Room on the right for the scale the recombination rate is read off,
    /// and its unit over it.
    fn right_axis_width(&self, theme: &Theme) -> f64 {
        if !self.show_scale || self.points.is_empty() {
            return 0.0;
        }
        let Some((axis, top)) = self.rate_scale() else {
            return 0.0;
        };
        let size = theme.font_size - 1.0;
        axis.label_room(0.0, top, size)
            + crate::svg::text_width(&format!(" {RATE_UNIT}"), size)
            + 8.0
    }

    fn draw(&self, ctx: &mut DrawContext<'_>) {
        let band = ctx.band;
        let baseline = band.bottom();
        ctx.svg.line(
            band.x,
            baseline - 0.5,
            band.right(),
            baseline - 0.5,
            &ctx.theme.rule,
            ctx.theme.tokens.hairline,
        );

        if self.points.is_empty() {
            return;
        }
        let (floor, ceiling) = match ctx.extent {
            Some((_, high)) => self.range_to(high),
            None => self.range(),
        };
        let y_of =
            |value: f64| baseline - ((value - floor) / (ceiling - floor)).clamp(0.0, 1.0) * band.h;
        let size = ctx.theme.font_size - 1.0;
        // Where a pinned top below the scan cuts points short, in view: they
        // are drawn on the top edge, which reads as a value measured there,
        // so the top label says `5+` and the alert colour strikes the edge
        // over each of them, as a coverage profile cut short is struck.
        let cut: Vec<f64> = self
            .points
            .iter()
            .filter(|point| ctx.region.contains(point.pos))
            .filter(|point| point.value.is_finite() && point.value > ceiling)
            .map(|point| ctx.scale.x_center(point.pos))
            .collect();
        let (ticks, labels) = cut_ticks(
            &self.axis,
            self.axis.values(floor, ceiling),
            (floor, ceiling),
            (false, !cut.is_empty()),
        );
        let shown = legible_ticks(&ticks, y_of, size);

        for &value in shown.iter().filter(|&&value| value > floor) {
            ctx.svg.line(
                band.x,
                y_of(value),
                band.right(),
                y_of(value),
                &ctx.theme.rule,
                ctx.theme.tokens.hairline,
            );
        }

        let plain = self
            .color
            .clone()
            .unwrap_or_else(|| ctx.theme.muted.clone());
        let significant = self
            .significant_color
            .clone()
            .unwrap_or_else(|| ctx.theme.color(1).to_string());

        if let Some(threshold) = self.threshold {
            if threshold >= floor && threshold <= ceiling {
                let y = y_of(threshold);
                ctx.svg.line_pattern(
                    band.x,
                    y,
                    band.right(),
                    y,
                    &significant,
                    ctx.theme.tokens.stroke,
                    LinePattern::Dashed,
                );
            }
        }

        for reference in &self.axis.references {
            if !reference.value.is_finite() || reference.value < floor || reference.value > ceiling
            {
                continue;
            }
            let style = ctx.theme.mark_style(reference.emphasis);
            let color = if reference.emphasis == Emphasis::Alert {
                &significant
            } else {
                &ctx.theme.muted
            };
            ctx.svg.line_pattern(
                band.x,
                y_of(reference.value),
                band.right(),
                y_of(reference.value),
                color,
                style.stroke_width,
                reference.pattern,
            );
        }

        // The recombination rate under the points, as steps: a map's rate
        // holds from one of its positions to the next. A gap between spans is
        // a stretch the map says nothing about, and the line breaks there.
        let rate_scale = self.rate_scale();
        if let Some((_, top)) = rate_scale {
            let rate_y = |rate: f64| baseline - (rate / top).clamp(0.0, 1.0) * band.h;
            let color = Self::rate_color(ctx.theme);
            let mut line: Vec<(f64, f64)> = Vec::new();
            let mut reached: Option<u64> = None;
            for &(start, end, rate) in &self.recombination {
                let (from, to) = (start.max(ctx.region.start()), end.min(ctx.region.end()));
                if from >= to {
                    continue;
                }
                if reached.is_some_and(|reached| reached != from) {
                    ctx.svg.polyline(&line, &color, ctx.theme.tokens.stroke);
                    line.clear();
                }
                let y = rate_y(rate);
                line.push((ctx.scale.x(from), y));
                line.push((ctx.scale.x(to), y));
                reached = Some(to);
            }
            ctx.svg.polyline(&line, &color, ctx.theme.tokens.stroke);
        }

        // A point drawn over one of its own look on the same pixel is the same
        // ink twice, which adds an element to the document and nothing to the
        // picture, and a scan is usually far denser than its pixels. So each
        // pixel keeps one point of each look, and the one kept is the last,
        // since the last was on top: keeping the first would bring a hit in
        // front of a miss that was drawn over it. Measured on a hundred
        // thousand tests over a megabase, 101,385 elements and 5.9 MB became
        // 10,996 elements and 0.6 MB.
        let mut taken: BTreeSet<(i64, i64, bool, u8, bool, u8)> = BTreeSet::new();
        let mut kept: Vec<(f64, f64, bool, Symbol, bool, Option<f64>)> = Vec::new();
        let mut lead_at: Option<(f64, f64)> = None;
        for point in self.points.iter().rev() {
            if !ctx.region.contains(point.pos) || !point.value.is_finite() {
                continue;
            }
            let (x, y) = (ctx.scale.x_center(point.pos), y_of(point.value));
            // Coloured by linkage, a point is a circle of its r², and the
            // lead is drawn last, over everything, as a diamond of its own.
            if self.lead.is_some() {
                if Some(point.pos) == self.lead {
                    lead_at.get_or_insert((x, y));
                    continue;
                }
                let r2 = self.linkage.get(&point.pos).copied();
                // One point a pixel for each shade the ramp can show apart,
                // or each bin.
                let shade = r2.map_or(u8::MAX, |r2| match self.linkage_colors {
                    LinkageColors::LocusZoom => Self::bin(r2) as u8,
                    LinkageColors::Ramp => (r2 * 32.0).round() as u8,
                });
                let pixel = (x.round() as i64, y.round() as i64);
                if taken.insert((pixel.0, pixel.1, false, 0, false, shade)) {
                    kept.push((x, y, false, Symbol::Circle, false, Some(r2.unwrap_or(-1.0))));
                }
                continue;
            }
            let above = self.threshold.is_some_and(|t| point.value >= t);
            // A hit looks the same in every band. A miss takes the shape of its
            // band, and every other sequence a shade lighter, which is what
            // separates one chromosome from the next when the axis is all of
            // them.
            let (symbol, lighter) = if above {
                (Symbol::Diamond, false)
            } else {
                let nth = self.band_of(point.pos);
                (ctx.theme.symbol(nth), self.bands.len() > 1 && nth % 2 == 1)
            };
            let pixel = (x.round() as i64, y.round() as i64);
            if taken.insert((pixel.0, pixel.1, above, symbol as u8, lighter, 0)) {
                kept.push((x, y, above, symbol, lighter, None));
            }
        }

        let shaded = mix(&plain, ctx.theme.surface(), 0.42);
        let radius = self.radius * ctx.visual_scale;
        // Weakest drawn first, so a point in strong linkage is never under one
        // in weak linkage on the same spot: sorted strongest first here, as
        // the loop below walks the list from its end.
        if self.lead.is_some() {
            kept.sort_by(|a, b| b.5.unwrap_or(-1.0).total_cmp(&a.5.unwrap_or(-1.0)));
        }
        // The hits are drawn after every miss, their rings in a pass of their
        // own under every hit's fill, so a tower of hits is one shape in the
        // hit colour with one ring round its edge. A ring and a fill at a time,
        // each ring was laid over the hits beneath it, and a dense tower read
        // as hatched in the colour of the page rather than solid.
        let mut hits: Vec<(f64, f64, Symbol)> = Vec::new();
        for &(x, y, above, symbol, lighter, r2) in kept.iter().rev() {
            if let Some(r2) = r2 {
                // A locus is a few dozen points rather than a genome's
                // texture, and each is read for its colour, so each is bigger.
                let size = radius * 1.35 + ctx.theme.tokens.hairline * 0.5;
                // A variant the linkage file gives no r² for is keyed apart:
                // grey among the bins, which give no r² a grey, and an open
                // ring on the ramp. Filled a shade lighter than the ramp's
                // weakest linkage, five of them read as r² of nought:
                // #c1becf against #b5b2c6, and nothing in the key said
                // otherwise.
                if r2 < 0.0 {
                    match self.linkage_colors {
                        LinkageColors::LocusZoom => ctx.svg.symbol_ringed(
                            x,
                            y,
                            size,
                            symbol,
                            LOCUSZOOM_UNKNOWN,
                            ctx.theme.surface(),
                            ctx.theme.tokens.hairline * 0.6,
                        ),
                        LinkageColors::Ramp => {
                            let edge = ctx.theme.tokens.stroke;
                            ctx.svg.circle_ringed(
                                x,
                                y,
                                size - edge,
                                ctx.theme.surface(),
                                &ctx.theme.muted,
                                edge,
                            );
                        }
                    }
                    continue;
                }
                let color = self.linkage_color(r2, ctx.theme);
                ctx.svg.symbol_ringed(
                    x,
                    y,
                    size,
                    symbol,
                    &color,
                    ctx.theme.surface(),
                    ctx.theme.tokens.hairline * 0.6,
                );
                continue;
            }
            if above {
                hits.push((x, y, symbol));
            } else {
                let color = if lighter { &shaded } else { &plain };
                ctx.svg.symbol(x, y, radius, symbol, color);
            }
        }
        // A hit is worth a ring, so it stays a point where the texture around
        // it is densest.
        let ring = ctx.theme.tokens.hairline;
        for &(x, y, symbol) in &hits {
            ctx.svg
                .symbol(x, y, radius + ring * 2.0, symbol, ctx.theme.surface());
        }
        for &(x, y, symbol) in &hits {
            ctx.svg.symbol(x, y, radius + ring, symbol, &significant);
        }
        let rule = ctx.theme.tokens.stroke * 1.25;
        for (from, to) in runs_of(cut, radius + ring * 2.0) {
            ctx.svg.line(
                from,
                band.y + rule / 2.0,
                to,
                band.y + rule / 2.0,
                ctx.theme.color(1),
                rule,
            );
        }

        // The lead over everything, with its place above it, so the tower
        // says which variant the colours are read against.
        if let (Some((x, y)), Some(lead)) = (lead_at, self.lead) {
            let lead_radius = radius * 1.9;
            let place = crate::track::axis::group_thousands(lead.saturating_add(1));
            ctx.svg.begin_titled(&match &self.lead_name {
                Some(name) => format!("lead variant {name} at {place}"),
                None => format!("lead variant {place}"),
            });
            let lead_color = self.lead_color(ctx.theme);
            ctx.svg.symbol_ringed(
                x,
                y,
                lead_radius,
                Symbol::Diamond,
                &lead_color,
                ctx.theme.surface(),
                ctx.theme.tokens.hairline,
            );
            ctx.svg.end_group();
            let text = self.lead_text(lead);
            let above = y - lead_radius - ctx.theme.tokens.row_gap;
            // Under the diamond where there is no room over it.
            let baseline_y = if above - size * 0.8 >= band.y {
                above
            } else {
                y + lead_radius + ctx.theme.tokens.row_gap + size * 0.8
            };
            // Its name in the ink of the text among the bins, as LocusZoom
            // writes it: the purple stands 3.1 to 1 against the dark page,
            // which a mark clears and a word of this size does not.
            let ink = match self.linkage_colors {
                LinkageColors::LocusZoom => &ctx.theme.foreground,
                LinkageColors::Ramp => &lead_color,
            };
            // Over a halo of the page: the lead stands in the thick of its
            // peak, and its name was written across its neighbours.
            ctx.svg.text_haloed(
                x,
                baseline_y,
                &text,
                ink,
                ctx.theme.surface(),
                size,
                Anchor::Middle,
                false,
            );
        }

        // The rate's own scale on the right, in the line's colour, with its
        // unit after the highest number, so each number sits level with its
        // value and the unit costs no line of its own.
        if let (Some((axis, top)), true) = (rate_scale, ctx.right_axis.w > 0.0) {
            let rate_y = |rate: f64| baseline - (rate / top).clamp(0.0, 1.0) * band.h;
            let ticks = axis.values(0.0, top);
            let shown = legible_ticks(&ticks, rate_y, size);
            let highest = shown.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let left = ctx.right_axis.x + 4.0;
            let color = Self::rate_color(ctx.theme);
            for (value, label) in ticks.iter().zip(axis.labels(&ticks)) {
                if !shown.contains(value) {
                    continue;
                }
                let label = if *value == highest {
                    format!("{label} {RATE_UNIT}")
                } else {
                    label
                };
                ctx.svg.text(
                    left,
                    (rate_y(*value) + size * 0.35)
                        .max(band.y + size)
                        .min(baseline - size * 0.22),
                    &label,
                    &color,
                    size,
                    Anchor::Start,
                );
            }
        }

        if self.show_scale && ctx.axis.w > 0.0 {
            let right = ctx.axis.right() - 4.0;
            for (value, label) in ticks.iter().zip(labels) {
                if !shown.contains(value) {
                    continue;
                }
                ctx.svg.text(
                    right,
                    (y_of(*value) + size * 0.35)
                        .max(band.y + size)
                        .min(baseline - size * 0.22),
                    &label,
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

        // Last, so no point is drawn over the words. A dashed line with
        // nothing on it was a line the reader had to be told the meaning of.
        if let (Some(threshold), Some(text)) = (self.threshold, self.threshold_text()) {
            if threshold >= floor && threshold <= ceiling {
                // Over the line where a line of text fits there, and under it
                // where the line runs along the top of the band, rather than
                // pushed down onto the line and struck through by it.
                let y = y_of(threshold);
                let gap = ctx.theme.tokens.row_gap;
                let baseline = if y - gap - size * 0.8 >= band.y {
                    y - gap
                } else {
                    y + gap + size * 0.8
                };
                ctx.svg.text(
                    band.x + ctx.theme.tokens.label_gap,
                    baseline,
                    &text,
                    &significant,
                    size,
                    Anchor::Start,
                );
            }
        }
    }
}

impl ManhattanTrack {
    /// What is said of a threshold above a pinned top of the scale, whose
    /// line is not drawn: `--max 5` under `--threshold genome-wide` dropped
    /// the line at 7.3 and its `p = 5e-8` without a word.
    fn threshold_out_of_reach(&self) -> Option<String> {
        let threshold = self.threshold?;
        self.axis.max.or(self.max)?;
        let (_, ceiling) = self.range();
        if threshold <= ceiling {
            return None;
        }
        let at = self
            .threshold_p
            .clone()
            .unwrap_or_else(|| self.axis.format.format(threshold));
        Some(format!(
            "the threshold at {at} is above the top of the scale, {}, and its line is not \
             drawn",
            self.axis.format.format(ceiling)
        ))
    }

    /// The words on the threshold line: what was set, or the p-value it was
    /// put at, or the value as the axis writes its numbers, and none for an
    /// empty label.
    fn threshold_text(&self) -> Option<String> {
        let value = self.threshold?;
        match (&self.threshold_label, &self.threshold_p) {
            (Some(label), _) if label.is_empty() => None,
            (Some(label), _) => Some(label.clone()),
            (None, Some(p)) => Some(p.clone()),
            (None, None) => Some(self.axis.format.format(value)),
        }
    }
}

/// What a recombination rate is counted in, written after the highest number
/// of its scale and in the key.
const RATE_UNIT: &str = "cM/Mb";

/// The stretches of x that marks at `xs`, each `half` either side of its
/// centre, cover, those that touch joined into one.
fn runs_of(mut xs: Vec<f64>, half: f64) -> Vec<(f64, f64)> {
    xs.sort_by(f64::total_cmp);
    let mut runs: Vec<(f64, f64)> = Vec::new();
    for x in xs {
        match runs.last_mut() {
            Some((_, to)) if x - half <= *to => *to = (*to).max(x + half),
            _ => runs.push((x - half, x + half)),
        }
    }
    runs
}

/// A p-value as it is usually written: `0.05` and `0.001` as they are, and
/// smaller ones in scientific notation, `5e-8`.
fn p_text(p: f64) -> String {
    if p >= 1e-3 {
        format!("{p}")
    } else {
        format!("{p:e}")
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::figure::Figure;
    use crate::region::Region;

    fn region() -> Region {
        Region::new("chr1", 0, 10_000).unwrap()
    }

    #[test]
    fn two_scans_share_one_ceiling_when_asked() {
        let low = ManhattanTrack::new(vec![
            Association::new(2_000, 3.0),
            Association::new(6_000, 7.3),
        ]);
        let high = ManhattanTrack::new(vec![Association::new(3_000, 12.5)]);
        let (_, top) = high.range_to(12.5);
        let shared = Figure::new(region())
            .push(low.clone())
            .push(high.clone())
            .same_scale()
            .to_svg();
        let pinned = Figure::new(region())
            .push(low.clone().max(top))
            .push(high.clone().max(top))
            .to_svg();
        assert_eq!(shared, pinned);
        assert_ne!(shared, Figure::new(region()).push(low).push(high).to_svg());
    }

    /// A recombination rate laid over a scan is a line under the points, read
    /// off a scale of its own on the right, which the figure makes room for,
    /// and the key names it.
    #[test]
    fn a_recombination_rate_is_laid_over_the_scan_with_a_scale_on_the_right() {
        let points = vec![Association::new(2_000, 3.0), Association::new(6_000, 8.0)];
        let plain = ManhattanTrack::new(points.clone());
        let theme = Theme::light();
        assert_eq!(plain.right_axis_width(&theme), 0.0, "no rate, no room");
        let overlaid = ManhattanTrack::new(points).recombination(vec![
            (0, 4_000, 2.0),
            (4_000, 5_000, 38.0),
            (7_000, 10_000, 1.0),
            (8_000, 8_000, 99.0),
        ]);
        assert!(overlaid.right_axis_width(&theme) > 0.0);
        let svg = Figure::new(region())
            .show_region_label(false)
            .push(overlaid.clone())
            .to_svg();
        // Two lines, since the map says nothing between 5,000 and 7,000, and
        // the empty span is left out.
        let lines = crate::track::polylines(&svg);
        assert_eq!(lines.len(), 2, "{lines:?}");
        assert_eq!(lines[0].len(), 4, "two steps: {lines:?}");
        assert!(
            svg.contains(">40 cM/Mb</text>"),
            "the unit after the top number"
        );
        // Under the points: the line comes before the first of them.
        assert!(svg.find("<polyline").unwrap() < svg.find("<circle").unwrap());
        let key = overlaid.key(&region(), 1.0, &theme).unwrap();
        assert!(
            key.items().iter().any(|item| matches!(item,
                crate::track::legend::LegendItem::Key { label, .. } if label == "recombination, cM/Mb")),
            "{:?}",
            key.items()
        );
        // The band ends where the scale on the right begins, for every track,
        // and the scale is inside the image, which keeps its width.
        let (with, _) = Figure::new(region()).push(overlaid.clone()).dimensions();
        let (without, _) = Figure::new(region()).push(plain).dimensions();
        assert_eq!(with, without, "the image keeps its width");
        let size = theme.font_size - 1.0;
        let label = svg
            .split("<text ")
            .find(|text| text.contains(">40 cM/Mb</text>"))
            .unwrap();
        let x: f64 = label
            .split("x=\"")
            .nth(1)
            .and_then(|rest| rest.split('"').next())
            .and_then(|x| x.parse().ok())
            .unwrap();
        assert!(
            x + crate::svg::text_width("40 cM/Mb", size) <= with,
            "the scale runs off the image at {x}"
        );
        let stacked = Figure::new(region())
            .push(overlaid)
            .push(crate::track::CoverageTrack::new(0, vec![1.0; 10_000]))
            .to_svg();
        assert!(stacked.contains(">40 cM/Mb</text>"));
    }

    /// A variant the linkage gives no r² for is keyed and counted apart: an
    /// open ring on the ramp, and grey among the bins, which give no r² a
    /// grey. Filled a shade off the ramp's weakest linkage, five of them read
    /// as r² of nought, and nothing said they had none.
    #[test]
    fn a_variant_with_no_r2_is_drawn_apart_keyed_and_counted() {
        let theme = Theme::light();
        let points = vec![
            Association::new(1_000, 2.0),
            Association::new(3_000, 3.0),
            Association::new(4_999, 9.0),
            Association::new(7_000, 4.0),
        ];
        let binned = ManhattanTrack::new(points)
            .linkage(4_999, vec![(1_000, 0.0), (3_000, 0.6)])
            .lead_name("snp1");
        let track = binned.clone().linkage_colors(LinkageColors::Ramp);
        let figure = Figure::new(region())
            .show_region_label(false)
            .push(track.clone());
        let svg = figure.to_svg();
        // The ring: an edge in the muted ink round a disc of the page.
        let ring = format!("fill=\"{}\"/><circle", theme.muted);
        assert_eq!(svg.matches(&ring).count(), 1, "{svg}");
        let key = track.key(&region(), 1.0, &theme).unwrap();
        assert!(
            key.items().iter().any(|item| matches!(item,
                crate::track::legend::LegendItem::Key { label, marker, .. }
                    if label == "no r² (1)" && *marker == crate::track::legend::Marker::Ring)),
            "{:?}",
            key.items()
        );
        assert_eq!(
            figure.notes(),
            ["1 of 3 variants in view have no r² with snp1, and are drawn as open rings"]
        );
        let figure = Figure::new(region())
            .show_region_label(false)
            .push(binned.clone());
        let svg = figure.to_svg();
        assert_eq!(svg.matches(&ring).count(), 0, "{svg}");
        assert_eq!(
            svg.matches(&format!("fill=\"{LOCUSZOOM_UNKNOWN}\""))
                .count(),
            1
        );
        let key = binned.key(&region(), 1.0, &theme).unwrap();
        assert!(
            key.items().iter().any(|item| matches!(item,
                crate::track::legend::LegendItem::Key { label, marker, color }
                    if label == "no r² (1)"
                        && *marker == crate::track::legend::Marker::Dot
                        && color == LOCUSZOOM_UNKNOWN)),
            "{:?}",
            key.items()
        );
        assert_eq!(
            figure.notes(),
            ["1 of 3 variants in view have no r² with snp1, and are drawn grey"]
        );
        // Every variant given an r², nothing is keyed or said.
        let whole = ManhattanTrack::new(vec![
            Association::new(1_000, 2.0),
            Association::new(4_999, 9.0),
        ])
        .linkage(4_999, vec![(1_000, 0.2)]);
        let key = whole.key(&region(), 1.0, &theme).unwrap();
        assert!(
            !key.items().iter().any(|item| matches!(item,
                crate::track::legend::LegendItem::Key { label, .. } if label.starts_with("no r²"))),
            "{:?}",
            key.items()
        );
        assert!(Figure::new(region()).push(whole).notes().is_empty());
    }

    /// A scan coloured by its linkage with a lead is drawn as LocusZoom draws
    /// one: five bins of r² in its colours, keyed as five swatches under the
    /// lead's name, and the lead a purple diamond. A continuous ramp from grey
    /// to blue put an r² of 0.6 and one of 0.91 a shade apart, where a reader
    /// of a regional plot looks for orange and red.
    #[test]
    fn a_scan_coloured_by_linkage_is_drawn_in_locuszoom_s_five_bins() {
        let r2 = [0.0, 0.19, 0.2, 0.39, 0.4, 0.6, 0.79, 0.8, 1.0];
        let mut points: Vec<Association> = (0..r2.len() as u64)
            .map(|at| Association::new(500 + at * 1_000, 2.0 + at as f64 * 0.5))
            .collect();
        points.push(Association::new(9_900, 9.0));
        let linkage: Vec<(u64, f64)> = r2
            .iter()
            .enumerate()
            .map(|(at, r2)| (500 + at as u64 * 1_000, *r2))
            .collect();
        let track = ManhattanTrack::new(points)
            .linkage(9_900, linkage)
            .lead_name("rs9");
        let svg = Figure::new(region()).push(track.clone()).to_svg();
        let fills: Vec<&str> = svg
            .split("<circle ")
            .skip(1)
            .filter_map(|circle| circle.split("fill=\"").nth(1)?.split('"').next())
            .filter(|fill| *fill != "#ffffff")
            .collect();
        let expected = [
            "#357ebd", "#357ebd", "#46b8da", "#46b8da", "#5cb85c", "#eea236", "#eea236", "#d43f3a",
            "#d43f3a",
        ];
        let mut sorted = fills.clone();
        sorted.sort_unstable();
        let mut wanted = expected.to_vec();
        wanted.sort_unstable();
        assert_eq!(sorted, wanted, "{fills:?}");
        // The lead is LocusZoom's purple diamond, named in the ink of text.
        assert!(
            svg.contains(&format!("fill=\"{LOCUSZOOM_LEAD}\"/></g>")),
            "{svg}"
        );
        let theme = Theme::light();
        assert!(
            svg.contains(&format!(
                "fill=\"{}\" font-size=\"10.5\" text-anchor=\"middle\">rs9</text>",
                theme.foreground
            )),
            "{svg}"
        );
        let key = track.key(&region(), 1.0, &theme).unwrap();
        let [crate::track::legend::LegendItem::Steps {
            label,
            steps,
            marker,
        }, lead] = key.items()
        else {
            panic!("{:?}", key.items());
        };
        assert_eq!(label, "r² with rs9");
        assert_eq!(*marker, crate::track::legend::Marker::Dot);
        let named: Vec<(&str, &str)> = steps
            .iter()
            .map(|(color, values)| (color.as_str(), values.as_str()))
            .collect();
        assert_eq!(
            named,
            [
                ("#357ebd", "< 0.2"),
                ("#46b8da", "0.2–0.4"),
                ("#5cb85c", "0.4–0.6"),
                ("#eea236", "0.6–0.8"),
                ("#d43f3a", "≥ 0.8"),
            ]
        );
        assert!(matches!(lead,
            crate::track::legend::LegendItem::Key { label, color, .. }
                if label == "lead variant" && color == LOCUSZOOM_LEAD));
        // The ramp is there for a reader who wants the r² itself.
        let ramped = Figure::new(region())
            .push(track.linkage_colors(LinkageColors::Ramp))
            .to_svg();
        for color in expected {
            assert!(!ramped.contains(color), "{color} on the ramp");
        }
    }

    /// A name the same as the axis's title is said once: `--label '-log10
    /// p'` on a scan of p-values printed `-log10 p` twice, one line over the
    /// other. A name of its own keeps the title under it.
    #[test]
    fn a_name_that_is_the_axis_title_is_written_once() {
        let drawn = |label: &str| {
            let track = ManhattanTrack::new(vec![Association::new(1_000, 4.0)])
                .axis_title("-log10 p")
                .label(label);
            Figure::new(region()).push(track).to_svg()
        };
        assert_eq!(drawn("-log10 p").matches(">-log10 p</text>").count(), 1);
        let named = drawn("GWAS");
        assert!(named.contains(">GWAS</text>"), "{named}");
        assert_eq!(named.matches(">-log10 p</text>").count(), 1, "{named}");
    }

    /// A lead with a name is called by it, over its diamond, in its tooltip
    /// and in the key, where its position was written.
    #[test]
    fn a_named_lead_is_called_by_its_name() {
        let points = vec![Association::new(4_999, 9.0), Association::new(6_000, 3.0)];
        let track = ManhattanTrack::new(points)
            .linkage(4_999, vec![(6_000, 0.4)])
            .lead_name("rs1234");
        let svg = Figure::new(region())
            .show_region_label(false)
            .push(track.clone())
            .to_svg();
        assert!(svg.contains(">rs1234</text>"), "{svg}");
        assert!(svg.contains("lead variant rs1234 at 5,000"), "{svg}");
        let key = track.key(&region(), 1.0, &Theme::light()).unwrap();
        assert!(
            key.items().iter().any(|item| matches!(item,
                crate::track::legend::LegendItem::Steps { label, .. } if label == "r² with rs1234")),
            "{:?}",
            key.items()
        );
        let key = track
            .linkage_colors(LinkageColors::Ramp)
            .key(&region(), 1.0, &Theme::light())
            .unwrap();
        assert!(
            key.items().iter().any(|item| matches!(item,
                crate::track::legend::LegendItem::Ramp { label, .. } if label == "r² with rs1234")),
            "{:?}",
            key.items()
        );
        // An empty name leaves the position.
        let unnamed = ManhattanTrack::new(vec![Association::new(4_999, 9.0)])
            .linkage(4_999, Vec::new())
            .lead_name(" ");
        let svg = Figure::new(region()).push(unnamed).to_svg();
        assert!(svg.contains(">5,000</text>"), "{svg}");
    }

    #[test]
    fn a_p_value_becomes_minus_log10_of_itself() {
        assert!((Association::from_p_value(0, 0.1).value - 1.0).abs() < 1e-12);
        assert!((Association::from_p_value(0, 1e-8).value - 8.0).abs() < 1e-12);
        assert_eq!(Association::from_p_value(0, 1.0).value, 0.0);
    }

    #[test]
    fn a_p_value_of_zero_stays_finite() {
        let point = Association::from_p_value(0, 0.0);
        assert!(point.value.is_finite());
        assert!(
            point.value > 300.0,
            "and is still enormous: {}",
            point.value
        );
    }

    /// A number that is no p-value is no test, and is left out of the scan.
    /// A negative one was floored as a nought is and drew the strongest hit
    /// the track can show, which stretched the axis to 300 and flattened
    /// every real hit; a NaN was a test at p = 1 on the baseline; a 2 hung
    /// under it.
    #[test]
    fn a_value_that_is_no_p_value_has_no_point() {
        for p in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -9.0, -0.5, 2.0] {
            assert!(Association::from_p_value(7, p).value.is_nan(), "{p}");
        }
        let scan = vec![
            Association::from_p_value(2_000, 1e-9),
            Association::from_p_value(4_000, -9.0),
            Association::from_p_value(6_000, f64::NAN),
            Association::from_p_value(8_000, 2.0),
        ];
        let svg = Figure::new(region())
            .push(ManhattanTrack::new(scan))
            .to_svg();
        assert_eq!(svg.matches("<circle").count(), 1, "{svg}");
        assert!(
            svg.contains(">10</text>"),
            "the axis tops out over 9: {svg}"
        );
        assert!(!svg.contains(">300</text>"), "{svg}");
    }

    #[test]
    fn the_genome_wide_threshold_is_the_conventional_one() {
        let track = ManhattanTrack::new(Vec::new()).genome_wide_threshold();
        let threshold = track.threshold.unwrap();
        assert!((threshold - 7.30103).abs() < 1e-5, "got {threshold}");
    }

    #[test]
    fn banding_alternates_at_each_boundary() {
        let track = ManhattanTrack::new(Vec::new()).bands(vec![0u64, 1_000, 1_600]);
        assert_eq!(track.band_of(0), 0);
        assert_eq!(track.band_of(999), 0);
        assert_eq!(track.band_of(1_000), 1);
        assert_eq!(track.band_of(1_599), 1);
        assert_eq!(track.band_of(9_000), 2, "past the last boundary");
        // Boundaries arrive in whatever order they are given.
        assert_eq!(
            ManhattanTrack::new(Vec::new())
                .bands(vec![1_600u64, 0, 1_000])
                .band_of(1_200),
            1
        );
    }

    #[test]
    fn banded_sequences_come_out_in_two_shades() {
        let points = vec![Association::new(10, 3.0), Association::new(1_200, 3.0)];
        let plain = Figure::new(Region::new("genome", 0, 2_000).unwrap())
            .show_region_label(false)
            .push(ManhattanTrack::new(points.clone()))
            .to_svg();
        let banded = Figure::new(Region::new("genome", 0, 2_000).unwrap())
            .show_region_label(false)
            .push(ManhattanTrack::new(points).bands(vec![0u64, 1_000]))
            .to_svg();
        assert_ne!(plain, banded, "nothing alternated");
        let base = Theme::light().muted;
        assert!(banded.contains(&mix(&base, Theme::light().surface(), 0.42)));
    }

    #[test]
    fn one_boundary_is_not_a_banding() {
        // A single sequence has nothing to alternate with.
        let points = vec![Association::new(10, 3.0)];
        let one = Figure::new(Region::new("genome", 0, 2_000).unwrap())
            .show_region_label(false)
            .push(ManhattanTrack::new(points.clone()).bands(vec![0u64]))
            .to_svg();
        let none = Figure::new(Region::new("genome", 0, 2_000).unwrap())
            .show_region_label(false)
            .push(ManhattanTrack::new(points))
            .to_svg();
        assert_eq!(one, none);
    }

    /// The text of every `<text>` in a document, in order.
    fn words(svg: &str) -> Vec<String> {
        svg.split("<text")
            .skip(1)
            .filter_map(|piece| {
                let body = &piece[piece.find('>')? + 1..];
                Some(body[..body.find("</text>")?].to_string())
            })
            .collect()
    }

    /// A pin below a hit drew it as half a diamond on the top edge, under a
    /// top label of the pin, and dropped a threshold above the pin, line and
    /// words, without a word. The top label says `5+`, the edge is struck
    /// over the hit, and the threshold is said in the notes.
    #[test]
    fn a_scan_cut_short_by_its_pin_says_so() {
        let scan = || {
            ManhattanTrack::new(vec![
                Association::from_p_value(1_000, 0.1),
                Association::from_p_value(4_000, 1e-8),
                Association::from_p_value(9_000, 1e-4),
            ])
        };
        let svg = Figure::new(region())
            .push(scan().max(5.0).genome_wide_threshold())
            .to_svg();
        let text = words(&svg);
        assert!(text.contains(&"5+".to_string()), "{text:?}");
        // Solid lines in the alert colour, which the dashed threshold is not.
        let struck = |svg: &str| {
            let alert = format!("stroke=\"{}\"", Theme::light().color(1));
            svg.split("<line")
                .skip(1)
                .filter(|line| {
                    let line = &line[..line.find("/>").unwrap_or(line.len())];
                    line.contains(&alert) && !line.contains("dasharray")
                })
                .count()
        };
        assert_eq!(struck(&svg), 1, "{svg}");
        assert!(!text.contains(&"p = 5e-8".to_string()), "{text:?}");
        let notes = scan()
            .max(5.0)
            .genome_wide_threshold()
            .notes(&region(), 1.0, &Theme::light());
        assert_eq!(
            notes,
            [
                "the threshold at p = 5e-8 is above the top of the scale, 5, and its line is not \
              drawn"
            ]
        );
        // A pin that is no round tick is a tick of its own, and over a window
        // short of the hit, or under a pin above it, nothing is said.
        let odd = words(&Figure::new(region()).push(scan().max(6.5)).to_svg());
        assert!(odd.contains(&"6.5+".to_string()), "{odd:?}");
        let short = Figure::new(Region::new("chr1", 5_000, 10_000).unwrap())
            .push(scan().max(5.0))
            .to_svg();
        assert!(!words(&short).iter().any(|word| word.ends_with('+')));
        assert_eq!(struck(&short), 0);
        let high = scan().max(10.0).genome_wide_threshold();
        assert!(high.notes(&region(), 1.0, &Theme::light()).is_empty());
        let svg = Figure::new(region()).push(high).to_svg();
        assert!(!words(&svg).iter().any(|word| word.ends_with('+')));
        assert_eq!(struck(&svg), 0);
        assert!(words(&svg).contains(&"p = 5e-8".to_string()));
    }

    /// A dashed line with nothing on it had to be explained to every reader,
    /// and `-log10 p` after the top tick read as ten minus something.
    #[test]
    fn the_threshold_says_its_value_and_the_axis_says_what_it_measures() {
        let points = vec![Association::new(100, 12.0), Association::new(900, 1.0)];
        let drawn = |track: ManhattanTrack| {
            words(&Figure::new(region()).push(track.label("scan")).to_svg())
        };
        let genome_wide = drawn(
            ManhattanTrack::new(points.clone())
                .genome_wide_threshold()
                .axis_title("-log10 p"),
        );
        assert!(
            genome_wide.contains(&"p = 5e-8".to_string()),
            "{genome_wide:?}"
        );
        assert!(
            genome_wide.contains(&"-log10 p".to_string()),
            "{genome_wide:?}"
        );
        assert!(
            genome_wide.iter().all(|word| !word.ends_with(" -log10 p")),
            "a tick carries the title: {genome_wide:?}"
        );
        let own = drawn(ManhattanTrack::new(points.clone()).p_value_threshold(1e-5));
        assert!(own.contains(&"p = 1e-5".to_string()), "{own:?}");
        let loose = drawn(ManhattanTrack::new(points.clone()).p_value_threshold(0.05));
        assert!(loose.contains(&"p = 0.05".to_string()), "{loose:?}");
        // In the axis's own units, a line says the number it is at.
        let plain = drawn(ManhattanTrack::new(points.clone()).threshold(6.0));
        assert!(plain.contains(&"6".to_string()), "{plain:?}");
        // Unless it is told to say something else, or nothing.
        let named = drawn(
            ManhattanTrack::new(points.clone())
                .threshold(6.0)
                .threshold_label("FDR 5%"),
        );
        assert!(named.contains(&"FDR 5%".to_string()), "{named:?}");
        // Written before the threshold, the label was dropped and the line
        // said its value; it counts the same either way round, and a
        // p-value's line says it too.
        let first = drawn(
            ManhattanTrack::new(points.clone())
                .threshold_label("suggestive")
                .threshold(5.5),
        );
        assert!(first.contains(&"suggestive".to_string()), "{first:?}");
        assert!(!first.contains(&"5.5".to_string()), "{first:?}");
        let before_p = drawn(
            ManhattanTrack::new(points.clone())
                .threshold_label("FDR 5%")
                .p_value_threshold(1e-5),
        );
        assert!(before_p.contains(&"FDR 5%".to_string()), "{before_p:?}");
        assert!(!before_p.contains(&"p = 1e-5".to_string()), "{before_p:?}");
        // A line moved off the p-value no longer says it.
        let moved = drawn(
            ManhattanTrack::new(points.clone())
                .p_value_threshold(1e-5)
                .threshold(6.5),
        );
        assert!(!moved.contains(&"p = 1e-5".to_string()), "{moved:?}");
        assert!(moved.contains(&"6.5".to_string()), "{moved:?}");
        let quiet = drawn(
            ManhattanTrack::new(points.clone())
                .genome_wide_threshold()
                .threshold_label(""),
        );
        assert!(
            !quiet.iter().any(|word| word.starts_with("p =")),
            "{quiet:?}"
        );
        // A p outside nought to one draws no line.
        assert_eq!(
            ManhattanTrack::new(points.clone())
                .p_value_threshold(0.0)
                .threshold,
            None
        );
        assert_eq!(
            ManhattanTrack::new(points.clone())
                .p_value_threshold(2.0)
                .threshold,
            None
        );
        // No scale, no title for it.
        let hidden = ManhattanTrack::new(points)
            .axis_title("-log10 p")
            .show_scale(false);
        assert_eq!(Track::axis_title(&hidden), None);
    }

    /// A line along the top of the band has no room over it, and a label
    /// pushed down onto it was struck through.
    #[test]
    fn a_threshold_at_the_top_is_labelled_under_its_line() {
        let track =
            ManhattanTrack::new(vec![Association::new(100, 7.0), Association::new(900, 1.0)])
                .genome_wide_threshold();
        let svg = Figure::new(region()).push(track).to_svg();
        let line_y: f64 = {
            let at = svg.find("stroke-dasharray").expect("a dashed line");
            let tag = &svg[svg[..at].rfind("<line").expect("the line")..at];
            let y1 = &tag[tag.find("y1=\"").unwrap() + 4..];
            y1[..y1.find('"').unwrap()].parse().unwrap()
        };
        let label_y: f64 = {
            let at = svg.find(">p = 5e-8<").expect("the label");
            let tag = &svg[svg[..at].rfind("<text").unwrap()..at];
            let y = &tag[tag.find(" y=\"").unwrap() + 4..];
            y[..y.find('"').unwrap()].parse().unwrap()
        };
        assert!(
            label_y > line_y,
            "the label at {label_y} is over the line at {line_y}"
        );
    }

    #[test]
    fn nothing_is_significant_without_a_threshold() {
        let points = vec![Association::new(1, 50.0), Association::new(2, 0.1)];
        let track = ManhattanTrack::new(points.clone());
        assert!(track.significant().is_empty());
        assert_eq!(
            ManhattanTrack::new(points)
                .threshold(1.0)
                .significant()
                .len(),
            1
        );
    }

    #[test]
    fn the_ceiling_leaves_headroom_but_a_pin_does_not() {
        let points = vec![Association::new(1, 10.0)];
        let fitted = ManhattanTrack::new(points.clone());
        let pinned = ManhattanTrack::new(points).max(10.0);
        assert!(fitted.ceiling() > 10.0);
        assert_eq!(pinned.ceiling(), 10.0);
    }

    #[test]
    fn a_threshold_above_every_point_still_fits_on_the_axis() {
        let track = ManhattanTrack::new(vec![Association::new(1, 2.0)]).threshold(7.3);
        assert!(track.ceiling() >= 7.3, "the line would be off the top");
    }

    #[test]
    fn an_empty_track_asks_for_no_axis_and_draws_a_baseline() {
        let track = ManhattanTrack::new(Vec::new());
        assert_eq!(track.y_axis_width(&Theme::light()), 0.0);
        let svg = Figure::new(region())
            .show_region_label(false)
            .push(track)
            .to_svg();
        assert!(svg.contains("<line"));
        assert!(!svg.contains("NaN"));
    }

    #[test]
    fn hits_and_misses_are_drawn_in_different_colours() {
        let points = vec![Association::new(1_000, 1.0), Association::new(2_000, 9.0)];
        let svg = Figure::new(region())
            .show_region_label(false)
            .push(
                ManhattanTrack::new(points)
                    .threshold(5.0)
                    .color("#111111")
                    .significant_color("#ff0000"),
            )
            .to_svg();
        assert!(svg.contains("#111111"), "the quiet point");
        assert!(svg.contains("#ff0000"), "the hit and the threshold line");
    }

    #[test]
    fn non_finite_values_are_skipped_rather_than_drawn_at_zero() {
        let points = vec![
            Association::new(1_000, f64::NAN),
            Association::new(2_000, 4.0),
        ];
        let svg = Figure::new(region())
            .show_region_label(false)
            .push(ManhattanTrack::new(points).show_scale(false))
            .to_svg();
        assert_eq!(svg.matches("<circle").count(), 1);
    }

    #[test]
    fn points_outside_the_region_are_not_drawn() {
        let points = vec![Association::new(50_000, 4.0)];
        let svg = Figure::new(region())
            .show_region_label(false)
            .push(ManhattanTrack::new(points).show_scale(false))
            .to_svg();
        assert!(!svg.contains("<circle"));
    }

    #[test]
    fn marks_are_bounded_by_the_pixels_and_not_by_the_points() {
        // Every test was drawn before this, so the band here held a hundred
        // thousand circles, more than six for every pixel it has, and a scan
        // of that size through the command line was 5.9 MB. A point drawn over
        // one of its own look on the same pixel adds an element to the
        // document and nothing to the picture.
        let points: Vec<Association> = (0..100_000u64)
            .map(|i| Association::new(i * 10, (i * 7_919 % 1_000) as f64 / 100.0))
            .collect();
        let (width, height) = (400.0, 40.0);
        let svg = Figure::new(Region::new("chr1", 0, 1_000_000).unwrap())
            .width(width)
            .show_region_label(false)
            .push(ManhattanTrack::new(points).height(height).show_scale(false))
            .to_svg();

        // The band is no wider than the figure and exactly as tall as asked,
        // so this is every pixel a mark can be centred on.
        let pixels = ((width + 1.0) * (height + 1.0)) as usize;
        let marks = svg.matches("<circle").count();
        assert!(
            marks <= pixels,
            "{marks} marks for a band of at most {pixels} pixels"
        );
    }

    #[test]
    fn a_pixel_keeps_one_mark_of_each_look_and_the_hit_on_top() {
        // A miss, a hit and a second miss on one pixel. The hit and the misses
        // look different, so both looks are drawn, and of the two misses the
        // second, which was drawn over the first, is the one kept. The hit
        // goes on after every miss, whatever order the file gave them in, so
        // a hit is never under a miss at the threshold.
        let at = 5_000;
        let points = vec![
            Association::new(at, 5.0 - 1e-9),
            Association::new(at, 5.0),
            Association::new(at, 5.0 - 2e-9),
        ];
        let svg = Figure::new(region())
            .show_region_label(false)
            .push(ManhattanTrack::new(points).threshold(5.0).show_scale(false))
            .to_svg();

        assert_eq!(svg.matches("<circle").count(), 1, "one miss on one pixel");
        assert_eq!(
            svg.matches("<polygon").count(),
            2,
            "the hit, a diamond and its ring"
        );
        let hit = svg.find("<polygon").unwrap();
        let miss = svg.rfind("<circle").unwrap();
        assert!(miss < hit, "the miss was drawn over the hit");
    }

    /// A tower of hits is one shape in the hit colour: every ring is drawn
    /// before every fill, so no ring is laid over a hit beneath it.
    #[test]
    fn a_tower_of_hits_is_solid_with_one_ring_round_it() {
        let points: Vec<Association> = (0..6)
            .map(|step| Association::new(5_000 + step * 40, 7.0 + step as f64 * 0.05))
            .collect();
        let svg = Figure::new(region())
            .show_region_label(false)
            .push(ManhattanTrack::new(points).threshold(5.0).show_scale(false))
            .to_svg();
        let page = Theme::light().surface().to_string();
        let marks: Vec<bool> = svg
            .split("<polygon ")
            .skip(1)
            .map(|mark| mark.contains(&format!("fill=\"{page}\"")))
            .collect();
        assert_eq!(marks.len(), 12, "six hits, each a ring and a fill");
        assert!(
            marks[..6].iter().all(|&ring| ring) && marks[6..].iter().all(|&ring| !ring),
            "a ring after a fill: {marks:?}"
        );
    }

    #[test]
    fn a_pixel_holds_one_mark_per_look_and_not_one_per_sequence() {
        // Four sequences a base long after the first, so a point on the first,
        // the second and the fifth all land on one pixel. The first and the
        // fifth are drawn alike, a circle in the plain shade, and the second
        // is a square a shade lighter, which is a mark of its own.
        let points = vec![
            Association::new(999, 3.0),
            Association::new(1_000, 3.0),
            Association::new(1_003, 3.0),
        ];
        let svg = Figure::new(Region::new("genome", 0, 100_000).unwrap())
            .show_region_label(false)
            .push(
                ManhattanTrack::new(points)
                    .bands(vec![0u64, 1_000, 1_001, 1_002, 1_003])
                    .show_scale(false),
            )
            .to_svg();

        let plain = Theme::light().muted;
        let lighter = mix(&plain, Theme::light().surface(), 0.42);
        assert_eq!(
            svg.matches(&format!("fill=\"{plain}\"")).count(),
            1,
            "two circles in one shade on one pixel"
        );
        assert_eq!(
            svg.matches(&format!("fill=\"{lighter}\"")).count(),
            1,
            "the lighter square went with them"
        );
    }
}
