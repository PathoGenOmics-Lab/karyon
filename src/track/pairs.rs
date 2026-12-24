//! Two places at once: linkage between variants, contacts between the bins of
//! a chromosome, epistasis between sites, a loop from an enhancer to its gene.
//!
//! A [`Pair`] is two stretches of the sequence and a value measured between
//! them. [`PairTrack`] draws a set of them one of two ways, and which way is a
//! question about how many there are rather than about what they mean.
//!
//! # A triangle, where most pairs were measured
//!
//! Linkage disequilibrium between every two variants of a window, or contacts
//! between every two bins, is a matrix, and half of it says everything since
//! the pair of `a` and `b` is the pair of `b` and `a`. Turned a quarter and
//! hung under the axis, that half is a triangle: each pair is a cell below the
//! point half way between its two places, as deep as they are far apart, so a
//! block of variants inherited together is a dark triangle under the stretch
//! it covers. Each variant is given the stretch from half way to the one
//! before it to half way to the one after, so the cells tile the triangle
//! with no gaps at any spacing, and each still sits under its own place.
//!
//! # Arcs, where a few were
//!
//! A handful of pairs spread along a gene, a set of epistatic sites or the
//! loops a caller found, would be a few cells lost in an empty triangle. Each
//! is an arc from one place to the other instead, as tall as they are far
//! apart, the strongest drawn last so none is hidden under a weaker one.
//!
//! In both, the colour is the value, on a ramp from nought to the largest
//! value drawn, which [`Track::key`] hands to the figure's key. A value below
//! nought, as a signed r is, is drawn either side of nought instead, in a
//! second hue as far as it is below it.

use crate::region::Region;
use crate::scale::Scale;
use crate::style::scale_numbers;
use crate::svg::text_rounded;
use crate::theme::{mix, Theme};
use crate::track::{arc_path, DrawContext, Track};

/// How far off the page the bottom of the ramp sits, as a matrix has it.
const ZERO_TINT: f64 = 0.1;

/// Above this many cells a triangle carries no tooltip on each: a thousand
/// variants are half a million cells, and a figure that grew by a title on
/// every one of them would be too big to open.
const TITLED_CELLS: usize = 2_500;

/// Two stretches of the sequence and a value measured between them.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct Pair {
    /// The first stretch, 0-based and half-open.
    pub first: (u64, u64),
    /// The second.
    pub second: (u64, u64),
    /// What was measured between them: an r², a contact count, a score. A
    /// value that is not a number is a pair with no answer, and is not drawn.
    pub value: f64,
}

impl Pair {
    /// Two single bases, at 0-based `first` and `second`, as two variants in
    /// linkage are.
    #[must_use]
    pub fn new(first: u64, second: u64, value: f64) -> Self {
        Pair {
            first: (first, first.saturating_add(1)),
            second: (second, second.saturating_add(1)),
            value,
        }
    }

    /// Two stretches, each 0-based and half-open, as two bins of a contact
    /// map or the two anchors of a loop are.
    #[must_use]
    pub fn spans(first: (u64, u64), second: (u64, u64), value: f64) -> Self {
        Pair {
            first,
            second,
            value,
        }
    }

    /// The two stretches, the one that starts first first.
    fn ordered(&self) -> ((u64, u64), (u64, u64)) {
        if self.second.0 < self.first.0 {
            (self.second, self.first)
        } else {
            (self.first, self.second)
        }
    }

    /// Whether both places reach into the window from `low` to `high`, which
    /// is what it takes to draw the pair there.
    pub(crate) fn touches(&self, (low, high): (u64, u64)) -> bool {
        let reaches = |(start, end): (u64, u64)| end > start && start < high && end > low;
        reaches(self.first) && reaches(self.second)
    }

    /// Whether this pair is a single base paired with another, rather than
    /// two stretches.
    fn is_points(&self) -> bool {
        self.first.1 == self.first.0 + 1 && self.second.1 == self.second.0 + 1
    }
}

/// How a [`PairTrack`] draws its pairs.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
pub enum PairStyle {
    /// Every pair a cell of a triangle hung under the axis, for pairs
    /// measured between most of their places: linkage, contacts.
    #[default]
    Triangle,
    /// Every pair an arc from one place to the other, for a few pairs far
    /// apart: epistasis, co-occurrence, loops.
    Arcs,
}

impl PairStyle {
    /// The style a set of pairs is best drawn in: a triangle where most
    /// places were measured against the next place along, and arcs where
    /// few were.
    ///
    /// Next to each other is where a triangle is full. Linkage within a
    /// window, as PLINK writes it by default, and every contact map measure
    /// each place against its neighbours, however far out they stop; a set of
    /// epistatic sites or of loops joins places far apart and seldom the
    /// next one. Counting all the pairs the places could make instead called
    /// a hundred variants in PLINK's window of ten a sparse set.
    pub fn for_pairs(pairs: &[Pair]) -> PairStyle {
        let mut places: Vec<(u64, u64)> = pairs
            .iter()
            .flat_map(|pair| [pair.first, pair.second])
            .collect();
        places.sort_unstable();
        places.dedup();
        if places.len() < 3 {
            return PairStyle::Arcs;
        }
        let measured: std::collections::BTreeSet<((u64, u64), (u64, u64))> =
            pairs.iter().map(Pair::ordered).collect();
        let next = places
            .windows(2)
            .filter(|two| measured.contains(&(two[0], two[1])))
            .count();
        if next * 2 >= places.len() - 1 {
            PairStyle::Triangle
        } else {
            PairStyle::Arcs
        }
    }
}

/// Pairs of places along the sequence, as a triangle or as arcs.
///
/// ```
/// use karyon::{Figure, Pair, PairTrack, Region};
///
/// // Three variants, the first two in strong linkage.
/// let pairs = vec![
///     Pair::new(1_000, 1_400, 0.92),
///     Pair::new(1_000, 2_600, 0.10),
///     Pair::new(1_400, 2_600, 0.15),
/// ];
/// let svg = Figure::new(Region::new("chr1", 800, 3_000).unwrap())
///     .push(PairTrack::new(pairs).label("r²"))
///     .to_svg();
/// assert!(svg.contains("1,001 and 1,401: 0.92"));
/// ```
#[derive(Debug, Clone)]
#[must_use = "a track draws nothing until it is pushed into a figure"]
pub struct PairTrack {
    pairs: Vec<Pair>,
    style: PairStyle,
    label: Option<String>,
    height: Option<f64>,
    ceiling: Option<f64>,
    floor: Option<f64>,
    hue: Option<String>,
    log: bool,
    footnotes: Vec<String>,
}

impl PairTrack {
    /// A track of `pairs`, drawn as a triangle until told otherwise.
    pub fn new(pairs: impl Into<Vec<Pair>>) -> Self {
        PairTrack {
            pairs: pairs.into(),
            style: PairStyle::Triangle,
            label: None,
            height: None,
            ceiling: None,
            floor: None,
            hue: None,
            log: false,
            footnotes: Vec::new(),
        }
    }

    /// Adds a sentence the figure writes under the band, for what a reader of
    /// the figure has to know to read the pairs right: how many join a place
    /// on another sequence and are not among the arcs. See
    /// [`Track::footnotes`].
    pub fn footnote(mut self, sentence: impl Into<String>) -> Self {
        self.footnotes.push(sentence.into());
        self
    }

    /// Colours on a log scale, as a contact map is read: contacts fall by
    /// orders of magnitude with distance, and on a straight ramp the
    /// diagonal is the only thing with a colour.
    ///
    /// The scale is `ln(1 + x)`, so a value of nought is the pale end, and
    /// the key says so and writes the value half way along it.
    pub fn log_scale(mut self, log: bool) -> Self {
        self.log = log;
        self
    }

    /// Chooses a triangle or arcs.
    pub fn style(mut self, style: PairStyle) -> Self {
        self.style = style;
        self
    }

    /// Sets the text shown in the left gutter.
    pub fn label(mut self, label: impl Into<String>) -> Self {
        self.label = Some(label.into());
        self
    }

    /// Sets the band height in pixels. A triangle is as deep as its farthest
    /// pair is wide until told, up to 240 pixels, and arcs are 90 tall.
    pub fn height(mut self, pixels: f64) -> Self {
        if pixels.is_finite() && pixels > 0.0 {
            self.height = Some(pixels.max(16.0));
        }
        self
    }

    /// The value the ramp saturates at, instead of the largest one drawn: 1
    /// for an r², so a window whose strongest linkage is 0.4 does not look
    /// complete.
    pub fn ceiling(mut self, value: f64) -> Self {
        if value.is_finite() && value > 0.0 {
            self.ceiling = Some(value);
        }
        self
    }

    /// Draws only the pairs whose value is at least this.
    pub fn threshold(mut self, value: f64) -> Self {
        if value.is_finite() {
            self.floor = Some(value);
        }
        self
    }

    /// The hue at the top of the ramp, the theme's accent by default.
    pub fn color(mut self, color: impl Into<String>) -> Self {
        self.hue = Some(color.into());
        self
    }

    /// The pairs, as they were given.
    pub fn pairs(&self) -> &[Pair] {
        &self.pairs
    }

    /// The pairs that are drawn: a value, above the threshold, and both
    /// places in reach of the window from `low` to `high`.
    fn drawn(&self, window: (u64, u64)) -> Vec<&Pair> {
        self.pairs
            .iter()
            .filter(|pair| pair.value.is_finite())
            .filter(|pair| self.floor.map_or(true, |floor| pair.value >= floor))
            .filter(|pair| pair.touches(window))
            .collect()
    }

    /// Whether any pair drawn is below nought, as a signed r of -0.95 is:
    /// the scale then runs either side of nought, and the value's distance
    /// from it is its strength. On a ramp from nought, -0.95 was painted
    /// paler than 0.05, as no linkage at all. A log scale is for counts, and
    /// stays one ramp.
    fn signed(&self, drawn: &[&Pair]) -> bool {
        !self.log && drawn.iter().any(|pair| pair.value < 0.0)
    }

    /// How strong a value is drawn: its distance from nought on a scale
    /// either side of it, and the value itself on a ramp.
    fn strength(&self, value: f64) -> f64 {
        if self.log {
            value
        } else {
            value.abs()
        }
    }

    /// The value the ramp tops out at, and the scale either side of nought
    /// reaches as far below it.
    fn top(&self, drawn: &[&Pair]) -> Option<f64> {
        self.ceiling.or_else(|| {
            drawn
                .iter()
                .map(|pair| self.strength(pair.value))
                .fold(None, |top: Option<f64>, value| {
                    Some(top.map_or(value, |t| t.max(value)))
                })
                .filter(|top| *top > 0.0)
        })
    }

    /// Whether a value lies past a ceiling set below it, and is painted as
    /// the ceiling: above it, or as far below nought on a scale either side
    /// of it.
    fn past(&self, value: f64) -> bool {
        self.ceiling
            .is_some_and(|ceiling| value.is_finite() && self.strength(value) > ceiling)
    }

    /// Whether a pair drawn lies past the ceiling below nought, when `low`,
    /// or above it.
    fn runs_past(&self, drawn: &[&Pair], low: bool) -> bool {
        drawn
            .iter()
            .any(|pair| self.past(pair.value) && (pair.value < 0.0) == low)
    }

    /// A dot in the ink that reads on a pair's colour, where a value past a
    /// ceiling set below it is painted as the ceiling: an r² of 0.9 under a
    /// ceiling of 0.5 was the colour of 0.5, and nothing said it went past.
    fn dot_past(&self, ctx: &mut DrawContext<'_>, (x, y): (f64, f64), room: f64, color: &str) {
        if room >= ctx.px(5.0) {
            ctx.svg.circle(
                x,
                y,
                (room * 0.15).clamp(ctx.px(1.2), ctx.px(2.5)),
                crate::theme::contrast_ink(color),
            );
        }
    }

    /// The hue a value below nought is painted in: the palette's second
    /// colour, as the loss of a scale either side of a centre is in a matrix,
    /// or its first where the pairs above nought are painted in the second.
    fn below_hue(&self, theme: &Theme) -> String {
        let hue = self.hue.clone().unwrap_or_else(|| theme.accent.clone());
        if hue.eq_ignore_ascii_case(theme.color(1)) {
            theme.color(0).to_string()
        } else {
            theme.color(1).to_string()
        }
    }

    fn color_of(&self, value: f64, top: f64, theme: &Theme) -> String {
        let hue = if !self.log && value < 0.0 {
            self.below_hue(theme)
        } else {
            self.hue.clone().unwrap_or_else(|| theme.accent.clone())
        };
        let fraction = if self.log {
            value.max(0.0).ln_1p() / top.ln_1p()
        } else {
            value.abs() / top
        }
        .clamp(0.0, 1.0);
        mix(
            theme.surface(),
            &hue,
            ZERO_TINT + (1.0 - ZERO_TINT) * fraction,
        )
    }

    /// The stretch each place owns in a triangle: a stretch as given, and a
    /// single base from half way to the place before it to half way to the
    /// one after, so cells tile the triangle whatever the spacing.
    fn cells(drawn: &[&Pair]) -> Vec<((u64, u64), (f64, f64))> {
        let mut places: Vec<(u64, u64)> = drawn
            .iter()
            .flat_map(|pair| [pair.first, pair.second])
            .collect();
        places.sort_unstable();
        places.dedup();
        if !drawn.iter().all(|pair| pair.is_points()) {
            return places
                .into_iter()
                .map(|place| (place, (place.0 as f64, place.1 as f64)))
                .collect();
        }
        let centres: Vec<f64> = places.iter().map(|place| place.0 as f64 + 0.5).collect();
        (0..places.len())
            .map(|index| {
                let here = centres[index];
                let before = index
                    .checked_sub(1)
                    .map_or(here - 0.5, |previous| (centres[previous] + here) / 2.0);
                let after = centres
                    .get(index + 1)
                    .map_or(here + 0.5, |next| (here + next) / 2.0);
                // The ends reach as far past the last place as the half
                // step before it, so the outermost cells are not slivers.
                let before = if index == 0 {
                    here - (after - here)
                } else {
                    before
                };
                let after = if index + 1 == places.len() {
                    here + (here - before)
                } else {
                    after
                };
                (places[index], (before, after))
            })
            .collect()
    }

    /// How deep a triangle of these pairs is at this scale, before it is fitted
    /// to a band: half the width its farthest pair spans.
    fn natural_depth(&self, scale: &Scale) -> f64 {
        let drawn = self.drawn(scale.bounds());
        let cells = Self::cells(&drawn);
        let extent = |place: (u64, u64)| {
            cells
                .iter()
                .find(|(known, _)| *known == place)
                .map_or((place.0 as f64, place.1 as f64), |(_, span)| *span)
        };
        drawn
            .iter()
            .map(|pair| {
                let (a, b) = pair.ordered();
                (scale.x_at(extent(b).1) - scale.x_at(extent(a).0)) / 2.0
            })
            .fold(0.0, f64::max)
    }

    fn draw_triangle(&self, ctx: &mut DrawContext<'_>, drawn: &[&Pair], top: f64) {
        let cells = Self::cells(drawn);
        let extent = |place: (u64, u64)| {
            cells
                .iter()
                .find(|(known, _)| *known == place)
                .map_or((place.0 as f64, place.1 as f64), |(_, span)| *span)
        };
        let depth = self.natural_depth(ctx.scale).max(1.0);
        let room = (ctx.band.h - ctx.px(4.0)).max(1.0);
        // Squeezed to the band where the farthest pair is deeper than it,
        // and never stretched: a cell's shape then says the pair is short.
        let squeeze = (room / depth).min(1.0);
        let baseline = ctx.band.y + ctx.px(2.0);
        let at = |u: f64, v: f64| {
            let (xu, xv) = (ctx.scale.x_at(u), ctx.scale.x_at(v));
            ((xu + xv) / 2.0, baseline + (xv - xu).abs() / 2.0 * squeeze)
        };
        let titled = drawn.len() <= TITLED_CELLS;
        // Weakest first, so the colour of a strong pair is the one on top
        // where two cells share an edge.
        let mut order: Vec<&&Pair> = drawn.iter().collect();
        order.sort_by(|a, b| self.strength(a.value).total_cmp(&self.strength(b.value)));
        for pair in order {
            let (a, b) = pair.ordered();
            let ((sa, ea), (sb, eb)) = (extent(a), extent(b));
            let corners = if a == b {
                vec![at(sa, sa), at(ea, ea), at(sa, ea)]
            } else {
                vec![at(ea, sb), at(ea, eb), at(sa, eb), at(sa, sb)]
            };
            if titled {
                ctx.svg.begin_titled(&pair_title(pair));
            }
            let color = self.color_of(pair.value, top, ctx.theme);
            ctx.svg.polygon(&corners, &color);
            if self.past(pair.value) {
                let (xs, ys): (Vec<f64>, Vec<f64>) = corners.iter().copied().unzip();
                let span = |values: &[f64]| {
                    values.iter().copied().fold(f64::MIN, f64::max)
                        - values.iter().copied().fold(f64::MAX, f64::min)
                };
                let centre = (
                    xs.iter().sum::<f64>() / xs.len() as f64,
                    ys.iter().sum::<f64>() / ys.len() as f64,
                );
                // A diamond is half as wide inside at its centre's height as
                // it is across, and a triangle's room is its height.
                self.dot_past(ctx, centre, span(&xs).min(span(&ys)) / 2.0, &color);
            }
            if titled {
                ctx.svg.end_group();
            }
        }
    }

    fn draw_arcs(&self, ctx: &mut DrawContext<'_>, drawn: &[&Pair], top: f64) {
        let baseline = ctx.band.bottom() - ctx.px(1.0);
        let room = (ctx.band.h - ctx.px(6.0)).max(1.0);
        let middle = |(start, end): (u64, u64)| ctx.scale.x_at((start + end) as f64 / 2.0);
        let widest = drawn
            .iter()
            .map(|pair| (middle(pair.second) - middle(pair.first)).abs())
            .fold(0.0, f64::max)
            .max(1.0);
        let mut order: Vec<&&Pair> = drawn.iter().collect();
        order.sort_by(|a, b| self.strength(a.value).total_cmp(&self.strength(b.value)));
        for pair in order {
            let (a, b) = pair.ordered();
            let (x0, x1) = (middle(a), middle(b));
            // As tall as the pair is wide against the widest, so two arcs
            // of one length are one height and a near pair is a low one.
            let apex = baseline - room * ((x1 - x0) / widest).clamp(0.08, 1.0);
            let fraction = if self.log {
                pair.value.max(0.0).ln_1p() / top.ln_1p()
            } else {
                pair.value.abs() / top
            }
            .clamp(0.0, 1.0);
            let width = ctx.px(0.8 + 2.4 * fraction);
            ctx.svg.begin_titled(&pair_title(pair));
            let color = self.color_of(pair.value, top, ctx.theme);
            ctx.svg
                .path_stroked(&arc_path(x0, x1, baseline, apex), &color, width);
            if self.past(pair.value) {
                ctx.svg.circle(
                    (x0 + x1) / 2.0,
                    apex,
                    (width * 0.4).max(ctx.px(1.0)),
                    crate::theme::contrast_ink(&color),
                );
            }
            ctx.svg.end_group();
        }
    }
}

/// What a reader hovering a pair is told: both places, counted from one as
/// the ruler counts them, and the value.
fn pair_title(pair: &Pair) -> String {
    let place = |(start, end): (u64, u64)| {
        if end == start + 1 {
            crate::track::axis::group_thousands(start + 1)
        } else {
            format!(
                "{}-{}",
                crate::track::axis::group_thousands(start + 1),
                crate::track::axis::group_thousands(end)
            )
        }
    };
    let (a, b) = pair.ordered();
    format!(
        "{} and {}: {}",
        place(a),
        place(b),
        text_rounded(pair.value, 4)
    )
}

impl Track for PairTrack {
    fn noun(&self) -> &str {
        match self.style {
            PairStyle::Triangle => "a triangle of pairs",
            PairStyle::Arcs => "arcs between pairs",
        }
    }

    fn footnotes(&self, _region: &Region, _px_per_bp: f64, _theme: &Theme) -> Vec<String> {
        self.footnotes.clone()
    }

    fn height(&self, scale: &Scale) -> f64 {
        if let Some(height) = self.height {
            return height;
        }
        match self.style {
            PairStyle::Triangle => {
                let depth = self.natural_depth(scale);
                (depth + 4.0).clamp(24.0, 240.0).ceil()
            }
            PairStyle::Arcs => 90.0,
        }
    }

    fn label(&self) -> Option<&str> {
        self.label.as_deref()
    }

    fn key(
        &self,
        region: &Region,
        px_per_bp: f64,
        theme: &Theme,
    ) -> Option<crate::track::legend::Legend> {
        let drawn = self.drawn((region.start(), region.end()));
        let top = self.top(&drawn)?;
        let hue = self.hue.clone().unwrap_or_else(|| theme.accent.clone());
        let named = self.label.clone().unwrap_or_else(|| "value".to_string());
        let low = mix(theme.surface(), &hue, ZERO_TINT);
        // A ceiling set below a pair in view is written `0.5+`, and `≤-0.5`
        // below nought: the pairs past it are its colour, with a dot.
        let [reached] = scale_numbers([top]);
        let high = format!(
            "{reached}{}",
            if self.runs_past(&drawn, false) {
                "+"
            } else {
                ""
            }
        );
        let legend = crate::track::legend::Legend::new();
        // Either side of nought, from as far below it as the top is above,
        // as a signed r is read from -1 to 1.
        if self.signed(&drawn) {
            return Some(legend.diverging(
                named,
                self.below_hue(theme),
                low,
                hue,
                format!(
                    "{}-{reached}",
                    if self.runs_past(&drawn, true) {
                        "≤"
                    } else {
                        ""
                    }
                ),
                "0",
                high,
            ));
        }
        if !self.log {
            return Some(legend.ramp(named, low, hue, "0", high));
        }
        // On a log scale the key says which, since a count of nought stays
        // at nought only because it is `ln(1 + x)`, and a key reading `log
        // scale` from `0` was taken for a mistake. With its ends alone the
        // ramp could not be read back to a count: a colour half way along a
        // map topped at 302.64 is 16.43, not 151. So the value half way is
        // written between the two halves of the strip, in the colour a pair
        // of that value is painted, where it rounds to a number of its own
        // and the key has room for it: the key is drawn across the plot, and
        // where the plot is narrower than the title, three numbers and two
        // halves of the strip, it would run past the figure's edge, so it
        // keeps its two ends, as a straight ramp does.
        let middle = (1.0 + top).sqrt() - 1.0;
        let [middle_text] = scale_numbers([middle]);
        let title = format!("{named}, log(1 + x)");
        let ends = legend
            .clone()
            .ramp(title.clone(), low.clone(), hue.clone(), "0", high.clone());
        if middle_text == "0" || middle_text == high {
            return Some(ends);
        }
        let middled = legend.diverging(
            title,
            low,
            self.color_of(middle, top, theme),
            hue,
            "0",
            middle_text,
            high,
        );
        let plot = region.len() as f64 * px_per_bp;
        if middled.widest(theme.font_size - 1.0) > plot {
            return Some(ends);
        }
        Some(middled)
    }

    fn draw(&self, ctx: &mut DrawContext<'_>) {
        let drawn = self.drawn((ctx.region.start(), ctx.region.end()));
        let Some(top) = self.top(&drawn) else {
            return;
        };
        match self.style {
            PairStyle::Triangle => self.draw_triangle(ctx, &drawn, top),
            PairStyle::Arcs => self.draw_arcs(ctx, &drawn, top),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::figure::Figure;

    fn region() -> Region {
        Region::new("chr1", 0, 1_000).unwrap()
    }

    #[test]
    fn a_dense_set_is_a_triangle_and_a_sparse_one_is_arcs() {
        let dense: Vec<Pair> = (0..6u64)
            .flat_map(|a| ((a + 1)..6).map(move |b| Pair::new(a * 100, b * 100, 0.5)))
            .collect();
        assert_eq!(PairStyle::for_pairs(&dense), PairStyle::Triangle);
        let sparse = vec![
            Pair::new(10, 900, 1.0),
            Pair::new(200, 600, 0.3),
            Pair::new(50, 70, 0.1),
            Pair::new(300, 800, 0.2),
        ];
        assert_eq!(PairStyle::for_pairs(&sparse), PairStyle::Arcs);
    }

    #[test]
    fn each_pair_is_drawn_and_named_by_its_places_from_one() {
        let pairs = vec![
            Pair::new(100, 400, 0.9),
            Pair::new(100, 800, 0.1),
            Pair::new(400, 800, 0.3),
        ];
        for style in [PairStyle::Triangle, PairStyle::Arcs] {
            let svg = Figure::new(region())
                .push(PairTrack::new(pairs.clone()).style(style))
                .to_svg();
            assert!(svg.contains("101 and 401: 0.9"), "{style:?}: {svg}");
            assert!(svg.contains("401 and 801: 0.3"), "{style:?}");
        }
    }

    #[test]
    fn a_pair_below_the_threshold_or_without_a_value_is_not_drawn() {
        let pairs = vec![
            Pair::new(100, 400, 0.9),
            Pair::new(100, 800, 0.1),
            Pair::new(400, 800, f64::NAN),
        ];
        let svg = Figure::new(region())
            .push(PairTrack::new(pairs).threshold(0.5))
            .to_svg();
        assert!(svg.contains("101 and 401"));
        assert!(!svg.contains("101 and 801"), "under the threshold");
        assert!(!svg.contains("NaN"), "no value is no cell");
    }

    #[test]
    fn the_cells_of_a_triangle_meet_whatever_the_spacing() {
        let drawn = [
            Pair::new(100, 130, 1.0),
            Pair::new(130, 700, 1.0),
            Pair::new(100, 700, 1.0),
        ];
        let refs: Vec<&Pair> = drawn.iter().collect();
        let cells = PairTrack::cells(&refs);
        for window in cells.windows(2) {
            assert_eq!(
                window[0].1 .1, window[1].1 .0,
                "a gap or an overlap between two cells"
            );
        }
    }

    /// A `.hic` keeps only the cells that hold a count, and the formats page
    /// said a cell that holds nothing is a count of nought, which a reader
    /// took to say it is drawn as one. It is not: a map listed out to twenty
    /// bins from its diagonal stopped there in a jagged edge with the page
    /// below, beside a key whose nought is a pale tint, and nothing said
    /// which of the two a blank cell meant. The triangle draws the cells it
    /// is given and no others, a cell given at nought in the pale end of the
    /// key, as deep as its farthest pair, and the pages say so.
    #[test]
    fn a_cell_not_given_is_left_as_the_page_as_the_pages_say() {
        const FORMATS: &str = include_str!("../../docs/guide/formats.md");
        const GUIDE: &str = include_str!("../../docs/guide/cli.md");
        // Ten bins of 100 bases, each paired with itself and the next two,
        // one pair left out as a `.hic` leaves out a cell of nought, and one
        // given at nought.
        let mut pairs = Vec::new();
        for a in 0..10u64 {
            for apart in 0..3u64 {
                let b = a + apart;
                if b >= 10 || (a, apart) == (4, 1) {
                    continue;
                }
                let value = if (a, apart) == (6, 2) { 0.0 } else { 5.0 };
                let bin = |n: u64| (n * 100, n * 100 + 100);
                pairs.push(Pair::spans(bin(a), bin(b), value));
            }
        }
        let track = PairTrack::new(pairs.clone()).style(PairStyle::Triangle);
        let svg = Figure::new(region()).push(track.clone()).to_svg();
        let fills: Vec<&str> = svg
            .split("<polygon ")
            .skip(1)
            .filter_map(|rest| rest.split("fill=\"").nth(1)?.split('"').next())
            .collect();
        assert_eq!(fills.len(), pairs.len(), "a cell drawn that was not given");
        let theme = Theme::light();
        let nought = mix(theme.surface(), &theme.accent, ZERO_TINT);
        assert_eq!(
            fills.iter().filter(|fill| **fill == nought).count(),
            1,
            "the pair given at nought is the pale end of the key: {fills:?}"
        );
        // Three bins apart at most is three tenths of the window: a triangle
        // that reached the apex would be half the width deep.
        let scale = Scale::new(&region(), 0.0, 1_000.0);
        let depth = Track::height(&track, &scale);
        assert!(depth < 200.0, "{depth}");

        let flat = |text: &str| {
            text.split_whitespace()
                .collect::<Vec<_>>()
                .join(" ")
                .to_lowercase()
        };
        for (page, text) in [("formats.md", FORMATS), ("cli.md", GUIDE)] {
            let text = flat(text);
            assert!(
                text.contains("a cell it does not list is left as the page"),
                "{page} does not say what a cell the file does not list is"
            );
            assert!(
                text.contains("the triangle is as deep as the farthest"),
                "{page} does not say how deep the triangle is"
            );
        }
    }

    /// A key on a log scale says which, `log(1 + x)`, and writes the value
    /// half way along it, in the colour a pair of that value is painted: a
    /// contact map's key read `contacts, log scale` from `0` to `302.64`, and
    /// a colour could not be read back to a count.
    #[test]
    fn a_log_key_says_log_one_plus_x_and_writes_its_middle() {
        let theme = Theme::light();
        let pairs = vec![Pair::new(100, 400, 302.64), Pair::new(100, 200, 3.0)];
        let track = PairTrack::new(pairs.clone())
            .label("contacts")
            .log_scale(true);
        let key = track.key(&region(), 1.0, &theme).unwrap();
        let crate::LegendItem::Ramp {
            label,
            low,
            high,
            through,
            ..
        } = &key.items()[0]
        else {
            panic!("not a ramp: {key:?}");
        };
        assert_eq!(label, "contacts, log(1 + x)");
        assert_eq!((low.as_str(), high.as_str()), ("0", "302.64"));
        let (ink, middle) = through.as_ref().expect("a middle");
        // Half way along ln(1 + x) to ln(303.64) is the square root of
        // 303.64, less one.
        assert_eq!(middle, "16.43");
        assert_eq!(ink, &track.color_of(303.64f64.sqrt() - 1.0, 302.64, &theme));
        // A straight ramp is read from its two ends, as it always was.
        let straight = PairTrack::new(pairs).label("contacts");
        let key = straight.key(&region(), 1.0, &theme).unwrap();
        let crate::LegendItem::Ramp { label, through, .. } = &key.items()[0] else {
            panic!("not a ramp: {key:?}");
        };
        assert_eq!((label.as_str(), through), ("contacts", &None));
    }

    /// A log key keeps its two ends where its middle would carry it past
    /// the plot: in a figure 300 pixels wide the key with `16.43` between
    /// its halves wrote `302.64` at 284 pixels, past the plot's edge, where
    /// the key of two ends fitted. And a middle that comes out as nought is
    /// not written, since it would say a second `0`.
    #[test]
    fn a_log_key_keeps_its_ends_where_its_middle_has_no_room() {
        let theme = Theme::light();
        let pairs = vec![Pair::new(100, 400, 302.64), Pair::new(100, 200, 3.0)];
        let track = PairTrack::new(pairs).label("contacts").log_scale(true);
        let font = theme.font_size - 1.0;
        let middle = |width: f64| {
            let figure = Figure::new(region()).width(width).push(track.clone());
            let key = track.key(&region(), figure.px_per_bp(), &theme).unwrap();
            // Drawn under the pairs, the key's last number ends inside the
            // figure.
            let svg = figure
                .push(crate::track::legend::LegendTrack::new(key.clone()))
                .to_svg();
            let (before, _) = svg.split_once(">302.64</text>").expect("the top");
            let x: f64 = before.rsplit(" x=\"").next().unwrap()[..]
                .split('"')
                .next()
                .unwrap()
                .parse()
                .unwrap();
            let end = x + crate::svg::text_width("302.64", font);
            assert!(end <= width, "302.64 ends at {end} in a {width} px figure");
            let crate::LegendItem::Ramp { through, .. } = &key.items()[0] else {
                panic!("not a ramp: {key:?}");
            };
            through.as_ref().map(|(_, middle)| middle.clone())
        };
        assert_eq!(middle(300.0), None);
        assert_eq!(middle(900.0).as_deref(), Some("16.43"));
        // Half way along a top of 0.004 is 0.002, and both are written: two
        // decimals called the top itself 0. Half way along a top one can no
        // longer be told from one and a bit is nought.
        let ends = |top: f64| {
            let faint = PairTrack::new(vec![Pair::new(100, 400, top)])
                .label("contacts")
                .log_scale(true);
            let key = faint.key(&region(), 1.0, &theme).unwrap();
            let crate::LegendItem::Ramp { high, through, .. } = &key.items()[0] else {
                panic!("not a ramp: {key:?}");
            };
            let middle = through.as_ref().map(|(_, middle)| middle.clone());
            (high.clone(), middle)
        };
        assert_eq!(ends(0.004), ("0.004".into(), Some("0.002".into())));
        assert_eq!(ends(1e-17), ("1e-17".into(), None));
    }

    /// PLINK's `--r` writes r with its sign, and on a ramp from nought a
    /// pair at -0.95, linkage as strong as r² 0.90, was painted paler than
    /// one at 0.05, beside a key that ran from 0 to 1. A value below nought
    /// is now as strong as it is far from it, in a hue of its own, and the
    /// key runs from -1 to 1.
    #[test]
    fn a_signed_value_is_as_strong_as_it_is_far_from_nought() {
        let theme = Theme::light();
        let pairs = vec![
            Pair::new(99, 199, -0.95),
            Pair::new(199, 299, 0.95),
            Pair::new(99, 299, 0.05),
        ];
        let track = PairTrack::new(pairs.clone()).label("r").ceiling(1.0);
        let svg = Figure::new(Region::new("1", 0, 400).unwrap())
            .push(track.clone())
            .to_svg();
        let fill = |title: &str| -> String {
            let at = svg.find(&format!("<title>{title}</title>")).unwrap();
            let rest = &svg[at..];
            rest.split("fill=\"")
                .nth(1)
                .unwrap()
                .split('"')
                .next()
                .unwrap()
                .to_string()
        };
        let (negative, positive, weak) = (
            fill("100 and 200: -0.95"),
            fill("200 and 300: 0.95"),
            fill("100 and 300: 0.05"),
        );
        assert_eq!(negative, mix(theme.surface(), theme.color(1), 0.955));
        assert_eq!(positive, mix(theme.surface(), &theme.accent, 0.955));
        assert_eq!(weak, mix(theme.surface(), &theme.accent, 0.145));
        let key = track.key(&region(), 1.0, &theme).unwrap();
        let [crate::track::legend::LegendItem::Ramp {
            low, high, through, ..
        }] = key.items()
        else {
            panic!("one ramp: {:?}", key.items());
        };
        assert_eq!((low.as_str(), high.as_str()), ("-1", "1"));
        assert_eq!(
            through.as_ref().map(|(_, centre)| centre.as_str()),
            Some("0")
        );
        // Unpinned, either side reaches as far as the strongest pair, which
        // is the one furthest below nought; all at or above it is one ramp.
        let free = PairTrack::new(vec![Pair::new(99, 199, -0.6), Pair::new(199, 299, 0.3)]);
        let key = free.key(&region(), 1.0, &theme).unwrap();
        assert!(format!("{key:?}").contains("\"-0.6\""), "{key:?}");
        let ramp = PairTrack::new(vec![Pair::new(99, 199, 0.6)]);
        let key = ramp.key(&region(), 1.0, &theme).unwrap();
        let [crate::track::legend::LegendItem::Ramp { through, .. }] = key.items() else {
            panic!("one ramp: {:?}", key.items());
        };
        assert!(through.is_none());
    }

    /// A pair past a ceiling set below it was the ceiling's colour with
    /// nothing to say so. It carries a dot, and the key's end says `0.5+`,
    /// or `≤-0.5` below nought; a ceiling that holds every pair in view
    /// says nothing.
    #[test]
    fn a_pair_past_its_ceiling_is_dotted_and_the_key_says_plus() {
        let theme = Theme::light();
        let pairs = vec![
            Pair::new(100, 400, 0.9),
            Pair::new(400, 900, 0.2),
            Pair::new(100, 900, 0.5),
        ];
        let ends = |track: &PairTrack| -> (String, String) {
            let key = track.key(&region(), 1.0, &theme).unwrap();
            let [crate::track::legend::LegendItem::Ramp { low, high, .. }] = key.items() else {
                panic!("one ramp: {:?}", key.items());
            };
            (low.clone(), high.clone())
        };
        let pinned = PairTrack::new(pairs.clone()).ceiling(0.5);
        assert_eq!(ends(&pinned), ("0".to_string(), "0.5+".to_string()));
        let svg = Figure::new(region()).push(pinned).to_svg();
        assert_eq!(svg.matches("<circle").count(), 1, "{svg}");
        let arcs = PairTrack::new(pairs.clone())
            .ceiling(0.5)
            .style(PairStyle::Arcs);
        let svg = Figure::new(region()).push(arcs).to_svg();
        assert_eq!(svg.matches("<circle").count(), 1, "{svg}");
        let held = PairTrack::new(pairs).ceiling(1.0);
        assert_eq!(ends(&held).1, "1");
        let svg = Figure::new(region()).push(held).to_svg();
        assert_eq!(svg.matches("<circle").count(), 0, "{svg}");
        // Either side of nought, the end below says it too.
        let signed =
            PairTrack::new(vec![Pair::new(100, 400, -0.9), Pair::new(400, 900, 0.2)]).ceiling(0.5);
        assert_eq!(ends(&signed), ("≤-0.5".to_string(), "0.5".to_string()));
    }

    #[test]
    fn the_key_is_a_ramp_to_the_strongest_pair_or_the_ceiling() {
        let pairs = vec![Pair::new(100, 400, 0.4)];
        let track = PairTrack::new(pairs.clone()).label("r²");
        let theme = Theme::light();
        let key = track.key(&region(), 1.0, &theme).unwrap();
        assert!(format!("{key:?}").contains("0.4"));
        let pinned = PairTrack::new(pairs).label("r²").ceiling(1.0);
        assert!(format!("{:?}", pinned.key(&region(), 1.0, &theme).unwrap()).contains("\"1\""));
    }
}
