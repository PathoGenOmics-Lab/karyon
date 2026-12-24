//! A key to the colours, as a band of its own.
//!
//! A [`Legend`] is a list of keys and colour ramps, and [`LegendTrack`] draws it
//! wherever in the stack the caller pushes it. Nothing in the crate builds one
//! automatically: a track knows the colours it drew, but which of them a reader
//! needs explained is a judgement about the figure rather than about the track.
//!
//! # Why this is a track
//!
//! A legend is a horizontal strip of the figure that carries no coordinates,
//! which is exactly what a [`Track`] is. Making it one means it stacks, clips
//! and lays itself out like everything else, and it goes where the caller puts
//! it rather than where a track decided to squeeze it.
//!
//! It also means the figure reserves room for it. A legend drawn into a corner
//! of a plot that already has data in that corner is a legend with a line
//! through it, which is the failure mode this exists to avoid.
//!
//! # Entries wrap
//!
//! Keys are laid across the band and wrap onto another row when they run out
//! of width, so [`Legend::height`] depends on how wide the figure is. That
//! width is the only thing this track ever asks the shared [`Scale`] for;
//! nothing in it is placed at a position. Nothing is ever dropped for want of
//! room, however many rows that takes.
//!
//! # A key is a copy of the mark
//!
//! Which is what [`Marker`] is for. A colour alone does not identify a mark the
//! figure drew as a wash inside an edge, or as an outline with nothing in it,
//! and the reader has to make the connection by matching hues across half a
//! page. [`Legend::area`] and [`Legend::outline`] draw the swatch the way the
//! track drew the thing.
//!
//! A [`Legend::ramp`] has no fixed colours to copy, so take its two ends from
//! the track that owns them rather than writing them down here. Written down,
//! they stop being true the first time the ramp moves and nothing says so:
//! [`LocusTrack::ramp_ends`](crate::LocusTrack::ramp_ends) is the other side of
//! that.

use crate::scale::Scale;
use crate::style::Symbol;
use crate::svg::{fit_text, text_width, Anchor, SvgWriter};
use crate::theme::{mix, wash, Theme};
use crate::track::{DrawContext, Track};

/// How one key is drawn.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Marker {
    /// A filled square, for anything drawn as an area.
    Box,
    /// A filled circle, for anything drawn as a point.
    Dot,
    /// A categorical point whose geometry carries identity with its colour.
    Symbol(Symbol),
    /// A short stroke, for anything drawn as a line.
    Line,
    /// A stroke half as thick as [`Marker::Line`]'s, for a line drawn
    /// thinner than another of the same colour, as a copy number's minor
    /// allele under its total: two strokes of one width and one colour are a
    /// key that cannot say which line is which.
    ThinLine,
    /// An empty square with an edge, for anything marked by being outlined
    /// rather than by being filled.
    Outline,
    /// A square washed in the colour and edged in it, which is how the crate
    /// draws a large filled shape. A solid swatch beside a washed arrow is a
    /// key that does not look like the thing it explains.
    Area,
    /// An open circle edged in the colour, for a point drawn open rather
    /// than filled because it lacks what the filled ones are coloured by.
    Ring,
}

/// One thing a legend explains.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum LegendItem {
    /// A colour and what it means.
    Key {
        /// What the colour stands for.
        label: String,
        /// The colour itself.
        color: String,
        /// How to draw the swatch.
        marker: Marker,
    },
    /// A continuous scale between two colours.
    ///
    /// For a quantity carried by shade rather than by hue: alignment identity,
    /// a distance, a depth. Drawn as a strip of steps rather than an SVG
    /// gradient, which keeps the output to elements every renderer agrees on.
    Ramp {
        /// What the scale measures.
        label: String,
        /// Colour at the low end.
        from: String,
        /// Colour at the high end.
        to: String,
        /// Number under the low end.
        low: String,
        /// Number under the high end.
        high: String,
        /// A colour the scale passes through on its way, and the number
        /// written there, for a scale with a middle: two hues either side of
        /// a centre that is neither, or one hue on a scale that is not
        /// straight, whose middle is not half its top. `None` for a straight
        /// scale of one hue.
        through: Option<(String, String)>,
    },
    /// A scale cut into steps under one name, each step a colour and the
    /// values it holds, in order: the five bins of linkage with a lead
    /// variant, as LocusZoom draws them.
    ///
    /// One item rather than a key a step, so the name is written once and
    /// the steps stay together on a row, read left to right as a ramp is.
    Steps {
        /// What the steps measure.
        label: String,
        /// Each step's colour and the values it holds, in order.
        steps: Vec<(String, String)>,
        /// How each swatch is drawn.
        marker: Marker,
    },
}

/// A key to what the colours in a figure mean.
///
/// ```
/// use karyon::{AxisTrack, Figure, Legend, LegendTrack, Region};
///
/// let legend = Legend::new()
///     .key("resistant", "#d55e00")
///     .key("susceptible", "#0072b2")
///     .ramp("identity", "#eeeeee", "#333333", "70%", "100%");
///
/// let svg = Figure::new(Region::new("chr1", 0, 1_000).unwrap())
///     .push(AxisTrack::new())
///     .push(LegendTrack::new(legend))
///     .to_svg();
/// assert!(svg.contains("resistant"));
/// ```
#[derive(Debug, Clone, Default, PartialEq)]
#[must_use = "a legend draws nothing until it is in a track"]
pub struct Legend {
    items: Vec<LegendItem>,
    swatch: f64,
    gap: f64,
}

impl Legend {
    /// An empty legend.
    pub fn new() -> Self {
        Legend {
            items: Vec::new(),
            swatch: 10.0,
            gap: 16.0,
        }
    }

    /// Adds a colour and what it means, drawn as a filled square.
    pub fn key(self, label: impl Into<String>, color: impl Into<String>) -> Self {
        self.marked(label, color, Marker::Box)
    }

    /// Adds a key drawn as a point, for a series plotted as points.
    pub fn dot(self, label: impl Into<String>, color: impl Into<String>) -> Self {
        self.marked(label, color, Marker::Dot)
    }

    /// Adds a key drawn with an explicit categorical point shape.
    pub fn symbol(
        self,
        label: impl Into<String>,
        color: impl Into<String>,
        symbol: Symbol,
    ) -> Self {
        self.marked(label, color, Marker::Symbol(symbol))
    }

    /// Adds a key drawn as a stroke, for a series plotted as a line.
    pub fn line(self, label: impl Into<String>, color: impl Into<String>) -> Self {
        self.marked(label, color, Marker::Line)
    }

    /// Adds a key drawn the way a large filled shape is drawn: washed in the
    /// colour and edged in it.
    ///
    /// For gene arrows, matrix cells, ribbons: anything the figure fills. A
    /// solid swatch beside a washed shape is a key that does not look like the
    /// thing it explains.
    pub fn area(self, label: impl Into<String>, color: impl Into<String>) -> Self {
        self.marked(label, color, Marker::Area)
    }

    /// Adds a key drawn as an empty square with an edge.
    ///
    /// For anything the figure marks by outlining rather than by filling. A
    /// solid swatch for an outlined mark is a legend that does not match what
    /// it explains.
    pub fn outline(self, label: impl Into<String>, color: impl Into<String>) -> Self {
        self.marked(label, color, Marker::Outline)
    }

    /// Adds a key with the marker named.
    pub fn marked(
        mut self,
        label: impl Into<String>,
        color: impl Into<String>,
        marker: Marker,
    ) -> Self {
        self.items.push(LegendItem::Key {
            label: label.into(),
            color: color.into(),
            marker,
        });
        self
    }

    /// Adds a continuous scale between two colours.
    pub fn ramp(
        mut self,
        label: impl Into<String>,
        from: impl Into<String>,
        to: impl Into<String>,
        low: impl Into<String>,
        high: impl Into<String>,
    ) -> Self {
        self.items.push(LegendItem::Ramp {
            label: label.into(),
            from: from.into(),
            to: to.into(),
            low: low.into(),
            high: high.into(),
            through: None,
        });
        self
    }

    /// Adds a scale with a middle: `from` at the low end, `middle` at the
    /// centre, which is written between the two halves of the strip, and
    /// `to` at the high end.
    ///
    /// For a quantity read either side of a value that is neither, as a
    /// depth against a sample's usual one or a log ratio against nought. One
    /// hue on a log scale takes it too, with `middle` the colour half way
    /// along: [`PairTrack`](crate::PairTrack) writes there the count it is,
    /// 16.43 on a scale topped at 302.64, which its two ends alone left the
    /// reader to work out.
    #[allow(clippy::too_many_arguments)]
    pub fn diverging(
        mut self,
        label: impl Into<String>,
        from: impl Into<String>,
        middle: impl Into<String>,
        to: impl Into<String>,
        low: impl Into<String>,
        centre: impl Into<String>,
        high: impl Into<String>,
    ) -> Self {
        self.items.push(LegendItem::Ramp {
            label: label.into(),
            from: from.into(),
            to: to.into(),
            low: low.into(),
            high: high.into(),
            through: Some((middle.into(), centre.into())),
        });
        self
    }

    /// Adds a scale cut into steps, each `(colour, values)` in order, under
    /// one name, each swatch drawn as `marker`.
    ///
    /// ```
    /// use karyon::{Legend, LegendItem, Marker};
    ///
    /// let key = Legend::new().steps(
    ///     "r² with rs123",
    ///     [("#357ebd", "< 0.5"), ("#d43f3a", "≥ 0.5")],
    ///     Marker::Dot,
    /// );
    /// assert!(matches!(&key.items()[0], LegendItem::Steps { steps, .. } if steps.len() == 2));
    /// ```
    pub fn steps(
        mut self,
        label: impl Into<String>,
        steps: impl IntoIterator<Item = (impl Into<String>, impl Into<String>)>,
        marker: Marker,
    ) -> Self {
        self.items.push(LegendItem::Steps {
            label: label.into(),
            steps: steps
                .into_iter()
                .map(|(color, values)| (color.into(), values.into()))
                .collect(),
            marker,
        });
        self
    }

    /// Sets the size of one swatch in pixels.
    pub fn swatch(mut self, size: f64) -> Self {
        self.swatch = size.max(2.0);
        self
    }

    /// Sets the space between one key and the next.
    pub fn gap(mut self, gap: f64) -> Self {
        self.gap = gap.max(0.0);
        self
    }

    /// Adds the keys of `other` this legend does not have yet, in `other`'s
    /// order, so a colour two tracks share is explained once.
    pub fn and(mut self, other: &Legend) -> Self {
        for item in &other.items {
            if !self.items.contains(item) {
                self.items.push(item.clone());
            }
        }
        self
    }

    /// The items.
    pub fn items(&self) -> &[LegendItem] {
        &self.items
    }

    /// How many keys the legend holds.
    pub fn len(&self) -> usize {
        self.items.len()
    }

    /// Whether the legend explains nothing.
    pub fn is_empty(&self) -> bool {
        self.items.is_empty()
    }

    /// How wide the widest of its items is drawn with letters of `font`
    /// pixels, which a row narrower than that cannot hold: such an item has
    /// a row to itself and runs past its end.
    pub(crate) fn widest(&self, font: f64) -> f64 {
        self.items
            .iter()
            .map(|item| self.item_width(item, font))
            .fold(0.0, f64::max)
    }

    /// How wide one item needs to be.
    fn item_width(&self, item: &LegendItem, font: f64) -> f64 {
        match item {
            LegendItem::Key { label, .. } => self.swatch + 5.0 + text_width(label, font),
            LegendItem::Ramp {
                label,
                low,
                high,
                through,
                ..
            } => {
                let middle = through
                    .as_ref()
                    .map_or(0.0, |(_, centre)| text_width(centre, font) + 6.0);
                text_width(label, font)
                    + 5.0
                    + text_width(low, font)
                    + 3.0
                    + RAMP_WIDTH
                    + middle
                    + 3.0
                    + text_width(high, font)
            }
            LegendItem::Steps { label, steps, .. } => {
                text_width(label, font)
                    + steps
                        .iter()
                        .map(|(_, values)| 5.0 + self.swatch + 3.0 + text_width(values, font))
                        .sum::<f64>()
            }
        }
    }

    /// The rows the items fall into at this width, each as `(x, item index)`.
    ///
    /// Wrapping rather than truncating: a key that is not drawn is worse than a
    /// legend that is two rows tall, because the reader cannot tell that
    /// anything is missing.
    #[must_use]
    pub fn rows(&self, width: f64, font: f64) -> Vec<Vec<(f64, usize)>> {
        let mut rows: Vec<Vec<(f64, usize)>> = Vec::new();
        let mut current: Vec<(f64, usize)> = Vec::new();
        let mut x = 0.0f64;
        for (index, item) in self.items.iter().enumerate() {
            let needed = self.item_width(item, font);
            if !current.is_empty() && x + needed > width {
                rows.push(std::mem::take(&mut current));
                x = 0.0;
            }
            current.push((x, index));
            x += needed + self.gap;
        }
        if !current.is_empty() {
            rows.push(current);
        }
        rows
    }

    /// Where each step of a scale goes, as a line and how far along it, in the
    /// `width` a scale is given.
    ///
    /// A scale wider than its row has the row to itself and goes on to a
    /// second line under its first step, or from the left edge where a step
    /// does not fit there. Drawn on past the edge, a figure the width of a
    /// journal's column lost the last classes of its colours.
    fn step_places(
        &self,
        label: &str,
        steps: &[(String, String)],
        width: f64,
        font: f64,
    ) -> Vec<(usize, f64)> {
        let start = text_width(label, font) + 5.0;
        let needed = |values: &str| self.swatch + 3.0 + text_width(values, font);
        let widest = steps
            .iter()
            .map(|(_, values)| needed(values))
            .fold(0.0, f64::max);
        let indent = if start + widest <= width { start } else { 0.0 };
        let (mut line, mut x) = (0, start);
        steps
            .iter()
            .map(|(_, values)| {
                let needed = needed(values);
                // A hair over, since a row is handed exactly what it adds to.
                if x > indent && x + needed > width + 1e-6 {
                    line += 1;
                    x = indent;
                }
                let place = (line, x);
                x += needed + 5.0;
                place
            })
            .collect()
    }

    /// Whether a ramp is written on two lines, its name over its colours,
    /// because the row is too narrow for both. On one it ran past the edge of
    /// the image, and what the far end of the scale stood for was lost.
    fn ramp_stands(&self, item: &LegendItem, width: f64, font: f64) -> bool {
        matches!(item, LegendItem::Ramp { label, .. } if !label.is_empty())
            && self.item_width(item, font) > width + 1e-6
    }

    /// How many lines each row takes: one, but for a scale too wide for it.
    fn lines(&self, row: &[(f64, usize)], width: f64, font: f64) -> usize {
        row.iter()
            .map(|&(offset, index)| match &self.items[index] {
                LegendItem::Steps { label, steps, .. } => self
                    .step_places(label, steps, width - offset, font)
                    .last()
                    .map_or(1, |(line, _)| line + 1),
                item if self.ramp_stands(item, width - offset, font) => 2,
                _ => 1,
            })
            .max()
            .unwrap_or(1)
    }

    /// How tall the legend is at this width.
    pub fn height(&self, width: f64, theme: &Theme) -> f64 {
        if self.items.is_empty() {
            return 0.0;
        }
        let font = theme.font_size - 1.0;
        let row = self.swatch.max(font) + 6.0;
        let rows = self.rows(width, font);
        let lines: usize = rows.iter().map(|row| self.lines(row, width, font)).sum();
        lines as f64 * row
    }

    /// Draws one swatch as `marker`, its left edge at `x` and its middle at
    /// `middle`.
    fn mark(
        &self,
        svg: &mut SvgWriter,
        marker: Marker,
        (x, middle): (f64, f64),
        color: &str,
        theme: &Theme,
    ) {
        match marker {
            Marker::Box => svg.rect_rounded(
                x,
                middle - self.swatch / 2.0,
                self.swatch,
                self.swatch,
                theme.corner_radius,
                color,
            ),
            Marker::Dot => svg.circle(x + self.swatch / 2.0, middle, self.swatch / 2.5, color),
            Marker::Symbol(symbol) => svg.symbol(
                x + self.swatch / 2.0,
                middle,
                self.swatch / 2.5,
                symbol,
                color,
            ),
            Marker::Line => svg.line(
                x,
                middle,
                x + self.swatch,
                middle,
                color,
                (self.swatch / 4.0).max(1.5),
            ),
            Marker::ThinLine => svg.line(
                x,
                middle,
                x + self.swatch,
                middle,
                color,
                (self.swatch / 8.0).max(0.75),
            ),
            Marker::Area => {
                svg.rect_rounded(
                    x,
                    middle - self.swatch / 2.0,
                    self.swatch,
                    self.swatch,
                    theme.corner_radius,
                    &wash(color, theme),
                );
                svg.rect_outline(
                    x + 0.55,
                    middle - self.swatch / 2.0 + 0.55,
                    self.swatch - 1.1,
                    self.swatch - 1.1,
                    color,
                    theme.tokens.stroke,
                );
            }
            Marker::Outline => svg.rect_outline(
                x + 0.75,
                middle - self.swatch / 2.0 + 0.75,
                self.swatch - 1.5,
                self.swatch - 1.5,
                color,
                theme.tokens.strong_stroke,
            ),
            Marker::Ring => {
                let edge = theme.tokens.stroke;
                svg.circle_ringed(
                    x + self.swatch / 2.0,
                    middle,
                    self.swatch / 2.5 - edge,
                    theme.surface(),
                    color,
                    edge,
                )
            }
        }
    }

    /// Draws the legend into a rectangle whose top left is `(x, y)`.
    pub fn draw(&self, svg: &mut SvgWriter, x: f64, y: f64, width: f64, theme: &Theme) {
        if self.items.is_empty() {
            return;
        }
        let font = theme.font_size - 1.0;
        let row_height = self.swatch.max(font) + 6.0;

        let mut line = 0;
        for entries in &self.rows(width, font) {
            let top = y + line as f64 * row_height;
            let lines = self.lines(entries, width, font);
            line += lines;
            let middle = top + row_height / 2.0;
            let baseline = middle + font * 0.35;
            // A key drawn in a band keeps the shaded stretches' edges off
            // its words, from its first item to the end of its last.
            if let Some(&(offset, index)) = entries.last() {
                let reach = offset + self.item_width(&self.items[index], font);
                let reach = if lines > 1 { reach.min(width) } else { reach };
                svg.keep_clear(x, top, reach, lines as f64 * row_height);
            }
            for (offset, index) in entries {
                let at = x + offset;
                // A key is one datum drawn as one mark, so it gets a tooltip,
                // and the tooltip carries the colour itself: the swatch shows
                // which hue it is, and a reader matching a figure against a
                // palette wants the value.
                let title = item_title(&self.items[*index]);
                let titled = !title.is_empty();
                if titled {
                    svg.begin_titled(&title);
                }
                match &self.items[*index] {
                    LegendItem::Key {
                        label,
                        color,
                        marker,
                    } => {
                        self.mark(svg, *marker, (at, middle), color, theme);
                        // An item wider than the row has the row to itself,
                        // and its words are cut to the row, every one of them
                        // in its tooltip: at a figure's narrowest they ran
                        // past the right edge of the image.
                        let room = width - offset - self.swatch - 5.0;
                        svg.text(
                            at + self.swatch + 5.0,
                            baseline,
                            &fit_text(label, room, font),
                            &theme.muted,
                            font,
                            Anchor::Start,
                        );
                    }
                    LegendItem::Ramp {
                        label,
                        from,
                        to,
                        low,
                        high,
                        through,
                    } => {
                        let room = width - offset;
                        let stands = self.ramp_stands(&self.items[*index], room, font);
                        // A name longer than the row is cut to it, and whole
                        // in a tooltip, as a key's is.
                        let shown = if stands {
                            fit_text(label, room, font)
                        } else {
                            label.clone()
                        };
                        if shown != *label {
                            svg.begin_titled(label);
                        }
                        svg.text(at, baseline, &shown, &theme.muted, font, Anchor::Start);
                        if shown != *label {
                            svg.end_group();
                        }
                        let (mut cursor, down) = if stands {
                            (at, row_height)
                        } else {
                            (at + text_width(label, font) + 5.0, 0.0)
                        };
                        let (middle, baseline) = (middle + down, baseline + down);
                        svg.text(cursor, baseline, low, &theme.muted, font, Anchor::Start);
                        cursor += text_width(low, font) + 3.0;
                        let top = middle - self.swatch / 2.0;
                        match through {
                            // Two halves with the centre written between them,
                            // so a scale whose ends are not the same distance
                            // from its middle says where the middle is.
                            Some((colour, centre)) => {
                                let half = (RAMP_WIDTH / 2.0, self.swatch);
                                strip(svg, (cursor, top), half, RAMP_STEPS / 2, from, colour);
                                cursor += RAMP_WIDTH / 2.0 + 3.0;
                                svg.text(
                                    cursor,
                                    baseline,
                                    centre,
                                    &theme.muted,
                                    font,
                                    Anchor::Start,
                                );
                                cursor += text_width(centre, font) + 3.0;
                                strip(svg, (cursor, top), half, RAMP_STEPS / 2, colour, to);
                                cursor += RAMP_WIDTH / 2.0 + 3.0;
                            }
                            None => {
                                let whole = (RAMP_WIDTH, self.swatch);
                                strip(svg, (cursor, top), whole, RAMP_STEPS, from, to);
                                cursor += RAMP_WIDTH + 3.0;
                            }
                        }
                        svg.text(cursor, baseline, high, &theme.muted, font, Anchor::Start);
                    }
                    LegendItem::Steps {
                        label,
                        steps,
                        marker,
                    } => {
                        svg.text(at, baseline, label, &theme.muted, font, Anchor::Start);
                        let places = self.step_places(label, steps, width - offset, font);
                        // Each step its own tooltip, as a key is, with its
                        // colour named: the name is the scale's, and the
                        // values are the step's.
                        for ((color, values), (line, along)) in steps.iter().zip(places) {
                            let down = line as f64 * row_height;
                            let left = at + along;
                            svg.begin_titled(&format!("{label} {values}, colour {color}"));
                            self.mark(svg, *marker, (left, middle + down), color, theme);
                            svg.text(
                                left + self.swatch + 3.0,
                                baseline + down,
                                values,
                                &theme.muted,
                                font,
                                Anchor::Start,
                            );
                            svg.end_group();
                        }
                    }
                }
                if titled {
                    svg.end_group();
                }
            }
        }
    }
}

/// What one key stands for, for its tooltip.
///
/// A key with nothing to say gets no group at all rather than an empty one,
/// and a ramp never has anything to say. Its label and both of its ends are
/// already drawn beside the strip in text a reader is looking straight at, so
/// its tooltip was the one in the crate that repeated the page back to it.
///
/// A key does have something: the colour value. The swatch shows the hue and a
/// reader matching a figure against a palette wants the number, so it is
/// named rather than left as a bare hex string dangling after a comma, which
/// made it the one tooltip in the crate that ended in an unlabelled datum.
fn item_title(item: &LegendItem) -> String {
    match item {
        LegendItem::Key { label, color, .. } => {
            if label.is_empty() {
                String::new()
            } else {
                format!("{label}, colour {color}")
            }
        }
        LegendItem::Ramp { .. } | LegendItem::Steps { .. } => String::new(),
    }
}

/// The coloured strip of a ramp, from `from` to `to` in `steps` steps across
/// `size`, with its top left at `at`.
///
/// Steps rather than a gradient, so the output stays to elements every
/// renderer draws the same way.
fn strip(
    svg: &mut SvgWriter,
    at: (f64, f64),
    size: (f64, f64),
    steps: usize,
    from: &str,
    to: &str,
) {
    let step = size.0 / steps as f64;
    for index in 0..steps {
        let t = index as f64 / (steps - 1).max(1) as f64;
        svg.rect(
            at.0 + index as f64 * step,
            at.1,
            step + 0.5,
            size.1,
            &mix(from, to, t),
        );
    }
}

/// How wide the coloured strip of a ramp is drawn.
const RAMP_WIDTH: f64 = 56.0;
/// How many steps the strip is made of.
const RAMP_STEPS: usize = 24;

/// A [`Legend`] as a band of the figure.
#[derive(Debug, Clone)]
#[must_use = "a track draws nothing until it is pushed into a figure"]
pub struct LegendTrack {
    legend: Legend,
    label: Option<String>,
}

impl LegendTrack {
    /// A band drawing `legend`.
    pub fn new(legend: Legend) -> Self {
        LegendTrack {
            legend,
            label: None,
        }
    }

    /// Sets the text shown in the left gutter.
    pub fn label(mut self, label: impl Into<String>) -> Self {
        self.label = Some(label.into());
        self
    }

    /// The legend.
    pub fn legend(&self) -> &Legend {
        &self.legend
    }
}

impl Track for LegendTrack {
    fn noun(&self) -> &str {
        "a key to the colours"
    }

    fn height(&self, scale: &Scale) -> f64 {
        // The theme reaches the height only through the font size, and the
        // default is what the figure will use unless the caller changed it, as
        // in the feature track.
        self.legend
            .height(scale.width(), &Theme::default())
            .max(1.0)
    }

    fn label(&self) -> Option<&str> {
        self.label.as_deref()
    }

    // A key places nothing at a position, so it gives a ruler nothing to
    // measure. Stacked under a tree or a panel of sites, answering yes here
    // brought back the ruler those had just declined.
    fn on_coordinates(&self) -> bool {
        false
    }

    fn draw(&self, ctx: &mut DrawContext<'_>) {
        let band = ctx.band;
        self.legend.draw(ctx.svg, band.x, band.y, band.w, ctx.theme);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An item wider than its row is cut to the row, with every word of it
    /// in its tooltip: at a figure's narrowest, `lowest value in a pixel`
    /// ran past the right edge of the image.
    #[test]
    fn an_item_wider_than_its_row_is_cut_to_it_and_whole_in_its_tooltip() {
        let theme = Theme::default();
        let legend = Legend::new().key("lowest value in a pixel", "#1634c2");
        let mut svg = SvgWriter::new();
        legend.draw(&mut svg, 10.0, 0.0, 80.0, &theme);
        let svg = svg.finish(100.0, 40.0, "#ffffff", "sans-serif");
        assert!(
            svg.contains("<title>lowest value in a pixel, colour #1634c2</title>"),
            "{svg}"
        );
        let font = theme.font_size - 1.0;
        let written = svg
            .split("<text ")
            .nth(1)
            .and_then(|text| text.split_once('>'))
            .and_then(|(_, rest)| rest.split_once("</text>"))
            .map(|(words, _)| words.to_string())
            .expect("the item's words");
        assert!(written.ends_with('\u{2026}'), "{written}");
        let swatch = 10.0 + 5.0;
        assert!(swatch + text_width(&written, font) <= 80.0, "{written}");
        // With room, the item is written whole.
        let mut svg = SvgWriter::new();
        legend.draw(&mut svg, 10.0, 0.0, 400.0, &theme);
        assert!(svg
            .finish(420.0, 40.0, "#ffffff", "sans-serif")
            .contains(">lowest value in a pixel</text>"));
    }

    #[test]
    fn a_key_two_legends_share_is_kept_once() {
        let one = Legend::new().key("A", "#111111").key("C", "#222222");
        let two = Legend::new().key("C", "#222222").key("G", "#333333");
        let both = one.and(&two);
        assert_eq!(both.len(), 3);
        assert_eq!(both.and(&two).len(), 3);
    }
    use crate::figure::Figure;
    use crate::region::Region;
    use crate::svg::escape;

    fn region() -> Region {
        Region::new("chr1", 0, 1_000).unwrap()
    }

    fn legend() -> Legend {
        Legend::new()
            .key("resistant", "#d55e00")
            .dot("susceptible", "#0072b2")
            .line("mean depth", "#009e73")
    }

    /// A scale with a middle is drawn as two halves with the centre written
    /// between them, and one without as a single strip, as it was.
    #[test]
    fn a_diverging_ramp_writes_its_centre_between_two_halves() {
        let draw = |legend: Legend| {
            Figure::new(region())
                .show_region_label(false)
                .push(LegendTrack::new(legend))
                .to_svg()
        };
        let plain = draw(Legend::new().ramp("depth", "#ffffff", "#000000", "0", "9"));
        let middle = draw(
            Legend::new().diverging("depth", "#0000ff", "#eeeeee", "#ff0000", "0×", "1×", "3×"),
        );
        let steps = |svg: &str| svg.matches("<rect").count();
        assert_eq!(
            steps(&middle),
            steps(&plain),
            "two halves of half the steps"
        );
        assert!(middle.contains(">1×</text>"), "{middle}");
        assert!(
            middle.contains("fill=\"#eeeeee\""),
            "through the centre colour"
        );
    }

    /// A scale in steps writes its name once and each step's swatch and
    /// values after it, each step with its colour in its tooltip, and takes
    /// the room it draws in, on one row.
    #[test]
    fn steps_are_keyed_under_one_name_each_with_its_colour() {
        let theme = Theme::light();
        let steps = Legend::new().steps(
            "r² with rs1",
            [("#357ebd", "< 0.5"), ("#d43f3a", "≥ 0.5")],
            Marker::Dot,
        );
        let svg = Figure::new(region())
            .show_region_label(false)
            .push(LegendTrack::new(steps.clone()))
            .to_svg();
        assert_eq!(svg.matches(">r² with rs1</text>").count(), 1, "{svg}");
        for (color, values) in [("#357ebd", "< 0.5"), ("#d43f3a", "≥ 0.5")] {
            let title = format!(
                "<title>r² with rs1 {}, colour {color}</title>",
                escape(values)
            );
            let at = svg
                .find(&title)
                .unwrap_or_else(|| panic!("no {title} in {svg}"));
            let step = &svg[at..at + svg[at..].find("</g>").unwrap()];
            assert!(step.contains("<circle") && step.contains(color), "{step}");
            assert!(
                step.contains(&format!(">{}</text>", escape(values))),
                "{step}"
            );
        }
        let font = theme.font_size - 1.0;
        let wide = text_width("r² with rs1", font)
            + 2.0 * (5.0 + 10.0 + 3.0)
            + text_width("< 0.5", font)
            + text_width("≥ 0.5", font);
        assert!((steps.widest(font) - wide).abs() < 1e-9);
        assert_eq!(steps.rows(wide, font).len(), 1);
    }

    /// A scale of more classes than its row holds goes on to another line, at
    /// every width a figure can be, and the legend is as tall as its lines.
    #[test]
    fn a_scale_too_wide_for_its_row_goes_on_to_another_line() {
        let theme = Theme::light();
        let font = theme.font_size - 1.0;
        let names = [
            "< 0.2",
            "0.2\u{2013}0.4",
            "0.4\u{2013}0.6",
            "0.6\u{2013}0.8",
            "\u{2265} 0.8",
        ];
        let legend = Legend::new()
            .steps(
                "r\u{b2} with rs1",
                names.map(|name| ("#357ebd", name)),
                Marker::Dot,
            )
            .key("after it", "#000000");
        let one = Legend::new()
            .key("after it", "#000000")
            .height(900.0, &theme);
        for width in [90.0, 140.0, 200.0, 260.0, 336.0, 900.0] {
            let height = legend.height(width, &theme);
            let mut svg = SvgWriter::new();
            legend.draw(&mut svg, 0.0, 0.0, width, &theme);
            let body = svg.finish(900.0, height, "#ffffff", "Arial");
            let mut lowest = 0.0f64;
            for name in names.iter().chain([&"after it"]) {
                let end = body
                    .find(&format!(">{}</text>", escape(name)))
                    .unwrap_or_else(|| panic!("no {name} at {width}"));
                let tag = &body[body[..end].rfind("<text").unwrap()..end];
                let number = |key: &str| -> f64 {
                    let at = tag.find(key).unwrap() + key.len();
                    tag[at..at + tag[at..].find('"').unwrap()].parse().unwrap()
                };
                assert!(
                    number(" x=\"") + text_width(name, font) <= width + 0.01,
                    "{name} runs past {width}: {tag}"
                );
                lowest = lowest.max(number(" y=\""));
            }
            assert!(lowest < height && lowest > height - one, "{width}");
        }
        assert_eq!(legend.height(900.0, &theme), one);
        assert!(legend.height(200.0, &theme) >= 3.0 * one);
    }

    /// A ramp its row has no room for is written on two lines, its name over
    /// its colours, so both ends of the scale are on the figure.
    #[test]
    fn a_ramp_too_wide_for_its_row_puts_its_name_above_its_colours() {
        let theme = Theme::light();
        let name = "alternate copies among a pixel's calls";
        let legend = Legend::new().ramp(name, "#ffffff", "#000000", "some", "all");
        let one = legend.height(900.0, &theme);
        assert_eq!(legend.height(200.0, &theme), 2.0 * one);
        for (width, cut) in [(900.0, false), (240.0, false), (130.0, true)] {
            let mut svg = SvgWriter::new();
            legend.draw(&mut svg, 0.0, 0.0, width, &theme);
            let body = svg.finish(900.0, 40.0, "#ffffff", "Arial");
            let end = body.find(">all</text>").unwrap();
            let tag = &body[body[..end].rfind("<text").unwrap()..end];
            let x: f64 = tag[tag.find(" x=\"").unwrap() + 4..]
                .split('"')
                .next()
                .unwrap()
                .parse()
                .unwrap();
            assert!(
                x + text_width("all", theme.font_size - 1.0) <= width,
                "{tag}"
            );
            // Cut only where it has to be, and then whole in a tooltip.
            assert_eq!(
                body.contains("<title>alternate copies"),
                cut,
                "{width}: {body}"
            );
        }
    }

    /// A ring is keyed as a ring: an edge in the colour round a disc of the
    /// page, so the key looks like the open point it explains.
    #[test]
    fn a_ring_is_keyed_as_an_edge_round_the_page() {
        let theme = Theme::light();
        let svg = Figure::new(region())
            .show_region_label(false)
            .push(LegendTrack::new(Legend::new().marked(
                "no r²",
                "#5b5480",
                Marker::Ring,
            )))
            .to_svg();
        let edge = svg.find("fill=\"#5b5480\"").expect("the edge");
        let disc = svg[edge..]
            .find(&format!("fill=\"{}\"", theme.surface()))
            .expect("and the disc over it");
        assert!(
            svg[edge..edge + disc].matches("<circle").count() == 1,
            "{svg}"
        );
    }

    /// A thin line is keyed half as thick as a line, so a key holding both
    /// in one colour says which is which.
    #[test]
    fn a_thin_line_is_keyed_thinner_than_a_line() {
        let svg = Figure::new(region())
            .show_region_label(false)
            .push(LegendTrack::new(
                Legend::new()
                    .line("total", "#777777")
                    .marked("minor", "#777777", Marker::ThinLine),
            ))
            .to_svg();
        let widths: Vec<&str> = svg
            .split("stroke=\"#777777\" stroke-width=\"")
            .skip(1)
            .map(|rest| &rest[..rest.find('"').unwrap()])
            .collect();
        assert_eq!(widths, ["2.5", "1.25"], "{svg}");
    }

    #[test]
    fn an_empty_legend_takes_no_room_and_draws_nothing() {
        let theme = Theme::light();
        assert_eq!(Legend::new().height(500.0, &theme), 0.0);
        let svg = Figure::new(region())
            .show_region_label(false)
            .push(LegendTrack::new(Legend::new()))
            .to_svg();
        assert!(!svg.contains("NaN"));
    }

    #[test]
    fn keys_wrap_rather_than_being_dropped() {
        let theme = Theme::light();
        let mut wide = Legend::new();
        for index in 0..12 {
            wide = wide.key(format!("category number {index}"), "#0072b2");
        }
        assert_eq!(wide.rows(2_000.0, 10.0).len(), 1, "room for one row");
        let narrow = wide.rows(300.0, 10.0);
        assert!(narrow.len() > 3, "wrapped onto {} rows", narrow.len());
        // Every key survives the wrapping.
        assert_eq!(narrow.iter().map(|row| row.len()).sum::<usize>(), 12);
        assert!(wide.height(300.0, &theme) > wide.height(2_000.0, &theme));
    }

    #[test]
    fn one_key_too_wide_for_the_band_still_gets_its_own_row() {
        let long = Legend::new().key("a".repeat(400), "#0072b2");
        assert_eq!(long.rows(100.0, 10.0).len(), 1);
    }

    #[test]
    fn an_area_key_is_washed_and_edged_like_the_shape_it_explains() {
        let svg = Figure::new(region())
            .show_region_label(false)
            .push(LegendTrack::new(
                Legend::new().area("gene family", "#0072b2"),
            ))
            .to_svg();
        let theme = Theme::light();
        assert!(svg.contains(&wash("#0072b2", &theme)), "no wash");
        assert!(svg.contains("stroke=\"#0072b2\""), "no edge");
    }

    #[test]
    fn an_outlined_key_is_drawn_as_an_outline() {
        // A solid swatch for a mark the figure draws as an outline is a legend
        // that does not match what it explains.
        let svg = Figure::new(region())
            .show_region_label(false)
            .push(LegendTrack::new(
                Legend::new().outline("unmatched", "#111111"),
            ))
            .to_svg();
        assert!(svg.contains("fill=\"none\" stroke=\"#111111\""), "{svg}");
    }

    #[test]
    fn every_marker_shape_is_drawn() {
        let svg = Figure::new(region())
            .show_region_label(false)
            .push(LegendTrack::new(legend()))
            .to_svg();
        assert!(svg.contains("#d55e00"), "the box");
        assert!(svg.contains("<circle"), "the dot");
        assert!(svg.contains("<line"), "the stroke");
        for word in ["resistant", "susceptible", "mean depth"] {
            assert!(svg.contains(word), "missing {word}");
        }
    }

    #[test]
    fn a_ramp_is_drawn_as_steps_between_its_two_ends() {
        let svg = Figure::new(region())
            .show_region_label(false)
            .push(LegendTrack::new(
                Legend::new().ramp("identity", "#ffffff", "#000000", "70%", "100%"),
            ))
            .to_svg();
        assert!(svg.contains(">identity</text>"));
        assert!(svg.contains(">70%</text>") && svg.contains(">100%</text>"));
        // A real ramp: both ends reached, and many shades between them.
        assert!(svg.contains("#000000"), "the dark end");
        let mut shades: Vec<&str> = svg
            .match_indices("<rect ")
            .filter_map(|(at, _)| {
                let rest = &svg[at..];
                let head = &rest[..rest.find("/>")?];
                let fill = head.find("fill=\"")? + 6;
                Some(&head[fill..fill + 7])
            })
            .filter(|shade| shade.starts_with('#'))
            .collect();
        shades.sort_unstable();
        shades.dedup();
        assert!(
            shades.len() > 15,
            "only {} shades: {shades:?}",
            shades.len()
        );
    }

    #[test]
    fn a_key_names_its_colour_and_a_ramp_says_nothing_at_all() {
        let svg = Figure::new(region())
            .show_region_label(false)
            .push(LegendTrack::new(
                Legend::new()
                    .key("resistant", "#d55e00")
                    .ramp("identity", "#eeeeee", "#333333", "70%", "100%"),
            ))
            .to_svg();
        // The colour is the one thing the swatch shows without saying, and it
        // is named rather than left bare after a comma.
        assert!(
            svg.contains("<title>resistant, colour #d55e00</title>"),
            "{svg}"
        );
        // The ramp's label and both its ends are drawn beside it in text, so a
        // tooltip repeating them would be the page read back to the reader.
        assert!(!svg.contains("70% to 100%</title>"), "{svg}");
        assert!(
            svg.contains(">70%</text>") && svg.contains(">100%</text>"),
            "the ends are still drawn, {svg}"
        );
        // One key and nothing else claiming a tooltip.
        assert_eq!(svg.matches("<title>").count(), 1);
        assert_eq!(svg.matches("<g>").count(), 1);
    }

    #[test]
    fn a_key_with_no_label_opens_no_group_at_all() {
        let svg = Figure::new(region())
            .show_region_label(false)
            .push(LegendTrack::new(Legend::new().key("", "#d55e00")))
            .to_svg();
        assert!(!svg.contains("<title>"), "{svg}");
        assert!(svg.contains("#d55e00"), "the swatch is still drawn");
    }

    #[test]
    fn the_band_is_as_tall_as_the_legend_needs() {
        let scale = Scale::new(&region(), 0.0, 900.0);
        let narrow = Scale::new(&region(), 0.0, 120.0);
        let track = LegendTrack::new(legend());
        assert!(track.height(&narrow) > track.height(&scale));
        assert!(track.height(&scale) > 0.0);
    }
}
