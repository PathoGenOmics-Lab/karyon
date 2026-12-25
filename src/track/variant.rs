//! Point events along the sequence: SNPs, indels, insertion sites, peaks.
//!
//! A [`Variant`] is a position, an optional value and an optional category,
//! which is the least a mark needs in order to be placed, sized and coloured.
//! Nothing about the track is particular to sequence variation: any event that
//! happens at one base and may carry a magnitude plots the same way.
//!
//! # Lollipops until they smear, then ticks
//!
//! A lollipop is a stem with a ringed head, and the height of the stem is the
//! value against the top of the track. Density is what decides between the two
//! styles, so [`VariantStyle`] is worth choosing again whenever the number of
//! marks changes by an order of magnitude. The ring is what keeps two marks a
//! base apart reading as two: it is drawn in the background colour, so a head
//! in front of another head still has an edge. Two heads closer than a head
//! is wide are one blot all the same, and are moved apart along the band, on
//! stems that rise at their calls and lean over to them; a head that touches
//! none stays where its call is.
//!
//! # Only lollipops carry a tooltip
//!
//! A lollipop is one mark per call that a pointer can land on, so each one
//! names itself: its position, its category and the number it carried.
//!
//! A tick does not, and the reason is the same one that chose ticks in the
//! first place. Reaching for [`VariantStyle::Tick`] is the caller saying the
//! marks are now too dense to be told apart, which is the statement a binned
//! track makes when it draws one point per pixel column rather than one per
//! datum. A mark a reader cannot isolate is not a mark worth naming, and
//! naming every tick in a genome-wide panel adds about two thirds again to the
//! size of the file for labels nobody can reach.
//!
//! # The axis appears only when the stems are measuring something
//!
//! Ticks ignore their values by design, and a variant with no value gets a full
//! height stem, so in either case a number at the top of the band would be one
//! invented for the picture. The axis is therefore drawn only when several
//! conditions hold at once, and the caller asking for it is only one of them.
//! Pin the ceiling with [`VariantTrack::max`] whenever two panels are meant to
//! carry the same quantity.
//!
//! # A category's colour is its place in the queue
//!
//! Categories take palette slots in order of first appearance, so the colouring
//! is a property of the order the list arrives in rather than of the names in
//! it. Appending leaves the marks already drawn alone; sorting the same
//! variants by position or by frequency hands out different colours. Two
//! figures that have to agree on what red means must be given their variants in
//! one order, or one order of categories through
//! [`VariantTrack::category_order`], which fixes each category's slot whatever
//! the window holds. The command line hands it the categories of every call
//! of the file ranked from the most damaging consequence to the least, so a
//! category's colour does not hang on which call happens to come first in
//! the window, nor move in a zoom that leaves out a more damaging one, and
//! is one colour across the panels of a figure of several places.
//!
//! [`VariantTrack::uniform_color`] paints every call one colour instead, as a
//! figure whose calls are to match a colour already used elsewhere asks. The
//! categories keep their shapes, on the marks and in the key, so a missense
//! call and a synonymous one can still be told apart in one colour. There are
//! four shapes, and a fifth category takes the first one's again, so in one
//! colour no more than four can be told apart; the command line refuses
//! more.

use std::collections::BTreeSet;

use crate::region::Region;
use crate::scale::Scale;
use crate::style::{cut_ticks, legible_ticks, Emphasis, QuantitativeAxis, Symbol};
use crate::svg::Anchor;
use crate::theme::Theme;
use crate::track::axis::group_thousands;
use crate::track::genotype::spelled;
use crate::track::{DrawContext, Legend, Track};

/// How a variant track is drawn.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum VariantStyle {
    /// A stem with a head, the height of the stem showing the value. Reads
    /// well up to a few hundred variants.
    Lollipop,
    /// A plain vertical tick, ignoring the value. The right choice once the
    /// variants are dense enough that heads would overlap into a smear.
    Tick,
    /// A small mark at each variant's value, with no stem down to the
    /// baseline: a thousand allele fractions along a chromosome, whose stems
    /// would be one block of ink.
    Point,
    /// Bars of how many variants fall in each window of round width, stacked
    /// by category, ignoring the value.
    Count,
}

/// A point event at a single base.
#[derive(Debug, Clone, PartialEq)]
#[must_use = "a variant draws nothing until it is in a track"]
#[non_exhaustive]
pub struct Variant {
    /// Position, 0-based. A VCF line at `POS` becomes `POS - 1`. A call at a
    /// position before the figure's window whose [`Variant::alleles`] differ
    /// at a base inside it, as a deletion's do, is drawn at the first base of
    /// the window.
    pub pos: u64,
    /// Height of the stem, in the units of the track maximum. `None` draws a
    /// full-height stem, which is what you want when the variant has no
    /// quantity attached.
    pub value: Option<f64>,
    /// Group this variant belongs to, which decides its colour and its legend
    /// entry. Typically the consequence, the lineage or the sample.
    pub category: Option<String>,
    /// The reference allele and the alternate allele this call is of, as a
    /// VCF's `REF` and `ALT` spell them, which its tooltip writes as `C>T`
    /// and, zoomed to a few pixels a base, the alternate beside its head.
    pub alleles: Option<(String, String)>,
}

impl Variant {
    /// A variant at a 0-based position.
    pub fn new(pos: u64) -> Self {
        Variant {
            pos,
            value: None,
            category: None,
            alleles: None,
        }
    }

    /// Sets the reference allele and the alternate one, as `REF` and `ALT`
    /// spell them.
    pub fn alleles(mut self, reference: impl Into<String>, alternate: impl Into<String>) -> Self {
        self.alleles = Some((reference.into(), alternate.into()));
        self
    }

    /// Sets the value driving the stem height, for example an allele frequency.
    pub fn value(mut self, value: f64) -> Self {
        self.value = Some(value);
        self
    }

    /// Sets the category driving the colour.
    pub fn category(mut self, category: impl Into<String>) -> Self {
        self.category = Some(category.into());
        self
    }

    /// Where in `region` the call is drawn, or `None` where it changes
    /// nothing there; see [`stands_at`].
    pub(crate) fn stands_in(&self, region: &Region) -> Option<u64> {
        let (reference, alternate) = self
            .alleles
            .as_ref()
            .map_or(("", ""), |(reference, alternate)| {
                (reference.as_str(), alternate.as_str())
            });
        stands_at(self.pos, reference, alternate, region)
    }
}

/// Where in `region` a call anchored at `pos` is drawn: at its anchor, or at
/// the region's first base where the anchor lies before it and what
/// `reference` and `alternate` differ by reaches in. `None` for a call that
/// changes no base of the region.
///
/// A deletion is written with the base before the ones it takes, so a window
/// that starts at the first of those holds the whole of it and not its `POS`.
/// Such a call was read, named in the key and measured on the axis, and drawn
/// nowhere.
pub(crate) fn stands_at(
    pos: u64,
    reference: &str,
    alternate: &str,
    region: &Region,
) -> Option<u64> {
    if region.contains(pos) {
        return Some(pos);
    }
    if pos > region.start() {
        return None;
    }
    // What the alleles share is no change. It is taken off their ends first
    // and off their starts after, which leaves a deletion inside a repeat
    // where a VCF aligns it, at the repeat's start.
    let (reference, alternate) = (reference.as_bytes(), alternate.as_bytes());
    let alike = |(a, b): &(&u8, &u8)| a.eq_ignore_ascii_case(b);
    let shortest = reference.len().min(alternate.len());
    let tail = reference
        .iter()
        .rev()
        .zip(alternate.iter().rev())
        .take_while(alike)
        .count();
    let head = reference
        .iter()
        .zip(alternate)
        .take(shortest - tail)
        .take_while(alike)
        .count();
    let from = pos.saturating_add(head as u64);
    let to = pos.saturating_add((reference.len() - tail) as u64);
    (from < to && from < region.end() && to > region.start()).then(|| region.start())
}

/// Variants drawn as lollipops or ticks, coloured by category.
///
/// Categories are coloured in order of first appearance, so the same input
/// always produces the same figure. That determinism is the point: a figure
/// that recolours itself when a sample is added is not one you can put in a
/// paper.
///
/// ```
/// use karyon::{Figure, Region, Variant, VariantTrack};
///
/// let variants = vec![
///     Variant::new(1000).value(0.9).category("missense"),
///     Variant::new(1500).value(0.3).category("synonymous"),
/// ];
/// let svg = Figure::new(Region::parse("chr1:1-3000").unwrap())
///     .push(VariantTrack::new(variants).label("variants"))
///     .to_svg();
/// assert!(svg.contains("missense"));
/// ```
#[derive(Debug, Clone)]
#[must_use = "a track draws nothing until it is pushed into a figure"]
pub struct VariantTrack {
    variants: Vec<Variant>,
    label: Option<String>,
    height: f64,
    style: Option<VariantStyle>,
    radius: f64,
    max: Option<f64>,
    show_legend: bool,
    show_scale: bool,
    color: Option<String>,
    uniform: Option<String>,
    axis: QuantitativeAxis,
    title: Option<String>,
    order: Vec<String>,
}

impl VariantTrack {
    /// A track holding `variants`.
    pub fn new(variants: impl Into<Vec<Variant>>) -> Self {
        VariantTrack {
            variants: variants.into(),
            label: None,
            height: 55.0,
            style: None,
            radius: 4.0,
            max: None,
            show_legend: true,
            show_scale: true,
            color: None,
            uniform: None,
            axis: QuantitativeAxis::new(),
            title: None,
            order: Vec::new(),
        }
    }

    /// Deals the palette's slots to the categories `order` names, each the
    /// slot of its place in it, whether or not a variant of the track carries
    /// it. Categories it leaves out take the slots after it, in order of
    /// first appearance.
    ///
    /// Two tracks cut from one list at different windows then paint a
    /// category alike, which first appearance alone cannot promise: the
    /// window decides which category comes first. Name every category the
    /// whole list holds, and the zoom no longer moves a colour.
    pub fn category_order<S: Into<String>>(mut self, order: impl IntoIterator<Item = S>) -> Self {
        self.order.clear();
        for category in order {
            let category = category.into();
            if !self.order.contains(&category) {
                self.order.push(category);
            }
        }
        self
    }

    /// Sets the text shown in the left gutter.
    pub fn label(mut self, label: impl Into<String>) -> Self {
        self.label = Some(label.into());
        self
    }

    /// Sets the band height in pixels.
    pub fn height(mut self, height: f64) -> Self {
        self.height = height.max(2.0);
        self
    }

    /// Sets how the variants are drawn, however many of them there are.
    ///
    /// Left alone, a track draws lollipops while there is room for their
    /// heads and changes past it, zoom by zoom: variants with values become
    /// [`VariantStyle::Point`], and variants without, whose heads would all
    /// stand in one row, [`VariantStyle::Count`]. The figure says so under
    /// its band.
    pub fn style(mut self, style: VariantStyle) -> Self {
        self.style = Some(style);
        self
    }

    /// Sets the radius of the lollipop head.
    pub fn radius(mut self, radius: f64) -> Self {
        self.radius = radius.max(0.5);
        self
    }

    /// Pins the value that reaches the full band height.
    ///
    /// Without this the track uses the largest value on screen, which makes
    /// two panels of the same figure silently disagree about scale.
    pub fn max(mut self, max: f64) -> Self {
        self.max = Some(max);
        self.axis.max = Some(max);
        self
    }

    /// Uses a shared quantitative-axis contract for range, ticks, units and
    /// reference lines.
    pub fn axis(mut self, axis: QuantitativeAxis) -> Self {
        self.max = axis.max;
        self.axis = axis;
        self
    }

    /// Draws or hides the category legend.
    pub fn show_legend(mut self, show: bool) -> Self {
        self.show_legend = show;
        self
    }

    /// Draws or hides the value axis.
    pub fn show_scale(mut self, show: bool) -> Self {
        self.show_scale = show;
        self
    }

    /// What the stems measure, written under the track's name while the
    /// value axis is drawn, such as `AF` for the allele fraction a VCF gives.
    pub fn axis_title(mut self, title: impl Into<String>) -> Self {
        self.title = Some(title.into());
        self
    }

    /// Whether the height of a mark is the value of its variant.
    fn by_value(&self) -> bool {
        !matches!(self.style, Some(VariantStyle::Tick | VariantStyle::Count))
    }

    /// Whether any variant carries a value, or the track was given a top to
    /// measure them against.
    fn valued(&self) -> bool {
        self.max.is_some() || self.axis.max.is_some() || self.value_ceiling().is_some()
    }

    /// How the variants in view are drawn: as [`VariantTrack::style`] says, or
    /// as lollipops while their heads fit.
    ///
    /// Heads with no value stand in one row, which holds a band's width of
    /// them. Values spread them over the height of the band, which holds
    /// [`ROWS_OF_HEADS`] times that before heads moved apart send their stems
    /// across each other. Points take over from there, until they would cover
    /// the band.
    fn style_in(&self, scale: &Scale) -> VariantStyle {
        if let Some(style) = self.style {
            return style;
        }
        let (start, end) = scale.bounds();
        let heads = self
            .variants
            .iter()
            .filter(|variant| (start..end).contains(&variant.pos))
            .count();
        let row = heads as f64 * 2.0 * self.radius;
        match self.valued() {
            true if self.covered_by(heads) > scale.width() => VariantStyle::Count,
            true if row > ROWS_OF_HEADS * scale.width() => VariantStyle::Point,
            false if row > scale.width() => VariantStyle::Count,
            _ => VariantStyle::Lollipop,
        }
    }

    /// How much of the band, in pixels along it, `points` of them would cover
    /// laid side by side. Forty thousand allele fractions over a genome were a
    /// solid bar in two colours, which said neither where the calls were nor
    /// what they were worth.
    fn covered_by(&self, points: usize) -> f64 {
        points as f64 * (2.0 * POINT).powi(2) / self.height
    }

    /// Whether there is a scale worth drawing.
    ///
    /// Three things have to be true. The heights have to be the values, which
    /// rules out [`VariantStyle::Tick`], where every mark is full height by
    /// design, and [`VariantStyle::Count`], which has a scale of its own. Some variant has to carry a value, or the ceiling of one is an
    /// invention rather than a measurement. And the caller has to want it.
    fn has_scale(&self) -> bool {
        self.show_scale && self.by_value() && (self.max.is_some() || self.value_ceiling().is_some())
    }

    /// Sets the colour used for variants without a category.
    pub fn color(mut self, color: impl Into<String>) -> Self {
        self.color = Some(color.into());
        self
    }

    /// Paints every variant `color`, whatever its category, in place of a
    /// colour each category.
    ///
    /// Each category keeps the shape its place in the queue gives it, on the
    /// marks and in the key, which is then drawn in the one colour, so a
    /// missense call is still told from a synonymous one in a figure whose
    /// calls all had to be dark red. There are four shapes, and the fifth
    /// place in the queue takes the first one's again, so a track of more
    /// than four categories in one colour draws two of them alike. A tick
    /// has no shape, so ticks in one colour carry no category a reader could
    /// see, and are drawn with no key: one of shapes would name marks the
    /// band does not draw.
    pub fn uniform_color(mut self, color: impl Into<String>) -> Self {
        self.uniform = Some(color.into());
        self
    }

    /// The variants in the track.
    pub fn variants(&self) -> &[Variant] {
        &self.variants
    }

    /// Distinct categories, in order of first appearance.
    #[must_use]
    pub fn categories(&self) -> Vec<&str> {
        let mut seen: Vec<&str> = Vec::new();
        for variant in &self.variants {
            if let Some(category) = variant.category.as_deref() {
                if !seen.contains(&category) {
                    seen.push(category);
                }
            }
        }
        seen
    }

    /// Largest finite value carried by any variant, if any.
    /// The floor and ceiling the stems are measured against.
    ///
    /// A free ceiling is rounded to a value worth labelling, so a panel whose
    /// tallest call is 0.98 is read against 1 and not against 0.98.
    fn value_range(&self) -> (f64, f64) {
        let pinned = self.axis.max.or(self.max);
        let data_ceiling = pinned.or_else(|| self.value_ceiling()).unwrap_or(1.0);
        let (floor, ceiling) = self.axis.resolve(0.0, data_ceiling);
        if pinned.is_some() {
            (floor, ceiling)
        } else {
            self.axis.nice(floor, ceiling)
        }
    }

    /// Whether a call `kept` keeps stands past `ceiling`, which its stem is
    /// drawn up to and no further.
    fn past(&self, ceiling: f64, kept: impl Fn(&Variant) -> bool) -> bool {
        self.by_value()
            && self
                .variants
                .iter()
                .filter(|variant| kept(variant))
                .any(|variant| {
                    variant
                        .value
                        .is_some_and(|value| value.is_finite() && value > ceiling)
                })
    }

    fn value_ceiling(&self) -> Option<f64> {
        self.variants
            .iter()
            .filter_map(|v| v.value)
            .filter(|v| v.is_finite() && *v > 0.0)
            .fold(None, |acc: Option<f64>, v| {
                Some(acc.map_or(v, |a| a.max(v)))
            })
    }

    /// The categories the track holds, each with its palette slot, in the
    /// order of their slots: the place [`VariantTrack::category_order`]
    /// gave it, else after every place it gave, by first appearance.
    fn slots(&self) -> Vec<(&str, usize)> {
        let mut unlisted = self.order.len();
        let mut slots: Vec<(&str, usize)> = self
            .categories()
            .into_iter()
            .map(|category| {
                let slot = self.order.iter().position(|known| known == category);
                let slot = slot.unwrap_or_else(|| {
                    unlisted += 1;
                    unlisted - 1
                });
                (category, slot)
            })
            .collect();
        slots.sort_by_key(|&(_, slot)| slot);
        slots
    }

    /// The key: each category as its mark, or as a swatch of its colour where
    /// `style` draws bars.
    fn legend(&self, theme: &Theme, style: VariantStyle) -> Legend {
        self.slots()
            .into_iter()
            .fold(Legend::new(), |legend, (category, slot)| {
                let ink = self.ink(theme, slot);
                match style {
                    VariantStyle::Count => legend.key(category, ink),
                    _ => legend.symbol(category, ink, theme.symbol(slot)),
                }
            })
    }

    /// Whether the key is drawn: where it is asked for, and not over ticks or
    /// bars in one colour, which nothing tells apart.
    fn keyed(&self, style: VariantStyle) -> bool {
        let shaped = matches!(style, VariantStyle::Lollipop | VariantStyle::Point);
        self.show_legend && (shaped || self.uniform.is_none())
    }

    /// The colour of the category in palette slot `slot`: its own, or the
    /// one every call is painted where [`VariantTrack::uniform_color`] says.
    fn ink<'a>(&'a self, theme: &'a Theme, slot: usize) -> &'a str {
        self.uniform.as_deref().unwrap_or_else(|| theme.color(slot))
    }
}

/// The stems a key of several rows leaves, in pixels, where the band is tall
/// enough to have had them under a key of one.
const STEMS: f64 = 40.0;

/// How many rows' worth of heads a band of values holds before its lollipops
/// are drawn without stems.
const ROWS_OF_HEADS: f64 = 1.25;

/// The width of a row of heads, in pixels, at which a track keeps room for the
/// numbers beside bars it may come to draw: about the plot of a figure one
/// column of a journal wide.
const FEWEST_FOR_BARS: f64 = 300.0;

/// The radius of a [`VariantStyle::Point`], in pixels.
const POINT: f64 = 1.75;

/// The narrowest window a bar of [`VariantStyle::Count`] counts, in pixels.
const NARROWEST_BAR: f64 = 4.0;

impl Track for VariantTrack {
    fn noun(&self) -> &str {
        "variant calls"
    }

    fn height(&self, scale: &Scale) -> f64 {
        self.height_in(scale, &Theme::default())
    }

    // In the theme it is drawn in, since the words of the key wrap in it.
    fn height_in(&self, scale: &Scale, theme: &Theme) -> f64 {
        let style = self.style_in(scale);
        if !self.keyed(style) {
            return self.height;
        }
        // The stems keep the room a key of one row leaves them, up to
        // `STEMS`, however many rows it wraps onto: in a figure the width of
        // a journal's column the second row came out of the stems, which had
        // 17 pixels left to tell a fraction of 0.1 from one of 1.
        let key = self.legend(theme, style).height(scale.width(), theme);
        let row = self.legend(theme, style).height(f64::INFINITY, theme);
        let stems = (self.height - row - self.radius).clamp(2.0, STEMS);
        self.height.max(key + self.radius + stems)
    }

    fn label(&self) -> Option<&str> {
        self.label.as_deref()
    }

    fn axis_title(&self) -> Option<&str> {
        self.has_scale().then_some(self.title.as_deref()).flatten()
    }

    fn axis_title_in(&self, scale: &Scale) -> Option<&str> {
        self.axis_title()
            .filter(|_| self.style_in(scale) != VariantStyle::Count)
    }

    /// Room for the labels of the axis, the `+` of a pinned top a call runs
    /// past among them wherever one does.
    fn y_axis_width(&self, theme: &Theme) -> f64 {
        // Whether bars are drawn is the window's to say and the window is not
        // known here, so a track with the variants for them keeps the room a
        // window of a crowded one would need.
        let row = match self.valued() {
            true => self.covered_by(self.variants.len()),
            false => self.variants.len() as f64 * 2.0 * self.radius,
        };
        let bars = self.style == Some(VariantStyle::Count)
            || self.style.is_none() && row > FEWEST_FOR_BARS;
        let counts = if self.show_scale && bars {
            let most = group_thousands((self.variants.len() as u64 / 30).max(100));
            crate::svg::text_width(&most, theme.font_size - 1.0) + 8.0
        } else {
            0.0
        };
        if !self.has_scale() {
            return counts;
        }
        let (floor, ceiling) = self.value_range();
        let past = self.past(ceiling, |_| true);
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
            .max(counts - 8.0)
            + 8.0
    }

    /// What the marks are, where they are not the lollipops a reader of the
    /// figure may take them for.
    fn footnotes(&self, region: &Region, px_per_bp: f64, _theme: &Theme) -> Vec<String> {
        let scale = Scale::new(region, 0.0, px_per_bp * region.len() as f64);
        if self.style_in(&scale) != VariantStyle::Count {
            return Vec::new();
        }
        let counts = Counts::of(self, &self.slots(), region, &scale);
        let total: usize = counts.bars.iter().map(Bar::total).sum();
        if total == 0 {
            return Vec::new();
        }
        vec![format!(
            "{} {} counted in windows of {} bases; the tallest bar holds {}",
            group_thousands(total as u64),
            if total == 1 { "variant" } else { "variants" },
            group_thousands(counts.window),
            group_thousands(counts.most() as u64)
        )]
    }

    /// How close a place has to be for every variant to have its own mark.
    fn notes(&self, region: &Region, px_per_bp: f64, _theme: &Theme) -> Vec<String> {
        let scale = Scale::new(region, 0.0, px_per_bp * region.len() as f64);
        let (None, drawn) = (self.style, self.style_in(&scale)) else {
            return Vec::new();
        };
        let heads = self
            .variants
            .iter()
            .filter(|variant| variant.stands_in(region).is_some())
            .count();
        let (rows, how) = match drawn {
            VariantStyle::Count if self.valued() => (
                ROWS_OF_HEADS,
                "so bars count them and their values are left out",
            ),
            VariantStyle::Count => (1.0, "so bars count them"),
            VariantStyle::Point => (ROWS_OF_HEADS, "so each is a point"),
            _ => return Vec::new(),
        };
        let fits = rows * scale.width() / (2.0 * self.radius);
        let span = region.len() as f64 * fits / heads as f64;
        let step = 10f64.powf(span.max(10.0).log10().floor() - 1.0);
        vec![format!(
            "{} variants are too many for a stem and a head each at this width, {how}; a \
             place of about {} bases gives each its own",
            group_thousands(heads as u64),
            group_thousands(((span / step).floor() * step).max(1.0) as u64)
        )]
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

        let style = self.style_in(ctx.scale);
        let slots = self.slots();
        let default_color = self
            .uniform
            .clone()
            .or_else(|| self.color.clone())
            .unwrap_or_else(|| ctx.theme.accent.clone());
        // A colour and a symbol are a property of the category, not of the
        // variant, and both were being worked out inside the loop: a linear
        // scan of the category list and a fresh `String` for every mark. On a
        // panel of two hundred thousand calls with a handful of consequences
        // that is two hundred thousand scans and two hundred thousand
        // allocations for a handful of distinct answers.
        let palette: Vec<(String, Symbol)> = slots
            .iter()
            .map(|&(_, slot)| {
                (
                    self.ink(ctx.theme, slot).to_string(),
                    ctx.theme.symbol(slot),
                )
            })
            .collect();
        let slot_of = |category: Option<&str>| -> Option<usize> {
            category.and_then(|name| slots.iter().position(|&(c, _)| c == name))
        };
        let (floor, ceiling) = self.value_range();

        let legend = self.legend(ctx.theme, style);

        // Leave room for the legend so a tall stem does not run through it.
        let legend_room = if self.keyed(style) && !slots.is_empty() {
            legend.height(band.w, ctx.theme)
        } else {
            0.0
        };
        let radius = self.radius * ctx.visual_scale;
        let stem_room = (band.h - legend_room - radius).max(ctx.px(2.0));
        if style == VariantStyle::Count {
            let counts = Counts::of(self, &slots, ctx.region, ctx.scale);
            let room = (band.h - legend_room - 2.0).max(2.0);
            counts.draw(ctx, room, |slot| match slot {
                Some(index) => palette[index].0.as_str(),
                None => default_color.as_str(),
            });
            if self.keyed(style) && !slots.is_empty() {
                legend.draw(ctx.svg, band.x, band.y, band.w, ctx.theme);
            }
            return;
        }
        let y_of = |value: f64| {
            baseline - ((value - floor) / (ceiling - floor)).clamp(0.0, 1.0) * stem_room
        };

        // A pinned top below a call in view draws it at the top, as a call
        // of the top's value: a fraction of 2 under a pin of 1 was drawn as
        // a 1. The top label says `1+`, and each call cut short carries a
        // bar across its head at the top.
        let cut = self.past(ceiling, |variant| variant.stands_in(ctx.region).is_some());
        let size = ctx.theme.font_size - 1.0;
        let (ticks, labels) = cut_ticks(
            &self.axis,
            self.axis.values(floor, ceiling),
            (floor, ceiling),
            (false, cut),
        );
        let shown = legible_ticks(&ticks, y_of, size);
        if self.has_scale() {
            // The height a variant at the ceiling reaches, which is where the
            // top of the scale is and nowhere else.
            for &value in &shown {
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
            for reference in &self.axis.references {
                if !reference.value.is_finite()
                    || reference.value < floor
                    || reference.value > ceiling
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
            if ctx.axis.w > 0.0 {
                let right = ctx.axis.right() - 4.0;
                for (value, label) in ticks.iter().zip(labels) {
                    if !shown.contains(value) {
                        continue;
                    }
                    let y = y_of(*value);
                    ctx.svg.text(
                        right,
                        (y + size * 0.35).min(baseline),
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
        }

        // Ticks are the caller saying the marks are too dense to be told apart,
        // and this is where that statement is made good. Two ticks on the same
        // pixel column in the same colour are the same ink: a tick carries no
        // height, no symbol and no tooltip, so the second one adds a line to
        // the document and nothing to the picture. Measured on two hundred
        // thousand calls over two megabases, they landed on eight hundred and
        // sixty-seven columns, so two hundred and thirty of every two hundred
        // and thirty-one were drawing over one already there.
        //
        // Lollipops are not folded, and must not be: their height is the value
        // and their head is a thing a pointer lands on, so two at one column
        // are two different claims.
        let mut drawn: BTreeSet<(i64, usize)> = BTreeSet::new();

        // Where each lollipop's head is drawn: at its call, but for heads that
        // would cover each other, which are moved apart along the band.
        let heads: Vec<(f64, f64)> = self
            .variants
            .iter()
            .filter_map(|variant| {
                let pos = variant.stands_in(ctx.region)?;
                let top = variant
                    .value
                    .filter(|value| value.is_finite())
                    .map_or(baseline - stem_room, y_of);
                Some((ctx.scale.x_center(pos), top))
            })
            .collect();
        let moved = if style == VariantStyle::Lollipop {
            apart(&heads, radius, band.x, band.right())
        } else {
            Vec::new()
        };
        // Zoomed until the reference's bases are letters, a head with room
        // on its right has its alternate allele written there.
        let lettered = ctx.scale.px_per_bp() >= crate::track::sequence::LETTER_PX;
        let letter_size = ctx.theme.font_size - 1.0;
        let mut at = 0;
        // Points are named while a pointer can tell one from the next.
        let named = heads.len() as f64 <= 4.0 * band.w;
        let mut pointed: BTreeSet<(i64, i64, usize)> = BTreeSet::new();

        for variant in &self.variants {
            let Some(pos) = variant.stands_in(ctx.region) else {
                continue;
            };
            let x = ctx.scale.x_center(pos);
            let slot = slot_of(variant.category.as_deref());
            let color: &str = match slot {
                Some(index) => palette
                    .get(index)
                    .map_or(default_color.as_str(), |(color, _)| color.as_str()),
                None => default_color.as_str(),
            };

            match style {
                VariantStyle::Count => unreachable!("bars are drawn above"),
                VariantStyle::Point => {
                    let top = variant
                        .value
                        .filter(|value| value.is_finite())
                        .map_or(baseline - stem_room, y_of);
                    // Whole at the baseline too, where the band ends.
                    let top = top.min(baseline - POINT);
                    // Two in one colour on one pixel are one mark.
                    let pixel = (x.round() as i64, top.round() as i64);
                    if !pointed.insert((pixel.0, pixel.1, slot.unwrap_or(usize::MAX))) {
                        continue;
                    }
                    let symbol = slot
                        .and_then(|index| palette.get(index))
                        .map_or(Symbol::Circle, |(_, symbol)| *symbol);
                    if named {
                        ctx.svg
                            .begin_titled(&tooltip(variant, self.title.as_deref()));
                    }
                    ctx.svg.symbol(x, top, POINT, symbol, color);
                    if named {
                        ctx.svg.end_group();
                    }
                }
                VariantStyle::Tick => {
                    // The column, not the coordinate: the mark is a hairline and
                    // its own width is what decides whether two of them are one.
                    if !drawn.insert((x.round() as i64, slot.unwrap_or(usize::MAX))) {
                        continue;
                    }
                    // Not named, and the style is the reason. Choosing ticks is
                    // the caller saying the marks are too dense to be told
                    // apart, which is the same statement a binned track makes
                    // when it draws one point per pixel column: a mark a
                    // pointer cannot land on alone is not one worth naming.
                    // Naming them anyway costs about two thirds of the file.
                    ctx.svg.line(
                        x,
                        baseline,
                        x,
                        baseline - stem_room,
                        color,
                        ctx.theme.tokens.stroke,
                    );
                }
                VariantStyle::Lollipop => {
                    let top = variant
                        .value
                        .filter(|value| value.is_finite())
                        .map_or(baseline - stem_room, y_of);
                    let head = moved.get(at).copied().unwrap_or(x);
                    // A lollipop is a stem and a head, and the group is what
                    // makes the two of them one thing. A tooltip on half of a
                    // mark is worse than none.
                    ctx.svg
                        .begin_titled(&tooltip(variant, self.title.as_deref()));
                    if (head - x).abs() < 1e-9 {
                        ctx.svg
                            .line(x, baseline, x, top, color, ctx.theme.tokens.stroke);
                    } else {
                        // A head moved off its call stands on a stem that
                        // rises at the call and leans over to it at the
                        // last, so the stem still says where the call is.
                        let knee = (top + 2.0 * radius).min(baseline);
                        ctx.svg.polyline(
                            &[(x, baseline), (x, knee), (head, top)],
                            color,
                            ctx.theme.tokens.stroke,
                        );
                    }
                    // The ring is what keeps two variants a base apart reading
                    // as two variants instead of one blob.
                    let symbol = slot
                        .and_then(|index| palette.get(index))
                        .map_or(Symbol::Circle, |(_, symbol)| *symbol);
                    ctx.svg.symbol_ringed(
                        head,
                        top,
                        radius,
                        symbol,
                        color,
                        ctx.theme.surface(),
                        ctx.theme.tokens.hairline,
                    );
                    // Past the top, a bar across the head in the alert
                    // colour, or in the ink where the head is in it already.
                    if variant
                        .value
                        .is_some_and(|value| value.is_finite() && value > ceiling)
                    {
                        let alert = ctx.theme.color(1);
                        let ink = if color.eq_ignore_ascii_case(alert) {
                            ctx.theme.foreground.as_str()
                        } else {
                            alert
                        };
                        ctx.svg.line(
                            head - radius * 1.8,
                            top,
                            head + radius * 1.8,
                            top,
                            ink,
                            ctx.theme.tokens.stroke * 1.25,
                        );
                    }
                    let written = variant
                        .alleles
                        .as_ref()
                        .map(|(_, alternate)| alternate.as_str())
                        .filter(|alternate| lettered && written_beside(alternate));
                    if let Some(alternate) = written {
                        let width = crate::svg::text_width(alternate, letter_size);
                        let beside = Beside {
                            radius,
                            size: letter_size,
                            width,
                            right: band.right(),
                        };
                        if beside.has_room(at, &heads, &moved) {
                            // A base in the colour the reference's letter of
                            // it is drawn in, and more than one in the ink.
                            let ink = match alternate.as_bytes() {
                                [base] => ctx.theme.bases.of(*base),
                                _ => &ctx.theme.foreground,
                            };
                            ctx.svg.text(
                                head + radius + 1.5,
                                top + letter_size * 0.35,
                                alternate,
                                ink,
                                letter_size,
                                Anchor::Start,
                            );
                        }
                    }
                    ctx.svg.end_group();
                    at += 1;
                }
            }
        }

        if self.keyed(style) && !slots.is_empty() {
            legend.draw(ctx.svg, band.x, band.y, band.w, ctx.theme);
        }
    }
}

/// The variants of one window, counted by category.
struct Bar {
    /// The first base of the window in view, 0-based.
    start: u64,
    /// One past its last base in view.
    end: u64,
    /// How many each category of the track's slots has, and last those with
    /// no category.
    held: Vec<usize>,
}

impl Bar {
    fn total(&self) -> usize {
        self.held.iter().sum()
    }
}

/// The variants in view counted in windows of a round width, which is what
/// [`VariantStyle::Count`] draws.
struct Counts<'a> {
    window: u64,
    bars: Vec<Bar>,
    categories: Vec<&'a str>,
}

impl<'a> Counts<'a> {
    /// The windows of 1, 2 or 5 times a power of ten bases that come out at
    /// [`NARROWEST_BAR`] pixels or wider, each starting at a multiple of its
    /// width whatever the figure's place, so the bars of two figures of one
    /// zoom are bars of the same windows.
    fn of(
        track: &VariantTrack,
        slots: &[(&'a str, usize)],
        region: &Region,
        scale: &Scale,
    ) -> Self {
        let least = (NARROWEST_BAR * scale.bp_per_px()).max(1.0);
        let power = 10f64.powf(least.log10().floor());
        let window = [1.0, 2.0, 5.0, 10.0]
            .iter()
            .map(|times| times * power)
            .find(|window| *window >= least * (1.0 - 1e-9))
            .unwrap_or(10.0 * power)
            .round() as u64;
        let mut held: std::collections::BTreeMap<u64, Vec<usize>> =
            std::collections::BTreeMap::new();
        for variant in &track.variants {
            let Some(pos) = variant.stands_in(region) else {
                continue;
            };
            let slot = variant
                .category
                .as_deref()
                .and_then(|name| slots.iter().position(|(category, _)| *category == name))
                .unwrap_or(slots.len());
            held.entry(pos / window)
                .or_insert_with(|| vec![0; slots.len() + 1])[slot] += 1;
        }
        Counts {
            window,
            bars: held
                .into_iter()
                .map(|(at, held)| Bar {
                    start: (at * window).max(region.start()),
                    end: (at + 1).saturating_mul(window).min(region.end()),
                    held,
                })
                .collect(),
            categories: slots.iter().map(|(category, _)| *category).collect(),
        }
    }

    /// The most variants any window holds.
    fn most(&self) -> usize {
        self.bars.iter().map(Bar::total).max().unwrap_or(0)
    }

    /// Draws the bars over the baseline of the band, `room` pixels to the
    /// tallest, under a scale of whole numbers.
    fn draw<'c>(
        &self,
        ctx: &mut DrawContext<'_>,
        room: f64,
        color: impl Fn(Option<usize>) -> &'c str,
    ) {
        let baseline = ctx.band.bottom();
        let most = self.most();
        if most == 0 {
            return;
        }
        let axis = QuantitativeAxis::new();
        let (_, ceiling) = axis.nice(0.0, most as f64);
        let y_of = |count: f64| baseline - count / ceiling * room;
        let size = ctx.theme.font_size - 1.0;
        // Under the bars, and at whole numbers alone: no window holds half a
        // variant.
        let ticks: Vec<f64> = axis
            .values(0.0, ceiling)
            .into_iter()
            .filter(|tick| tick.fract() == 0.0)
            .collect();
        for tick in legible_ticks(&ticks, y_of, size) {
            let y = y_of(tick);
            if tick > 0.0 {
                ctx.svg.line(
                    ctx.band.x,
                    y,
                    ctx.band.right(),
                    y,
                    &ctx.theme.rule,
                    ctx.theme.tokens.hairline,
                );
            }
            let label = group_thousands(tick as u64);
            if crate::svg::text_width(&label, size) + 4.0 <= ctx.axis.w {
                ctx.svg.text(
                    ctx.axis.right() - 4.0,
                    (y + size * 0.35).min(baseline),
                    &label,
                    &ctx.theme.muted,
                    size,
                    Anchor::End,
                );
            }
        }
        for bar in &self.bars {
            let left = ctx.scale.x(bar.start);
            // A gap between neighbours, which a window cut off by the edge of
            // the figure may be too narrow for.
            let width = (ctx.scale.x(bar.end) - left - 0.5).max(0.5);
            ctx.svg.begin_titled(&self.said(bar));
            let mut below = 0usize;
            for (slot, held) in bar.held.iter().enumerate().filter(|(_, held)| **held > 0) {
                let (from, to) = (y_of(below as f64), y_of((below + held) as f64));
                let known = (slot < self.categories.len()).then_some(slot);
                ctx.svg.rect(left, to, width, from - to, color(known));
                below += held;
            }
            ctx.svg.end_group();
        }
    }

    /// What a reader pointing at a bar is told: where the window is, how many
    /// variants it holds, and how many of each category.
    fn said(&self, bar: &Bar) -> String {
        let total = bar.total();
        let mut text = format!(
            "{} {}, {}-{}",
            group_thousands(total as u64),
            if total == 1 { "variant" } else { "variants" },
            group_thousands(bar.start.saturating_add(1)),
            group_thousands(bar.end)
        );
        for (category, held) in self.categories.iter().zip(&bar.held) {
            if *held > 0 && !category.is_empty() {
                text.push_str(&format!(", {held} {category}"));
            }
        }
        text
    }
}

/// Whether an alternate allele is written beside its head: a few bases, three
/// at most, of the letters a sequence is spelled in. A longer one, or a
/// symbolic allele such as `<DEL>`, is named in the tooltip alone.
fn written_beside(alternate: &str) -> bool {
    (1..=3).contains(&alternate.len()) && alternate.bytes().all(|b| b.is_ascii_alphabetic())
}

/// The room a head's alternate allele needs on its right.
struct Beside {
    radius: f64,
    size: f64,
    width: f64,
    right: f64,
}

impl Beside {
    /// Whether the allele beside head `at` of `heads`, their calls' centres,
    /// drawn at `drawn`, stays in the band and clear of every other head and
    /// stem: a mark whose head is lower than the letters passes under them,
    /// and any other in their way is crossed by them.
    fn has_room(&self, at: usize, heads: &[(f64, f64)], drawn: &[f64]) -> bool {
        let (x, top) = (drawn[at], heads[at].1);
        let (from, to) = (x + self.radius + 1.0, x + self.radius + 2.0 + self.width);
        if to > self.right {
            return false;
        }
        let bottom = top + self.size * 0.4;
        !heads
            .iter()
            .zip(drawn)
            .enumerate()
            .any(|(other, ((stem, high), head))| {
                let across = (head + self.radius > from && head - self.radius < to)
                    || (*stem >= from - 1.0 && *stem <= to + 1.0);
                other != at && across && high - self.radius < bottom
            })
    }
}

/// Where each head of `heads`, their centres in the order they are drawn,
/// is drawn across a band from `left` to `right`, so no two of them cover
/// each other.
///
/// Two heads whose centres are closer than a head is wide were one mark: a
/// call at 761,110 of 0.50 and one four bases on of 0.53 drew two heads of
/// four pixels a pixel apart, and the figure said nothing. Heads that touch,
/// and those that touch them, are laid in a row a head and a pixel apart,
/// in the order of their calls, centred where their calls are on average,
/// and kept inside the band, unless that carries one of them past
/// [`MOST_LEAN`]; a head that touches none stays where it was, so a figure
/// with no heads that touch is drawn as it always was. A row moved
/// onto another head takes that one in and is laid out again. Heads too many
/// for the band to hold in a row are left where they are, which is the
/// density ticks are for, and so is a band so crowded that a head has
/// thousands of others within a head's width of it: two hundred thousand
/// calls over four megabases were twenty times as slow to draw, looking at
/// every pair of heads, for rows no band could hold.
fn apart(heads: &[(f64, f64)], radius: f64, left: f64, right: f64) -> Vec<f64> {
    let mut drawn: Vec<f64> = heads.iter().map(|(x, _)| *x).collect();
    let width = 2.0 * radius;
    // The pairs of heads within a head's width of each other across the
    // band, which the rounds below look at each of.
    const MOST_PAIRS: usize = 1_000_000;
    let mut across = drawn.clone();
    across.sort_by(f64::total_cmp);
    let mut pairs = 0usize;
    let mut reach = 0;
    for (at, x) in across.iter().enumerate() {
        reach = reach.max(at);
        while reach + 1 < across.len() && across[reach + 1] - x < width {
            reach += 1;
        }
        pairs += reach - at;
        if pairs > MOST_PAIRS {
            return drawn;
        }
    }
    let mut group: Vec<usize> = (0..heads.len()).collect();
    fn root(group: &mut [usize], mut at: usize) -> usize {
        while group[at] != at {
            group[at] = group[group[at]];
            at = group[at];
        }
        at
    }
    let pitch = width + 1.0;
    // A row moved onto a head takes it in, so the groups only grow, and a
    // few rounds settle every figure a lollipop is drawn for.
    for _ in 0..16 {
        let mut order: Vec<usize> = (0..heads.len()).collect();
        order.sort_by(|a, b| drawn[*a].total_cmp(&drawn[*b]));
        let mut joined = false;
        for (from, &a) in order.iter().enumerate() {
            for &b in &order[from + 1..] {
                let dx = drawn[b] - drawn[a];
                if dx >= width {
                    break;
                }
                let dy = heads[b].1 - heads[a].1;
                if dx.hypot(dy) < width {
                    let (ra, rb) = (root(&mut group, a), root(&mut group, b));
                    if ra != rb {
                        group[ra] = rb;
                        joined = true;
                    }
                }
            }
        }
        if !joined {
            break;
        }
        let mut members: std::collections::BTreeMap<usize, Vec<usize>> =
            std::collections::BTreeMap::new();
        for at in 0..heads.len() {
            let top = root(&mut group, at);
            members.entry(top).or_default().push(at);
        }
        for mut row in members.into_values().filter(|row| row.len() > 1) {
            let span = (row.len() - 1) as f64 * pitch;
            if span > right - left - width {
                continue;
            }
            row.sort_by(|a, b| {
                heads[*a]
                    .0
                    .total_cmp(&heads[*b].0)
                    .then(heads[*a].1.total_cmp(&heads[*b].1))
                    .then(a.cmp(b))
            });
            let middle = row.iter().map(|at| heads[*at].0).sum::<f64>() / row.len() as f64;
            let first = (middle - span / 2.0)
                .max(left + radius)
                .min(right - radius - span);
            for (index, at) in row.iter().enumerate() {
                drawn[*at] = first + index as f64 * pitch;
            }
        }
    }
    let far = |at: &usize| (drawn[*at] - heads[*at].0).abs() > MOST_LEAN * pitch;
    let long: BTreeSet<usize> = (0..heads.len())
        .filter(far)
        .map(|at| root(&mut group, at))
        .collect();
    if !long.is_empty() {
        let loose = (0..heads.len())
            .filter(|at| long.contains(&root(&mut group, *at)))
            .collect();
        beside(heads, &mut drawn, loose, radius, (left, right));
    }
    drawn
}

/// How far a head is drawn from its call, in heads. Past it a stem lies over
/// its neighbours, and says less of where its call is than a head under
/// another does.
const MOST_LEAN: f64 = 3.0;

/// Puts each of the heads `loose` in the nearest free place to its call, at
/// its own height, among the others as `drawn` has them; one with no place
/// near enough stays at its call, under what is there.
///
/// For a row of [`apart`] that grew long: heads of a dozen heights, each
/// touching the next, were laid out as if they were all of one, and the last
/// of them stood eighty pixels from its call.
fn beside(
    heads: &[(f64, f64)],
    drawn: &mut [f64],
    mut loose: Vec<usize>,
    radius: f64,
    (left, right): (f64, f64),
) {
    let width = 2.0 * radius;
    let column = |x: f64| (x / width).floor() as i64;
    let mut placed: std::collections::BTreeMap<i64, Vec<(f64, f64)>> =
        std::collections::BTreeMap::new();
    let held: BTreeSet<usize> = loose.iter().copied().collect();
    for at in (0..heads.len()).filter(|at| !held.contains(at)) {
        let head = (drawn[at], heads[at].1);
        placed.entry(column(head.0)).or_default().push(head);
    }
    loose.sort_by(|a, b| heads[*a].0.total_cmp(&heads[*b].0).then(a.cmp(b)));
    let steps = (MOST_LEAN * (width + 1.0)).floor() as i64;
    for at in loose {
        let (x, y) = heads[at];
        let free = |near: &f64| {
            let inside = *near >= left + radius && *near <= right - radius;
            let clear = |head: &(f64, f64)| (head.0 - near).hypot(head.1 - y) >= width;
            inside
                && placed
                    .range(column(*near) - 1..=column(*near) + 1)
                    .all(|(_, column)| column.iter().all(clear))
        };
        let offsets = (1..=steps).flat_map(|step| [step as f64, -step as f64]);
        let near = std::iter::once(x)
            .chain(offsets.map(|offset| x + offset))
            .find(free)
            .unwrap_or(x);
        drawn[at] = near;
        placed.entry(column(near)).or_default().push((near, y));
    }
}

/// What a reader hovering one mark is told.
///
/// The noun first, then the position in the 1-based form the ruler under it
/// prints and the change, `C>T`, where the call carries its alleles, then
/// what kind of event it is and what number it carried. All but the position
/// are optional in the data and none is invented when it is absent: a mark
/// with nothing but a position says nothing but its noun and a position.
///
/// The noun is there because every tooltip in the crate is `what it is, where
/// it is`, and a mark that opened on a bare `31,218,401` was the one glyph on
/// a sheet answering in a different grammar from the pileup above it.
///
/// The number is named rather than printed bare, because `0.55` on its own is
/// not a statement. What it is named is what the caller titled the axis, `AF`
/// for the allele fractions a VCF gives, and `value` where the caller said
/// nothing, since the track takes any quantity at all: the same band draws
/// allele fractions, peak heights and read counts, and only the caller knows
/// which.
///
/// Only lollipops are named. See the module documentation for why a tick is
/// not.
fn tooltip(variant: &Variant, measure: Option<&str>) -> String {
    let mut text = format!(
        "variant, {}",
        group_thousands(variant.pos.saturating_add(1))
    );
    // The change, `C>T`, after the place it is at, each allele spelled to
    // twelve characters and counted past them, as a genotype's tooltip
    // spells it: an indel's REF can run to thousands of bases.
    if let Some((reference, alternate)) = &variant.alleles {
        text.push(' ');
        text.push_str(&spelled(reference));
        text.push('>');
        text.push_str(&spelled(alternate));
    }
    if let Some(category) = variant.category.as_deref() {
        if !category.is_empty() {
            text.push_str(", ");
            text.push_str(category);
        }
    }
    // Named as the axis names it, `AF 0.48`, where the axis has a title.
    if let Some(value) = variant.value {
        if value.is_finite() {
            text.push_str(", ");
            text.push_str(measure.unwrap_or("value"));
            text.push(' ');
            text.push_str(&exact_value(value));
        }
    }
    text
}

/// The value written out in full, for the tooltip and nowhere else.
///
/// [`format_value`] is an axis-label abbreviator and belongs on the axis, where
/// the room is a few characters wide and `1.2k` is the only thing that fits. A
/// tooltip has no width constraint at all and is the one place a reader goes
/// for the exact figure, so a read depth of 1,234 that came back as `1.2k` had
/// been rounded by a layout decision made somewhere else on the page.
///
/// The integer part is grouped like every other number in a tooltip, and the
/// fraction is written to a fixed two places rather than to however many the
/// value happens to need. Fixed, because the track takes allele fractions,
/// peak heights and read counts without being told which: a rule that dropped
/// the decimals from whole numbers would put `1` under a pointer and `0.98`
/// under the one beside it, and a reader comparing two marks would be reading
/// two formats. `1.00` and `0.98` line up; `1,234.00` is the price of that,
/// and it is a price paid in one trailing zero.
fn exact_value(value: f64) -> String {
    if !value.is_finite() {
        // The one caller filters these out. Saying `0.00` would claim a
        // measurement of zero, so if this is ever reached it says what it got.
        return format!("{value}");
    }
    let sign = if value < 0.0 { "-" } else { "" };
    let magnitude = value.abs();
    // An f64 holds consecutive integers up to 2^53, so it holds consecutive
    // hundredths up to a hundredth of that, and above it the two decimal
    // places below are the formatter's invention rather than the value's:
    // 999,999,999,999,999 comes back as `.04`. Past that the magnitude is all
    // there is to say, and it says it in seven characters rather than in the
    // three hundred and ten `f64::MAX` expands to under a pointer.
    const EXACT_HUNDREDTHS: f64 = (1u64 << 53) as f64 / 100.0;
    if magnitude >= EXACT_HUNDREDTHS {
        return format!("{value:.3e}");
    }
    let hundredths = (magnitude * 100.0).round() as u64;
    format!(
        "{sign}{}.{:02}",
        group_thousands(hundredths / 100),
        hundredths % 100
    )
}

/// Label for a point on the value axis.
///
/// Variant values are usually allele frequencies, which live between zero and
/// one and need decimals to say anything, but the track takes any quantity at
/// all, so large numbers still have to come out short.
#[cfg(test)]
fn format_value(value: f64) -> String {
    if !value.is_finite() {
        return "0".to_string();
    }
    if value >= 1_000_000.0 {
        return format!("{}M", crate::svg::text_rounded(value / 1e6, 1));
    }
    if value >= 1_000.0 {
        return format!("{}k", crate::svg::text_rounded(value / 1e3, 1));
    }
    if value >= 1.0 {
        return crate::svg::text_rounded(value, 1);
    }
    crate::svg::text_rounded(value, 2)
}

/// Rounds to `decimals` places and drops the point when nothing is left of it.
#[cfg(test)]
#[cfg(test)]
mod tests {
    use super::*;
    use crate::figure::Figure;

    /// A key that wraps takes its rows from the band's height and not from the
    /// stems, so two calls of different fractions are told apart in a figure
    /// the width of a journal's column. A band asked to be tall is left as
    /// asked, and one row of key changes nothing.
    #[test]
    fn a_key_of_several_rows_leaves_the_stems_their_room() {
        let calls: Vec<Variant> = ["missense_variant", "synonymous_variant", "stop_gained"]
            .iter()
            .zip([50, 150, 250])
            .map(|(kind, at)| Variant::new(at).value(0.5).category(*kind))
            .collect();
        let track = VariantTrack::new(calls);
        let theme = Theme::default();
        let region = Region::new("chr1", 0, 400).unwrap();
        let room = |track: &VariantTrack, width: f64| {
            let scale = Scale::new(&region, 0.0, width);
            let key = track
                .legend(&theme, VariantStyle::Lollipop)
                .height(width, &theme);
            track.height(&scale) - key - track.radius
        };
        let wide = room(&track, 900.0);
        for width in [110.0, 140.0, 200.0, 300.0] {
            assert!(
                room(&track, width) >= wide.min(STEMS),
                "{width}: {} of {wide}",
                room(&track, width)
            );
        }
        let height = |track: &VariantTrack, width| track.height(&Scale::new(&region, 0.0, width));
        assert_eq!(height(&track, 900.0), track.height);
        let tall = track.clone().height(200.0);
        assert_eq!(height(&tall, 110.0), 200.0);
    }

    /// The title names what the stems measure, and there is nothing to
    /// title where no stem measures anything.
    #[test]
    fn the_axis_is_titled_only_while_it_is_drawn() {
        let valued = vec![Variant::new(10).value(0.4), Variant::new(20).value(0.9)];
        let titled = VariantTrack::new(valued.clone()).axis_title("AF");
        assert_eq!(Track::axis_title(&titled), Some("AF"));
        let svg = Figure::new(Region::new("chr1", 0, 100).unwrap())
            .push(titled.clone().label("calls"))
            .to_svg();
        assert!(svg.contains(">AF</text>"), "{svg}");
        // And a stem's tooltip names its value the same way.
        assert!(svg.contains("<title>variant, 11, AF 0.40</title>"), "{svg}");
        let plain = Figure::new(Region::new("chr1", 0, 100).unwrap())
            .push(VariantTrack::new(valued.clone()))
            .to_svg();
        assert!(
            plain.contains("<title>variant, 11, value 0.40</title>"),
            "{plain}"
        );
        assert_eq!(Track::axis_title(&titled.clone().show_scale(false)), None);
        assert_eq!(Track::axis_title(&titled.style(VariantStyle::Tick)), None);
        let unvalued = VariantTrack::new(vec![Variant::new(10)]).axis_title("AF");
        assert_eq!(
            Track::axis_title(&unvalued),
            None,
            "no value, no scale, no title"
        );
    }

    /// A window of exactly the bases a deletion takes starts one base past
    /// its `POS`. The call was named in the key and measured on the axis and
    /// drawn nowhere; it is drawn at the first of them on the page.
    #[test]
    fn a_deletion_that_reaches_into_the_window_is_drawn_at_its_first_base() {
        let calls = [Variant::new(19)
            .value(0.25)
            .category("deletion")
            .alleles("GAAA", "G")];
        let drawn = |from: u64, to: u64, style: VariantStyle| {
            Figure::new(Region::new("chr1", from, to).unwrap())
                .push(VariantTrack::new(calls.clone()).style(style))
                .to_svg()
        };
        let stem = |svg: &str| -> Option<f64> {
            let (_, mark) = svg.split_once("GAAA&gt;G")?;
            let (_, x) = mark.split_once("<line x1=\"")?;
            x.split('"').next()?.parse().ok()
        };
        // The deleted bases, 21 to 23, and a window that opens on the last.
        for (from, to) in [(20, 23), (22, 40)] {
            let svg = drawn(from, to, VariantStyle::Lollipop);
            let region = Region::new("chr1", from, to).unwrap();
            // The rule under the band, which starts where the window does.
            let (_, rule) = svg.split_once("<line x1=\"").unwrap();
            let left: f64 = rule.split('"').next().unwrap().parse().unwrap();
            let x = stem(&svg).unwrap_or_else(|| panic!("no call in {svg}"));
            let base = (882.0 - left) / region.len() as f64;
            assert!((x - left - base / 2.0).abs() < 1.0, "{x} from {left}");
            assert!(svg.contains("<title>variant, 20 GAAA&gt;G, deletion, "));
            assert_ne!(
                drawn(from, to, VariantStyle::Tick).matches("<line").count(),
                Figure::new(region)
                    .push(VariantTrack::new(Vec::new()).style(VariantStyle::Tick))
                    .to_svg()
                    .matches("<line")
                    .count()
            );
        }
        // Past the last base it takes there is nothing of it.
        assert_eq!(stem(&drawn(23, 40, VariantStyle::Lollipop)), None);
    }

    /// Where a call stands: at its anchor wherever that is in view, at the
    /// window's first base where a base it changes is, and nowhere where only
    /// what its alleles share is.
    #[test]
    fn a_call_stands_where_it_changes_the_window() {
        let at = |reference: &str, alternate: &str, from: u64, to: u64| {
            let region = Region::new("chr1", from, to).unwrap();
            stands_at(19, reference, alternate, &region)
        };
        assert_eq!(at("GAAA", "G", 10, 30), Some(19));
        assert_eq!(at("GAAA", "G", 20, 23), Some(20));
        assert_eq!(at("gaaa", "G", 22, 30), Some(22));
        assert_eq!(at("GAAA", "G", 23, 30), None);
        // Two of four bases of a repeat gone, which are its first two.
        assert_eq!(at("GAAAA", "GAA", 20, 21), Some(20));
        assert_eq!(at("GAAAA", "GAA", 22, 30), None);
        assert_eq!(at("AC", "GT", 20, 30), Some(20));
        assert_eq!(at("AC", "GC", 20, 30), None);
        // A base inserted after the anchor, an allele with no letters to
        // compare, and a call that was given no alleles.
        assert_eq!(at("C", "CTT", 20, 30), None);
        assert_eq!(at("GAAA", "*", 20, 30), Some(20));
        assert_eq!(at("", "", 20, 30), None);
        assert_eq!(at("GAAA", "G", 5, 19), None);
    }

    /// One colour for every call takes the palette off the marks and the key,
    /// and leaves each category its shape in both.
    #[test]
    fn a_uniform_colour_paints_every_call_and_keeps_each_category_s_shape() {
        let theme = Theme::default();
        let calls = vec![
            Variant::new(10).value(0.5).category("missense_variant"),
            Variant::new(40).value(0.9).category("synonymous_variant"),
            Variant::new(70).value(0.3),
        ];
        let svg = |track: VariantTrack| {
            Figure::new(Region::new("chr1", 0, 100).unwrap())
                .push(track)
                .to_svg()
        };
        let painted = svg(VariantTrack::new(calls.clone()).uniform_color("#8b0000"));
        for slot in 0..2 {
            assert!(
                !painted.contains(theme.color(slot)),
                "slot {slot} is still painted: {painted}"
            );
        }
        assert!(!painted.contains(&theme.accent), "{painted}");
        // Three stems, three heads and two keys, all of them the one colour.
        assert!(painted.matches("#8b0000").count() >= 8, "{painted}");
        assert!(painted.contains(">missense_variant</text>"), "{painted}");
        assert!(painted.contains(">synonymous_variant</text>"), "{painted}");
        // The shapes are the ones the categories take in colour: the second
        // category is a square in both figures.
        let coloured = svg(VariantTrack::new(calls));
        let squares = |svg: &str| svg.matches("<rect").count();
        assert_eq!(squares(&painted), squares(&coloured), "{painted}");
        assert!(coloured.contains(theme.color(1)), "{coloured}");
        // Ticks in one colour have no shape to key, and no key.
        let ticks = svg(VariantTrack::new(vec![
            Variant::new(10).category("missense_variant"),
            Variant::new(40).category("synonymous_variant"),
        ])
        .style(VariantStyle::Tick)
        .uniform_color("#8b0000"));
        assert!(!ticks.contains("missense_variant"), "{ticks}");
    }

    #[test]
    fn categories_keep_their_first_appearance_order() {
        let track = VariantTrack::new(vec![
            Variant::new(1).category("indel"),
            Variant::new(2).category("snp"),
            Variant::new(3).category("indel"),
            Variant::new(4),
        ]);
        assert_eq!(track.categories(), vec!["indel", "snp"]);
    }

    #[test]
    fn a_category_order_keeps_a_slot_whatever_the_window_holds() {
        let theme = Theme::default();
        // The window of a zoom: only the second category of the file is in
        // it, and it keeps the second colour; first appearance gave it the
        // first.
        let zoom = VariantTrack::new(vec![Variant::new(5).category("missense")]);
        let ordered = zoom.clone().category_order(["synonymous", "missense"]);
        let svg = |track: VariantTrack| {
            Figure::new(Region::new("chr1", 0, 10).unwrap())
                .push(track)
                .to_svg()
        };
        assert!(svg(zoom).contains(&format!("missense, colour {}", theme.color(0))));
        let drawn = svg(ordered);
        assert!(
            drawn.contains(&format!("missense, colour {}", theme.color(1))),
            "{drawn}"
        );
        assert!(
            !drawn.contains("synonymous"),
            "only what is drawn is keyed: {drawn}"
        );

        // A category the order leaves out comes after it, and the key runs
        // in slot order.
        let track = VariantTrack::new(vec![
            Variant::new(1).category("odd"),
            Variant::new(2).category("b"),
        ])
        .category_order(["a", "b"]);
        let slots = track.slots();
        assert_eq!(slots, [("b", 1), ("odd", 2)]);
    }

    #[test]
    fn a_categorical_legend_wraps_and_copies_each_point_shape() {
        let variants: Vec<Variant> = (0..12)
            .map(|index| {
                Variant::new(index)
                    .value(1.0)
                    .category(format!("class_{index}"))
            })
            .collect();
        let track = VariantTrack::new(variants);
        let wide = Scale::new(&Region::new("chr1", 0, 20).unwrap(), 0.0, 900.0);
        let narrow = Scale::new(&Region::new("chr1", 0, 20).unwrap(), 0.0, 150.0);
        assert!(Track::height(&track, &narrow) > Track::height(&track, &wide));
        let svg = crate::Figure::new(Region::new("chr1", 0, 20).unwrap())
            .width(300.0)
            .show_region_label(false)
            .push(track)
            .to_svg();
        assert!(svg.contains("<circle"), "{svg}");
        assert!(svg.contains("<polygon"), "{svg}");
    }

    #[test]
    fn colours_do_not_shift_when_a_variant_is_appended() {
        let base = vec![Variant::new(1).category("a"), Variant::new(2).category("b")];
        let mut extended = base.clone();
        extended.push(Variant::new(3).category("a"));
        assert_eq!(
            VariantTrack::new(base).categories(),
            VariantTrack::new(extended).categories()
        );
    }

    #[test]
    fn the_ceiling_ignores_missing_and_non_finite_values() {
        let track = VariantTrack::new(vec![
            Variant::new(1),
            Variant::new(2).value(f64::NAN),
            Variant::new(3).value(0.4),
            Variant::new(4).value(0.9),
        ]);
        assert_eq!(track.value_ceiling(), Some(0.9));
    }

    #[test]
    fn a_track_with_no_values_has_no_ceiling() {
        let track = VariantTrack::new(vec![Variant::new(1), Variant::new(2)]);
        assert_eq!(track.value_ceiling(), None);
    }

    #[test]
    fn a_scale_needs_values_to_measure() {
        let theme = Theme::light();
        let with_values = VariantTrack::new(vec![Variant::new(1).value(0.8)]);
        let without = VariantTrack::new(vec![Variant::new(1), Variant::new(2)]);
        assert!(with_values.y_axis_width(&theme) > 0.0);
        assert_eq!(
            without.y_axis_width(&theme),
            0.0,
            "full height stems have no scale to put a number on"
        );
    }

    #[test]
    fn ticks_have_no_scale_because_they_ignore_the_value() {
        let theme = Theme::light();
        let variants = vec![Variant::new(1).value(0.8)];
        let ticks = VariantTrack::new(variants.clone()).style(VariantStyle::Tick);
        let lollipops = VariantTrack::new(variants);
        assert_eq!(ticks.y_axis_width(&theme), 0.0);
        assert!(lollipops.y_axis_width(&theme) > 0.0);
    }

    #[test]
    fn the_scale_can_be_turned_off() {
        let theme = Theme::light();
        let track = VariantTrack::new(vec![Variant::new(1).value(0.8)]).show_scale(false);
        assert_eq!(track.y_axis_width(&theme), 0.0);
    }

    #[test]
    fn a_pinned_maximum_gives_a_scale_even_with_no_values() {
        let theme = Theme::light();
        let track = VariantTrack::new(vec![Variant::new(1)]).max(1.0);
        assert!(track.y_axis_width(&theme) > 0.0);
    }

    /// A call past a pinned top was drawn as a call of the top's value, a
    /// fraction of 2 under a pin of 1 exactly like a 1. The top label says
    /// `1+`, and the call's head carries a bar.
    #[test]
    fn a_call_past_a_pinned_top_says_so() {
        let calls = vec![Variant::new(100).value(0.5), Variant::new(500).value(2.0)];
        let svg = Figure::new(Region::new("chr1", 0, 1_000).unwrap())
            .push(VariantTrack::new(calls.clone()).max(1.0))
            .to_svg();
        assert!(svg.contains(">1+</text>"), "{svg}");
        let alert = format!("stroke=\"{}\"", Theme::light().color(1));
        assert_eq!(svg.matches(&alert).count(), 1, "{svg}");
        // Out of view, or under a pin above it, nothing is said.
        let short = Figure::new(Region::new("chr1", 0, 400).unwrap())
            .push(VariantTrack::new(calls.clone()).max(1.0))
            .to_svg();
        assert!(!short.contains("+</text>"), "{short}");
        let high = Figure::new(Region::new("chr1", 0, 1_000).unwrap())
            .push(VariantTrack::new(calls).max(2.0))
            .to_svg();
        assert!(!high.contains("+</text>"), "{high}");
        assert_eq!(high.matches(&alert).count(), 0);
    }

    #[test]
    fn the_axis_labels_a_round_ceiling_and_the_floor() {
        let region = Region::parse("chr1:1-3000").unwrap();
        let svg = Figure::new(region)
            .show_region_label(false)
            .push(
                VariantTrack::new(vec![
                    Variant::new(1000).value(0.64),
                    Variant::new(2000).value(0.21),
                ])
                .show_legend(false)
                .label("af"),
            )
            .to_svg();
        assert!(
            svg.contains(">0.75</text>"),
            "the tallest stem is rounded up to a value worth labelling"
        );
        assert!(!svg.contains(">0.64</text>"));
        assert!(svg.contains(">0</text>"));
    }

    #[test]
    fn allele_frequencies_keep_their_decimals_and_counts_do_not() {
        assert_eq!(format_value(0.64), "0.64");
        assert_eq!(format_value(0.5), "0.5");
        assert_eq!(format_value(1.0), "1");
        assert_eq!(format_value(0.999), "1");
        assert_eq!(format_value(42.0), "42");
        assert_eq!(format_value(1500.0), "1.5k");
        assert_eq!(format_value(2_000_000.0), "2M");
        assert_eq!(format_value(f64::NAN), "0");
    }

    #[test]
    fn a_tooltip_prints_the_figure_and_the_axis_abbreviates_it() {
        // The axis has a few characters of room and the tooltip has none of
        // that constraint, so the two formatters are two functions. A read
        // depth of 1,234 rounded to `1.2k` had been rounded by a layout
        // decision taken somewhere else on the page.
        assert_eq!(format_value(1234.0), "1.2k");
        assert_eq!(exact_value(1234.0), "1,234.00");
        assert_eq!(exact_value(1_234_567.0), "1,234,567.00");
        // A number too large to have hundredths is given as a magnitude, not
        // as the three hundred and ten digits the formatter would expand it to.
        assert_eq!(exact_value(f64::MAX), "1.798e308");
        assert!(exact_value(f64::MAX).len() < 20);
        assert_eq!(exact_value(-f64::MAX), "-1.798e308");
        // The last magnitude whose hundredths an f64 still holds, and the
        // first one whose it does not.
        assert_eq!(exact_value(9e13), "90,000,000,000,000.00");
        assert_eq!(exact_value(1e14), "1.000e14");
        // Two places always, so a column of allele fractions lines up.
        assert_eq!(exact_value(1.0), "1.00");
        assert_eq!(exact_value(0.98), "0.98");
        assert_eq!(exact_value(0.5), "0.50");
        assert_eq!(exact_value(0.0), "0.00");
        assert_eq!(exact_value(-0.25), "-0.25");
        // The caller filters a non-finite value out, so this is unreachable
        // from a figure. If it is ever reached it says what it got, since
        // "0.00" would claim a measurement of zero that nobody made.
        assert_eq!(exact_value(f64::NAN), "NaN");
        assert_eq!(exact_value(f64::INFINITY), "inf");
    }

    #[test]
    fn variants_outside_the_region_are_not_drawn() {
        let region = Region::parse("chr1:1-100").unwrap();
        let svg = Figure::new(region)
            .show_region_label(false)
            .push(VariantTrack::new(vec![Variant::new(5_000)]).show_legend(false))
            .to_svg();
        assert!(!svg.contains("<circle"));
    }

    /// Every group a track opens has to be closed by exactly one `end_group`,
    /// or the rest of the figure ends up nested inside the last mark drawn.
    fn groups_balance(svg: &str) -> bool {
        svg.matches("<g ").count() + svg.matches("<g>").count() == svg.matches("</g>").count()
    }

    #[test]
    fn a_mark_says_where_it_is_what_it_is_and_what_it_carried() {
        let svg = Figure::new(Region::parse("chr1:761001-761300").unwrap())
            .show_region_label(false)
            .push(
                VariantTrack::new(vec![
                    Variant::new(761_154).value(1.00).category("missense"),
                    Variant::new(761_155).value(0.55).category("synonymous"),
                ])
                .show_legend(false),
            )
            .to_svg();
        // 1-based and thousands separated, the form the ruler prints, and the
        // number named rather than left bare.
        assert!(
            svg.contains("<title>variant, 761,155, missense, value 1.00</title>"),
            "{svg}"
        );
        assert!(svg.contains("<title>variant, 761,156, synonymous, value 0.55</title>"));
        assert!(groups_balance(&svg));
    }

    /// The heads of a document's lollipops, each with the title of its mark
    /// and where its stem stands at the foot of the band.
    fn heads(svg: &str) -> Vec<(String, f64, f64, f64)> {
        svg.split("<g><title>variant, ")
            .skip(1)
            .map(|mark| {
                let title = mark[..mark.find("</title>").unwrap()].to_string();
                let number = |after: &str, key: &str| -> f64 {
                    let rest = &after[after.find(&format!("{key}=\"")).unwrap() + key.len() + 2..];
                    rest[..rest.find('"').unwrap()].parse().unwrap()
                };
                let stem = match mark.find("points=\"") {
                    Some(at) if at < mark.find("<circle").unwrap() => {
                        let points = &mark[at + 8..];
                        points[..points.find(',').unwrap()].parse().unwrap()
                    }
                    _ => number(mark, "x1"),
                };
                let circle = &mark[mark.find("<circle").unwrap()..];
                (title, stem, number(circle, "cx"), number(circle, "cy"))
            })
            .collect()
    }

    /// Two heads closer than a head is wide are moved apart along the band,
    /// each on a stem that rises at its call and leans over to it, and each
    /// named at its call: a call at 761,110 of 0.50 and one four bases on of
    /// 0.53 were two heads a pixel apart, one mark. A head that touches
    /// neither stays where it is, on a straight stem.
    #[test]
    fn heads_that_would_cover_each_other_are_moved_apart() {
        let svg = Figure::new(Region::parse("NC_1:759,456-763,676").unwrap())
            .show_region_label(false)
            .push(
                VariantTrack::new(vec![
                    Variant::new(761_109).value(0.50).category("missense"),
                    Variant::new(761_113).value(0.53).category("missense"),
                    Variant::new(762_000).value(0.52).category("missense"),
                ])
                .show_legend(false),
            )
            .to_svg();
        let drawn = heads(&svg);
        assert_eq!(drawn.len(), 3, "{svg}");
        let (first, second, alone) = (&drawn[0], &drawn[1], &drawn[2]);
        assert!(first.0.starts_with("761,110,"), "{first:?}");
        assert!(second.0.starts_with("761,114,"), "{second:?}");
        // Apart by a head and a pixel, in the order of the calls, about
        // where the two calls are.
        // Written to a thousandth of a pixel.
        assert!((second.2 - first.2 - 9.0).abs() < 2e-3, "{drawn:?}");
        assert!(first.2 < first.1 && second.2 > second.1, "{drawn:?}");
        assert!(((first.2 + second.2) / 2.0 - (first.1 + second.1) / 2.0).abs() < 2e-3);
        assert!(svg.matches("<polyline").count() == 2, "{svg}");
        // The third is where its call is.
        assert_eq!(alone.1, alone.2, "{alone:?}");
        assert!(groups_balance(&svg));
    }

    /// Heads that touch none stay exactly where they were, on a straight
    /// stem: a figure with no heads that collide is drawn as it always was.
    #[test]
    fn heads_that_touch_none_are_where_their_calls_are() {
        let calls = vec![
            Variant::new(761_109).value(0.10),
            Variant::new(761_113).value(0.90),
            Variant::new(761_600).value(0.50),
        ];
        let svg = Figure::new(Region::parse("NC_1:759,456-763,676").unwrap())
            .show_region_label(false)
            .push(VariantTrack::new(calls).show_legend(false))
            .to_svg();
        assert!(!svg.contains("<polyline"), "{svg}");
        for (title, stem, x, _) in heads(&svg) {
            assert_eq!(stem, x, "{title}");
        }
    }

    /// Heads laid in a row take in a head the row reaches, and are laid out
    /// again with it; a row kept inside the band; and heads too many for the
    /// band to hold in a row left where they are.
    #[test]
    fn a_row_of_heads_takes_in_what_it_reaches_and_stays_in_the_band() {
        // Three at one height, the third far enough from the first two to
        // touch only the row they are moved into.
        let moved = apart(
            &[(100.0, 50.0), (101.0, 50.0), (110.0, 50.0)],
            4.0,
            0.0,
            400.0,
        );
        let middle = (100.0 + 101.0 + 110.0) / 3.0;
        for (at, expected) in moved.iter().zip([middle - 9.0, middle, middle + 9.0]) {
            assert!((at - expected).abs() < 1e-9, "{moved:?}");
        }
        // At the left edge the row starts a head's half inside it.
        let edge = apart(&[(1.0, 50.0), (2.0, 50.0)], 4.0, 0.0, 400.0);
        assert_eq!(edge, [4.0, 13.0]);
        // Far apart in height, they do not touch.
        let tall = apart(&[(100.0, 10.0), (100.5, 90.0)], 4.0, 0.0, 400.0);
        assert_eq!(tall, [100.0, 100.5]);
        // Fifty in a band of a hundred pixels cannot be a row.
        let crowd: Vec<(f64, f64)> = (0..50).map(|i| (50.0 + i as f64 * 0.1, 50.0)).collect();
        let left = apart(&crowd, 4.0, 0.0, 100.0);
        assert_eq!(left, crowd.iter().map(|(x, _)| *x).collect::<Vec<_>>());
        // Nor can twenty thousand over half a band of a thousand, and a band
        // that crowded is left as it is without looking at each of its pairs,
        // the two touching heads far from the crowd with it.
        let mut throng: Vec<(f64, f64)> = (0..20_000)
            .map(|i| (i as f64 * 0.025, 50.0 + (i % 7) as f64))
            .collect();
        throng.extend([(900.0, 50.0), (901.0, 50.0)]);
        let left = apart(&throng, 4.0, 0.0, 1_000.0);
        assert_eq!(left, throng.iter().map(|(x, _)| *x).collect::<Vec<_>>());
    }

    /// A row that would carry a head far from its call is not laid out: its
    /// heads go to the nearest free place each, none of them farther than a
    /// few heads away, and one with no such place stays at its call.
    #[test]
    fn no_head_is_drawn_far_from_its_call() {
        // Thirty heads three pixels apart at three heights: each touches the
        // next, and together they are a row of 261 pixels for 87.
        let heads: Vec<(f64, f64)> = (0..30)
            .map(|at| (200.0 + 3.0 * at as f64, 20.0 + 7.0 * (at % 3) as f64))
            .collect();
        let moved = apart(&heads, 4.0, 0.0, 800.0);
        for (at, (x, _)) in heads.iter().enumerate() {
            assert!((moved[at] - x).abs() <= 27.0, "{at}: {moved:?}");
        }
        let covered =
            |a: usize, b: usize| (moved[a] - moved[b]).hypot(heads[a].1 - heads[b].1) < 8.0 - 1e-9;
        for a in 0..heads.len() {
            let under = (0..a).filter(|b| covered(a, *b)).count();
            assert!(under == 0 || moved[a] == heads[a].0, "{a}: {moved:?}");
        }
        assert_ne!(moved, heads.iter().map(|(x, _)| *x).collect::<Vec<_>>());
        // Forty on one call cannot all have a place, and the rest stay on it.
        let stack = vec![(200.0, 50.0); 40];
        let moved = apart(&stack, 4.0, 0.0, 800.0);
        assert!(moved.iter().all(|x| (x - 200.0).abs() <= 27.0));
        assert!(moved.iter().filter(|x| **x == 200.0).count() > 30);
    }

    /// A mark says the change it is, after where it is: `761,139 C>T`. An
    /// allele longer than twelve bases is its first twelve and how many more,
    /// as a genotype's tooltip spells it.
    #[test]
    fn a_mark_says_its_change_after_where_it_is() {
        let long = "ACGTACGTACGTACGTACGT";
        let svg = Figure::new(Region::parse("chr1:761,001-761,300").unwrap())
            .show_region_label(false)
            .push(
                VariantTrack::new(vec![
                    Variant::new(761_138)
                        .value(0.62)
                        .category("missense_variant")
                        .alleles("C", "T"),
                    Variant::new(761_200).alleles(long, "A"),
                ])
                .axis_title("AF")
                .show_legend(false),
            )
            .to_svg();
        assert!(
            svg.contains("<title>variant, 761,139 C&gt;T, missense_variant, AF 0.62</title>"),
            "{svg}"
        );
        assert!(
            svg.contains("<title>variant, 761,201 ACGTACGTACGT+8&gt;A</title>"),
            "{svg}"
        );
    }

    /// Zoomed until a base is a letter wide, a head with room on its right
    /// has its alternate allele written there, a base in the colour of its
    /// letter; not over a wider window, not where another mark stands in the
    /// way, and not for an allele longer than three bases or one with no
    /// bases to it.
    #[test]
    fn at_a_letter_a_base_a_head_with_room_writes_its_alternate() {
        let theme = Theme::light();
        let calls = vec![
            Variant::new(761_109).value(0.35).alleles("A", "T"),
            Variant::new(761_138).value(0.62).alleles("C", "G"),
            // A taller call a base on stands where the letter would go.
            Variant::new(761_139).value(0.90).alleles("C", "A"),
            Variant::new(761_150).value(0.20).alleles("C", "<DEL>"),
            Variant::new(761_160).value(0.20).alleles("C", "CAAAA"),
        ];
        let drawn = |window: &str| {
            Figure::new(Region::parse(window).unwrap())
                .show_region_label(false)
                .push(VariantTrack::new(calls.clone()).show_legend(false))
                .to_svg()
        };
        let letters = |svg: &str| -> Vec<(String, String)> {
            svg.split("<text ")
                .skip(1)
                .filter_map(|text| {
                    let fill = text.split("fill=\"").nth(1)?.split('"').next()?;
                    let body = text.split_once('>')?.1.split("</text>").next()?;
                    Some((body.to_string(), fill.to_string()))
                })
                .filter(|(body, _)| {
                    body.len() <= 5 && body.chars().all(|c| c.is_ascii_alphabetic())
                })
                .collect()
        };
        let near = drawn("chr1:761,101-761,170");
        assert_eq!(
            letters(&near),
            [
                ("T".to_string(), theme.bases.of(b'T').to_string()),
                ("A".to_string(), theme.bases.of(b'A').to_string()),
            ],
            "{near}"
        );
        let far = drawn("chr1:760,001-763,000");
        assert!(letters(&far).is_empty(), "{far}");
    }

    #[test]
    fn a_mark_with_only_a_position_claims_only_a_position() {
        let svg = Figure::new(Region::parse("chr1:761001-761300").unwrap())
            .show_region_label(false)
            .push(VariantTrack::new(vec![Variant::new(761_200)]))
            .to_svg();
        assert!(svg.contains("<title>variant, 761,201</title>"), "{svg}");
    }

    #[test]
    fn ticks_are_not_named_and_lollipops_are() {
        // Choosing ticks is choosing not to resolve the marks one at a time,
        // and a mark a pointer cannot land on alone is not one worth naming.
        // Naming them anyway costs about two thirds of a genome-wide file.
        let variants = vec![Variant::new(761_154).value(0.55).category("missense")];
        let figure = |style| {
            Figure::new(Region::parse("chr1:761001-761300").unwrap())
                .show_region_label(false)
                .push(
                    VariantTrack::new(variants.clone())
                        .style(style)
                        .show_legend(false),
                )
                .to_svg()
        };

        let ticks = figure(VariantStyle::Tick);
        assert!(!ticks.contains("<title>"), "{ticks}");
        assert!(groups_balance(&ticks));

        let lollipops = figure(VariantStyle::Lollipop);
        assert!(
            lollipops.contains("<title>variant, 761,155, missense, value 0.55</title>"),
            "{lollipops}"
        );
        assert!(groups_balance(&lollipops));
    }

    #[test]
    fn ticks_fold_onto_their_pixel_column_and_lollipops_do_not() {
        // A tick carries no height, no symbol and no tooltip, so two of them on
        // one pixel column in one colour are the same ink and the second draws
        // nothing. Measured before this: two hundred thousand calls over two
        // megabases put 230.7 ticks on every column, and the file was sixteen
        // megabytes for eight hundred and sixty-seven columns of picture.
        //
        // A lollipop is not the same: its height is its value and its head is a
        // thing a pointer lands on, so two at one column are two claims and
        // both are drawn.
        let dense: Vec<Variant> = (0..2_000u64)
            .map(|i| Variant::new(1_000 + i).value((i % 10) as f64 / 10.0))
            .collect();
        let figure = |style| {
            Figure::new(Region::parse("chr1:1-100000").unwrap())
                .show_region_label(false)
                .push(
                    VariantTrack::new(dense.clone())
                        .style(style)
                        .show_legend(false),
                )
                .to_svg()
        };

        let ticks = figure(VariantStyle::Tick);
        let drawn = ticks.matches("stroke-width=\"1.2\"").count();
        assert!(
            drawn < 40,
            "two thousand ticks over a few pixels drew {drawn} marks"
        );
        assert!(groups_balance(&ticks));

        let lollipops = figure(VariantStyle::Lollipop);
        assert!(
            lollipops.matches("<circle").count() >= 2_000,
            "lollipops must not fold: {} heads",
            lollipops.matches("<circle").count()
        );
    }

    /// `count` variants evenly along a hundred kilobases, each with what
    /// `value` gives it, in two categories turn about.
    fn spread(count: u64, value: Option<f64>) -> Vec<Variant> {
        (0..count)
            .map(|at| {
                let variant = Variant::new(at * 100_000 / count).category(if at % 4 == 0 {
                    "deletion"
                } else {
                    "substitution"
                });
                match value {
                    Some(value) => variant.value(value),
                    None => variant,
                }
            })
            .collect()
    }

    fn drawn(region: &str, track: VariantTrack) -> (String, Vec<String>, Vec<String>) {
        let figure = Figure::new(Region::parse(region).unwrap())
            .show_region_label(false)
            .push(track);
        (figure.to_svg(), figure.footnotes(), figure.notes())
    }

    /// The number each bar's tooltip opens with, `14 variants, 1-20,000`.
    fn counted(svg: &str) -> Vec<usize> {
        svg.split("<title>")
            .skip(1)
            .filter_map(|rest| {
                let (number, after) = rest.split_once(' ')?;
                after.starts_with("variant").then(|| number.parse().ok())?
            })
            .collect()
    }

    /// Two thousand heads in one row are a solid bar of ink that says nothing
    /// of where the variants are, so past a row of them they are counted, and
    /// the figure says in what windows.
    #[test]
    fn more_heads_than_a_row_holds_are_counted() {
        let (svg, foot, notes) = drawn("chr1:1-100000", VariantTrack::new(spread(2_000, None)));
        let bars = counted(&svg);
        assert_eq!(bars.iter().sum::<usize>(), 2_000, "a variant in no bar");
        assert!(bars.len() > 40, "{} bars", bars.len());
        let most = bars.iter().max().unwrap();
        assert_eq!(
            foot,
            [format!(
                "2,000 variants counted in windows of 500 bases; the tallest bar holds {most}"
            )]
        );
        assert_eq!(notes.len(), 1, "{notes:?}");
        // The heads are gone and the key is swatches, so nothing is a circle.
        assert!(!svg.contains("<circle"), "{svg}");
        assert!(groups_balance(&svg));

        // Close enough for the heads, the same track is lollipops, and says
        // nothing of windows.
        let (svg, foot, notes) = drawn("chr1:1-2000", VariantTrack::new(spread(2_000, None)));
        assert!(svg.contains("<title>variant, 1,"), "{svg}");
        assert!(foot.is_empty() && notes.is_empty(), "{foot:?} {notes:?}");
    }

    /// A bar is as tall as its count, the categories in it stacked, and the
    /// place the note says is close enough is.
    #[test]
    fn a_bar_is_its_count_and_the_note_names_a_span_that_fits() {
        let mut variants = vec![Variant::new(10).category("deletion"); 30];
        variants.extend(vec![Variant::new(20).category("substitution"); 10]);
        variants.extend(vec![Variant::new(50_010).category("substitution"); 20]);
        let track = VariantTrack::new(variants).style(VariantStyle::Count);
        let (svg, foot, _) = drawn("chr1:1-100000", track);
        assert_eq!(counted(&svg), [40, 20]);
        assert!(
            svg.contains("40 variants, 1-500, 30 deletion, 10 substitution"),
            "{svg}"
        );
        assert_eq!(foot.len(), 1);
        let heights: Vec<f64> = svg
            .split("<title>")
            .skip(1)
            .filter(|rest| rest.contains(" variants, "))
            .map(|bar| {
                bar.split("</g>")
                    .next()
                    .unwrap()
                    .split(" height=\"")
                    .skip(1)
                    .map(|rest| rest.split('"').next().unwrap().parse::<f64>().unwrap())
                    .sum()
            })
            .collect();
        assert!((heights[0] - 2.0 * heights[1]).abs() < 0.01, "{heights:?}");

        let (_, _, notes) = drawn("chr1:1-100000", VariantTrack::new(spread(2_000, None)));
        let span: u64 = notes[0]
            .split("about ")
            .nth(1)
            .and_then(|rest| rest.split(" bases").next())
            .unwrap()
            .replace(',', "")
            .parse()
            .unwrap();
        let (svg, ..) = drawn(
            &format!("chr1:1-{span}"),
            VariantTrack::new(spread(2_000, None)),
        );
        assert!(
            svg.contains("<title>variant, "),
            "{span} bases are still counted"
        );
    }

    /// Values too many for stems keep their heights as points, one each, and
    /// a style asked for is drawn however many there are.
    #[test]
    fn values_too_many_for_stems_are_points_and_a_style_asked_for_is_kept() {
        let track = || VariantTrack::new(spread(400, Some(0.5))).show_legend(false);
        let stems = |svg: &str| svg.matches("stroke-width=\"1.2\"").count();
        let (svg, foot, notes) = drawn("chr1:1-100000", track());
        assert_eq!(stems(&svg), 0);
        assert_eq!(svg.matches("<title>variant, ").count(), 400);
        assert!(foot.is_empty(), "{foot:?}");
        assert_eq!(notes.len(), 1);

        // Past what the band holds of points they are counted, and the axis
        // is no longer what the values were of.
        let crowd = |many| {
            VariantTrack::new(spread(many, Some(0.5)))
                .label("calls")
                .axis_title("AF")
        };
        let (svg, foot, notes) = drawn("chr1:1-100000", crowd(8_000));
        assert_eq!(counted(&svg).iter().sum::<usize>(), 8_000);
        assert!(!svg.contains(">AF</text>"), "{svg}");
        assert_eq!(foot.len(), 1);
        assert!(notes[0].contains("their values are left out"), "{notes:?}");
        let (svg, foot, _) = drawn("chr1:1-100000", crowd(1_000));
        assert!(svg.contains(">AF</text>") && foot.is_empty(), "{foot:?}");
        let (svg, ..) = drawn("chr1:1-100000", crowd(8_000).style(VariantStyle::Point));
        assert!(svg.contains(">AF</text>"), "{svg}");

        let (svg, _, notes) = drawn("chr1:1-100000", track().style(VariantStyle::Lollipop));
        assert_eq!(stems(&svg), 400);
        assert!(notes.is_empty(), "{notes:?}");

        let (svg, _, notes) = drawn("chr1:1-100000", track().style(VariantStyle::Count));
        assert_eq!(counted(&svg).iter().sum::<usize>(), 400);
        assert!(notes.is_empty(), "{notes:?}");
    }

    #[test]
    fn two_categories_on_one_column_are_two_ticks() {
        // The fold is per colour, because two ticks of different colours at one
        // column are two different statements and the picture has to keep both.
        let svg = Figure::new(Region::parse("chr1:1-100000").unwrap())
            .show_region_label(false)
            .push(
                VariantTrack::new(vec![
                    Variant::new(1_000).category("missense"),
                    Variant::new(1_001).category("synonymous"),
                    Variant::new(1_002).category("missense"),
                ])
                .style(VariantStyle::Tick)
                .show_legend(false),
            )
            .to_svg();
        // The baseline is a line too, so the marks are counted by their own
        // stroke rather than by the element name.
        let ticks: Vec<&str> = svg.matches("stroke-width=\"1.2\"").collect();
        assert_eq!(ticks.len(), 2, "one tick per colour, and no more: {svg}");
        let theme = crate::Theme::light();
        assert!(
            svg.contains(&format!("stroke=\"{}\"", theme.color(0))),
            "first colour gone: {svg}"
        );
        assert!(
            svg.contains(&format!("stroke=\"{}\"", theme.color(1))),
            "second colour gone: {svg}"
        );
    }

    #[test]
    fn a_mark_off_screen_is_not_named_either() {
        let svg = Figure::new(Region::parse("chr1:1-100").unwrap())
            .show_region_label(false)
            .push(VariantTrack::new(vec![Variant::new(5_000)]).show_legend(false))
            .to_svg();
        assert!(!svg.contains("<title>"), "{svg}");
    }

    #[test]
    fn a_non_finite_value_is_left_out_rather_than_printed() {
        let svg = Figure::new(Region::parse("chr1:1-100").unwrap())
            .show_region_label(false)
            .push(VariantTrack::new(vec![Variant::new(10).value(f64::NAN)]))
            .to_svg();
        assert!(svg.contains("<title>variant, 11</title>"), "{svg}");
        assert!(!svg.contains("NaN"));
    }

    #[test]
    fn ticks_draw_no_heads() {
        let region = Region::parse("chr1:1-100").unwrap();
        let variants = vec![Variant::new(10), Variant::new(20)];
        let svg = Figure::new(region)
            .show_region_label(false)
            .push(VariantTrack::new(variants).style(VariantStyle::Tick))
            .to_svg();
        assert!(!svg.contains("<circle"));
        assert!(svg.contains("<line"));
    }
}
