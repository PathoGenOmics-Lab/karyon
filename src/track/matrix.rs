//! A sample by site matrix laid along the sequence.
//!
//! This is the plot that answers "which samples carry it": one row per sample,
//! one column per site, and a cell saying what that sample had there. A
//! genotype matrix out of a VCF is exactly this shape, and so is a pangenome
//! presence and absence matrix once its genes have coordinates.
//!
//! # What a cell says, and what it does not
//!
//! A cell says where and what. It does not say how wide: every cell is drawn at
//! one floor width, so its edges stand for no particular amount of sequence.
//!
//! A matrix of windows is the other kind, and its cells do say how wide:
//! [`MatrixTrack::windows`] takes a start and an end for every column, as a
//! depth or a copy number measured over each ten thousand bases of a genome
//! is, and each cell covers exactly its window.
//!
//! What the colours do have to keep apart is three states: a sample that does
//! not carry the allele, a sample that was never typed there, and stretches of
//! the region with no site in them at all. Those are three different statements,
//! and if any two of them look alike the figure is read wrong. It is why the
//! bottom of a sequential ramp is a step off the page colour and not the page
//! colour itself.
//!
//! # The row order is a claim
//!
//! Nothing about a matrix orders its rows, so whatever order they arrive in is
//! doing work in the figure whether or not anyone chose it. [`MatrixTrack::tree`]
//! is how that order gets chosen on purpose: it sorts the rows by descent and
//! draws the tree that justifies the sorting in the same strip as the row names.

use crate::region::Region;
use crate::scale::Scale;
use crate::style::scale_numbers;
use crate::svg::{text_width, Anchor};
use crate::theme::{contrast_ink, mix, Theme};
use crate::track::axis::group_thousands;
use crate::track::traits::Traits;
use crate::track::tree::{draw_tree, leaf_order, tree_beside_rows, TreeShape, TreeStyle};
use crate::track::{DrawContext, Rect, Track};
use crate::tree::Tree;

/// How far below and above what it is read against a matrix's values reach:
/// nought and a ceiling for a sequential ramp, and either side of the centre
/// for a diverging one.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Extent {
    below: f64,
    above: f64,
}

impl Extent {
    /// A sequential ramp from nought to `ceiling`.
    fn up_to(ceiling: f64) -> Self {
        Extent {
            below: 0.0,
            above: ceiling,
        }
    }
}

/// How far off the page the bottom of a sequential ramp sits.
///
/// Enough to see a cell, not enough to read it as a value.
const ZERO_TINT: f64 = 0.1;

/// How a cell value becomes a colour.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum CellScale {
    /// One hue, pale for zero and saturated for the maximum.
    ///
    /// The right choice for a quantity, and for presence and absence, where the
    /// two ends of the ramp are the whole story. A sequential ramp is one hue
    /// light to dark: two hues would imply a meaningful middle, and zero to one
    /// has no middle to mean anything.
    Sequential {
        /// Value that reaches full saturation. `None` takes the largest in the
        /// matrix.
        max: Option<f64>,
        /// The hue, defaulting to the theme accent.
        hue: Option<String>,
    },
    /// The value is an index into the categorical palette, rounded.
    ///
    /// For genotypes and other labels, where the numbers name things rather
    /// than measure them and a ramp would imply an order they do not have.
    Categorical,
    /// Two hues either side of a centre, which is drawn in neither.
    ///
    /// For a quantity with a middle that means something: a depth read
    /// against a sample's usual one, around one, or a log ratio around
    /// nought. Below the centre is the first colour of the theme and above it
    /// the second, as a copy number track draws a loss and a gain, so the two
    /// directions are told apart by hue and not only by shade.
    Diverging {
        /// The value drawn pale, which is neither side.
        center: f64,
        /// How far from the centre a cell is at full strength, the same on
        /// both sides. `None` saturates each side at its own furthest value,
        /// so a table of depths from nothing to three times the usual one
        /// runs from a full loss at nought to a full gain at three.
        spread: Option<f64>,
    },
}

impl Default for CellScale {
    fn default() -> Self {
        CellScale::Sequential {
            max: None,
            hue: None,
        }
    }
}

/// One sample, and what it had at every site.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct MatrixRow {
    /// Sample name, drawn beside the row.
    pub name: String,
    /// One value per site, in the same order as the sites. A non-finite value
    /// is missing data and is drawn as such.
    pub values: Vec<f64>,
}

impl MatrixRow {
    /// A row named `name`.
    pub fn new(name: impl Into<String>, values: impl Into<Vec<f64>>) -> Self {
        MatrixRow {
            name: name.into(),
            values: values.into(),
        }
    }

    /// The value at column `index`, if the row is long enough to have one.
    pub fn value(&self, index: usize) -> Option<f64> {
        self.values.get(index).copied().filter(|v| v.is_finite())
    }
}

/// A matrix of samples against sites.
///
/// ```
/// use karyon::{Figure, MatrixRow, MatrixTrack, Region};
///
/// // Three isolates typed at four variant sites.
/// let sites = vec![1_100, 1_400, 2_300, 2_800];
/// let rows = vec![
///     MatrixRow::new("ERR001", vec![1.0, 0.0, 1.0, 0.0]),
///     MatrixRow::new("ERR002", vec![1.0, 1.0, 1.0, 0.0]),
///     MatrixRow::new("ERR003", vec![0.0, 0.0, f64::NAN, 1.0]),
/// ];
///
/// let svg = Figure::new(Region::new("chr1", 1_000, 3_000).unwrap())
///     .push(MatrixTrack::new(sites, rows).label("isolates"))
///     .to_svg();
/// assert!(svg.contains("ERR001"));
/// ```
#[derive(Debug, Clone)]
#[must_use = "a track draws nothing until it is pushed into a figure"]
pub struct MatrixTrack {
    sites: Vec<u64>,
    /// Where each column ends, for a matrix of windows; `None` for sites.
    ends: Option<Vec<u64>>,
    rows: Vec<MatrixRow>,
    label: Option<String>,
    row_height: f64,
    row_gap: f64,
    scale: CellScale,
    missing_color: Option<String>,
    min_cell_width: f64,
    show_row_names: bool,
    tree: Option<Tree>,
    tree_width: f64,
    tree_shape: TreeShape,
    traits: Traits,
    unit: String,
    /// The value the ramp ends at, pinned; see [`MatrixTrack::max`].
    top: Option<f64>,
    footnotes: Vec<String>,
}

impl MatrixTrack {
    /// A matrix over `sites`, one row per sample.
    ///
    /// `sites[j]` is the 0-based position of column `j`, and `rows[i].values[j]`
    /// is what sample `i` had there. Rows shorter than the site list stop
    /// where they stop; nothing is invented to fill them.
    pub fn new(sites: impl Into<Vec<u64>>, rows: impl Into<Vec<MatrixRow>>) -> Self {
        MatrixTrack {
            sites: sites.into(),
            ends: None,
            rows: rows.into(),
            label: None,
            row_height: 11.0,
            row_gap: 1.0,
            scale: CellScale::default(),
            missing_color: None,
            min_cell_width: 3.0,
            show_row_names: true,
            tree: None,
            tree_width: 90.0,
            tree_shape: TreeShape::Phylogram,
            traits: Traits::default(),
            unit: String::new(),
            top: None,
            footnotes: Vec::new(),
        }
    }

    /// Adds a sentence the figure writes under the band, for what a reader of
    /// the figure has to know to read the cells right: which samples have no
    /// usual value to be read against. See [`Track::footnotes`].
    pub fn footnote(mut self, sentence: impl Into<String>) -> Self {
        self.footnotes.push(sentence.into());
        self
    }

    /// A matrix over `windows`, one row per sample: the depth, copy number
    /// or methylation of many samples, each measured over the same stretches
    /// of the sequence.
    ///
    /// `windows[j]` is the 0-based half-open span of column `j`, and a cell
    /// covers all of it, so its width is a length of sequence rather than a
    /// floor. A window with no length is not drawn.
    ///
    /// ```
    /// use karyon::{Figure, MatrixRow, MatrixTrack, Region};
    ///
    /// let windows = vec![(0, 10_000), (10_000, 20_000), (20_000, 30_000)];
    /// let rows = vec![
    ///     MatrixRow::new("S1", vec![52.0, 0.0, 49.0]),
    ///     MatrixRow::new("S2", vec![61.0, 58.0, 60.0]),
    /// ];
    /// let svg = Figure::new(Region::new("chr1", 0, 30_000).unwrap())
    ///     .push(MatrixTrack::windows(windows, rows).label("depth"))
    ///     .to_svg();
    /// assert!(svg.contains("S1, 3 of 3 windows called"));
    /// ```
    pub fn windows(windows: impl Into<Vec<(u64, u64)>>, rows: impl Into<Vec<MatrixRow>>) -> Self {
        let windows = windows.into();
        let mut track = MatrixTrack::new(
            windows.iter().map(|(start, _)| *start).collect::<Vec<_>>(),
            rows,
        );
        track.ends = Some(windows.iter().map(|(_, end)| *end).collect());
        track
    }

    /// Sets the text shown in the left gutter.
    pub fn label(mut self, label: impl Into<String>) -> Self {
        self.label = Some(label.into());
        self
    }

    /// Sets what the values are counted in, written after the numbers at
    /// the two ends of the key: `×` for a depth read against each sample's
    /// usual one, `%` for a methylation level.
    pub fn unit(mut self, unit: impl Into<String>) -> Self {
        self.unit = unit.into();
        self
    }

    /// Sets the height of one row.
    pub fn row_height(mut self, height: f64) -> Self {
        self.row_height = height.max(1.0);
        self
    }

    /// Sets the gap between rows.
    ///
    /// A gap in the page colour is what separates two cells of the same shade,
    /// rather than a border drawn round each one, which would add ink that is
    /// not data.
    pub fn row_gap(mut self, gap: f64) -> Self {
        self.row_gap = gap.max(0.0);
        self
    }

    /// Chooses how a value becomes a colour.
    pub fn scale(mut self, scale: CellScale) -> Self {
        self.scale = scale;
        self
    }

    /// Pins the value the colour ramp ends at, so matrices drawn apart are
    /// read off one ramp: left to itself each ends at its own largest value,
    /// and the same colour in two of them is two different depths.
    ///
    /// On a sequential ramp it is the value drawn at full strength, and it
    /// wins over [`CellScale::Sequential`]'s `max` whichever of the two is
    /// set last. On a diverging ramp it is the end of the gain above the
    /// centre, and the loss below keeps reaching its own furthest value, or
    /// the `spread` where one is set: a depth read against a sample's usual
    /// one runs down to nought whatever it runs up to, so the top is the
    /// one end with a choice in it. The key's ends say the pinned value.
    ///
    /// A top at or under where the ramp starts, nought for a sequential one
    /// and the centre for a diverging one, is not a ramp and is ignored, as is
    /// one that is not a number. A categorical scale has no ramp and ignores
    /// it too.
    ///
    /// ```
    /// use karyon::{CellScale, LegendItem, MatrixRow, MatrixTrack, Region, Theme, Track};
    ///
    /// let rows = vec![MatrixRow::new("S1", vec![0.0, 1.0, 2.19])];
    /// let track = MatrixTrack::windows(vec![(0, 10), (10, 20), (20, 30)], rows)
    ///     .unit("×")
    ///     .scale(CellScale::Diverging { center: 1.0, spread: None })
    ///     .max(3.0);
    /// let key = track
    ///     .key(&Region::new("chr1", 0, 30).unwrap(), 1.0, &Theme::light())
    ///     .unwrap();
    /// let [LegendItem::Ramp { low, high, .. }] = key.items() else {
    ///     unreachable!("one ramp")
    /// };
    /// assert_eq!((low.as_str(), high.as_str()), ("0×", "3×"));
    /// ```
    pub fn max(mut self, top: f64) -> Self {
        if top.is_finite() {
            self.top = Some(top);
        }
        self
    }

    /// The pinned top of a sequential ramp, where it is above nought.
    fn pinned_ceiling(&self) -> Option<f64> {
        self.top.filter(|top| *top > 0.0)
    }

    /// Sets the colour of a missing cell, a grey in no hue until told.
    pub fn missing_color(mut self, color: impl Into<String>) -> Self {
        self.missing_color = Some(color.into());
        self
    }

    /// The colour of a missing cell.
    ///
    /// A grey with no hue in it, half way from the page to the middle of the
    /// scale, so it is on no ramp the matrix paints. Mixed from the rule it
    /// was a tint of the page two or three units of colour difference from the
    /// cell of a nought, and a sample that was never typed read as one that
    /// was, and did not carry the allele.
    fn missing(&self, theme: &Theme) -> String {
        self.missing_color
            .clone()
            .unwrap_or_else(|| mix(theme.surface(), "#808080", 0.5))
    }

    /// Whether a cell drawn over `region` holds no value.
    fn any_missing(&self, region: &Region) -> bool {
        (0..self.sites.len())
            .filter(|column| self.shown(*column, region))
            .any(|column| self.rows.iter().any(|row| row.value(column).is_none()))
    }

    /// Sets how wide a cell is drawn at its narrowest.
    ///
    /// Variant sites are points, so at any useful zoom a cell would be a
    /// fraction of a pixel. The floor is what makes the matrix a matrix rather
    /// than a row of invisible slivers, and it means a cell's width says
    /// nothing about how much sequence it covers.
    pub fn min_cell_width(mut self, pixels: f64) -> Self {
        self.min_cell_width = pixels.max(0.5);
        self
    }

    /// Draws or hides the sample names.
    pub fn show_row_names(mut self, show: bool) -> Self {
        self.show_row_names = show;
        self
    }

    /// Draws a phylogeny beside the matrix and sorts the rows to match it.
    ///
    /// For a pangenome this is the difference between a figure and a shrug.
    /// Sorted by sample name, an accessory region present in one clade and
    /// absent from another is a speckle; sorted by descent it is a rectangle,
    /// and a rectangle is a claim about the biology.
    ///
    /// Rows match leaves by name. A sample the tree does not name keeps its
    /// place at the bottom rather than vanishing, since a row silently dropped
    /// from a figure is worse than a row out of order.
    pub fn tree(mut self, tree: Tree) -> Self {
        let names: Vec<String> = self.rows.iter().map(|row| row.name.clone()).collect();
        let order = leaf_order(&tree, &names);
        self.rows = order
            .iter()
            .map(|index| self.rows[*index].clone())
            .collect();
        self.tree = Some(tree);
        self
    }

    /// Sets how much of the strip the tree gets, in pixels.
    pub fn tree_width(mut self, width: f64) -> Self {
        self.tree_width = width.max(0.0);
        self
    }

    /// Chooses a phylogram or a cladogram for the tree beside the matrix.
    pub fn tree_shape(mut self, shape: TreeShape) -> Self {
        self.tree_shape = shape;
        self
    }

    /// Attaches metadata columns drawn between the row names and the cells.
    ///
    /// Joined by name, so the columns follow whatever order the rows are
    /// already in, including the one a phylogeny put them in.
    pub fn traits(mut self, traits: Traits) -> Self {
        self.traits = traits;
        self
    }

    /// The metadata columns attached to this track.
    pub fn attached_traits(&self) -> &Traits {
        &self.traits
    }

    /// The tree beside the matrix, if there is one.
    pub fn attached_tree(&self) -> Option<&Tree> {
        self.tree.as_ref()
    }

    /// The site positions, or where each window starts.
    pub fn sites(&self) -> &[u64] {
        &self.sites
    }

    /// Where each window ends, for a matrix of windows.
    pub fn ends(&self) -> Option<&[u64]> {
        self.ends.as_deref()
    }

    /// Whether column `column` is on display: its site inside the region, or
    /// any of its window.
    fn shown(&self, column: usize, region: &Region) -> bool {
        let start = self.sites[column];
        match self.ends.as_ref().and_then(|ends| ends.get(column)) {
            Some(&end) => end > start && start < region.end() && end > region.start(),
            None => region.contains(start),
        }
    }

    /// The rows.
    pub fn rows(&self) -> &[MatrixRow] {
        &self.rows
    }

    /// Largest finite value anywhere in the matrix.
    pub fn value_ceiling(&self) -> Option<f64> {
        self.rows
            .iter()
            .flat_map(|row| row.values.iter())
            .copied()
            .filter(|v| v.is_finite())
            .fold(None, |acc: Option<f64>, v| {
                Some(acc.map_or(v, |a| a.max(v)))
            })
    }

    /// How far below and above its centre a diverging scale reaches, each
    /// side at least a little, so a side nothing reaches draws nothing at
    /// full strength. A pinned top sets how far above, and leaves below to
    /// the data or the spread.
    fn reach(&self, center: f64, spread: Option<f64>) -> (f64, f64) {
        let pinned = self.top.filter(|top| *top > center).map(|top| top - center);
        if let Some(spread) = spread.filter(|spread| spread.is_finite() && *spread > 0.0) {
            return (spread, pinned.unwrap_or(spread));
        }
        let values = self
            .rows
            .iter()
            .flat_map(|row| row.values.iter())
            .copied()
            .filter(|v| v.is_finite());
        let (low, high) = values.fold((0.0f64, 0.0f64), |(low, high), value| {
            (low.max(center - value), high.max(value - center))
        });
        let floor = f64::EPSILON * center.abs().max(1.0);
        (low.max(floor), pinned.unwrap_or(high).max(floor))
    }

    /// The colour a diverging scale draws its centre in: off the page, as
    /// the foot of a sequential ramp is, and in neither hue.
    fn centre_color(theme: &Theme) -> String {
        mix(theme.surface(), &theme.rule, ZERO_TINT * 2.0)
    }

    /// What a cell's value is measured against, worked out once for the
    /// whole matrix rather than once a cell: the top of a sequential ramp,
    /// or how far a diverging scale reaches below and above its centre.
    fn extent(&self) -> Extent {
        match &self.scale {
            CellScale::Sequential { max, .. } => Extent::up_to(
                self.pinned_ceiling()
                    .or(*max)
                    .or_else(|| self.value_ceiling())
                    .unwrap_or(1.0),
            ),
            CellScale::Diverging { center, spread } => {
                let (below, above) = self.reach(*center, *spread);
                Extent { below, above }
            }
            CellScale::Categorical => Extent::up_to(self.value_ceiling().unwrap_or(1.0)),
        }
    }

    /// Whether `value` lies past an end of the scale and is painted as that
    /// end: above a pinned top, or either side of a pinned reach.
    fn past(&self, value: f64, extent: Extent) -> bool {
        match &self.scale {
            CellScale::Categorical => false,
            CellScale::Sequential { .. } => value > extent.above,
            CellScale::Diverging { center, .. } => {
                value > center + extent.above || value < center - extent.below
            }
        }
    }

    /// Whether a cell drawn over `region` lies past an end of the scale,
    /// below it when `low`, and above it when not.
    fn runs_past(&self, region: &Region, low: bool) -> bool {
        let extent = self.extent();
        let center = match &self.scale {
            CellScale::Diverging { center, .. } => *center,
            _ => 0.0,
        };
        let shown: Vec<usize> = (0..self.sites.len())
            .filter(|column| self.shown(*column, region))
            .collect();
        self.rows.iter().any(|row| {
            shown
                .iter()
                .filter_map(|column| row.value(*column))
                .any(|value| {
                    value.is_finite() && self.past(value, extent) && (value < center) == low
                })
        })
    }

    /// The key to the values: their ramp, or `None` for a matrix of labels.
    fn ramp_key(&self, region: &Region, theme: &Theme) -> Option<crate::track::legend::Legend> {
        if let CellScale::Diverging { center, spread } = &self.scale {
            let (below, above) = self.reach(*center, *spread);
            let ends = [center - below, *center, center + above];
            let [low_end, middle, high_end] =
                scale_numbers(ends).map(|number| format!("{number}{}", self.unit));
            // An end the data runs past says so, as `≤-3` below and `3+`
            // above.
            let low = if self.runs_past(region, true) {
                "≤"
            } else {
                ""
            };
            let high = if self.runs_past(region, false) {
                "+"
            } else {
                ""
            };
            return Some(crate::track::legend::Legend::new().diverging(
                self.label.clone().unwrap_or_else(|| "value".to_string()),
                theme.color(0),
                Self::centre_color(theme),
                theme.color(1),
                format!("{low}{low_end}"),
                middle,
                format!("{high_end}{high}"),
            ));
        }
        let CellScale::Sequential { max, hue } = &self.scale else {
            return None;
        };
        let ceiling = self
            .pinned_ceiling()
            .or(*max)
            .or_else(|| self.value_ceiling())?;
        let hue = hue.clone().unwrap_or_else(|| theme.accent.clone());
        // A pin the data runs past is written `150+`: the cells past it are
        // its colour, with a dot.
        let past = if self.runs_past(region, false) {
            "+"
        } else {
            ""
        };
        let [foot, top] = scale_numbers([0.0, ceiling]);
        Some(crate::track::legend::Legend::new().ramp(
            self.label.clone().unwrap_or_else(|| "value".to_string()),
            mix(theme.surface(), &hue, ZERO_TINT),
            hue,
            format!("{foot}{}", self.unit),
            format!("{top}{}{past}", self.unit),
        ))
    }

    /// Colour of one cell.
    fn cell_color(&self, value: f64, extent: Extent, theme: &Theme) -> String {
        let ceiling = extent.above;
        match &self.scale {
            CellScale::Categorical => theme.color(value.max(0.0).round() as usize).to_string(),
            CellScale::Diverging { center, .. } => {
                let (hue, fraction) = if value < *center {
                    (theme.color(0), (*center - value) / extent.below)
                } else {
                    (theme.color(1), (value - *center) / extent.above)
                };
                mix(&Self::centre_color(theme), hue, fraction.clamp(0.0, 1.0))
            }
            CellScale::Sequential { hue, .. } => {
                let hue = hue.clone().unwrap_or_else(|| theme.accent.clone());
                let fraction = if ceiling > 0.0 {
                    (value / ceiling).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                // The ramp starts a step off the page rather than on it. A pure
                // surface at the bottom would make an absent genotype
                // indistinguishable from no cell at all, and "this sample does
                // not have it" and "this sample was not typed" are different
                // statements that must not look the same.
                let t = ZERO_TINT + (1.0 - ZERO_TINT) * fraction;
                mix(theme.surface(), &hue, t)
            }
        }
    }
}

impl Track for MatrixTrack {
    fn noun(&self) -> &str {
        "a matrix of values by sample"
    }

    fn height(&self, scale: &Scale) -> f64 {
        self.height_in(scale, &Theme::default())
    }

    fn height_in(&self, _scale: &Scale, theme: &Theme) -> f64 {
        let rows = self.rows.len().max(1) as f64;
        // The headings of the metadata columns stand on end above the rows,
        // and the room they take is the track's own: a figure asks a track how
        // tall it is and then hands it exactly that, so anything drawn in room
        // nobody asked for is drawn outside the clip and is not drawn.
        rows * self.row_height
            + (rows - 1.0).max(0.0) * self.row_gap
            + self.traits.heading_height()
            + crate::track::note_room(self.tips_without_rows() > 0, theme)
    }

    fn label(&self) -> Option<&str> {
        self.label.as_deref()
    }

    /// The ramp a quantity is painted on, from nought to the value that
    /// saturates it, and the grey of a missing cell where one is in view.
    /// Without the ramp a matrix of depths says which cells are deeper and
    /// not how deep. A matrix of labels names its categories nowhere a ramp
    /// could, and keys the missing cell alone.
    fn key(
        &self,
        region: &Region,
        _px_per_bp: f64,
        theme: &Theme,
    ) -> Option<crate::track::legend::Legend> {
        let ramp = self.ramp_key(region, theme);
        if !self.any_missing(region) {
            return ramp;
        }
        // A new legend and not a default one, whose swatches have no size.
        let key = match ramp {
            Some(ramp) => ramp,
            None => crate::track::legend::Legend::new(),
        };
        Some(key.key("missing", self.missing(theme)))
    }

    fn footnotes(&self, _region: &Region, _px_per_bp: f64, _theme: &Theme) -> Vec<String> {
        self.footnotes.clone()
    }

    fn y_axis_width(&self, theme: &Theme) -> f64 {
        let tree = if self.tree.is_some() {
            self.tree_width
        } else {
            0.0
        };
        let strip = self.traits.strip_width();
        if !self.show_row_names || self.rows.is_empty() {
            return tree + strip;
        }
        let size = (theme.font_size - 2.0).min(self.row_height);
        let widest = self
            .rows
            .iter()
            .map(|row| text_width(&row.name, size))
            .fold(0.0f64, f64::max);
        widest + 8.0 + tree + strip
    }

    fn draw(&self, ctx: &mut DrawContext<'_>) {
        // The rows end above the line that says which tips have none.
        let without_row = self.tips_without_rows();
        let room = ctx.px(crate::track::note_room(without_row > 0, ctx.theme));
        let band = Rect {
            h: (ctx.band.h - room).max(1.0),
            ..ctx.band
        };
        // Scaled, because the band was: the figure multiplies what `height`
        // returned by the density it is drawing at, and room reserved raw and
        // stepped over scaled would put the last row past the bottom of it.
        let head = ctx.px(self.traits.heading_height());
        let strip = self.traits.strip_width();
        let extent = self.extent();
        let missing = self.missing(ctx.theme);
        let name_size = (ctx.theme.font_size - 2.0).min(self.row_height);

        // The tree takes the left of the strip and the names the right of it,
        // so a leaf, its name and its row of cells all sit on one line.
        let names: Vec<String> = self.rows.iter().map(|row| row.name.clone()).collect();
        let tree = self
            .tree
            .as_ref()
            .and_then(|tree| tree_beside_rows(tree, &names, names.len()).0);
        if let Some(tree) = tree.as_deref() {
            let area = Rect {
                x: ctx.axis.x + 2.0,
                y: band.y + head,
                w: (self.tree_width - 6.0).max(1.0),
                h: (band.h - head).max(1.0),
            };
            // Level with the rows, which start under the headings: the first
            // tip sat a heading's height above its row.
            draw_tree(
                ctx.svg,
                tree,
                area,
                self.row_height + self.row_gap,
                band.y + head + self.row_height / 2.0,
                TreeStyle {
                    shape: self.tree_shape,
                    color: &ctx.theme.foreground,
                    width: 1.1,
                    mirror: false,
                },
            );
        }

        for (index, row) in self.rows.iter().enumerate() {
            let top = band.y + head + index as f64 * (self.row_height + self.row_gap);
            // The gap between rows is left in the page colour rather than drawn.
            let cell_height = self.row_height;

            // The row is named and the cell is not. Rows times sites is tens of
            // thousands of elements on a matrix worth drawing, and a figure
            // that quadrupled in bytes would have given up the one thing this
            // crate promises. A cell's name is its row's name and its column's
            // position, and the row already carries the half a reader is
            // hovering to find out.
            ctx.svg.begin_titled(&self.row_tooltip(row, ctx.region));

            for (column, site) in self.sites.iter().enumerate() {
                if !self.shown(column, ctx.region) {
                    continue;
                }
                let (x, width) = match self.ends.as_ref() {
                    // A window is as wide as the sequence it covers, clipped
                    // to the region so a window across its edge does not
                    // reach past the band.
                    Some(ends) => {
                        let from = ctx.scale.x((*site).max(ctx.region.start()));
                        let to = ctx.scale.x(ends[column].min(ctx.region.end()));
                        (from, (to - from).max(0.5))
                    }
                    // The floor is hung symmetrically off the middle of the
                    // base, the point every other track marks a site at.
                    // Growing it rightwards from the left edge instead put a
                    // floored cell half a floor to the right of the site it
                    // stands for, so the tower of a Manhattan track above it
                    // did not stand over its own column.
                    None => {
                        let width = (ctx.scale.x(site.saturating_add(1)) - ctx.scale.x(*site))
                            .max(self.min_cell_width);
                        (ctx.scale.x_center(*site) - width / 2.0, width)
                    }
                };
                let color = match row.value(column) {
                    Some(value) => self.cell_color(value, extent, ctx.theme),
                    None => missing.clone(),
                };
                ctx.svg.rect(x, top, width, cell_height, &color);
                // A value past a pinned end is painted as the end, which a
                // reader takes for the end: a depth of 174.8 under a pin of
                // 150 was the colour of 150 and nothing said otherwise. A dot
                // in the ink that reads on the cell says it went past, where
                // the cell has room for one.
                let past = row
                    .value(column)
                    .is_some_and(|value| self.past(value, extent));
                if past && width >= 5.0 && cell_height >= 5.0 {
                    ctx.svg.circle(
                        x + width / 2.0,
                        top + cell_height / 2.0,
                        (width.min(cell_height) * 0.15).clamp(1.2, 2.5),
                        contrast_ink(&color),
                    );
                }
            }

            if self.show_row_names && ctx.axis.w > strip {
                ctx.svg.text(
                    ctx.axis.right() - strip - 4.0,
                    top + cell_height / 2.0 + name_size * 0.35,
                    &row.name,
                    &ctx.theme.muted,
                    name_size,
                    Anchor::End,
                );
            }

            ctx.svg.end_group();
        }

        // Drawn after the rows and outside their groups, so a cell of the
        // strip carries its own tooltip rather than inheriting the row's.
        let placed: Vec<(String, f64, f64)> = self
            .rows
            .iter()
            .enumerate()
            .map(|(index, row)| {
                (
                    row.name.clone(),
                    band.y + head + index as f64 * (self.row_height + self.row_gap),
                    self.row_height,
                )
            })
            .collect();
        self.traits.draw(
            ctx,
            Rect {
                x: ctx.axis.right() - strip,
                y: band.y,
                w: strip,
                h: band.h,
            },
            &placed,
        );
        if without_row > 0 {
            crate::track::band_note(ctx, &crate::track::tips_without_rows(without_row));
        }
    }
}

impl MatrixTrack {
    /// How many of the tree's tips name no row, which the line under the rows
    /// says.
    fn tips_without_rows(&self) -> usize {
        self.tree.as_ref().map_or(0, |tree| {
            let names: Vec<String> = self.rows.iter().map(|row| row.name.clone()).collect();
            tree_beside_rows(tree, &names, names.len()).1
        })
    }

    /// What a reader hovering one row is told.
    ///
    /// The sample, and how much of it there is. How many sites the row was
    /// called at is the one thing a row of cells does not say plainly: a
    /// missing cell and a cell at the bottom of the ramp are deliberately
    /// different colours, but counting them along a row is work, and the
    /// difference between a sample typed everywhere and one typed half the
    /// time is the difference between two readings of the same figure.
    ///
    /// `called` is the honest word for it whatever the cells hold. A value is
    /// either there or it is not; what it means when it is there is the
    /// caller's business, and the gutter label is where that is said.
    ///
    /// Both numbers are counted over the sites [`MatrixTrack::draw`] actually
    /// paints, which is why the region has to come in here. Counting the whole
    /// track instead described cells that were not on the page: six sites in
    /// the data, three of them inside a zoomed region, three cells drawn and a
    /// tooltip claiming six. A tooltip that disagrees with the figure it sits
    /// on is worse than no tooltip, so the filter is the same predicate the
    /// drawing loop uses and nothing else.
    fn row_tooltip(&self, row: &MatrixRow, region: &Region) -> String {
        let visible: Vec<usize> = (0..self.sites.len())
            .filter(|column| self.shown(*column, region))
            .collect();
        let total = visible.len();
        if total == 0 {
            return row.name.clone();
        }
        let called = visible
            .iter()
            .filter(|column| row.value(**column).is_some())
            .count();
        let noun = if self.ends.is_some() {
            "window"
        } else {
            "site"
        };
        format!(
            "{}, {} of {} {noun}{} called",
            row.name,
            group_thousands(called as u64),
            group_thousands(total as u64),
            if total == 1 { "" } else { "s" }
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::figure::Figure;
    use crate::region::Region;

    /// A window is as wide as the sequence it covers: half the region is half
    /// the band, where a site is drawn at a floor width that says nothing.
    #[test]
    fn a_window_is_as_wide_as_what_it_covers() {
        let widths = |windows: Vec<(u64, u64)>| -> Vec<f64> {
            let rows = vec![MatrixRow::new("S1", vec![1.0; windows.len()])];
            let svg = Figure::new(Region::new("c1", 0, 300).unwrap())
                .push(MatrixTrack::windows(windows, rows).show_row_names(false))
                .to_svg();
            svg.split("<rect ")
                // The cells, and not the band's clip, which has no fill.
                .filter(|rect| rect.contains("height=\"11\"") && rect.contains("fill="))
                .filter_map(|rect| {
                    rect.split("width=\"")
                        .nth(1)
                        .and_then(|rest| rest.split('"').next())
                        .and_then(|width| width.parse().ok())
                })
                .collect()
        };
        let half = widths(vec![(0, 150)]);
        let whole = widths(vec![(0, 300)]);
        assert_eq!((half.len(), whole.len()), (1, 1), "{half:?} {whole:?}");
        assert!(
            (whole[0] - 2.0 * half[0]).abs() < 0.01,
            "{half:?} {whole:?}"
        );
        // Two windows side by side meet, and together cover the whole.
        let two = widths(vec![(0, 100), (100, 300)]);
        assert!(
            (two[0] + two[1] - whole[0]).abs() < 0.01,
            "{two:?} {whole:?}"
        );
    }

    fn region() -> Region {
        Region::new("chr1", 1_000, 3_000).unwrap()
    }

    fn matrix() -> MatrixTrack {
        MatrixTrack::new(
            vec![1_100u64, 1_400, 2_300, 2_800],
            vec![
                MatrixRow::new("ERR001", vec![1.0, 0.0, 1.0, 0.0]),
                MatrixRow::new("ERR002", vec![1.0, 1.0, 1.0, 0.0]),
                MatrixRow::new("ERR003", vec![0.0, 0.0, f64::NAN, 1.0]),
            ],
        )
    }

    /// A missing cell reads as neither a nought nor any other step of a
    /// ramp, on either page, by eye and not only by its hex: the grey it was
    /// mixed from the rule in was three units of colour difference from the
    /// cell of a nought on the light page and two on the dark.
    #[test]
    fn a_missing_cell_is_on_no_ramp() {
        // CIE L*a*b*, D65, from the hex a cell is painted in.
        let lab = |color: &str| {
            let (r, g, b) = crate::theme::parse_hex(color).unwrap();
            let linear = |c: u8| {
                let s = f64::from(c) / 255.0;
                if s <= 0.04045 {
                    s / 12.92
                } else {
                    ((s + 0.055) / 1.055).powf(2.4)
                }
            };
            let (r, g, b) = (linear(r), linear(g), linear(b));
            let f = |t: f64| {
                if t > 0.008856 {
                    t.cbrt()
                } else {
                    7.787 * t + 16.0 / 116.0
                }
            };
            let x = f((0.4124 * r + 0.3576 * g + 0.1805 * b) / 0.95047);
            let y = f(0.2126 * r + 0.7152 * g + 0.0722 * b);
            let z = f((0.0193 * r + 0.1192 * g + 0.9505 * b) / 1.08883);
            [116.0 * y - 16.0, 500.0 * (x - y), 200.0 * (y - z)]
        };
        let apart = |a: &str, b: &str| {
            let (a, b) = (lab(a), lab(b));
            a.iter()
                .zip(b)
                .map(|(a, b)| (a - b).powi(2))
                .sum::<f64>()
                .sqrt()
        };
        let rows = vec![MatrixRow::new("S1", vec![0.0, 1.0, 2.0, f64::NAN])];
        let scales = [
            CellScale::default(),
            CellScale::Diverging {
                center: 1.0,
                spread: None,
            },
        ];
        for theme in [Theme::light(), Theme::dark()] {
            for scale in &scales {
                let track = MatrixTrack::new(vec![1, 2, 3, 4], rows.clone()).scale(scale.clone());
                let missing = track.missing(&theme);
                assert!(apart(&missing, theme.surface()) > 12.0, "{missing}");
                for step in 0..=40 {
                    let cell = track.cell_color(f64::from(step) / 20.0, track.extent(), &theme);
                    let far = apart(&missing, &cell);
                    assert!(far > 12.0, "{missing} is {far} from {cell}, step {step}");
                }
            }
        }
    }

    /// The key names the missing cell where one is on the page and nowhere
    /// else, under a ramp or, for a matrix of labels, on its own.
    #[test]
    fn the_key_names_a_missing_cell_in_view() {
        let theme = Theme::default();
        let rows = vec![MatrixRow::new("S1", vec![0.0, 1.0, f64::NAN])];
        let track = MatrixTrack::new(vec![10, 20, 80], rows);
        let labels = |track: &MatrixTrack, end: u64| -> Vec<String> {
            let region = Region::new("c1", 0, end).unwrap();
            track.key(&region, 1.0, &theme).map_or(Vec::new(), |key| {
                key.items()
                    .iter()
                    .map(|item| match item {
                        crate::LegendItem::Ramp { label, .. } => format!("ramp {label}"),
                        crate::LegendItem::Key { label, color, .. } => format!("{label} {color}"),
                        other => format!("{other:?}"),
                    })
                    .collect()
            })
        };
        let missing = format!("missing {}", track.missing(&theme));
        assert_eq!(
            labels(&track, 100),
            ["ramp value".to_string(), missing.clone()]
        );
        assert_eq!(labels(&track, 50), ["ramp value"]);
        let named = track.scale(CellScale::Categorical);
        assert_eq!(labels(&named, 100), [missing]);
        assert!(labels(&named, 50).is_empty());
    }

    #[test]
    fn a_missing_value_is_missing_rather_than_zero() {
        let row = MatrixRow::new("s", vec![1.0, f64::NAN, 0.0]);
        assert_eq!(row.value(0), Some(1.0));
        assert_eq!(row.value(1), None, "not there is not the same as zero");
        assert_eq!(row.value(2), Some(0.0));
        assert_eq!(row.value(9), None, "past the end of the row");
    }

    #[test]
    fn the_ceiling_ignores_missing_values() {
        let track = MatrixTrack::new(
            vec![1u64, 2],
            vec![MatrixRow::new("s", vec![f64::INFINITY, 3.0])],
        );
        assert_eq!(track.value_ceiling(), Some(3.0));
    }

    #[test]
    fn an_empty_matrix_has_no_ceiling_and_one_row_of_height() {
        let track = MatrixTrack::new(Vec::new(), Vec::new());
        assert_eq!(track.value_ceiling(), None);
        let scale = Scale::new(&region(), 0.0, 100.0);
        assert_eq!(track.height(&scale), 11.0);
    }

    #[test]
    fn height_follows_the_row_count() {
        let scale = Scale::new(&region(), 0.0, 100.0);
        assert_eq!(matrix().height(&scale), 3.0 * 11.0 + 2.0 * 1.0);
    }

    #[test]
    fn a_sequential_ramp_reaches_the_hue_but_starts_off_the_page() {
        let theme = Theme::light();
        let track = matrix().scale(CellScale::Sequential {
            max: Some(1.0),
            hue: Some("#000000".to_string()),
        });
        assert_eq!(track.cell_color(1.0, Extent::up_to(1.0), &theme), "#000000");
        // A zero cell is visible as a cell: "does not have it" must not look
        // like "was not typed", which in turn must not look like blank page.
        let zero = track.cell_color(0.0, Extent::up_to(1.0), &theme);
        assert_ne!(zero, theme.background);
        // But it is still nearly the page, not a value in its own right.
        assert_eq!(zero, "#e6e6e6");
        // Halfway is halfway, not one end or the other.
        let middle = track.cell_color(0.5, Extent::up_to(1.0), &theme);
        assert_ne!(middle, zero);
        assert_ne!(middle, "#000000");
    }

    /// A diverging scale draws its centre in neither hue, a value below it in
    /// the first colour of the theme and one above it in the second, each
    /// side at full strength at its own furthest value.
    #[test]
    fn a_diverging_scale_has_two_hues_and_a_pale_centre() {
        let theme = Theme::light();
        let track = MatrixTrack::new(
            vec![100u64, 200, 300],
            vec![MatrixRow::new("S1", vec![0.0, 1.0, 3.0])],
        )
        .unit("×")
        .scale(CellScale::Diverging {
            center: 1.0,
            spread: None,
        });
        let extent = track.extent();
        assert_eq!((extent.below, extent.above), (1.0, 2.0), "two slopes");
        assert_eq!(track.cell_color(0.0, extent, &theme), theme.color(0));
        assert_eq!(track.cell_color(3.0, extent, &theme), theme.color(1));
        let centre = MatrixTrack::centre_color(&theme);
        assert_eq!(track.cell_color(1.0, extent, &theme), centre);
        assert_ne!(
            centre,
            theme.surface(),
            "the centre is a cell, not the page"
        );
        // Halfway up is halfway to the second hue, and not the first.
        let half = track.cell_color(2.0, extent, &theme);
        assert_eq!(half, mix(&centre, theme.color(1), 0.5));
        // The key says where the middle is, since the two ends are not the
        // same distance from it.
        let key = track
            .key(&Region::new("chr1", 0, 400).unwrap(), 1.0, &theme)
            .unwrap();
        let [crate::track::legend::LegendItem::Ramp {
            low, high, through, ..
        }] = key.items()
        else {
            panic!("one ramp: {:?}", key.items());
        };
        assert_eq!((low.as_str(), high.as_str()), ("0×", "3×"));
        assert_eq!(through.as_ref().map(|(_, at)| at.as_str()), Some("1×"));
        // A spread given is the same on both sides.
        let even = track.clone().scale(CellScale::Diverging {
            center: 1.0,
            spread: Some(4.0),
        });
        assert_eq!(
            even.extent(),
            Extent {
                below: 4.0,
                above: 4.0
            }
        );
    }

    /// The two ends a key says, for a track over its own sites.
    fn key_ends(track: &MatrixTrack) -> (String, String) {
        let key = track
            .key(
                &Region::new("chr1", 0, 4_000).unwrap(),
                1.0,
                &Theme::light(),
            )
            .expect("a ramp");
        // The ramp comes first, before the missing cell of a matrix with one.
        let Some(crate::track::legend::LegendItem::Ramp { low, high, .. }) = key.items().first()
        else {
            panic!("a ramp: {:?}", key.items());
        };
        (low.clone(), high.clone())
    }

    /// Two ways to say where a sequential ramp ends, and the pin wins in
    /// either order, so a command line pinning a matrix whose scale was set
    /// after it is not undone by the setting.
    #[test]
    fn a_matrix_max_ends_a_sequential_ramp_whatever_the_order() {
        let theme = Theme::light();
        let set = CellScale::Sequential {
            max: Some(2.0),
            hue: None,
        };
        let before = matrix().max(5.0).scale(set.clone());
        let after = matrix().scale(set).max(5.0);
        for track in [&before, &after] {
            assert_eq!(track.extent(), Extent::up_to(5.0));
            assert_eq!(key_ends(track), ("0".to_string(), "5".to_string()));
        }
        // A one is a fifth of the way up, where unpinned it was the top.
        let one = before.cell_color(1.0, before.extent(), &theme);
        assert_ne!(one, matrix().cell_color(1.0, matrix().extent(), &theme));
        // A top that is no ramp is ignored rather than painting every cell
        // pale.
        for nothing in [0.0, -3.0, f64::NAN, f64::INFINITY] {
            assert_eq!(matrix().max(nothing).extent(), matrix().extent());
        }
    }

    /// A value past a pinned top is painted as the top, which read as the
    /// top: a depth of 174.8 under a pin of 150 was the colour of 150. The
    /// key's end is `150+` and the cell carries a dot, where a value past
    /// it is in view, and only there.
    #[test]
    fn a_value_past_a_pinned_top_is_dotted_and_the_key_says_plus() {
        let depths = || {
            MatrixTrack::windows(
                vec![(0, 1_000), (1_000, 2_000), (2_000, 3_000)],
                vec![
                    MatrixRow::new("S1", vec![120.0, 174.8, 90.0]),
                    MatrixRow::new("S2", vec![100.0, 140.0, 150.0]),
                ],
            )
        };
        let pinned = depths().max(150.0);
        assert_eq!(key_ends(&pinned), ("0".to_string(), "150+".to_string()));
        let svg = Figure::new(Region::new("chr1", 0, 3_000).unwrap())
            .push(pinned.clone())
            .to_svg();
        assert_eq!(svg.matches("<circle").count(), 1, "{svg}");
        // A cell at the pin is at it, not past it.
        assert_eq!(key_ends(&depths().max(174.8)).1, "174.8");
        // Over a window where nothing passes it, nothing says it did.
        let short = pinned
            .key(
                &Region::new("chr1", 2_000, 3_000).unwrap(),
                1.0,
                &Theme::light(),
            )
            .unwrap();
        let [crate::track::legend::LegendItem::Ramp { high, .. }] = short.items() else {
            panic!("one ramp: {:?}", short.items());
        };
        assert_eq!(high, "150");
        let svg = Figure::new(Region::new("chr1", 2_000, 3_000).unwrap())
            .push(pinned)
            .to_svg();
        assert_eq!(svg.matches("<circle").count(), 0, "{svg}");
        // Unpinned, the top is the data's and nothing is past it.
        assert_eq!(key_ends(&depths()).1, "174.8");
    }

    /// Pinned either side of a centre, the gain ends at the pin and the loss
    /// keeps its own reach: a depth halved is still drawn as far below as
    /// it was, while the top reads three times the usual depth.
    #[test]
    fn a_matrix_max_pins_the_gain_and_leaves_the_loss_its_own() {
        let depths = MatrixTrack::windows(
            vec![(0, 1_000), (1_000, 2_000), (2_000, 3_000)],
            vec![
                MatrixRow::new("S1", vec![0.0, 1.0, 2.19]),
                MatrixRow::new("S2", vec![0.5, 1.2, 1.0]),
            ],
        )
        .unit("×")
        .scale(CellScale::Diverging {
            center: 1.0,
            spread: None,
        });
        assert_eq!(key_ends(&depths), ("0×".to_string(), "2.19×".to_string()));
        let pinned = depths.clone().max(3.0);
        assert_eq!(
            pinned.extent(),
            Extent {
                below: 1.0,
                above: 2.0
            }
        );
        assert_eq!(key_ends(&pinned), ("0×".to_string(), "3×".to_string()));
        // With a spread the loss is the spread and the gain the pin.
        let spread = depths
            .clone()
            .scale(CellScale::Diverging {
                center: 1.0,
                spread: Some(0.5),
            })
            .max(4.0);
        assert_eq!(
            spread.extent(),
            Extent {
                below: 0.5,
                above: 3.0
            }
        );
        // A top at or under the centre is no gain and is ignored.
        assert_eq!(depths.clone().max(0.8).extent(), depths.extent());
        assert_eq!(depths.clone().max(1.0).extent(), depths.extent());
    }

    #[test]
    fn a_categorical_scale_indexes_the_palette() {
        let theme = Theme::light();
        let track = matrix().scale(CellScale::Categorical);
        assert_eq!(
            track.cell_color(0.0, Extent::up_to(1.0), &theme),
            theme.color(0)
        );
        assert_eq!(
            track.cell_color(2.0, Extent::up_to(1.0), &theme),
            theme.color(2)
        );
        // A value between two categories rounds to one of them.
        assert_eq!(
            track.cell_color(1.9, Extent::up_to(1.0), &theme),
            theme.color(2)
        );
        // And a negative one cannot index out of the palette.
        assert_eq!(
            track.cell_color(-5.0, Extent::up_to(1.0), &theme),
            theme.color(0)
        );
    }

    #[test]
    fn row_names_go_in_the_axis_strip_and_size_it() {
        let theme = Theme::light();
        let named = matrix();
        let anonymous = matrix().show_row_names(false);
        assert!(named.y_axis_width(&theme) > 0.0);
        assert_eq!(anonymous.y_axis_width(&theme), 0.0);

        let svg = Figure::new(region())
            .show_region_label(false)
            .push(named)
            .to_svg();
        assert!(svg.contains("ERR001"));
        assert!(svg.contains("ERR003"));
    }

    #[test]
    fn a_wider_name_asks_for_a_wider_strip() {
        let theme = Theme::light();
        let short = MatrixTrack::new(vec![1u64], vec![MatrixRow::new("a", vec![1.0])]);
        let long = MatrixTrack::new(
            vec![1u64],
            vec![MatrixRow::new("a_very_long_sample_name", vec![1.0])],
        );
        assert!(long.y_axis_width(&theme) > short.y_axis_width(&theme));
    }

    #[test]
    fn sites_outside_the_region_are_not_drawn() {
        let track = MatrixTrack::new(
            vec![1_100u64, 90_000],
            vec![MatrixRow::new("s", vec![1.0, 1.0])],
        )
        .show_row_names(false);
        let svg = Figure::new(region())
            .show_region_label(false)
            .push(track)
            .to_svg();
        // One cell, the page background, and the clip path's own rect.
        assert_eq!(svg.matches("<rect").count(), 3);
    }

    #[test]
    fn a_cell_is_never_narrower_than_the_floor() {
        // Two kilobases across the figure puts a single base well under a pixel.
        let svg = Figure::new(region())
            .show_region_label(false)
            .push(matrix().show_row_names(false).min_cell_width(6.0))
            .to_svg();
        let widths: Vec<f64> = svg
            .match_indices(r#"<rect x="#)
            .filter_map(|(index, _)| {
                let element = &svg[index..index + svg[index..].find("/>")?];
                let start = element.find(r#"width=""#)? + 7;
                let rest = &element[start..];
                let width: f64 = rest[..rest.find('"')?].parse().ok()?;
                // Skip the page background, which is the figure's own width.
                (width < 500.0).then_some(width)
            })
            .collect();
        assert!(!widths.is_empty());
        assert!(widths.iter().all(|w| *w >= 6.0), "{widths:?}");
    }

    #[test]
    fn a_floored_cell_stays_centred_on_the_site_it_stands_for() {
        // The cell used to grow rightwards from the left edge of the base, so
        // a 3 px floor over a 2 kb window put its middle 1.282 px right of
        // x_center, and a 6 px floor put it 2.782 px right: half a cell, which
        // is enough for a Manhattan point above it to miss its own column.
        use crate::track::manhattan::{Association, ManhattanTrack};

        for (floor, tolerance) in [(3.0f64, 1e-9), (6.0, 1e-9)] {
            let site = 2_000u64;
            let svg = Figure::new(Region::new("chr1", 1_000, 3_000).unwrap())
                .show_region_label(false)
                .push(ManhattanTrack::new(vec![Association::new(site, 5.0)]).show_scale(false))
                .push(
                    MatrixTrack::new(vec![site], vec![MatrixRow::new("S1", vec![1.0])])
                        .scale(CellScale::Categorical)
                        .show_row_names(false)
                        .min_cell_width(floor),
                )
                .to_svg();

            let circle = &svg[svg.find("<circle").unwrap()..];
            let cx: f64 = {
                let at = circle.find("cx=\"").unwrap() + 4;
                circle[at..at + circle[at..].find('"').unwrap()]
                    .parse()
                    .unwrap()
            };
            let cell = svg
                .match_indices("<rect x=\"")
                .map(|(i, _)| &svg[i..i + svg[i..].find("/>").unwrap()])
                .find(|element| {
                    let at = element.find("width=\"").unwrap() + 7;
                    let width: f64 = element[at..at + element[at..].find('"').unwrap()]
                        .parse()
                        .unwrap();
                    width < 500.0
                })
                .unwrap();
            let value = |name: &str| -> f64 {
                let at = cell.find(&format!("{name}=\"")).unwrap() + name.len() + 2;
                cell[at..at + cell[at..].find('"').unwrap()]
                    .parse()
                    .unwrap()
            };
            let (x, width) = (value("x"), value("width"));
            assert_eq!(width, floor, "the floor is what binds here");
            assert!(
                (x + width / 2.0 - cx).abs() < tolerance,
                "cell centre {} against the point at {cx}",
                x + width / 2.0
            );
        }
    }

    /// Every group a track opens has to be closed by exactly one `end_group`.
    fn groups_balance(svg: &str) -> bool {
        svg.matches("<g ").count() + svg.matches("<g>").count() == svg.matches("</g>").count()
    }

    #[test]
    fn a_row_names_the_sample_and_how_much_of_it_there_is() {
        let svg = Figure::new(region())
            .show_region_label(false)
            .push(matrix())
            .to_svg();
        assert!(
            svg.contains("<title>ERR001, 4 of 4 sites called</title>"),
            "{svg}"
        );
        // The third row was never typed at the third site, which is a different
        // statement from having been typed and found absent.
        assert!(
            svg.contains("<title>ERR003, 3 of 4 sites called</title>"),
            "{svg}"
        );
        assert!(groups_balance(&svg));
    }

    #[test]
    fn the_row_is_named_and_the_cell_is_not() {
        // Three rows of four sites is twelve cells. Naming each of them is
        // where a matrix figure quadruples in size, and a cell's name is its
        // row's name anyway.
        let svg = Figure::new(region())
            .show_region_label(false)
            .push(matrix())
            .to_svg();
        assert_eq!(svg.matches("<title>").count(), 3, "one per row, {svg}");
    }

    #[test]
    fn one_site_is_a_site_and_not_sites() {
        let svg = Figure::new(region())
            .show_region_label(false)
            .push(MatrixTrack::new(
                vec![1_100u64],
                vec![MatrixRow::new("S1", vec![1.0])],
            ))
            .to_svg();
        assert!(
            svg.contains("<title>S1, 1 of 1 site called</title>"),
            "{svg}"
        );
    }

    #[test]
    fn a_row_counts_the_cells_on_the_page_and_not_the_ones_off_it() {
        // Six sites in the track, one row called at every one of them, and a
        // region that reaches only the first three. Three cells are drawn, so
        // three is what the tooltip has to say: a row claiming six over three
        // rectangles is the figure disagreeing with itself.
        let track = MatrixTrack::new(
            vec![100u64, 200, 300, 400, 500, 600],
            vec![MatrixRow::new("S1", vec![1.0, 1.0, 1.0, 1.0, 1.0, 1.0])],
        );
        let svg = Figure::new(Region::parse("chr1:1-350").unwrap())
            .show_region_label(false)
            .push(track.clone())
            .to_svg();
        assert!(
            svg.contains("<title>S1, 3 of 3 sites called</title>"),
            "{svg}"
        );

        // Zoomed out to the whole track, all six are on the page again.
        let whole = Figure::new(Region::parse("chr1:1-1000").unwrap())
            .show_region_label(false)
            .push(track)
            .to_svg();
        assert!(
            whole.contains("<title>S1, 6 of 6 sites called</title>"),
            "{whole}"
        );
    }

    #[test]
    fn a_row_with_nothing_in_view_names_the_sample_and_stops() {
        let svg = Figure::new(Region::parse("chr1:5000-6000").unwrap())
            .show_region_label(false)
            .push(MatrixTrack::new(
                vec![100u64, 200],
                vec![MatrixRow::new("S1", vec![1.0, 1.0])],
            ))
            .to_svg();
        assert!(svg.contains("<title>S1</title>"), "{svg}");
    }

    #[test]
    fn counts_past_a_thousand_are_grouped_like_every_other_number() {
        let sites: Vec<u64> = (0..1_200u64).map(|i| i * 2 + 1_000).collect();
        let values = vec![1.0f64; 1_200];
        let svg = Figure::new(Region::parse("chr1:1-5000").unwrap())
            .show_region_label(false)
            .push(MatrixTrack::new(sites, vec![MatrixRow::new("S1", values)]))
            .to_svg();
        assert!(
            svg.contains("<title>S1, 1,200 of 1,200 sites called</title>"),
            "{svg}"
        );
    }

    #[test]
    fn a_matrix_with_no_sites_names_the_row_and_stops() {
        let svg = Figure::new(region())
            .show_region_label(false)
            .push(MatrixTrack::new(
                Vec::new(),
                vec![MatrixRow::new("S1", Vec::new())],
            ))
            .to_svg();
        assert!(svg.contains("<title>S1</title>"), "{svg}");
    }

    #[test]
    fn a_short_row_simply_stops() {
        let track = MatrixTrack::new(
            vec![1_100u64, 1_400, 2_300],
            vec![MatrixRow::new("s", vec![1.0])],
        )
        .show_row_names(false);
        let svg = Figure::new(region())
            .show_region_label(false)
            .push(track)
            .to_svg();
        assert!(!svg.contains("NaN"));
        // Three cells are drawn, one with data and two missing, plus the page
        // background and the clip path's own rect.
        assert_eq!(svg.matches("<rect").count(), 5);
    }

    /// A tip with no row is said on a line under the rows, which it was
    /// written over.
    #[test]
    fn a_tip_with_no_row_is_said_under_the_rows() {
        let track = || {
            MatrixTrack::new(
                vec![10, 20],
                vec![
                    MatrixRow::new("a", vec![1.0, 0.0]),
                    MatrixRow::new("b", vec![0.0, 1.0]),
                ],
            )
        };
        let tree = Tree::parse_newick("((a:1,b:1):1,gone:2);").unwrap();
        let scale = Scale::new(&region(), 0.0, 100.0);
        assert_eq!(
            track().tree(tree).height(&scale),
            track().height(&scale) + Theme::default().font_size + 2.0
        );
    }
}
