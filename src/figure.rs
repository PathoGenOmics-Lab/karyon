//! The figure: a stack of tracks over one shared coordinate axis.
//!
//! Layout is the whole of this module: one pass that turns a region, a width
//! and a list of tracks into rectangles, and it is kept away from the tracks on
//! purpose. A track is handed a band and the shared [`Scale`], and is never
//! told which band it is, how many others there are, or what any of them asked
//! for, so a track type has nothing to negotiate with and no way to disturb its
//! neighbours.
//!
//! # Why one track's value axis moves every other track
//!
//! Two strips come out of the width before anything is drawn, and each is
//! settled by asking every track and taking one answer for all of them. The
//! label gutter is there when any track has a [`label`](Track::label) to put in
//! it. The value axis is the widest [`y_axis_width`](Track::y_axis_width) any
//! one track asks for, and that width is then taken from all of them: a depth
//! profile with room for tick labels would otherwise begin a tick label's width
//! to the right of the ruler beneath it, and two tracks whose x axes disagree
//! are worse than either alone, because nothing in the picture says they do.
//!
//! # Heights are computed, and computed last
//!
//! The horizontal decisions come first because the heights depend on them. The
//! two strips are reserved, what is left of the width becomes the [`Scale`],
//! and only then is each track asked how tall it wants to be, since some answer
//! with the scale in hand: a pileup packs the reads that are in view, so it is
//! a different height at a different zoom. Nothing after that may change the
//! width, which is why the width is a setting on the figure that no track can
//! influence, while the height is not a setting at all: it is whatever the
//! tracks came to.
//!
//! # Nothing a track draws can leave its band
//!
//! [`Scale`] does not clamp, so a feature beginning before the window has a
//! negative x and a read running past the end has one off the right edge. Each
//! track is drawn inside a clip over its band and the axis strip it asked for
//! itself, which is what makes that overhang free: a track draws the whole of a
//! partly visible thing and the clip decides how much shows. A track that asked
//! for no axis is clipped to its band alone, so it cannot paint left of the
//! plot origin however wide a neighbour's axis is. The label is the exception,
//! drawn by the figure outside the clip and to the left of the widest axis
//! strip in the figure, so names line up whether or not a track drew an axis,
//! and cut down to the gutter when there is not room for the whole of it.
//!
//! # A shade crosses every band, so the figure draws it
//!
//! A [`Shade`] is the one other mark the figure owns. It marks a stretch of the
//! axis down the whole stack, and no track could draw that, since each is
//! clipped to its own band. The clip still holds for every track. The figure
//! draws the wash of a shade before any track, as one column from the first
//! band of a run to the last across the gaps between them, and the dashed
//! edges after every track, so the stretch stays visible over a band that
//! fills itself without a data colour changing under it. A run is the bands in
//! a row whose track [shows shades](Track::shows_shades), which a tree, an
//! ideogram or a key breaks, and both are held to the plotting area: never in
//! the label gutter, never in an axis strip, where a tree beside a matrix's
//! rows is drawn.
//!
//! A named shade in view adds the one row to the layout no track asked for:
//! one line of type directly above the first band on the coordinates, which
//! the names are written in. A figure with no shade in view writes exactly the
//! bytes it wrote before shades existed, down to the ids of its clips.

use std::fmt;
use std::fs;
use std::io;
use std::path::Path;

use crate::pdf::Pdf;
use crate::region::Region;
use crate::scale::Scale;
use crate::shade::{self, Shade};
use crate::style::{Density, RenderProfile};
use crate::svg::{
    fit_text_by, mono_width, text_width, text_width_strong, Anchor, SvgWriter, TextStyle,
};
use crate::theme::{mix, Theme};
use crate::track::{DrawContext, Extent, Rect, Track};

const DEFAULT_LABEL_WIDTH: f64 = 84.0;
const MIN_AUTO_LABEL_WIDTH: f64 = 48.0;
const MAX_AUTO_LABEL_WIDTH: f64 = 160.0;

/// Whitespace around the plotting area, in pixels.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Margin {
    /// Space above the title.
    pub top: f64,
    /// Space to the right of the plotting area.
    pub right: f64,
    /// Space below the last track.
    pub bottom: f64,
    /// Space to the left of the track labels.
    pub left: f64,
}

impl Default for Margin {
    fn default() -> Self {
        Margin {
            top: 14.0,
            right: 18.0,
            bottom: 14.0,
            left: 16.0,
        }
    }
}

/// A stack of tracks sharing one horizontal coordinate system.
///
/// The figure owns the layout. Tracks say how tall they want to be, and the
/// figure decides where each band sits, reserves a gutter for labels when any
/// track asks for one, clips every track to its band, and works out the total
/// image height. Nothing about a track depends on its position in the stack, so
/// reordering them is a matter of reordering the [`Figure::push`] calls.
///
/// ```
/// use karyon::{AxisTrack, CoverageTrack, Figure, Region};
///
/// let region = Region::parse("NC_000962.3:761000-761500").unwrap();
/// let depth: Vec<f64> = (0..500).map(|i| 40.0 - (i as f64 / 25.0)).collect();
///
/// let svg = Figure::new(region)
///     .title("rpoB promoter")
///     .push(CoverageTrack::new(760_999, depth).label("depth"))
///     .push(AxisTrack::new())
///     .to_svg();
///
/// assert!(svg.starts_with("<svg"));
/// assert!(svg.ends_with("</svg>"));
/// ```
#[must_use = "a figure is drawn only by to_svg, to_pdf, save_svg or save_pdf"]
pub struct Figure {
    region: Region,
    width: f64,
    title: Option<String>,
    theme: Theme,
    tracks: Vec<Box<dyn Track>>,
    margin: Margin,
    label_width: Option<f64>,
    track_gap: f64,
    visual_scale: f64,
    density: Density,
    show_region_label: bool,
    description: Option<String>,
    /// Whether tracks that measure the same thing share one scale.
    same_scale: bool,
    /// What the tracks of other figures measured, for a sheet whose panels
    /// share their scales; widens this figure's own.
    shared: Vec<Extent>,
    /// The stretches shaded across every band that shows them.
    shades: Vec<Shade>,
}

// By hand, because the tracks are `Box<dyn Track>` and the trait does not ask
// for Debug. Each is shown by what the figure's description calls it, its
// label or, with none, its noun.
impl fmt::Debug for Figure {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let tracks: Vec<&str> = self
            .tracks
            .iter()
            .map(|track| track.label().unwrap_or(track.noun()))
            .collect();
        f.debug_struct("Figure")
            .field("region", &self.region.to_string())
            .field("width", &self.width)
            .field("title", &self.title)
            .field("tracks", &tracks)
            .field("shades", &self.shades)
            .finish_non_exhaustive()
    }
}

impl Figure {
    /// An empty figure over `region`, 900 pixels wide with the light theme.
    pub fn new(region: Region) -> Self {
        Figure {
            region,
            width: 900.0,
            title: None,
            theme: Theme::light(),
            tracks: Vec::new(),
            margin: Margin::default(),
            label_width: None,
            track_gap: 12.0,
            visual_scale: 1.0,
            density: Density::Balanced,
            show_region_label: true,
            description: None,
            same_scale: false,
            shared: Vec::new(),
            shades: Vec::new(),
        }
    }

    /// Sets the image width in pixels.
    ///
    /// Widths that would leave no plotting area are raised to the smallest one
    /// that does, so a figure is always renderable. That smallest one depends
    /// on the margins and the label gutter, so it is worked out when the
    /// figure is laid out, and a [`Figure::margin`] or [`Figure::label_width`]
    /// counts the same written before this call as after it. A figure that
    /// narrow keeps what it draws inside it: the locus at the top right is
    /// left out where its pill has no room, and the words of a key are cut to
    /// the width of the plot, whole in the key's tooltip.
    pub fn width(mut self, width: f64) -> Self {
        self.width = width;
        self
    }

    /// Sets the title drawn above the tracks.
    pub fn title(mut self, title: impl Into<String>) -> Self {
        self.title = Some(title.into());
        self
    }

    /// Sets the `<desc>` of the rendered document: what the figure shows.
    ///
    /// This is the alt text. It is read by a screen reader in place of the
    /// several thousand rectangles a figure is made of, and it is what a reader
    /// gets when the image does not load. Without it the document still carries
    /// a `<title>`, but a title says which locus this is and an alt text says
    /// what happens in it, and only the person drawing the figure knows that.
    ///
    /// ```
    /// use karyon::{AxisTrack, Figure, Region};
    ///
    /// let svg = Figure::new(Region::parse("chr7:1-1000").unwrap())
    ///     .description("Read depth falls to zero across the deleted exon.")
    ///     .push(AxisTrack::new())
    ///     .to_svg();
    ///
    /// assert!(svg.contains("<desc"));
    /// assert!(svg.contains("Read depth falls to zero"));
    /// ```
    pub fn description(mut self, description: impl Into<String>) -> Self {
        self.description = Some(description.into());
        self
    }

    /// Replaces the theme.
    pub fn theme(mut self, theme: Theme) -> Self {
        self.theme = theme;
        self
    }

    /// Applies a named output profile as one coherent starting point.
    ///
    /// Profiles select palette, type scale and track density together. Any
    /// later [`Figure::theme`], [`Figure::visual_scale`] or [`Figure::density`]
    /// call may still override the relevant part.
    pub fn profile(mut self, profile: RenderProfile) -> Self {
        self.theme = if profile.is_dark() {
            Theme::dark()
        } else {
            Theme::light()
        };
        self.visual_scale = profile.visual_scale();
        self.density = profile.density();
        self
    }

    /// Scales the visual chrome without changing the canvas width or genomic
    /// coordinates.
    ///
    /// Fonts, margins, the label gutter, gaps and rounded corners move together,
    /// so a slide-sized figure can be made more assertive without retuning each
    /// value independently. Data marks retain their meaning and coordinates.
    /// The one width that moves is the floor: a width too narrow for the
    /// scaled margins and gutter is raised to what they need, as it is at the
    /// plain scale.
    pub fn visual_scale(mut self, factor: f64) -> Self {
        self.visual_scale = if factor.is_finite() {
            factor.max(0.25)
        } else {
            1.0
        };
        self
    }

    /// Sets the packing of repeated rows and track-internal marks.
    pub fn density(mut self, density: Density) -> Self {
        self.density = density;
        self
    }

    /// Replaces the margins.
    ///
    /// A side that is negative or not a number is taken as zero, since the
    /// margins are added into the total height and a total height that is not a
    /// number is written out as a document zero pixels tall.
    pub fn margin(mut self, margin: Margin) -> Self {
        let side = |value: f64| {
            if value.is_finite() {
                value.max(0.0)
            } else {
                0.0
            }
        };
        self.margin = Margin {
            top: side(margin.top),
            right: side(margin.right),
            bottom: side(margin.bottom),
            left: side(margin.left),
        };
        self
    }

    /// Sets the width of the left gutter holding track labels.
    ///
    /// The gutter is only reserved when at least one track returns a label, so
    /// a figure of unlabelled tracks uses the full width whatever this says.
    /// Without this override the gutter is measured from the widest label and
    /// capped so a single long sample name cannot consume the figure.
    ///
    /// A width that is negative or not a number is taken as zero, since the
    /// gutter is part of the floor the image width is held to, and an image
    /// width that is not a number is written out as a document zero pixels
    /// wide.
    pub fn label_width(mut self, width: f64) -> Self {
        self.label_width = Some(if width.is_finite() {
            width.max(0.0)
        } else {
            0.0
        });
        self
    }

    /// Sets the vertical gap between tracks. One that is negative or not
    /// finite is taken as zero, as a margin is.
    pub fn track_gap(mut self, gap: f64) -> Self {
        self.track_gap = crate::svg::finite_within(gap, 0.0, f64::MAX, 0.0);
        self
    }

    /// Shows or hides the locus string in the top right corner.
    ///
    /// A figure where no track [shows the window](Track::shows_region) never
    /// shows it, whatever this says: a locus above a phylogeny names a window
    /// the tree is not drawn in, which every figure is given, and reads as a
    /// claim about where the tree is.
    pub fn show_region_label(mut self, show: bool) -> Self {
        self.show_region_label = show;
        self
    }

    /// Whether the locus is drawn: asked for, and something in the figure
    /// shows the window it names.
    fn shows_region_label(&self) -> bool {
        self.show_region_label && self.names_region()
    }

    /// Whether the locus is drawn in its pill at the top right of a figure
    /// `width` wide: shown, and with room for the pill between the margins.
    ///
    /// A figure held to its floor, 168 pixels at the plain scale, has room
    /// for a pill of about eighteen letters, and a longer locus was drawn
    /// running off the left edge of the image. It is in the document's title
    /// and on the ruler as well, so a pill with no room is left out.
    fn draws_locus(&self, width: f64, theme: &Theme) -> bool {
        let room = width - (self.margin.left + self.margin.right) * self.visual_scale;
        self.shows_region_label() && locus_pill(&self.locus(), theme).0 <= room
    }

    /// Whether the window means anything to a reader of this figure: empty,
    /// or holding a track that [shows where it is](Track::shows_region).
    fn names_region(&self) -> bool {
        self.tracks.is_empty() || self.tracks.iter().any(|track| track.shows_region())
    }

    /// Draws the tracks that measure the same thing on one scale.
    ///
    /// Left alone, each track's value axis runs to the largest value it
    /// holds, so the depth of a sample sequenced to fifty and of one
    /// sequenced to a hundred fill their bands alike, and a reader comparing
    /// the two bands compares two scales. On one scale the axis of each runs
    /// as far as the largest of them, and the same height is the same depth.
    ///
    /// Tracks share a scale where [`Track::extent`] says they measure one
    /// thing, which for the tracks the crate ships is the same kind of track
    /// in the same units on the same kind of scale; a track whose maximum was
    /// pinned keeps its pin.
    pub fn same_scale(mut self) -> Self {
        self.same_scale = true;
        self
    }

    /// What each thing measured in this figure spans over its region, one
    /// extent for each, for a sheet whose panels share their scales: join
    /// the extents of every panel with [`Extent::join`] and hand them to each
    /// panel's [`Figure::share_extents`].
    #[must_use]
    pub fn extents(&self) -> Vec<Extent> {
        Extent::join(self.tracks.iter().filter_map(|t| t.extent(&self.region)))
    }

    /// Draws the tracks that measure the same thing on one scale, as
    /// [`Figure::same_scale`] does, widened to take in these extents too: the
    /// ones the other panels of a sheet measured.
    pub fn share_extents(mut self, extents: impl IntoIterator<Item = Extent>) -> Self {
        self.same_scale = true;
        self.shared.extend(extents);
        self
    }

    /// The span each track's value axis is drawn over, where the figure draws
    /// its tracks on one scale: the joined span of every track measuring
    /// what it measures. `None` for a track drawn over its own values.
    fn scales(&self) -> Vec<Option<(f64, f64)>> {
        if !self.same_scale {
            return vec![None; self.tracks.len()];
        }
        let own: Vec<Option<Extent>> = self.tracks.iter().map(|t| t.extent(&self.region)).collect();
        let joined = Extent::join(
            own.iter()
                .flatten()
                .cloned()
                .chain(self.shared.iter().cloned()),
        );
        own.iter()
            .map(|extent| {
                let extent = extent.as_ref()?;
                joined
                    .iter()
                    .find(|j| j.measure == extent.measure)
                    .map(|j| (j.low, j.high))
            })
            .collect()
    }

    /// The room a track asks for its value axis, over the span it is drawn
    /// over.
    fn axis_room(track: &dyn Track, theme: &Theme, scale: Option<(f64, f64)>) -> f64 {
        match scale {
            Some((low, high)) => track.y_axis_width_over(theme, low, high),
            None => track.y_axis_width(theme),
        }
        .max(0.0)
    }

    /// Shades a stretch of the axis across every band laid on it: the region
    /// of interest of a genome browser. Call it once for each stretch.
    ///
    /// The wash goes behind every band whose track
    /// [shows shades](Track::shows_shades), as one column from the first band
    /// of a run to the last, across the gaps, and its edges are dashed
    /// hairlines drawn over the tracks, so the stretch reads across a heatmap
    /// whose cells hide the wash without a data colour changing. It is never
    /// drawn in the label gutter, in an axis strip, or across a band off the
    /// coordinates, so a phylogeny or an ideogram breaks the column and it
    /// goes on under them. A named shade in view writes its name at the head
    /// of the column, in a row one line tall above the first band on the
    /// coordinates. A shade outside the window draws nothing and takes no
    /// room, so a figure panned past it is the figure without it.
    ///
    /// The alt text says what is shaded, by name and span, after what the
    /// figure is made of; a [`Figure::description`] of your own is kept as you
    /// wrote it.
    ///
    /// ```
    /// use karyon::{AxisTrack, CoverageTrack, Figure, Region, Shade};
    ///
    /// let svg = Figure::new(Region::parse("chr1:1-10,000").unwrap())
    ///     .push(CoverageTrack::new(0, vec![30.0; 10_000]).label("depth"))
    ///     .push(AxisTrack::new())
    ///     .shade(Shade::new(1_000, 2_000).name("deletion"))
    ///     .to_svg();
    ///
    /// assert!(svg.contains("<title>deletion, 1,001 to 2,000</title>"));
    /// assert!(svg.contains("Shaded: deletion, 1,001 to 2,000.</desc>"));
    /// ```
    pub fn shade(mut self, shade: Shade) -> Self {
        self.shades.push(shade);
        self
    }

    /// The stretches shaded, in the order they were given.
    pub fn shades(&self) -> &[Shade] {
        &self.shades
    }

    /// Appends a track below the ones already added.
    pub fn push(mut self, track: impl Track + 'static) -> Self {
        self.tracks.push(Box::new(track));
        self
    }

    /// Appends a boxed track, for building a stack at runtime.
    pub fn push_boxed(mut self, track: Box<dyn Track>) -> Self {
        self.tracks.push(track);
        self
    }

    /// Takes the last track off again.
    pub(crate) fn pop(&mut self) {
        self.tracks.pop();
    }

    /// Puts a ruler under the last track measured against the coordinates,
    /// or at the bottom of a figure that has none.
    ///
    /// A ruler numbers what is above it. At the bottom of a stack that ends in
    /// a tree, or in a panel of sites laid out by their own index, it sat a
    /// track away from the coverage it numbered, under something it does not
    /// measure.
    pub(crate) fn push_ruler(mut self, ruler: impl Track + 'static) -> Self {
        let at = self
            .tracks
            .iter()
            .rposition(|track| track.on_coordinates())
            .map_or(self.tracks.len(), |last| last + 1);
        self.tracks.insert(at, Box::new(ruler));
        self
    }

    /// Whether a ruler would be measuring anything.
    ///
    /// True unless everything in the figure says otherwise. A stack of
    /// phylogenies says otherwise: a ruler under one measures a window that
    /// exists because every figure is given one, and not because the tree is
    /// anywhere in it.
    ///
    /// An empty figure is a window with nothing in it yet, and a window is
    /// worth showing, so it keeps its ruler.
    pub fn measures_coordinates(&self) -> bool {
        self.tracks.is_empty() || self.tracks.iter().any(|track| track.on_coordinates())
    }

    /// The region on display.
    pub fn region(&self) -> &Region {
        &self.region
    }

    /// How many tracks the figure holds.
    pub fn track_count(&self) -> usize {
        self.tracks.len()
    }

    /// Width and height of the rendered image in pixels.
    ///
    /// The height is computed, not configured: it follows from the tracks, so
    /// asking for it means laying the figure out.
    pub fn dimensions(&self) -> (f64, f64) {
        let layout = self.layout();
        (layout.width, layout.total_height)
    }

    /// What the document calls itself: the visible title, and the locus where
    /// anything is measured against it.
    ///
    /// Never empty, so a reader hovering the image is never told nothing. A
    /// figure with no title and nothing on coordinates, a phylogeny drawn on
    /// its own, is named by what its tracks are called; it was named by the
    /// window every figure is given, which for a tree was a placeholder the
    /// command line made up.
    fn document_name(&self) -> String {
        let region = self.names_region().then(|| self.locus());
        match (&self.title, region) {
            (Some(title), Some(region)) => format!("{title}, {region}"),
            (Some(title), None) => title.clone(),
            (None, Some(region)) => region,
            (None, None) => {
                let labels: Vec<&str> = self.tracks.iter().filter_map(|t| t.label()).collect();
                if labels.is_empty() {
                    "A karyon figure".to_string()
                } else {
                    labels.join(", ")
                }
            }
        }
    }

    /// The window as the figure writes it: as the first track that writes
    /// it otherwise gives it, [`Track::locus`], or as the window writes
    /// itself, `chr1:1-1000`.
    ///
    /// A figure of a continuous time is drawn over thousandths of its unit,
    /// so its title and its description said `year:2015251-2015501` of a
    /// table that runs from 2015.25 to 2015.5, under a ruler that said so.
    fn locus(&self) -> String {
        self.tracks
            .iter()
            .find_map(|track| track.locus(&self.region))
            .unwrap_or_else(|| self.region.to_string())
    }

    /// The alt text: whatever [`Figure::description`] was given, or a
    /// statement of what the figure is made of.
    ///
    /// The fallback is composed only from things the figure knows for certain,
    /// the region and the tracks in the order they are drawn, each by its
    /// label or, where it has none, by what it is, so it can say what is here
    /// without claiming anything about what it shows. That is the part
    /// [`Figure::description`] exists for.
    ///
    /// It counted every track and named only the labelled ones, so a figure
    /// of four tracks was three names long, the ruler said by nothing.
    fn document_description(&self) -> String {
        if let Some(description) = &self.description {
            return description.clone();
        }
        let named: Vec<&str> = self
            .tracks
            .iter()
            .map(|track| track.label().unwrap_or_else(|| track.noun()))
            .collect();
        // The window only where something shows it.
        let over = if self.names_region() {
            format!(" over {}", self.locus())
        } else {
            String::new()
        };
        let made = match named.as_slice() {
            [] => format!("A karyon figure{over}, with no tracks."),
            [one] => format!("A karyon figure{over}, with one track: {one}."),
            [first @ .., last] => format!(
                "A karyon figure{over}, with {} tracks, drawn top to bottom: {} and {last}.",
                named.len(),
                first.join(", ")
            ),
        };
        // A shade is a stretch someone chose to point at, which is a thing
        // the figure knows for certain and a reader who cannot see the wash
        // would otherwise never hear of.
        let shaded: Vec<String> = self.shaded().iter().map(|shade| shade.said()).collect();
        if shaded.is_empty() {
            made
        } else {
            format!("{made} Shaded: {}.", shaded.join("; "))
        }
    }

    /// Renders the figure to a standalone SVG document.
    #[must_use = "the SVG is returned, not written; save_svg writes a file"]
    pub fn to_svg(&self) -> String {
        self.to_svg_with_id_prefix("")
    }

    /// Renders the figure with every id it generates carrying `prefix`.
    ///
    /// Only needed when the result is going to be nested inside another SVG
    /// alongside a second figure. Ids are document-wide in SVG, so two figures
    /// in one document would otherwise both claim `karyon-clip-0` and the
    /// second one's clips would resolve to the first one's rectangles, cropping
    /// its tracks to the wrong bands. [`Panels`](crate::Panels) does this for
    /// you; do it yourself if you assemble a sheet by hand.
    #[must_use = "the SVG is returned, not written; save_svg writes a file"]
    pub fn to_svg_with_id_prefix(&self, prefix: &str) -> String {
        let theme = self.theme.clone().scaled(self.visual_scale);
        let layout = self.layout_with_theme(&theme);
        let mut svg = SvgWriter::with_id_prefix(prefix);
        // A prefix means this document is going inside another one, and a
        // nested document must not name itself. `<title>` resolves to the
        // innermost element under the pointer, so a title here would shadow
        // the one the sheet puts on the panel over the panel's whole area,
        // and `role="img"` inside another `role="img"` hides its contents
        // from a screen reader rather than describing them. The sheet is the
        // root and names itself; see [`Panels`](crate::Panels).
        if prefix.is_empty() {
            svg.describe(&self.document_name(), &self.document_description());
        }

        let locus = self.locus();
        let (pill_width, pill_height) = locus_pill(&locus, &theme);
        let pill = self.draws_locus(layout.width, &theme);
        if let Some(title) = &self.title {
            let room = if pill {
                layout.width
                    - layout.margin_right
                    - pill_width
                    - theme.tokens.label_gap
                    - layout.margin_left
            } else {
                layout.width - layout.margin_right - layout.margin_left
            };
            // A title too long for its line is set a little smaller before it
            // is cut short, as a category too long for its strip is: a point
            // less type costs far less than the end of the sentence.
            let room = room.max(0.0);
            let largest = theme.title_font_size;
            let smallest = largest * 0.85;
            let mut size = largest;
            while size > smallest && text_width_strong(title, size) > room {
                size = (size - 0.5).max(smallest);
            }
            let visible_title = fit_text_by(title, room, |text| text_width_strong(text, size));
            svg.text_bold(
                layout.margin_left,
                layout.header_baseline,
                &visible_title,
                &theme.foreground,
                size,
                Anchor::Start,
            );
        }
        if pill {
            // The locus in a pill, in the monospaced stack: it is a pair of
            // coordinates to be read digit by digit against the ruler, not a
            // phrase, and the pill keeps it from reading as the end of the
            // title beside it.
            let right = layout.width - layout.margin_right;
            let middle = layout.header_baseline - theme.font_size * 0.35;
            svg.rect_rounded(
                right - pill_width,
                middle - pill_height / 2.0,
                pill_width,
                pill_height,
                pill_height / 2.0,
                &mix(&theme.foreground, theme.surface(), 0.9),
            );
            svg.text_styled(
                right - pill_width / 2.0,
                layout.header_baseline,
                &locus,
                &theme.muted,
                theme.font_size,
                Anchor::Middle,
                TextStyle {
                    family: Some(&theme.mono_family),
                    ..TextStyle::default()
                },
            );
        }

        // The shades first, behind every track, and nothing at all where none
        // is in view: an empty group here was one more id taken, and every
        // clip after it moved, in every figure that shades nothing.
        let plot_right = layout.plot_x + layout.plot_width;
        let columns = shade::columns(
            &self.shades,
            &self.region,
            &layout.scale,
            layout.plot_x,
            plot_right,
        );
        let runs = if columns.is_empty() {
            Vec::new()
        } else {
            self.shade_runs(&layout)
        };
        if !runs.is_empty() {
            shade::wash(&mut svg, &columns, &runs, &theme);
        }

        for ((((track, height), shared), top), (foot, foot_size)) in self
            .tracks
            .iter()
            .zip(&layout.track_heights)
            .zip(&layout.scales)
            .zip(&layout.track_tops)
            .zip(&layout.feet)
        {
            let y = *top;
            let band = Rect {
                x: layout.plot_x,
                y,
                w: layout.plot_width,
                h: *height,
            };

            // The strip is what this track asked for, laid against the plot
            // area, and not the widest strip in the figure: a track that asked
            // for no axis gets none, and is clipped to its band alone rather
            // than to a neighbour's room.
            let axis_width =
                Self::axis_room(track.as_ref(), &layout.band_theme, *shared) * layout.band_factor;
            let axis = Rect {
                x: band.x - axis_width,
                y,
                w: axis_width,
                h: *height,
            };

            // What the value axis measures goes under the name, a line of
            // its own in the ticks' ink, so the name and the title read as one
            // block centred on the band.
            // A title the name already says is left out: `--label '-log10
            // p'` on a scan of p-values printed `-log10 p` twice, one line
            // over the other.
            let title = track
                .axis_title_in(&layout.scale)
                .filter(|title| !title.is_empty())
                .filter(|title| track.label().map(str::trim) != Some(title.trim()));
            let title_size = self.axis_title_size(&theme);
            let lift = match (track.label(), title) {
                (Some(_), Some(_)) => (title_size + 3.0 * self.visual_scale) / 2.0,
                _ => 0.0,
            };
            if let Some(title) = title {
                let right = band.x - layout.axis_width - 10.0 * self.visual_scale;
                let visible = fit_text_by(title, right - layout.margin_left, |text| {
                    text_width(text, title_size)
                });
                let baseline = if track.label().is_some() {
                    band.mid_y() + theme.label_font_size * 0.35 + lift
                } else {
                    band.mid_y() + title_size * 0.35
                };
                svg.text(
                    right,
                    baseline,
                    &visible,
                    &theme.muted,
                    title_size,
                    Anchor::End,
                );
            }

            if let Some(label) = track.label() {
                // Labels sit to the left of the widest value axis, so a track
                // with an axis and one without still line their names up, and
                // they are cut down to the gutter, since a name wider than the
                // room reserved for it would start off the left edge of the
                // image and lose its first characters.
                //
                // They are set semibold and a little spaced, in the quieter
                // ink: the weight is what sets a track's name apart from the
                // tick labels beside it, so the ink can step back and leave
                // the data the loudest thing in the figure. The name keeps the
                // case it was given, since `katG` and `KATG` are not the same
                // gene.
                let right = band.x - layout.axis_width - 10.0 * self.visual_scale;
                let size = theme.label_font_size;
                let visible = fit_text_by(label, right - layout.margin_left, |text| {
                    label_width(text, size)
                });
                svg.text_styled(
                    right,
                    band.mid_y() + size * 0.35 - lift,
                    &visible,
                    &theme.muted,
                    size,
                    Anchor::End,
                    TextStyle {
                        weight: Some(600),
                        tracking: LABEL_TRACKING,
                        ..TextStyle::default()
                    },
                );
            }

            let right_axis = Rect {
                x: band.right(),
                y,
                w: track.right_axis_width(&layout.band_theme).max(0.0) * layout.band_factor,
                h: *height,
            };
            svg.begin_clip(axis.x, band.y, axis.w + band.w + right_axis.w, band.h);
            // The track draws at the plain scale, in the pixels it answered
            // its height in, and the group around it takes all of it to the
            // size it is seen at: see `Figure::band_factor`.
            let plain = |rect: Rect| Rect {
                x: rect.x / layout.band_factor,
                y: rect.y / layout.band_factor,
                w: rect.w / layout.band_factor,
                h: rect.h / layout.band_factor,
            };
            svg.begin_scaled(layout.band_factor);
            let mut ctx = DrawContext {
                svg: &mut svg,
                scale: &layout.band_scale,
                theme: &layout.band_theme,
                band: plain(band),
                axis: plain(axis),
                right_axis: plain(right_axis),
                region: &self.region,
                visual_scale: 1.0,
                extent: *shared,
            };
            track.draw(&mut ctx);
            svg.end_scaled();
            svg.end_group();
            // Under the band and outside its clip, in the room the layout
            // kept for it, from the plot's left edge, and at the band's size.
            if !foot.is_empty() {
                let band = plain(band);
                svg.begin_scaled(layout.band_factor);
                crate::track::draw_foot(
                    &mut svg,
                    band.x + 4.0,
                    band.bottom(),
                    foot,
                    *foot_size,
                    &layout.band_theme,
                );
                svg.end_scaled();
            }
        }

        // The edges over every track, from under the row of names, and the
        // names in it: an edge drawn from the top of the row struck through
        // the name it stood beside.
        if let Some(&(top, _)) = runs.first() {
            shade::edges(&mut svg, &columns, &runs, top + layout.name_row, &theme);
            if layout.name_row > 0.0 {
                shade::names(&mut svg, &columns, top, layout.name_row, plot_right, &theme);
            }
        }

        svg.finish(
            layout.width,
            layout.total_height,
            &theme.background,
            &theme.font_family,
        )
    }

    /// Renders the figure and writes it to `path`.
    ///
    /// # Errors
    ///
    /// Returns whatever [`fs::write`] returns.
    pub fn save_svg(&self, path: impl AsRef<Path>) -> io::Result<()> {
        fs::write(path, self.to_svg())
    }

    /// Renders the figure as a one-page PDF, converted from
    /// [`Figure::to_svg`]; see [`Pdf`] for what carries over.
    #[must_use = "the PDF is returned, not written; save_pdf writes a file"]
    pub fn to_pdf(&self) -> Pdf {
        crate::pdf::drawn(&self.to_svg())
    }

    /// Renders the figure as PDF and writes it to `path`.
    ///
    /// # Errors
    ///
    /// Returns whatever [`fs::write`] returns.
    pub fn save_pdf(&self, path: impl AsRef<Path>) -> io::Result<()> {
        self.to_pdf().save(path)
    }

    /// How many pixels one base is drawn across, once the gutter and the
    /// value axes are taken out of the width: what decides whether a base is
    /// a letter, a block of colour or nothing.
    pub fn px_per_bp(&self) -> f64 {
        self.layout().scale.px_per_bp()
    }

    /// The keys this figure's tracks need at the zoom it is drawn at, each
    /// once, for a [`LegendTrack`](crate::LegendTrack) to explain: the colours
    /// of bases drawn as blocks, for one. Empty where every mark names itself.
    pub fn key(&self) -> crate::track::legend::Legend {
        let layout = self.layout();
        let px_per_bp = layout.band_scale.px_per_bp();
        self.tracks
            .iter()
            .filter_map(|track| track.key(&self.region, px_per_bp, &layout.band_theme))
            .fold(crate::track::legend::Legend::new(), |key, more| {
                key.and(&more)
            })
    }

    /// What the tracks leave off the page at the zoom the figure is drawn
    /// at, a sentence each, in the order the tracks are stacked: see
    /// [`Track::notes`].
    #[must_use]
    pub fn notes(&self) -> Vec<String> {
        let layout = self.layout();
        let px_per_bp = layout.band_scale.px_per_bp();
        self.tracks
            .iter()
            .flat_map(|track| track.notes(&self.region, px_per_bp, &layout.band_theme))
            .collect()
    }

    /// What the tracks write under their bands at the zoom the figure is
    /// drawn at, a sentence each, in the order the tracks are stacked: see
    /// [`Track::footnotes`]. The figure draws them; this is for a caller who
    /// also says them, as the command line does on its terminal.
    #[must_use]
    pub fn footnotes(&self) -> Vec<String> {
        let layout = self.layout();
        let px_per_bp = layout.band_scale.px_per_bp();
        self.tracks
            .iter()
            .flat_map(|track| track.footnotes(&self.region, px_per_bp, &layout.band_theme))
            .collect()
    }

    /// What a terminal is told of the figure: each track's notes, then what it
    /// writes under its band. Not a caption that opens as one of the notes
    /// does, `4,000 genes`: the note says there are too many and how close to
    /// look, and the caption how to read what is drawn instead, which is for
    /// the page.
    pub(crate) fn said(&self) -> Vec<String> {
        fn opening(said: &str) -> Vec<&str> {
            let words = said.split_whitespace().take(2);
            words
                .map(|word| word.trim_end_matches([',', ';']))
                .collect()
        }
        let layout = self.layout();
        let px_per_bp = layout.band_scale.px_per_bp();
        self.tracks
            .iter()
            .flat_map(|track| {
                let mut said = track.notes(&self.region, px_per_bp, &layout.band_theme);
                let mut under = track.footnotes(&self.region, px_per_bp, &layout.band_theme);
                under.retain(|line| said.iter().all(|note| opening(note) != opening(line)));
                said.append(&mut under);
                said
            })
            .collect()
    }

    /// How many times the plain size every band is drawn at: the visual
    /// scale and the density together.
    ///
    /// A track is asked for its height and drawn at the plain scale, and the
    /// group around its band scales the whole of it. Each track used to be
    /// left to multiply its own rows, gaps and marks by the factor its band
    /// had been multiplied by, and those that did not kept their rows apart as
    /// they were: a compact figure cut the last samples of an alignment and
    /// the last tips of a tree off the bottom of the band, and a figure for
    /// slides left an empty strip under them.
    fn band_factor(&self) -> f64 {
        self.visual_scale * self.density.scale()
    }

    fn layout(&self) -> Layout {
        let theme = self.theme.clone().scaled(self.visual_scale);
        self.layout_with_theme(&theme)
    }

    fn layout_with_theme(&self, theme: &Theme) -> Layout {
        // The floor is settled here and not in `width`, which only ever saw
        // the settings written before it: a gutter or a margin set after the
        // width never reached the floor, so the same settings written in two
        // orders drew two figures. The default is held to it as well, since
        // 900 is a width like any other and was set before everything else.
        // It is scaled as the layout below scales what it adds up: added up
        // unscaled, a figure at twice the visual scale was held to the width
        // of one at the plain scale, and its plotting area started past the
        // right edge of the image.
        let spacing = self.visual_scale;
        let floor = (self.margin.left
            + self.margin.right
            + self.label_width.unwrap_or(DEFAULT_LABEL_WIDTH)
            + 50.0)
            * spacing;
        let width = if self.width.is_finite() {
            self.width.max(floor)
        } else {
            floor
        };
        let margin_top = self.margin.top * spacing;
        let margin_right = self.margin.right * spacing;
        let margin_bottom = self.margin.bottom * spacing;
        let margin_left = self.margin.left * spacing;
        let track_gap = self.track_gap * spacing;
        // The theme a band is drawn in, inside the group that scales it. The
        // type of a figure follows its visual scale and not its density, so
        // what the density adds to the group is taken out of the type first.
        let band_factor = self.band_factor();
        let band_theme = self.theme.clone().scaled(self.visual_scale / band_factor);
        let has_header = self.title.is_some() || self.draws_locus(width, theme);
        let header_height = if has_header {
            theme.title_font_size + 12.0 * spacing
        } else {
            0.0
        };
        let header_baseline = margin_top + theme.title_font_size;

        let named = self
            .tracks
            .iter()
            .any(|t| t.label().is_some() || t.axis_title().is_some());
        let gutter = if named {
            self.label_width.map_or_else(
                || self.automatic_label_width(theme),
                |width| width * spacing,
            )
        } else {
            0.0
        };
        // The widest axis any track asks for, reserved for all of them, so that
        // every plotting area still starts at the same x. A track drawn on a
        // shared scale asks for the room that scale's labels take.
        let scales = self.scales();
        let axis_width = self
            .tracks
            .iter()
            .zip(&scales)
            .map(|(t, scale)| Self::axis_room(t.as_ref(), &band_theme, *scale) * band_factor)
            .fold(0.0f64, f64::max);
        let plot_x = margin_left + gutter + axis_width;
        // And the widest strip any track asks for on the right, taken from
        // every plotting area the same way.
        let right_axis_width = self
            .tracks
            .iter()
            .map(|t| t.right_axis_width(&band_theme).max(0.0) * band_factor)
            .fold(0.0f64, f64::max);
        let plot_width = (width - plot_x - margin_right - right_axis_width).max(1.0);
        let scale = Scale::new(&self.region, plot_x, plot_width);
        let band_scale = Scale::new(&self.region, plot_x / band_factor, plot_width / band_factor);

        // A height that is not a number is not a height. It would reach
        // `total_height`, which is written out as `height="0"`, and on a sheet
        // it would stack every later panel back at the top.
        let track_heights: Vec<f64> = self
            .tracks
            .iter()
            .map(|t| {
                let height = t.height_in(&band_scale, &band_theme);
                let scaled = height.max(1.0) * band_factor;
                if height.is_finite() && scaled.is_finite() {
                    scaled
                } else {
                    band_factor
                }
            })
            .collect();
        // What each track writes under its band, broken to the width of the
        // plot, and the room it takes there, which is the band's and not a
        // gap between two: a note under a track is read as that track's.
        let px_per_bp = band_scale.px_per_bp();
        let feet: Vec<(Vec<String>, f64)> = self
            .tracks
            .iter()
            .map(|t| {
                let notes = t.footnotes(&self.region, px_per_bp, &band_theme);
                crate::track::foot_lines(&notes, band_scale.width(), &band_theme)
            })
            .collect();
        let foot_heights: Vec<f64> = feet
            .iter()
            .map(|(lines, size)| crate::track::foot_room(lines.len(), *size) * band_factor)
            .collect();
        let content_height: f64 = track_heights.iter().sum::<f64>()
            + foot_heights.iter().sum::<f64>()
            + track_gap * (self.tracks.len().saturating_sub(1)) as f64;
        // Checking each height on its own is not enough: two of them can each
        // be a number and still add to one that is not, and then the total
        // goes out as `height="0"` while `dimensions` keeps saying infinity.
        // The ceiling is where an f64 stops holding consecutive integers, so a
        // figure taller than this could not state its own height exactly even
        // if something were willing to draw it.
        const TALLEST: f64 = (1u64 << 53) as f64;

        // The row the names of the shades are written in, directly above the
        // first band they are drawn across, and only while one with a name is
        // in view: 19.5 pixels at the plain scale, which a figure shading
        // nothing it names does not pay.
        let first_shaded = self.tracks.iter().position(|track| track.shows_shades());
        let name_row = match first_shaded {
            Some(_) if shade::any_named(&self.shades, &self.region) => {
                theme.font_size + 8.0 * spacing
            }
            _ => 0.0,
        };
        // Where each band starts, worked out here once rather than counted up
        // as the tracks are drawn, so the shades drawn before them know where
        // the bands will be. No rule between one track and the next: the gap
        // separates them and each name sits level with the middle of its own
        // band, and a hairline across the full width was one more line in a
        // figure made of lines, and the one that measured nothing.
        let mut track_tops = Vec::with_capacity(track_heights.len());
        let mut y = margin_top + header_height;
        for (index, (height, foot)) in track_heights.iter().zip(&foot_heights).enumerate() {
            if name_row > 0.0 && first_shaded == Some(index) {
                y += name_row;
            }
            track_tops.push(y);
            y += height + foot + track_gap;
        }
        let content_height = if name_row > 0.0 {
            content_height + name_row
        } else {
            content_height
        };

        Layout {
            width,
            scale,
            band_factor,
            band_scale,
            band_theme,
            scales,
            plot_x,
            axis_width,
            plot_width,
            header_baseline,
            margin_right,
            margin_left,
            track_heights,
            track_tops,
            feet,
            foot_heights,
            name_row,
            total_height: (margin_top + header_height + content_height + margin_bottom)
                .min(TALLEST),
        }
    }

    /// Each run of bands in a row whose track shows shades, top and bottom,
    /// the first reaching up over the row of names. A band that does not show
    /// them ends a run, and the gap after it is not shaded.
    fn shade_runs(&self, layout: &Layout) -> Vec<(f64, f64)> {
        let mut runs: Vec<(f64, f64)> = Vec::new();
        let mut open: Option<(f64, f64)> = None;
        for (((track, top), height), foot) in self
            .tracks
            .iter()
            .zip(&layout.track_tops)
            .zip(&layout.track_heights)
            .zip(&layout.foot_heights)
        {
            if track.shows_shades() {
                let bottom = top + height;
                open = Some(open.map_or((*top, bottom), |(from, _)| (from, bottom)));
                // The lines written under a band end its run, so the edges
                // of a shade do not strike through them.
                if *foot > 0.0 {
                    runs.extend(open.take());
                }
            } else if let Some(run) = open.take() {
                runs.push(run);
            }
        }
        runs.extend(open);
        if let Some(first) = runs.first_mut() {
            first.0 -= layout.name_row;
        }
        runs
    }

    /// The shades a reader is shown: those touching the window, where some
    /// band shows them.
    fn shaded(&self) -> Vec<&Shade> {
        if !self.takes_shades() {
            return Vec::new();
        }
        self.shades
            .iter()
            .filter(|shade| shade.touches(&self.region))
            .collect()
    }

    /// Whether any band of the figure would show a shade: whether
    /// [`Figure::shade`] can mark anything in it at all.
    pub(crate) fn takes_shades(&self) -> bool {
        self.tracks.iter().any(|track| track.shows_shades())
    }

    /// The size what a value axis measures is written at, under the track's
    /// name: a point under the figure's type, the point scaled as the type is.
    fn axis_title_size(&self, theme: &Theme) -> f64 {
        theme.font_size - self.visual_scale
    }

    /// Room for the widest label plus the quiet gap between labels and axes.
    fn automatic_label_width(&self, theme: &Theme) -> f64 {
        let names = self
            .tracks
            .iter()
            .filter_map(|track| track.label())
            .map(|label| label_width(label, theme.label_font_size));
        let titles = self
            .tracks
            .iter()
            .filter_map(|track| track.axis_title())
            .map(|title| text_width(title, self.axis_title_size(theme)));
        let widest = names.chain(titles).fold(0.0f64, f64::max);
        (widest + 14.0 * self.visual_scale).clamp(
            MIN_AUTO_LABEL_WIDTH * self.visual_scale,
            MAX_AUTO_LABEL_WIDTH * self.visual_scale,
        )
    }
}

/// Extra space after every letter of a track's name, in ems.
const LABEL_TRACKING: f64 = 0.03;

/// How wide a track's name is as it is set: semibold, and spaced out.
fn label_width(label: &str, size: f64) -> f64 {
    text_width_strong(label, size) + LABEL_TRACKING * size * label.chars().count() as f64
}

/// The width and height of the pill the locus sits in beside the title.
fn locus_pill(locus: &str, theme: &Theme) -> (f64, f64) {
    let height = theme.font_size + 9.0 * theme.font_size / 11.5;
    (mono_width(locus, theme.font_size) + height, height)
}

impl crate::rings::Drawing for Figure {
    fn dimensions(&self) -> (f64, f64) {
        Figure::dimensions(self)
    }

    fn to_svg_with_id_prefix(&self, prefix: &str) -> String {
        Figure::to_svg_with_id_prefix(self, prefix)
    }

    fn content_anchor(&self) -> Option<f64> {
        Some(self.layout().plot_x)
    }

    fn region(&self) -> Option<&Region> {
        // The test that decides whether a plot gets a ruler.
        // A window nothing is measured against is not one worth moving.
        self.measures_coordinates().then_some(&self.region)
    }
}

struct Layout {
    /// The width the figure is drawn at: the one it was given, held to the
    /// floor.
    width: f64,
    scale: Scale,
    /// How many times its plain size a band is drawn at.
    band_factor: f64,
    /// The scale and the theme a band is drawn with, inside the group that
    /// multiplies both by `band_factor`.
    band_scale: Scale,
    band_theme: Theme,
    /// The span each track's value axis is drawn over, where it shares one.
    scales: Vec<Option<(f64, f64)>>,
    plot_x: f64,
    axis_width: f64,
    plot_width: f64,
    header_baseline: f64,
    margin_right: f64,
    margin_left: f64,
    track_heights: Vec<f64>,
    /// Where each band starts.
    track_tops: Vec<f64>,
    /// The lines each track writes under its band, and the size they are
    /// set at.
    feet: Vec<(Vec<String>, f64)>,
    /// The room under each band for its lines, nought for a track with
    /// nothing to say.
    foot_heights: Vec<f64>,
    /// How tall the row of shade names is, above the first band that shows
    /// shades, or nought where no named shade is in view.
    name_row: f64,
    total_height: f64,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::track::{AxisTrack, CoverageTrack, Extent, Feature, FeatureTrack};

    /// A track that answers with whatever height it was built with.
    struct Tall(f64);

    impl Track for Tall {
        fn height(&self, _scale: &Scale) -> f64 {
            self.0
        }
        fn draw(&self, ctx: &mut DrawContext<'_>) {
            let _ = ctx.scale;
        }
    }

    #[test]
    fn two_heights_that_are_numbers_cannot_add_to_one_that_is_not() {
        // Every height is checked for being a number on its own, and that is
        // one track at a time. Two of them can each pass and still overflow
        // the sum, and then the total went out as `height="0"` while
        // `dimensions` reported infinity: the file and the API disagreed about
        // the same figure.
        let figure = Figure::new(region())
            .show_region_label(false)
            .push(Tall(1e300))
            .push(Tall(f64::MAX));
        let (width, height) = figure.dimensions();
        assert!(
            width.is_finite() && height.is_finite() && height > 0.0,
            "dimensions {width} x {height}"
        );
        let svg = figure.to_svg();
        let stated: f64 = svg
            .split("height=\"")
            .nth(1)
            .and_then(|rest| rest.split('"').next())
            .and_then(|value| value.parse().ok())
            .expect("the document states a height");
        assert!(
            (stated - height).abs() < 0.01,
            "the document says {stated} and dimensions says {height}"
        );
    }

    fn region() -> Region {
        Region::parse("chr1:1-1000").unwrap()
    }

    #[test]
    fn an_empty_figure_still_renders_a_valid_document() {
        let svg = Figure::new(region()).to_svg();
        assert!(svg.starts_with("<svg"));
        assert!(svg.ends_with("</svg>"));
        assert!(svg.contains("chr1:1-1000"));
    }

    #[test]
    fn height_grows_with_each_track() {
        let one = Figure::new(region()).push(AxisTrack::new().height(20.0));
        let two = Figure::new(region())
            .push(AxisTrack::new().height(20.0))
            .push(AxisTrack::new().height(20.0));
        let (_, h1) = one.dimensions();
        let (_, h2) = two.dimensions();
        assert_eq!(h2 - h1, 20.0 + 12.0);
    }

    #[test]
    fn named_profiles_move_type_marks_and_density_as_one_system() {
        let manuscript = Figure::new(region())
            .title("profile")
            .push(FeatureTrack::new(vec![Feature::new(0, 10)]));
        let presentation = Figure::new(region())
            .title("profile")
            .profile(RenderProfile::Presentation)
            .push(FeatureTrack::new(vec![Feature::new(0, 10)]));
        assert!(presentation.dimensions().1 > manuscript.dimensions().1);
        let svg = presentation.to_svg();
        assert!(
            svg.contains(r#"font-size="22.95""#),
            "a 17 px title at 1.35"
        );
    }

    #[test]
    fn a_long_header_keeps_its_exact_accessible_name_when_the_visible_line_is_fitted() {
        let title = "A deliberately long title that would otherwise run through the locus label";
        let svg = Figure::new(region()).width(260.0).title(title).to_svg();
        assert!(svg.contains("\u{2026}</text>"), "{svg}");
        assert!(svg.contains(&format!(
            "<title id=\"karyon-title\">{title}, chr1:1-1000</title>"
        )));
    }

    #[test]
    fn the_label_gutter_is_only_reserved_when_a_track_wants_it() {
        let bare = Figure::new(region()).push(AxisTrack::new());
        let labelled = Figure::new(region()).push(AxisTrack::new().label("pos"));
        assert_eq!(bare.layout().plot_x, 16.0);
        assert_eq!(labelled.layout().plot_x, 16.0 + MIN_AUTO_LABEL_WIDTH);
        assert!(labelled.layout().plot_width < bare.layout().plot_width);
    }

    #[test]
    fn a_value_axis_is_only_reserved_when_a_track_asks_for_one() {
        let bare = Figure::new(region()).push(AxisTrack::new());
        let quantitative = Figure::new(region()).push(CoverageTrack::new(0, vec![1.0; 1000]));
        assert_eq!(bare.layout().axis_width, 0.0);
        assert!(quantitative.layout().axis_width > 0.0);
        assert!(quantitative.layout().plot_x > bare.layout().plot_x);
    }

    #[test]
    fn one_track_asking_for_an_axis_moves_every_plotting_area() {
        // The whole point of reserving the widest request for all of them: two
        // tracks in one figure must still share an x axis.
        let figure = Figure::new(region())
            .push(CoverageTrack::new(0, vec![1.0; 1000]).label("depth"))
            .push(AxisTrack::new());
        let layout = figure.layout();
        assert!(layout.axis_width > 0.0);
        // Both bands start at plot_x, because there is only one plot_x.
        let gutter = figure.automatic_label_width(&Theme::light());
        assert_eq!(layout.plot_x, 16.0 + gutter + layout.axis_width);
    }

    #[test]
    fn turning_the_axis_off_gives_the_room_back() {
        let with = Figure::new(region()).push(CoverageTrack::new(0, vec![1.0; 1000]));
        let without =
            Figure::new(region()).push(CoverageTrack::new(0, vec![1.0; 1000]).show_max(false));
        assert!(without.layout().plot_width > with.layout().plot_width);
        assert_eq!(without.layout().axis_width, 0.0);
    }

    #[test]
    fn every_track_is_clipped_to_its_own_band() {
        let svg = Figure::new(region())
            .push(AxisTrack::new())
            .push(CoverageTrack::new(0, vec![1.0; 1000]))
            .to_svg();
        assert_eq!(svg.matches("<clipPath").count(), 2);
        assert_eq!(svg.matches("clip-path=").count(), 2);
        assert_eq!(svg.matches("</g>").count(), 2);
    }

    #[test]
    fn tracks_are_stacked_top_to_bottom_in_push_order() {
        let figure = Figure::new(region())
            .push(AxisTrack::new().height(20.0))
            .push(AxisTrack::new().height(40.0));
        let layout = figure.layout();
        assert_eq!(layout.track_heights, vec![20.0, 40.0]);
    }

    /// A track that says something under its band.
    struct Noted(Vec<String>);

    impl Track for Noted {
        fn height(&self, _scale: &Scale) -> f64 {
            20.0
        }
        fn footnotes(&self, _region: &Region, _px_per_bp: f64, _theme: &Theme) -> Vec<String> {
            self.0.clone()
        }
        fn draw(&self, ctx: &mut DrawContext<'_>) {
            let _ = ctx.scale;
        }
    }

    /// A terminal is told what a track notes and what it writes under its
    /// band, but not both where the two are of one thing.
    #[test]
    fn a_caption_its_track_has_a_note_on_is_not_said_twice() {
        use crate::track::variant::{Variant, VariantTrack};
        let calls = (0..900).map(|at| Variant::new(at * 1_000));
        let figure = Figure::new(Region::new("chr1", 0, 900_000).unwrap())
            .push(VariantTrack::new(calls.collect::<Vec<_>>()))
            .push(Noted(vec!["900 cells pool calls".to_string()]));
        let (notes, under) = (figure.notes(), figure.footnotes());
        assert!(notes[0].starts_with("900 variants are"), "{notes:?}");
        assert!(under[0].starts_with("900 variants counted"), "{under:?}");
        assert_eq!(figure.said(), [notes[0].clone(), under[1].clone()]);
    }

    /// What a track writes under its band takes room there, between it and
    /// the next band, broken into lines as wide as the plot and drawn
    /// outside the band's clip; a shade's edges stop above it. A track with
    /// nothing to say takes none.
    #[test]
    fn a_track_writes_its_footnotes_under_its_band() {
        let short = vec!["drawn flat".to_string()];
        let long = vec![["a sentence long enough to run onto a second line"; 6].join(" ")];
        let quiet = Figure::new(region())
            .push(Noted(Vec::new()))
            .push(AxisTrack::new());
        let one = Figure::new(region())
            .push(Noted(short.clone()))
            .push(AxisTrack::new());
        let two = Figure::new(region())
            .push(Noted(long.clone()))
            .push(AxisTrack::new());
        let room = |figure: &Figure| figure.dimensions().1 - quiet.dimensions().1;
        let theme = Theme::default();
        let size = theme.font_size - 1.0;
        assert_eq!(room(&one), crate::track::foot_room(1, size));
        assert!(room(&two) > room(&one), "{} {}", room(&two), room(&one));
        let (layout, plain) = (one.layout(), quiet.layout());
        assert_eq!(layout.track_heights, plain.track_heights);
        assert_eq!(
            layout.track_tops[1] - plain.track_tops[1],
            crate::track::foot_room(1, size)
        );
        assert_eq!(one.footnotes(), short);
        let svg = one.to_svg();
        assert!(svg.contains(">drawn flat</text>"), "{svg}");
        // Every line of the long note fits the plot.
        let (lines, _) = crate::track::foot_lines(&long, two.layout().plot_width, &theme);
        assert!(lines.len() > 1, "{lines:?}");
        for line in &lines {
            assert!(
                text_width(line, size) <= two.layout().plot_width - 8.0,
                "{line}"
            );
        }
        // A shade over both bands stops at the foot of the first.
        let shaded = Figure::new(region())
            .push(Noted(short))
            .push(Noted(Vec::new()))
            .shade(crate::Shade::new(100, 200));
        let layout = shaded.layout();
        let runs = shaded.shade_runs(&layout);
        assert_eq!(runs.len(), 2, "{runs:?}");
        assert_eq!(runs[0].1, layout.track_tops[0] + layout.track_heights[0]);
        assert_eq!(runs[1].0, layout.track_tops[1]);
    }

    #[test]
    fn an_absurd_width_is_raised_to_something_renderable() {
        let figure = Figure::new(region()).width(1.0).push(AxisTrack::new());
        let (width, _) = figure.dimensions();
        assert!(width >= 50.0);
        assert!(figure.layout().plot_width >= 1.0);
        assert!(figure.to_svg().starts_with("<svg"));
    }

    #[test]
    fn the_settings_a_width_is_floored_against_count_before_it_or_after_it() {
        // The smallest width that leaves a plotting area depends on the
        // margins and the label gutter, and `width` used to work it out on the
        // spot, from whatever those two were when it was called. A gutter or a
        // margin written after it never reached the floor, so the same
        // settings written in two orders drew two different figures.
        let draw = |figure: Figure| {
            let figure = figure
                .push(CoverageTrack::new(0, vec![10.0; 1000]).label("depth"))
                .push(AxisTrack::new());
            (figure.dimensions(), figure.to_svg())
        };
        let wide = Margin {
            left: 120.0,
            right: 120.0,
            ..Margin::default()
        };
        let orders = [
            (
                Figure::new(region()).width(200.0).label_width(150.0),
                Figure::new(region()).label_width(150.0).width(200.0),
            ),
            (
                Figure::new(region()).width(200.0).margin(wide),
                Figure::new(region()).margin(wide).width(200.0),
            ),
        ];
        for (width_first, width_last) in orders {
            let (first, last) = (draw(width_first), draw(width_last));
            assert_eq!(first.0, last.0, "the width written first, then last");
            assert_eq!(first.1, last.1);
        }
    }

    #[test]
    fn the_default_width_is_held_to_the_same_floor_as_one_that_was_asked_for() {
        // 900 is a width like any other, and it is set when the figure is
        // made, so before every other setting. A gutter wider than it used to
        // leave the plotting area off the right of the image, unless `width`
        // was called afterwards, even with 900, to have it raised.
        let gutter = |figure: Figure| {
            figure
                .label_width(1_000.0)
                .push(AxisTrack::new().label("position"))
        };
        let unset = gutter(Figure::new(region()));
        let set = gutter(Figure::new(region())).width(900.0);
        assert_eq!(unset.dimensions(), set.dimensions());
        assert_eq!(unset.to_svg(), set.to_svg());
        let (width, _) = unset.dimensions();
        let layout = unset.layout();
        assert!(
            layout.plot_x + layout.plot_width <= width,
            "the plotting area runs from {} to {} on an image {width} wide",
            layout.plot_x,
            layout.plot_x + layout.plot_width
        );
    }

    #[test]
    fn the_floor_grows_with_the_visual_scale_the_margins_and_gutter_grow_with() {
        // The layout multiplies the margins and the gutter by the visual
        // scale, and the floor added them up unmultiplied. At twice the scale
        // a figure held to its floor was 234 pixels wide and started its
        // plotting area at 332, so the track and its name were both drawn
        // off the right of the image.
        let floored = |scale: f64| {
            Figure::new(region())
                .visual_scale(scale)
                .label_width(150.0)
                .width(1.0)
                .push(CoverageTrack::new(0, vec![10.0; 1000]).label("depth"))
        };
        let unscaled = floored(1.0).layout().plot_width;
        for scale in [1.0, 2.0, 3.5] {
            let figure = floored(scale);
            let (width, _) = figure.dimensions();
            let layout = figure.layout();
            assert!(
                layout.plot_x + layout.plot_width + layout.margin_right <= width,
                "at {scale} the plotting area runs from {} to {} on an image {width} wide",
                layout.plot_x,
                layout.plot_x + layout.plot_width
            );
            // The area grows with everything else, rather than being what is
            // left of an image that did not.
            assert!(
                layout.plot_width >= unscaled * scale * 0.99,
                "at {scale} the plotting area is {} wide, against {unscaled} unscaled",
                layout.plot_width
            );
        }
        // Nothing moves at the scale every committed figure is drawn at.
        assert_eq!(floored(1.0).dimensions().0, 234.0);
    }

    #[test]
    fn a_gutter_that_is_not_finite_does_not_make_a_document_zero_pixels_wide() {
        // The gutter is part of the floor a width is held to, so an infinite
        // one made the floor infinite, and that went out as `width="0"`. It
        // did so already when `width` came after it, and with the floor
        // settled at layout it would have in every order.
        for figure in [
            Figure::new(region()).label_width(f64::INFINITY),
            Figure::new(region())
                .label_width(f64::INFINITY)
                .width(900.0),
            Figure::new(region())
                .width(900.0)
                .label_width(f64::INFINITY),
        ] {
            let figure = figure.push(AxisTrack::new().label("position"));
            let (width, _) = figure.dimensions();
            assert_eq!(width, 900.0);
            let layout = figure.layout();
            assert!(
                layout.plot_x + layout.plot_width <= width,
                "the plotting area runs from {} to {} on an image {width} wide",
                layout.plot_x,
                layout.plot_x + layout.plot_width
            );
        }
    }

    #[test]
    fn a_non_finite_width_does_not_leak_into_the_output() {
        let svg = Figure::new(region())
            .width(f64::NAN)
            .push(AxisTrack::new())
            .to_svg();
        assert!(!svg.contains("NaN"));
    }

    #[test]
    fn the_region_label_can_be_turned_off() {
        // What is turned off is the drawn label. The document still calls
        // itself by its locus, since a figure with no accessible name is
        // worse than one with a name nobody can see.
        let svg = Figure::new(region()).show_region_label(false).to_svg();
        assert!(!drawn_text(&svg).contains("chr1:1-1000"));
        assert!(svg.contains("<title id=\"karyon-title\">chr1:1-1000</title>"));
    }

    /// A continuous time is drawn over thousandths of its unit, and the
    /// figure named itself by them: `year:2015251-2015501` over a table from
    /// 2015.25 to 2015.5, under a ruler that read 2015.25 to 2015.5. A ruler
    /// or a track that counts the time to decimals writes the window as it
    /// writes the times, in the title, the description and the locus.
    #[test]
    fn a_window_of_a_continuous_time_is_written_in_its_units() {
        let thousandths = Region::new("year", 2_015_250, 2_015_501).unwrap();
        let named = |figure: Figure| {
            let svg = figure.to_svg();
            let title = svg.split("<title id=\"karyon-title\">").nth(1).unwrap();
            let desc = svg.split("<desc id=\"karyon-desc\">").nth(1).unwrap();
            (
                title[..title.find('<').unwrap()].to_string(),
                desc[..desc.find('<').unwrap()].to_string(),
            )
        };
        let ruler = AxisTrack::new().counting().decimals(3).label("year");
        let (title, desc) = named(Figure::new(thousandths.clone()).push(ruler));
        assert_eq!(title, "year:2015.25-2015.5");
        assert!(desc.contains("over year:2015.25-2015.5,"), "{desc}");
        // A track of the time says so with no ruler at all.
        let skyline = crate::PhylodynamicTrack::new(Vec::new()).time_decimals(3);
        let (title, _) = named(Figure::new(thousandths.clone()).push(skyline));
        assert_eq!(title, "year:2015.25-2015.5");
        // The pill at the top right writes it so too.
        let svg = Figure::new(thousandths.clone())
            .push(AxisTrack::new().counting().decimals(3))
            .to_svg();
        assert!(drawn_text(&svg).contains("year:2015.25-2015.5"), "{svg}");
        // Whole units, and bases, are written as the window writes itself.
        let weeks = Region::new("week", 0, 4).unwrap();
        let (title, _) = named(Figure::new(weeks).push(AxisTrack::new().counting()));
        assert_eq!(title, "week:1-4");
        let (title, _) = named(Figure::new(thousandths).push(AxisTrack::new()));
        assert_eq!(title, "year:2015251-2015501");
    }

    #[test]
    fn a_figure_nothing_is_measured_in_does_not_print_or_speak_its_window() {
        // A phylogeny is not drawn in the window every figure is given, so a
        // locus above it, or in its accessible name, is a claim about where
        // the tree is. The command line had to make one up for a tree, and
        // printed it: "x:1-1".
        let tree = crate::Tree::parse_newick("((A:1,B:1):1,C:2);").unwrap();
        let bare = Figure::new(region())
            .push(crate::TreeTrack::new(tree.clone()))
            .to_svg();
        assert!(!bare.contains("chr1:1-1000"), "{bare}");
        assert!(bare.contains("<title id=\"karyon-title\">A karyon figure</title>"));
        assert!(bare.contains("A karyon figure, with one track: a phylogeny."));

        let titled = Figure::new(region())
            .title("Outbreak")
            .push(crate::TreeTrack::new(tree.clone()).label("phylogeny"))
            .to_svg();
        assert!(!titled.contains("chr1:1-1000"), "{titled}");
        assert!(titled.contains("<title id=\"karyon-title\">Outbreak</title>"));

        let labelled = Figure::new(region())
            .push(crate::TreeTrack::new(tree).label("phylogeny"))
            .to_svg();
        assert!(labelled.contains("<title id=\"karyon-title\">phylogeny</title>"));

        // An ideogram is not on the coordinates either, and it marks the
        // window on its chromosome, so the locus names something on the page.
        let banded = Figure::new(region())
            .push(crate::IdeogramTrack::new(5_000, Vec::new()))
            .to_svg();
        assert!(drawn_text(&banded).contains("chr1:1-1000"), "{banded}");

        // One track on coordinates and the window is back, pill and all.
        let mixed = Figure::new(region())
            .push(crate::TreeTrack::new(
                crate::Tree::parse_newick("(A:1,B:1);").unwrap(),
            ))
            .push(AxisTrack::new())
            .to_svg();
        assert!(drawn_text(&mixed).contains("chr1:1-1000"));
    }

    /// Everything the figure actually draws as text, with the title and the
    /// description left out.
    fn drawn_text(svg: &str) -> String {
        svg.split("<text")
            .skip(1)
            .filter_map(|piece| piece.split_once('>'))
            .filter_map(|(_, rest)| rest.split_once("</text>"))
            .map(|(content, _)| content)
            .collect::<Vec<_>>()
            .join(" ")
    }

    #[test]
    fn a_label_wider_than_the_gutter_is_shortened_rather_than_run_off_the_canvas() {
        // An explicitly narrow gutter keeps long names from silently running
        // off the canvas: they retain their recognisable start and an ellipsis.
        let name = "NC_000962.3 read depth";
        let svg = Figure::new(region())
            .label_width(DEFAULT_LABEL_WIDTH)
            .show_region_label(false)
            .push(CoverageTrack::new(0, vec![10.0; 1000]).label(name))
            .to_svg();

        let drawn = drawn_text(&svg);
        assert!(!drawn.contains(name), "the whole name was drawn: {drawn}");
        let shown = drawn
            .split_whitespace()
            .find(|word| word.ends_with('\u{2026}'))
            .unwrap_or_else(|| panic!("no shortened name in {drawn}"));
        assert!(
            name.starts_with(shown.trim_end_matches('\u{2026}')),
            "{shown}"
        );
        assert!(shown.len() > "NC_0".len(), "kept too little of it: {shown}");
        // Right aligned at x = 90, so the ink starts inside the left margin,
        // measured as it is set: semibold, and spaced.
        assert!(90.0 - label_width(shown, Theme::light().label_font_size) >= 16.0);
    }

    #[test]
    fn a_label_that_fits_the_gutter_is_left_exactly_as_it_was() {
        let name = "enrich / deplete";
        let svg = Figure::new(region())
            .label_width(130.0)
            .show_region_label(false)
            .push(CoverageTrack::new(0, vec![10.0; 1000]).label(name))
            .to_svg();
        assert!(drawn_text(&svg).contains(name), "{svg}");
    }

    #[test]
    fn a_gutter_with_no_room_draws_no_label_rather_than_one_off_the_canvas() {
        // With the gutter turned off the label has no drawable room.
        let svg = Figure::new(region())
            .label_width(0.0)
            .show_region_label(false)
            .push(CoverageTrack::new(0, vec![10.0; 1000]).label("dp"))
            .to_svg();
        assert!(!drawn_text(&svg).contains("dp"), "{svg}");
    }

    #[test]
    fn a_track_that_asked_for_no_axis_is_clipped_to_its_band_alone() {
        // The feature track asks for no axis, and a gene overhanging the left
        // of the window has to stop at the plot origin rather than inside the
        // quantitative track's y-axis strip.
        let figure = Figure::new(Region::new("chr1", 1000, 2000).unwrap())
            .show_region_label(false)
            .push(CoverageTrack::new(1000, vec![40.0; 1000]))
            .push(FeatureTrack::new(vec![Feature::new(0, 1500)]));
        let layout = figure.layout();
        assert!(layout.axis_width > 0.0, "{}", layout.axis_width);
        assert_eq!(layout.plot_x, 16.0 + layout.axis_width);

        let svg = figure.to_svg();
        let clips: Vec<f64> = svg
            .match_indices("<clipPath")
            .map(|(at, _)| {
                let rest = &svg[at..];
                let x = rest.find(r#"x=""#).unwrap() + 3;
                rest[x..].split('"').next().unwrap().parse().unwrap()
            })
            .collect();
        // The document writes three decimals, so that is as close as the
        // comparison can be.
        assert_eq!(clips.len(), 2);
        assert!(
            (clips[0] - 16.0).abs() < 1e-3,
            "the strip this track asked for: {clips:?}"
        );
        assert!(
            (clips[1] - layout.plot_x).abs() < 1e-3,
            "and no strip at all for the track that asked for none: {clips:?}"
        );
    }

    #[test]
    fn a_label_still_lines_up_with_its_neighbours_when_the_strips_differ() {
        // The strips are now the track's own, but the names are not: they hang
        // off the widest strip in the figure so that a track with an axis and
        // one without still read down a single edge.
        let svg = Figure::new(region())
            .show_region_label(false)
            .push(CoverageTrack::new(0, vec![10.0; 1000]).label("depth"))
            .push(AxisTrack::new().label("position"))
            .to_svg();
        let anchors: Vec<&str> = svg
            .match_indices(r#"<text x=""#)
            .map(|(at, prefix)| {
                let rest = &svg[at + prefix.len()..];
                &rest[..rest.find('"').unwrap()]
            })
            .collect();
        assert!(anchors.windows(2).any(|pair| pair[0] == pair[1]), "{svg}");
    }

    #[test]
    fn a_non_finite_margin_is_taken_as_no_margin_rather_than_no_document() {
        // Margin is added into the total height, and a total height that is
        // not a number is written out as a document zero pixels tall.
        let figure = Figure::new(region())
            .margin(Margin {
                top: f64::NAN,
                right: 16.0,
                bottom: -4.0,
                left: 12.0,
            })
            .push(AxisTrack::new());
        assert_eq!(figure.margin.top, 0.0);
        assert_eq!(figure.margin.bottom, 0.0);
        let (_, height) = figure.dimensions();
        assert!(height.is_finite() && height > 0.0, "{height}");
        assert!(!figure.to_svg().contains(r#"height="0""#));
    }

    #[test]
    fn a_non_finite_track_height_is_floored_rather_than_flattening_the_document() {
        let broken = Figure::new(region())
            .show_region_label(false)
            .push(AxisTrack::new().height(f64::INFINITY));
        let (_, height) = broken.dimensions();
        assert_eq!(height, 29.0, "14 of margin, one pixel of band, 14 more");
        let svg = broken.to_svg();
        assert!(!svg.contains(r#"height="0""#), "{svg}");
        assert!(!svg.contains("inf"), "{svg}");
    }

    #[test]
    fn no_rule_runs_between_one_track_and_the_next() {
        // The gap separates the bands. A line across the whole width between
        // them was the one line in the figure that measured nothing.
        let theme = Theme::light();
        let two = Figure::new(region())
            .show_region_label(false)
            .push(FeatureTrack::new(vec![Feature::new(0, 10)]).label("genes"))
            .push(FeatureTrack::new(vec![Feature::new(0, 10)]).label("more"))
            .to_svg();
        let full_width = format!(r#"<line x1="{}" "#, crate::svg::num(Margin::default().left));
        assert!(!two.contains(&full_width), "{two}");
        assert!(!two.contains(&theme.rule), "{two}");
    }

    #[test]
    fn a_track_is_named_semibold_in_the_quiet_ink_and_keeps_its_case() {
        // The weight sets a name apart from the tick labels beside it, so the
        // ink can step back; and a name is never re-cased, since `katG` and
        // `KATG` are different genes.
        let theme = Theme::light();
        let svg = Figure::new(region())
            .push(FeatureTrack::new(vec![Feature::new(0, 10)]).label("katG"))
            .to_svg();
        let named = format!(
            r#"fill="{}" font-size="{}" text-anchor="end" font-weight="600" letter-spacing="0.03em">katG<"#,
            theme.muted,
            crate::svg::num(theme.label_font_size)
        );
        assert!(svg.contains(&named), "{svg}");
    }

    /// A track that says what its axis measures has it written under its
    /// name, the two lines centred on the band together, and a title alone
    /// still has a gutter to go in.
    #[test]
    fn an_axis_title_goes_under_the_track_s_name() {
        struct Titled(Option<&'static str>);
        impl Track for Titled {
            fn height(&self, _scale: &Scale) -> f64 {
                60.0
            }
            fn label(&self) -> Option<&str> {
                self.0
            }
            fn axis_title(&self) -> Option<&str> {
                Some("-log10 p")
            }
            fn draw(&self, _ctx: &mut DrawContext<'_>) {}
        }
        let y_of = |svg: &str, text: &str| -> f64 {
            let at = svg.find(&format!(">{text}<")).expect("the text");
            let tag = &svg[svg[..at].rfind("<text").unwrap()..at];
            let y = &tag[tag.find(" y=\"").unwrap() + 4..];
            y[..y.find('"').unwrap()].parse().unwrap()
        };
        let both = Figure::new(region()).push(Titled(Some("scan"))).to_svg();
        let (name, title) = (y_of(&both, "scan"), y_of(&both, "-log10 p"));
        assert!(
            title > name,
            "the title at {title} is not under the name at {name}"
        );
        // Alone, the title takes the name's place, and the gutter is kept for it.
        let alone = Figure::new(region()).push(Titled(None));
        assert!(alone.layout().plot_x > Margin::default().left);
        assert!(alone.to_svg().contains(">-log10 p<"));
        // A title wider than any name widens the gutter to fit it.
        struct Wide;
        impl Track for Wide {
            fn height(&self, _scale: &Scale) -> f64 {
                40.0
            }
            fn label(&self) -> Option<&str> {
                Some("a")
            }
            fn axis_title(&self) -> Option<&str> {
                Some("a title a good deal wider than the name")
            }
            fn draw(&self, _ctx: &mut DrawContext<'_>) {}
        }
        let wide = Figure::new(region()).push(Wide);
        let named = Figure::new(region()).push(Titled(Some("a")));
        assert!(wide.layout().plot_x > named.layout().plot_x);
    }

    /// The keys are the ones the tracks need at the zoom the figure draws at,
    /// which only the figure knows once it has laid out its gutter.
    #[test]
    fn a_figure_asks_its_tracks_for_the_keys_its_zoom_needs() {
        use crate::track::SequenceTrack;
        let bases = b"ACGT".repeat(1_000);
        let blocks = Figure::new(Region::new("chr1", 0, 400).unwrap())
            .push(SequenceTrack::new(0, bases.clone()).label("reference"));
        assert_eq!(blocks.key().len(), 4);
        let letters = Figure::new(Region::new("chr1", 0, 40).unwrap())
            .push(SequenceTrack::new(0, bases).label("reference"));
        assert!(letters.key().is_empty());
    }

    /// The description counted every track and named only the labelled
    /// ones, so four tracks were three names long; each is named now, by its
    /// label or by what it is.
    #[test]
    fn the_description_names_every_track_it_counts() {
        use crate::track::legend::{Legend, LegendTrack};
        use crate::track::CoverageTrack;
        let svg = Figure::new(region())
            .push(CoverageTrack::new(0, vec![1.0; 1000]).label("depth"))
            .push(AxisTrack::new())
            .push(LegendTrack::new(Legend::new().key("A", "#111111")))
            .to_svg();
        assert!(
            svg.contains(
                "with 3 tracks, drawn top to bottom: depth, a ruler and a key to the colours."
            ),
            "{svg}"
        );
        // A track that says nothing of itself is still counted and named.
        struct Quiet;
        impl Track for Quiet {
            fn height(&self, _scale: &Scale) -> f64 {
                10.0
            }
            fn draw(&self, _ctx: &mut DrawContext<'_>) {}
        }
        let svg = Figure::new(region()).push(Quiet).push(Quiet).to_svg();
        assert!(
            svg.contains("with 2 tracks, drawn top to bottom: a track and a track."),
            "{svg}"
        );
    }

    #[test]
    fn the_locus_sits_in_a_pill_in_the_monospaced_stack() {
        let theme = Theme::light();
        let svg = Figure::new(region()).title("a locus").to_svg();
        let locus = format!(r#"font-family="{}">chr1:1-1000</text>"#, theme.mono_family);
        assert!(svg.contains(&locus), "{svg}");
        let pill = mix(&theme.foreground, theme.surface(), 0.9);
        assert!(svg.contains(&format!(r#"fill="{pill}""#)), "{svg}");
    }

    /// A pill with no room between the margins is left out, and the title
    /// has the line to itself. A figure held to its floor drew the pill of a
    /// long locus from x = -43, off the left edge of the image, and dropped
    /// the title, which the pill left no room for.
    #[test]
    fn a_locus_with_no_room_for_its_pill_is_left_out() {
        let theme = Theme::light();
        let long = Region::parse("NC_000962.3:759456-763676").unwrap();
        let locus = format!(
            r#"font-family="{}">NC_000962.3:759456-763676</text>"#,
            theme.mono_family
        );
        let at = |width: f64| {
            Figure::new(long.clone())
                .width(width)
                .title("rpoB")
                .push(AxisTrack::new())
                .to_svg()
        };
        for width in [100.0, 200.0] {
            let svg = at(width);
            assert!(!svg.contains(&locus), "{width}: {svg}");
            assert!(svg.contains(">rpoB</text>"), "{width}: {svg}");
            // Nothing rounded, the pill or a key's swatch, starts left of
            // the image.
            for piece in svg.split("<rect x=\"").skip(1) {
                let x: f64 = piece[..piece.find('"').unwrap()].parse().unwrap();
                assert!(x >= 0.0, "{width}: a rect at x = {x}");
            }
        }
        let svg = at(300.0);
        assert!(svg.contains(&locus), "{svg}");
        assert!(svg.contains(">rpoB</text>"), "{svg}");
    }

    #[test]
    fn the_title_is_drawn_when_given() {
        let svg = Figure::new(region()).title("H37Rv rpoB").to_svg();
        assert!(svg.contains("H37Rv rpoB"));
        assert!(svg.contains("font-weight=\"bold\""));
    }

    #[test]
    fn the_dark_theme_paints_a_dark_page() {
        let svg = Figure::new(region()).theme(Theme::dark()).to_svg();
        assert!(svg.contains(&Theme::dark().background));
    }

    #[test]
    fn automatic_label_width_tracks_content_and_has_a_cap() {
        let short = Figure::new(region()).push(AxisTrack::new().label("pos"));
        let medium = Figure::new(region()).push(AxisTrack::new().label("chromosome position"));
        let huge = Figure::new(region()).push(AxisTrack::new().label("x".repeat(200)));

        assert!(medium.layout().plot_x > short.layout().plot_x);
        assert_eq!(
            huge.layout().plot_x,
            Margin::default().left + MAX_AUTO_LABEL_WIDTH
        );
    }

    #[test]
    fn visual_scale_moves_type_and_spacing_together() {
        let normal = Figure::new(region())
            .title("Scaled")
            .push(AxisTrack::new().label("position"));
        let scaled = Figure::new(region())
            .title("Scaled")
            .visual_scale(1.5)
            .push(AxisTrack::new().label("position"));

        assert!(scaled.layout().plot_x > normal.layout().plot_x);
        assert!(scaled.dimensions().1 > normal.dimensions().1);
        assert!(
            scaled.to_svg().contains(r#"font-size="25.5""#),
            "a 17 px title at 1.5"
        );
    }

    #[test]
    fn a_figure_offers_its_region_only_where_something_is_measured_against_it() {
        use crate::rings::Drawing;
        use crate::track::TreeTrack;
        use crate::tree::Tree;

        let depth = Figure::new(region()).push(CoverageTrack::new(0, vec![5.0; 1_000]));
        assert_eq!(Drawing::region(&depth), Some(&region()));

        // A window a phylogeny is handed because every figure is handed one is
        // not a window a viewer can move along, whatever it says.
        let tree = Tree::parse_newick("((a:1,b:1):1,c:2);").unwrap();
        let alone = Figure::new(Region::parse("tree:1-1").unwrap()).push(TreeTrack::new(tree));
        assert_eq!(Drawing::region(&alone), None);

        // And an empty figure is a window with nothing in it yet, which is
        // still a window.
        assert_eq!(Drawing::region(&Figure::new(region())), Some(&region()));
    }

    /// Two depths of one region: one reaching 97, one 48.
    fn depths() -> (CoverageTrack, CoverageTrack) {
        let deep: Vec<f64> = (0..1_000).map(|i| 60.0 + (i % 38) as f64).collect();
        let shallow: Vec<f64> = (0..1_000).map(|i| 30.0 + (i % 19) as f64).collect();
        (
            CoverageTrack::new(0, deep).label("deep"),
            CoverageTrack::new(0, shallow).label("shallow"),
        )
    }

    fn depth_region() -> Region {
        Region::new("chr1", 0, 1_000).unwrap()
    }

    #[test]
    fn tracks_measuring_one_thing_share_one_scale_when_asked() {
        let (deep, shallow) = depths();
        let shared = Figure::new(depth_region())
            .push(deep.clone())
            .push(shallow.clone())
            .same_scale()
            .to_svg();
        // Both read off the ceiling the deeper one rounds to, as if each had
        // been pinned there by hand.
        let pinned = Figure::new(depth_region())
            .push(deep.clone().max(100.0))
            .push(shallow.clone().max(100.0))
            .to_svg();
        assert_eq!(shared, pinned);
        // And not otherwise: each to its own.
        let own = Figure::new(depth_region())
            .push(deep)
            .push(shallow)
            .to_svg();
        assert_ne!(own, shared);
    }

    #[test]
    fn a_pinned_track_keeps_its_pin_and_another_measure_its_own_scale() {
        let (deep, shallow) = depths();
        let figure = |same: bool, deep: CoverageTrack, shallow: CoverageTrack| {
            let figure = Figure::new(depth_region()).push(deep).push(shallow);
            if same { figure.same_scale() } else { figure }.to_svg()
        };
        // A pin is a decision about one track, and the other has nothing
        // left to share with.
        assert_eq!(
            figure(true, deep.clone().max(200.0), shallow.clone()),
            figure(false, deep.clone().max(200.0), shallow.clone())
        );
        // A log scale and a linear one are not one scale.
        assert_eq!(
            figure(true, deep.clone().log_scale(true), shallow.clone()),
            figure(false, deep.clone().log_scale(true), shallow.clone())
        );
        // Nor are a depth and a rate.
        assert_eq!(
            figure(true, deep.clone().axis_title("cM/Mb"), shallow.clone()),
            figure(false, deep.axis_title("cM/Mb"), shallow)
        );
    }

    #[test]
    fn the_panels_of_a_sheet_share_a_scale_through_their_extents() {
        let (deep, shallow) = depths();
        let left = Figure::new(depth_region()).push(deep);
        let right = Figure::new(depth_region()).push(shallow.clone());
        let joined = Extent::join(left.extents().into_iter().chain(right.extents()));
        assert_eq!(joined.len(), 1, "{joined:?}");
        assert_eq!((joined[0].low, joined[0].high), (0.0, 97.0));
        assert_eq!(
            right.share_extents(joined).to_svg(),
            Figure::new(depth_region())
                .push(shallow.max(100.0))
                .to_svg()
        );
    }

    #[test]
    fn a_shared_scale_makes_room_for_labels_wider_than_a_track_own() {
        let theme = Theme::light();
        let small = CoverageTrack::new(0, vec![9.0; 100]);
        assert!(small.y_axis_width_over(&theme, 0.0, 12_000.0) > small.y_axis_width(&theme));
        // And the figure gives it that room: the strip a track's ticks are
        // written in, inside its clip, is as wide over the small depth as
        // over the large one, so `10k` is not cut off on the left.
        let big = CoverageTrack::new(0, vec![12_000.0; 100]);
        let svg = Figure::new(Region::new("chr1", 0, 100).unwrap())
            .push(small)
            .push(big)
            .same_scale()
            .to_svg();
        assert_eq!(svg.matches(">10k</text>").count(), 2, "{svg}");
        // The left edge of each track's clip, in the order they are drawn.
        let clips: Vec<f64> = svg
            .split("<clipPath id=\"")
            .skip(1)
            .filter_map(|rest| rest.split("x=\"").nth(1)?.split('"').next()?.parse().ok())
            .collect();
        assert_eq!(clips.len(), 2, "{svg}");
        assert_eq!(clips[0], clips[1], "{svg}");
    }

    /// A number out of an attribute of the element at the start of `tag`.
    fn attribute(tag: &str, name: &str) -> f64 {
        let key = format!(" {name}=\"");
        let at = tag
            .find(&key)
            .unwrap_or_else(|| panic!("no {name} in {tag}"))
            + key.len();
        tag[at..].split('"').next().unwrap().parse().unwrap()
    }

    /// Every rectangle of the wash titled `said`, as x, y, width and height,
    /// and where in the document the group of them starts.
    fn washes(svg: &str, said: &str) -> (usize, Vec<(f64, f64, f64, f64)>) {
        let title = format!("<g><title>{said}</title>");
        let at = svg
            .find(&title)
            .unwrap_or_else(|| panic!("no wash titled {said} in {svg}"));
        let group = &svg[at + title.len()..];
        let group = &group[..group.find("</g>").unwrap()];
        let rects = group
            .split("<rect")
            .skip(1)
            .map(|rect| {
                assert!(rect.contains(r#"fill-opacity="0.08""#), "{rect}");
                (
                    attribute(rect, "x"),
                    attribute(rect, "y"),
                    attribute(rect, "width"),
                    attribute(rect, "height"),
                )
            })
            .collect();
        (at, rects)
    }

    /// The dashed edges drawn over the tracks, as x, top and bottom.
    fn edges(svg: &str) -> Vec<(f64, f64, f64)> {
        let Some(at) = svg.find(r#"<g pointer-events="none"><line"#) else {
            return Vec::new();
        };
        let group = &svg[at..];
        let group = &group[..group.find("</g>").unwrap()];
        group
            .split("<line")
            .skip(1)
            .map(|line| {
                assert!(line.contains("stroke-dasharray"), "{line}");
                (
                    attribute(line, "x1"),
                    attribute(line, "y1"),
                    attribute(line, "y2"),
                )
            })
            .collect()
    }

    fn shaded_region() -> Region {
        Region::new("chr1", 0, 10_000).unwrap()
    }

    /// A depth, a gene and a ruler over ten kilobases.
    fn stack() -> Figure {
        Figure::new(shaded_region())
            .push(CoverageTrack::new(0, vec![30.0; 10_000]).label("depth"))
            .push(FeatureTrack::new(vec![
                Feature::new(2_000, 6_000).name("geneA")
            ]))
            .push(AxisTrack::new())
    }

    fn tree() -> crate::TreeTrack {
        crate::TreeTrack::new(crate::Tree::parse_newick("((a:1,b:1):1,c:2);").unwrap())
    }

    /// Nothing is drawn for a shade the window does not reach, not even an
    /// empty group: one took an id, and every clip after it in the document
    /// moved, in every figure that shaded nothing.
    #[test]
    fn a_shade_outside_the_window_draws_exactly_what_no_shade_draws() {
        let plain = stack();
        let away = stack()
            .shade(Shade::new(20_000, 30_000).name("elsewhere"))
            .shade(Shade::new(10_000, 10_500));
        assert_eq!(plain.to_svg(), away.to_svg());
        assert_eq!(plain.dimensions(), away.dimensions());
        // Nor for one ending where the window starts: half-open, its last
        // base is the one before the first drawn, and counted in view it drew
        // an edge and a name row over a stretch with no base on the page.
        let later = |figure: Figure| {
            figure
                .push(CoverageTrack::new(1_000, vec![30.0; 1_000]).label("depth"))
                .push(AxisTrack::new())
        };
        let window = Region::new("chr1", 1_000, 2_000).unwrap();
        let plain = later(Figure::new(window.clone()));
        let before = later(Figure::new(window)).shade(Shade::new(0, 1_000).name("before"));
        assert_eq!(plain.to_svg(), before.to_svg());
        assert_eq!(plain.dimensions(), before.dimensions());
        // And nothing for a shade in view of a figure no band of which
        // shows it.
        let trees = Figure::new(shaded_region())
            .push(tree())
            .shade(Shade::new(1_000, 2_000).name("deletion"));
        assert_eq!(
            trees.to_svg(),
            Figure::new(shaded_region()).push(tree()).to_svg()
        );
    }

    #[test]
    fn a_shade_is_drawn_behind_every_band_on_the_coordinates() {
        let figure = stack().shade(Shade::new(1_000, 2_000));
        let layout = figure.layout();
        let svg = figure.to_svg();
        let (at, rects) = washes(&svg, "1,001 to 2,000");
        // Behind: written before the first track's clip.
        assert!(at < svg.find("<g clip-path=").unwrap(), "{svg}");
        assert_eq!(rects.len(), 1, "one column down the whole run: {rects:?}");
        let (x, y, width, height) = rects[0];
        let first = layout.track_tops[0];
        let last = layout.track_tops[2] + layout.track_heights[2];
        assert!((y - first).abs() < 1e-3, "{y} against {first}");
        assert!(
            (y + height - last).abs() < 1e-3,
            "{} against {last}",
            y + height
        );
        assert!((x - layout.scale.x(1_000)).abs() < 1e-3, "{x}");
        assert!((x + width - layout.scale.x(2_000)).abs() < 1e-3, "{width}");
        // An edge each side, over the tracks, after the last of them.
        assert_eq!(edges(&svg).len(), 2, "{svg}");
        assert!(svg.rfind("<g clip-path=").unwrap() < svg.find("pointer-events").unwrap());
    }

    #[test]
    fn a_shade_breaks_at_a_track_that_is_not_on_the_coordinates() {
        let figure = Figure::new(shaded_region())
            .push(CoverageTrack::new(0, vec![30.0; 10_000]))
            .push(tree())
            .push(CoverageTrack::new(0, vec![30.0; 10_000]))
            .shade(Shade::new(1_000, 2_000));
        let layout = figure.layout();
        let (_, rects) = washes(&figure.to_svg(), "1,001 to 2,000");
        assert_eq!(rects.len(), 2, "{rects:?}");
        let (top, bottom) = (
            layout.track_tops[1],
            layout.track_tops[1] + layout.track_heights[1],
        );
        for (_, y, _, height) in &rects {
            assert!(
                y + height <= top + 1e-3 || *y >= bottom - 1e-3,
                "a wash from {y} to {} crosses the tree from {top} to {bottom}",
                y + height
            );
        }
    }

    #[test]
    fn a_shade_never_reaches_into_the_gutter_or_an_axis() {
        // A labelled depth with a value axis, and a stretch that starts
        // before the window and ends after it.
        let figure = Figure::new(Region::new("chr1", 1_000, 2_000).unwrap())
            .push(CoverageTrack::new(1_000, vec![40.0; 1_000]).label("depth"))
            .shade(Shade::new(0, 5_000));
        let layout = figure.layout();
        assert!(layout.axis_width > 0.0);
        let svg = figure.to_svg();
        let (_, rects) = washes(&svg, "1 to 5,000");
        let (x, _, width, _) = rects[0];
        assert!(
            (x - layout.plot_x).abs() < 1e-3,
            "{x} against {}",
            layout.plot_x
        );
        assert!((x + width - (layout.plot_x + layout.plot_width)).abs() < 1e-3);
        // Both ends are outside the window, so neither has an edge.
        assert!(edges(&svg).is_empty(), "{svg}");
        // A base at the window's first, widened to be seen, is widened into
        // the plotting area and not over the axis beside it.
        let first = Figure::new(Region::new("chr1", 1_000, 2_000).unwrap())
            .width(300.0)
            .push(CoverageTrack::new(1_000, vec![40.0; 1_000]).label("depth"))
            .shade(Shade::new(1_000, 1_001));
        let layout = first.layout();
        assert!(
            layout.scale.px_per_bp() < 2.0,
            "{}",
            layout.scale.px_per_bp()
        );
        let (_, rects) = washes(&first.to_svg(), "1,001 to 1,001");
        assert!(
            rects[0].0 >= layout.plot_x - 1e-3,
            "{} against {}",
            rects[0].0,
            layout.plot_x
        );
    }

    #[test]
    fn a_named_shade_in_view_adds_one_row_and_an_unnamed_one_adds_none() {
        let (_, plain) = stack().dimensions();
        let (_, named) = stack()
            .shade(Shade::new(1_000, 2_000).name("deletion"))
            .dimensions();
        assert_eq!(named - plain, 19.5, "a line of type and eight pixels");
        let (_, unnamed) = stack().shade(Shade::new(1_000, 2_000)).dimensions();
        assert_eq!(unnamed, plain);
        let (_, away) = stack()
            .shade(Shade::new(20_000, 21_000).name("deletion"))
            .dimensions();
        assert_eq!(away, plain);
        // Two named shades share the one row.
        let (_, two) = stack()
            .shade(Shade::new(1_000, 2_000).name("one"))
            .shade(Shade::new(5_000, 6_000).name("two"))
            .dimensions();
        assert_eq!(two, named);
    }

    #[test]
    fn the_name_row_sits_above_the_first_band_on_the_coordinates() {
        let figure = Figure::new(shaded_region())
            .push(tree())
            .push(CoverageTrack::new(0, vec![30.0; 10_000]))
            .shade(Shade::new(1_000, 2_000).name("deletion"));
        let layout = figure.layout();
        let svg = figure.to_svg();
        let at = svg.find(">deletion</text>").expect("the name is written");
        let tag = &svg[svg[..at].rfind("<text").unwrap()..at];
        let y = attribute(tag, "y");
        let tree_bottom = layout.track_tops[0] + layout.track_heights[0];
        let depth_top = layout.track_tops[1];
        assert!(
            y > tree_bottom && y < depth_top,
            "the name at {y}, the tree ending at {tree_bottom}, the depth starting at {depth_top}"
        );
        // The tree stays where it was, and the depth moves down by the row.
        let plain = Figure::new(shaded_region())
            .push(tree())
            .push(CoverageTrack::new(0, vec![30.0; 10_000]))
            .layout();
        assert_eq!(layout.track_tops[0], plain.track_tops[0]);
        assert_eq!(layout.track_tops[1] - plain.track_tops[1], layout.name_row);
        // The wash goes up over the row and the edges start under it.
        let (_, rects) = washes(&svg, "deletion, 1,001 to 2,000");
        assert!((rects[0].1 - (depth_top - layout.name_row)).abs() < 1e-3);
        let drawn = edges(&svg);
        assert_eq!(drawn.len(), 2);
        for (_, top, _) in drawn {
            assert!((top - depth_top).abs() < 1e-3, "an edge from {top}");
        }
    }

    #[test]
    fn a_shade_narrower_than_two_pixels_is_two_pixels_with_one_edge() {
        let svg = stack()
            .width(900.0)
            .shade(Shade::new(5_000, 5_001))
            .to_svg();
        let (_, rects) = washes(&svg, "5,001 to 5,001");
        assert!((rects[0].2 - 2.0).abs() < 1e-3, "{rects:?}");
        let drawn = edges(&svg);
        assert_eq!(drawn.len(), 1, "{drawn:?}");
        let middle = rects[0].0 + 1.0;
        assert!(
            (drawn[0].0 - middle).abs() < 1e-3,
            "{drawn:?} against {middle}"
        );
    }

    /// The edges of a shade come down to a ruler's ticks and stop there,
    /// short of its numbers: an edge through `761.0 kb` hid half of the `kb`.
    #[test]
    fn an_edge_reaches_a_ruler_s_ticks_and_leaves_its_numbers_whole() {
        // One base at the tick for 2,000, so the single edge runs down the
        // middle of its number.
        let figure = stack().width(900.0).shade(Shade::new(1_999, 2_000));
        let layout = figure.layout();
        let svg = figure.to_svg();
        let (top, bottom) = (
            layout.track_tops[2],
            layout.track_tops[2] + layout.track_heights[2],
        );
        let theme = Theme::light();
        // Each number on the ruler, as left, right, top and bottom.
        let numbers: Vec<(f64, f64, f64, f64)> = svg
            .split("<text")
            .skip(1)
            .filter(|text| text.contains(&theme.mono_family))
            .filter_map(|text| {
                let y = attribute(text, "y");
                if y < top || y > bottom {
                    return None;
                }
                let said = text.split('>').nth(1)?.split('<').next()?;
                let width = crate::svg::mono_width(said, theme.font_size);
                let x = attribute(text, "x");
                let left = if text.contains(r#"text-anchor="end""#) {
                    x - width
                } else if text.contains(r#"text-anchor="middle""#) {
                    x - width / 2.0
                } else {
                    x
                };
                Some((
                    left,
                    left + width,
                    y - theme.font_size,
                    y + 0.3 * theme.font_size,
                ))
            })
            .collect();
        assert!(!numbers.is_empty(), "{svg}");
        let drawn = edges(&svg);
        assert!(
            drawn.iter().any(|(_, _, to)| *to > top),
            "the edge stops short of the ruler: {drawn:?} against {top}"
        );
        for (x, from, to) in &drawn {
            for (left, right, above, below) in &numbers {
                assert!(
                    x < left || x > right || to <= above || from >= below,
                    "an edge at {x} from {from} to {to} crosses a number \
                     from {left} to {right}, {above} to {below}"
                );
            }
        }
    }

    /// Every value of one attribute of every `tag` element in `svg`.
    fn attributes<'a>(svg: &'a str, tag: &str, name: &str) -> Vec<&'a str> {
        let key = format!(" {name}=\"");
        svg.split(&format!("<{tag}"))
            .skip(1)
            .filter_map(|element| {
                let element = &element[..element.find('>').unwrap_or(element.len())];
                let at = element.find(&key)? + key.len();
                element[at..].split('"').next()
            })
            .collect()
    }

    /// A shade of its own colour takes it on the wash and on both edges, and
    /// one of none takes the foreground ink for the wash and the muted ink
    /// for the edges.
    #[test]
    fn a_shade_s_colour_is_its_wash_and_its_edges() {
        let theme = Theme::light();
        for (shade, wash, edge) in [
            (
                Shade::new(1_000, 2_000).color("#d55e00"),
                "#d55e00",
                "#d55e00",
            ),
            (
                Shade::new(1_000, 2_000),
                theme.foreground.as_str(),
                theme.muted.as_str(),
            ),
        ] {
            let svg = stack().theme(theme.clone()).shade(shade).to_svg();
            let title = "<g><title>1,001 to 2,000</title>";
            let group = &svg[svg.find(title).unwrap() + title.len()..];
            let group = &group[..group.find("</g>").unwrap()];
            assert_eq!(attributes(group, "rect", "fill"), [wash], "{group}");
            let inert = &svg[svg.find(r#"<g pointer-events="none"><line"#).unwrap()..];
            let inert = &inert[..inert.find("</g>").unwrap()];
            assert_eq!(attributes(inert, "line", "stroke"), [edge, edge], "{inert}");
        }
    }

    #[test]
    fn the_edges_are_inert_and_the_wash_answers_hover() {
        let svg = stack()
            .shade(Shade::new(1_000, 2_000).name("deletion"))
            .to_svg();
        assert!(svg.contains("<g><title>deletion, 1,001 to 2,000</title><rect"));
        let inert = svg
            .find(r#"<g pointer-events="none"><line"#)
            .expect("inert edges");
        let group = &svg[inert..];
        let group = &group[..group.find("</g>").unwrap()];
        assert!(!group.contains("<title>"), "{group}");
        assert_eq!(group.matches("<line").count(), 2);
    }

    #[test]
    fn two_names_that_would_collide_are_cut_to_the_room_between_them() {
        // Starting 85 bases apart, under seven pixels at 900 wide over ten
        // kilobases, which is no room for the first name.
        let svg = stack()
            .shade(Shade::new(1_000, 1_040).name("first stretch"))
            .shade(Shade::new(1_085, 1_100).name("second stretch"))
            .to_svg();
        let written = drawn_text(&svg);
        assert!(!written.contains("first"), "{written}");
        assert!(written.contains("second stretch"), "{written}");
        // Both are still said where a reader can find them.
        assert!(svg.contains("<title>first stretch, 1,001 to 1,040</title>"));
        assert!(svg.contains("<title>second stretch, 1,086 to 1,100</title>"));
    }

    #[test]
    fn the_alt_text_names_the_shaded_stretches() {
        let svg = stack()
            .shade(Shade::new(1_000, 2_000).name("deletion"))
            .shade(Shade::new(5_000, 6_000))
            .shade(Shade::new(50_000, 60_000).name("not in view"))
            .to_svg();
        assert!(
            svg.contains(" Shaded: deletion, 1,001 to 2,000; 5,001 to 6,000.</desc>"),
            "{svg}"
        );
        // A description of one's own is kept as it was written.
        let own = stack()
            .description("Depth falls across the deletion.")
            .shade(Shade::new(1_000, 2_000).name("deletion"))
            .to_svg();
        assert!(
            own.contains(">Depth falls across the deletion.</desc>"),
            "{own}"
        );
    }
}
