//! Annotated intervals from a BED or GFF file.
//!
//! A [`Feature`] is a span with an optional name, strand and colour: a gene, an
//! exon, a repeat, a primer. Coordinates are BED's, 0-based and half-open, so a
//! BED record goes in as it stands while a GFF or GenBank one has to be
//! converted first. The track's work is then to get a lot of them onto a few
//! rows without any two of them touching.
//!
//! # A gene with introns is not a bar
//!
//! A feature can carry its exons and the stretches that code, as a BED12 row
//! writes them in its blocks and its thick span, and is then drawn the way a
//! genome browser draws a gene model: each exon a box, a line with arrows along
//! it through the introns, and the untranslated ends of the exons at half the
//! height of the coding part. A gene of a hundred kilobases whose exons cover
//! three was a solid bar from end to end, which says the opposite of what the
//! annotation says about nearly all of it.
//!
//! Only what can be seen is drawn that way. An intron narrower than a pixel is
//! no gap at all on the page, so exons closer than that are joined, and a gene
//! too small on screen to show a gap is drawn as one piece, the way it always
//! was. A feature that is one piece and codes from end to end is exactly the
//! arrow it was before any of this, which is every gene of a bacterial genome.
//!
//! # Rows follow the zoom, not the data
//!
//! Packing is first fit, leftmost first, and it is done in pixels rather than
//! in bases, so the same features take one row in a wide view and four in a
//! narrow one. A name too long to sit inside its feature is drawn to the right
//! of it on the same row, or to its left when the feature runs off the right
//! edge, which is why the room a name needs is reserved during the packing and
//! not after it. Inside means inside the part of the feature on the page, so a
//! window opened in the middle of a gene still names it.
//!
//! Only the features in view are packed, which is also what sets the height, so
//! a cluster off the left edge cannot push the one gene on screen down a row.
//!
//! # Too many to name
//!
//! A name takes some forty pixels and a gene of a whole genome a fifth of one,
//! so packing four thousand of them by name drew a column of names 370 rows
//! deep, taller than any page and of no use on one. Past
//! [`FeatureTrack::max_rows`] rows, and where most of what is in view is too
//! narrow to be told apart anyway, the track folds: a row for each strand, each
//! stretch of it as dark as the share of it that features cover, and the few
//! wide enough to be seen still drawn, and named where the name fits inside
//! them. The figure says so in a line under the track. Features that are wide
//! and overlap, as the transcripts of one gene do, are never folded, since what
//! they say is in their rows.
//!
//! # Three places a colour can come from
//!
//! In order: the feature's own colour if it has one, then the track colour set
//! with [`FeatureTrack::color`], then [`strand_color`]. Falling through to the
//! last of those rather than to a track accent is what makes the default
//! useful, since five other tracks and the circular plots import that same
//! function from this module: a reverse feature drawn in the accent would wear
//! the colour that means forward in the pileup two bands down.

use crate::region::Region;
use crate::scale::Scale;
use crate::svg::{text_width, Anchor};
use crate::theme::{contrast_ink, wash, Theme};
use crate::track::axis::group_thousands;
use crate::track::{DrawContext, Track};
use std::sync::Mutex;

/// The rows a track packs into, names and all, before it folds.
const NAMED_ROWS: usize = 16;

/// The width, in pixels, half the features in view have to be under for the
/// track to fold.
const NARROW: f64 = 8.0;

/// The width a feature of a folded track is drawn from as itself, rather than
/// as part of the shade of its row.
const DRAWN: f64 = 4.0;

/// A span as a reader reads it: 1-based, inclusive, thousands separated.
///
/// Coordinates are 0-based and half-open everywhere the crate computes, and a
/// tooltip is one of the two places that reaches a reader, the ruler being the
/// other. So `100..900` comes back as `101 to 900`, the coordinates the tick
/// labels print and the ones that go into a browser search box. It shares
/// [`group_thousands`] with the ruler for the same reason the ruler has one
/// unit across its whole width: two conventions on one figure have to be
/// decoded rather than read.
///
/// **This is the only place in the crate that writes a span.** Four tracks
/// once spelled `start + 1 .. end` out by hand and every one of them lost the
/// degenerate case with it: a zero-length interval has no last base to count
/// from one, so `100..100` came out `101 to 100`, a span running backwards on
/// a figure whose whole subject is direction. The floor below is what stops
/// that, and it only stops it for callers who come through here.
pub(crate) fn span_label(start: u64, end: u64) -> String {
    // Half-open in, inclusive out: the last base of `start..end` is `end - 1`,
    // which is `end` again once it is counted from one. The adds saturate
    // because a coordinate is a caller's number: counting the last base of the
    // range from one has nowhere to go, and a tooltip is not worth a panic.
    let last = end.max(start.saturating_add(1)) - 1;
    format!(
        "{} to {}",
        group_thousands(start.saturating_add(1)),
        group_thousands(last.saturating_add(1))
    )
}

/// How a strand is named in a tooltip, and nothing at all when it is unknown.
///
/// [`Strand::Unknown`] is drawn as a plain box precisely because there is
/// nothing to say about it, and a tooltip reading `unknown` would be a claim
/// where the glyph makes none.
pub(crate) fn strand_label(strand: Strand) -> &'static str {
    match strand {
        Strand::Forward => "forward",
        Strand::Reverse => "reverse",
        Strand::Unknown => "",
    }
}

/// What a reader hovering one feature is told: its name, its span, its strand.
///
/// The name leads because it is what was looked for. A feature without one
/// still gets its span, since where it is is the other half of the question and
/// the only half a nameless interval can answer.
///
/// A nameless one is given the noun `feature` in front of that span rather
/// than opening on a bare coordinate. Every tooltip in the crate is
/// `what it is, where it is`, and a name is what fills the first slot when
/// there is one; the fallback has to fill it too, or one glyph in a figure of
/// thirty answers a pointer in a different grammar from the rest.
///
/// A gene model says what it is made of after that: how many exons, and for a
/// gene drawn once for several transcripts, how many it merged, since the
/// figure shows the exons all of them use and none of them alone. A transcript
/// names its gene beside its own name.
pub(crate) fn feature_title(feature: &Feature) -> String {
    let mut title = String::new();
    let name = feature.name.as_deref().filter(|name| !name.is_empty());
    match name {
        Some(name) => title.push_str(name),
        None => title.push_str("feature"),
    }
    if let Some(gene) = feature
        .gene
        .as_deref()
        .filter(|gene| !gene.is_empty() && Some(*gene) != name)
    {
        title.push_str(" (");
        title.push_str(gene);
        title.push(')');
    }
    title.push_str(", ");
    if feature.end < feature.start {
        // Round the origin of a circular sequence, which a ring draws: the
        // span pushed its end up to its start, and said `4,400,001 to
        // 4,400,001` of a gene of twelve thousand bases.
        title.push_str(&format!(
            "{} to {} across the origin",
            group_thousands(feature.start.saturating_add(1)),
            group_thousands(feature.end.max(1))
        ));
    } else {
        title.push_str(&span_label(feature.start, feature.end));
    }
    let strand = strand_label(feature.strand);
    if !strand.is_empty() {
        title.push_str(", ");
        title.push_str(strand);
    }
    let exons = feature.exons.len();
    if exons > 1 {
        title.push_str(&format!(", {exons} exons"));
    }
    if feature.transcripts > 1 {
        let joint = if exons > 1 { " from" } else { "," };
        title.push_str(&format!("{joint} {} transcripts", feature.transcripts));
    }
    title
}

/// The colour a strand is drawn in, wherever a track colours by strand.
///
/// One convention for the whole crate, because it has to be. A figure holding
/// a read pileup with a methylation track under it, both coloured by strand,
/// would otherwise have blue meaning forward in one band and reverse in the
/// next, and nothing on the page would say so. An unknown strand is drawn as
/// forward, since a track that has to pick one may as well pick the common one.
///
/// A track that wants its own pair still has one: this is only the default.
#[must_use]
pub fn strand_color(strand: Strand, theme: &Theme) -> &str {
    match strand {
        Strand::Reverse => theme.color(1),
        _ => theme.color(0),
    }
}

/// Which strand a feature sits on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Strand {
    /// Plus strand, drawn pointing right.
    Forward,
    /// Minus strand, drawn pointing left.
    Reverse,
    /// Unknown or not applicable, drawn as a plain box.
    #[default]
    Unknown,
}

impl Strand {
    /// Reads the `+`, `-` and `.` of BED and GFF, and anything else as
    /// [`Strand::Unknown`].
    #[must_use]
    pub fn from_symbol(symbol: char) -> Self {
        match symbol {
            '+' => Strand::Forward,
            '-' => Strand::Reverse,
            _ => Strand::Unknown,
        }
    }
}

/// One annotated interval, in 0-based half-open coordinates.
///
/// A GFF file counts from 1 and includes its end, so a GFF line `start..end`
/// becomes `Feature::new(start - 1, end)`.
///
/// A gene model is a feature with its exons and the stretches that code for
/// protein, [`Feature::exons`] and [`Feature::coding`]:
///
/// ```
/// use karyon::{Feature, Strand};
///
/// // Three exons, coding from inside the first to inside the last.
/// let gene = Feature::new(1_000, 9_000)
///     .name("GENE1")
///     .strand(Strand::Forward)
///     .exons([(1_000, 1_500), (4_000, 4_500), (8_000, 9_000)])
///     .coding([(1_200, 8_600)]);
/// assert_eq!(gene.exons.len(), 3);
/// ```
#[derive(Debug, Clone, PartialEq)]
#[must_use = "a feature draws nothing until it is in a track"]
#[non_exhaustive]
pub struct Feature {
    /// First base, 0-based.
    pub start: u64,
    /// One past the last base.
    pub end: u64,
    /// Label drawn on or beside the feature.
    pub name: Option<String>,
    /// Strand, which decides which way the arrow points.
    pub strand: Strand,
    /// Colour override, otherwise the track colour is used.
    pub color: Option<String>,
    /// The pieces the feature is made of, each `(start, end)`, in order and
    /// apart: the exons of a transcript, or the blocks of a BED12 row. Empty
    /// for a feature that is one piece from end to end, which is what most
    /// features are. Set it through [`Feature::exons`], which sorts and joins.
    pub exons: Vec<(u64, u64)>,
    /// The stretches that code for protein, each `(start, end)`, drawn at the
    /// full height of the row while the rest of each exon is drawn at half of
    /// it, as untranslated. Empty when nothing is known to code, and then every
    /// exon is drawn at full height: a non-coding RNA is not an untranslated
    /// region from end to end.
    pub coding: Vec<(u64, u64)>,
    /// How many transcripts the feature stands for, when it is a gene drawn
    /// once for all of them, with every exon any of them uses. Its tooltip
    /// says so, since merging isoforms is a choice a figure should not make
    /// in silence. Nought or one says nothing.
    pub transcripts: usize,
    /// The gene a transcript belongs to, which its tooltip names beside its
    /// own name: isoforms are named for themselves, and `NM_000546.6` alone
    /// does not say which gene it is.
    pub gene: Option<String>,
    /// What the annotation calls the feature, as GFF3 and GTF write it in
    /// their third column: `gene`, `CDS`, `origin_of_transfer`. `None` where
    /// the file says nothing of it, as a BED row, which is drawn as a gene.
    /// A ring of features draws the ones that are not genes or a part of
    /// one apart; see [`Feature::is_genic`].
    pub kind: Option<String>,
}

impl Feature {
    /// A feature spanning `start..end`.
    ///
    /// An end at or before the start is widened to a single base, so a
    /// zero-length record from a converter still shows up rather than silently
    /// vanishing. A start at the very top of the coordinate range has no next
    /// base to widen into, so it keeps the end it was given.
    pub fn new(start: u64, end: u64) -> Self {
        Feature {
            start,
            end: end.max(start.saturating_add(1)),
            name: None,
            strand: Strand::Unknown,
            color: None,
            exons: Vec::new(),
            coding: Vec::new(),
            transcripts: 0,
            gene: None,
            kind: None,
        }
    }

    /// Sets the label.
    pub fn name(mut self, name: impl Into<String>) -> Self {
        self.name = Some(name.into());
        self
    }

    /// Sets the strand.
    pub fn strand(mut self, strand: Strand) -> Self {
        self.strand = strand;
        self
    }

    /// Sets a colour for this feature alone.
    pub fn color(mut self, color: impl Into<String>) -> Self {
        self.color = Some(color.into());
        self
    }

    /// Sets the exons, or the blocks of a BED12 row, each `(start, end)`,
    /// 0-based and half-open.
    ///
    /// They are sorted, and joined where they touch or overlap, since two
    /// exons with no intron between them are one stretch of the transcript.
    /// An empty span is left out. The feature is widened to hold them where it
    /// did not, so an exon is never cut off by the span it belongs to.
    pub fn exons(mut self, exons: impl IntoIterator<Item = (u64, u64)>) -> Self {
        self.exons = joined(exons);
        if let (Some(first), Some(last)) = (self.exons.first(), self.exons.last()) {
            self.start = self.start.min(first.0);
            self.end = self.end.max(last.1);
        }
        self
    }

    /// Sets the stretches that code for protein, each `(start, end)`: a
    /// transcript's CDS, or a BED12 row's thick span.
    ///
    /// Sorted and joined as the exons are. Only where they fall on an exon
    /// are they drawn, so a CDS given as one span from its first base to its
    /// last, as BED writes it, is drawn over the exons and not over the
    /// introns between them.
    pub fn coding(mut self, coding: impl IntoIterator<Item = (u64, u64)>) -> Self {
        self.coding = joined(coding);
        self
    }

    /// Says how many transcripts the feature stands for, as a gene drawn once
    /// for all of them.
    pub fn transcripts(mut self, count: usize) -> Self {
        self.transcripts = count;
        self
    }

    /// Names the gene a transcript belongs to.
    pub fn gene(mut self, gene: impl Into<String>) -> Self {
        self.gene = Some(gene.into());
        self
    }

    /// Says what the annotation calls the feature, as `origin_of_transfer`.
    pub fn kind(mut self, kind: impl Into<String>) -> Self {
        self.kind = Some(kind.into());
        self
    }

    /// Whether the feature is a gene, a transcript of one or a part of one,
    /// which is read off its [`Feature::kind`]: a gene, a pseudogene or any
    /// `_gene`, an mRNA, a transcript or any other RNA, a CDS or an exon. A
    /// feature of no stated kind is taken for one, as every BED row is drawn.
    /// The rest, an origin of replication or of transfer, a repeat, a
    /// mobile element, a binding site, is something on the sequence that is
    /// transcribed into nothing, and has no 3' end to point a head at.
    ///
    /// ```
    /// use karyon::Feature;
    ///
    /// assert!(Feature::new(0, 900).kind("gene").is_genic());
    /// assert!(Feature::new(0, 90).kind("tRNA").is_genic());
    /// assert!(Feature::new(0, 900).is_genic());
    /// assert!(!Feature::new(0, 120).kind("origin_of_transfer").is_genic());
    /// ```
    pub fn is_genic(&self) -> bool {
        let Some(kind) = &self.kind else {
            return true;
        };
        let kind = kind.to_ascii_lowercase();
        matches!(
            kind.as_str(),
            "gene" | "pseudogene" | "cds" | "exon" | "mrna" | "transcript" | "operon"
        ) || kind.ends_with("_gene")
            || kind.ends_with("rna")
            || kind.ends_with("_transcript")
            || kind.ends_with("_exon")
    }

    /// Length in bases.
    pub fn len(&self) -> u64 {
        self.end - self.start
    }

    /// Always `false`: [`Feature::new`] guarantees at least one base.
    pub fn is_empty(&self) -> bool {
        false
    }
}

/// Spans sorted by start and joined where they touch or overlap, with the
/// empty ones left out.
fn joined(spans: impl IntoIterator<Item = (u64, u64)>) -> Vec<(u64, u64)> {
    let mut spans: Vec<(u64, u64)> = spans.into_iter().filter(|(s, e)| e > s).collect();
    spans.sort_unstable();
    let mut out: Vec<(u64, u64)> = Vec::with_capacity(spans.len());
    for (start, end) in spans {
        match out.last_mut() {
            Some(last) if start <= last.1 => last.1 = last.1.max(end),
            _ => out.push((start, end)),
        }
    }
    out
}

/// A row of features, packed so that nothing overlaps on screen.
///
/// Features that would collide are pushed onto extra rows, and the track grows
/// taller to fit them. Because collisions are measured in pixels and include
/// the space taken by labels, the number of rows changes with the zoom level:
/// this is why [`Track::height`] takes a [`Scale`].
///
/// ```
/// use karyon::{Feature, FeatureTrack, Figure, Region, Strand};
///
/// let genes = vec![
///     Feature::new(100, 900).name("rpoB").strand(Strand::Forward),
///     Feature::new(1200, 2000).name("katG").strand(Strand::Reverse),
/// ];
/// let svg = Figure::new(Region::parse("chr1:1-3000").unwrap())
///     .push(FeatureTrack::new(genes).label("genes"))
///     .to_svg();
/// assert!(svg.contains("rpoB"));
/// ```
#[derive(Debug)]
#[must_use = "a track draws nothing until it is pushed into a figure"]
pub struct FeatureTrack {
    features: Vec<Feature>,
    label: Option<String>,
    row_height: f64,
    row_gap: f64,
    color: Option<String>,
    show_names: bool,
    max_rows: Option<usize>,
    /// The last packing, and what it was computed for. See [`Packing`].
    packing: Mutex<Option<Packing>>,
}

/// A remembered row assignment, and the inputs it answers for.
///
/// A figure asks each track how tall it is and then asks it to draw, and this
/// track answers both by packing its features into rows. So the packing ran
/// twice per figure and half of it was thrown away, which at four hundred
/// thousand features was 58 of the 236 milliseconds the whole render took.
///
/// The two calls do not always ask the same question: `height` packs against
/// the default theme on purpose, so a figure carrying a custom font size asks
/// twice and gets two different answers, and it has to keep getting them. The
/// key is therefore every input the packing reads. `x_at` is affine, so the
/// first and last base in view and the width they are spread over pin every
/// horizontal position, and the font size and the name flag pin the label
/// widths reserved beside each feature. Where the figure puts its left edge is
/// not in here: two features collide when one ends within four pixels of the
/// next, and moving both by the same offset does not change that. A key that
/// does not match is recomputed, and a `NaN` anywhere in it simply never
/// matches, which is a miss rather than a wrong answer.
#[derive(Debug)]
struct Packing {
    width: f64,
    view_start: f64,
    view_end: f64,
    font_size: f64,
    show_names: bool,
    rows: Vec<usize>,
    count: usize,
}

impl Packing {
    fn answers(&self, scale: &Scale, theme: &Theme, show_names: bool) -> bool {
        self.width == scale.width()
            && self.view_start == scale.pos_at_x(scale.x0())
            && self.view_end == scale.pos_at_x(scale.x0() + scale.width())
            && self.font_size == theme.font_size
            && self.show_names == show_names
    }
}

// Derived by hand because a `Mutex` is not `Clone`, and because a clone should
// start out with nothing remembered rather than carry a lock across.
impl Clone for FeatureTrack {
    fn clone(&self) -> Self {
        FeatureTrack {
            features: self.features.clone(),
            label: self.label.clone(),
            row_height: self.row_height,
            row_gap: self.row_gap,
            color: self.color.clone(),
            show_names: self.show_names,
            max_rows: self.max_rows,
            packing: Mutex::new(None),
        }
    }
}

impl FeatureTrack {
    /// A track holding `features`.
    pub fn new(features: impl Into<Vec<Feature>>) -> Self {
        FeatureTrack {
            features: features.into(),
            label: None,
            row_height: 14.0,
            row_gap: 3.0,
            color: None,
            show_names: true,
            max_rows: Some(NAMED_ROWS),
            packing: Mutex::new(None),
        }
    }

    /// Sets the text shown in the left gutter.
    pub fn label(mut self, label: impl Into<String>) -> Self {
        self.label = Some(label.into());
        self
    }

    /// Sets the height of a single row of features.
    pub fn row_height(mut self, height: f64) -> Self {
        self.row_height = height.max(2.0);
        self
    }

    /// Sets the vertical gap between rows.
    pub fn row_gap(mut self, gap: f64) -> Self {
        self.row_gap = gap.max(0.0);
        self
    }

    /// Sets the default colour for features without one of their own.
    pub fn color(mut self, color: impl Into<String>) -> Self {
        self.color = Some(color.into());
        self
    }

    /// Draws or hides feature names.
    ///
    /// Hiding them also makes the track shorter, since names no longer take
    /// part in collision detection.
    pub fn show_names(mut self, show: bool) -> Self {
        self.show_names = show;
        self
    }

    /// Sets how many rows the features may pack into before they are folded
    /// into one for each strand, sixteen by default; `None` never folds.
    ///
    /// Only features too narrow to be told apart are folded: where half of
    /// those in view are eight pixels wide or more, each keeps its row however
    /// many rows that takes.
    ///
    /// ```
    /// use karyon::{Feature, FeatureTrack, Figure, Region};
    ///
    /// // A thousand genes over a megabase, half a pixel each.
    /// let genes: Vec<Feature> = (0..1_000)
    ///     .map(|at| Feature::new(at * 1_000, at * 1_000 + 800).name(format!("gene{at}")))
    ///     .collect();
    /// let figure = |track| Figure::new(Region::new("chr1", 0, 1_000_000).unwrap()).push(track);
    /// let folded = figure(FeatureTrack::new(genes.clone()));
    /// let named = figure(FeatureTrack::new(genes).max_rows(None));
    /// assert!(named.dimensions().1 > 5.0 * folded.dimensions().1);
    /// ```
    pub fn max_rows(mut self, rows: Option<usize>) -> Self {
        self.max_rows = rows.map(|rows| rows.max(1));
        self
    }

    /// The features in the track.
    pub fn features(&self) -> &[Feature] {
        &self.features
    }

    /// Assigns each feature to a row, first fit, left to right.
    ///
    /// Returns the row per feature in input order, plus the number of rows.
    ///
    /// Only what is on screen takes part, by the same test [`FeatureTrack::draw`]
    /// uses to skip a feature. Packing the rest decided the band height and the
    /// row of every visible feature from data the reader cannot see: three short
    /// features ending ten bases before the window opened reserved label room in
    /// pixels that reached into it, took the first three rows, and left the one
    /// gene in view floating on the fourth under three empty ones. A feature
    /// that merely overlaps an edge is kept, so its full pixel extent and its
    /// label room still count.
    fn layout(&self, scale: &Scale, theme: &Theme) -> (Vec<usize>, usize) {
        // A poisoned lock means a previous packing panicked. There is nothing
        // unsafe to recover from here, so take the value through the poison
        // and carry on rather than bringing the whole render down.
        let mut slot = self.packing.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(cached) = slot.as_ref() {
            if cached.answers(scale, theme, self.show_names) {
                return (cached.rows.clone(), cached.count);
            }
        }
        let (rows, count) = self.pack(scale, theme);
        *slot = Some(Packing {
            width: scale.width(),
            view_start: scale.pos_at_x(scale.x0()),
            view_end: scale.pos_at_x(scale.x0() + scale.width()),
            font_size: theme.font_size,
            show_names: self.show_names,
            rows: rows.clone(),
            count,
        });
        (rows, count)
    }

    /// The features in view, by the test [`FeatureTrack::draw`] skips the
    /// rest with.
    fn in_view(&self, scale: &Scale) -> impl Iterator<Item = &Feature> + '_ {
        let start = scale.pos_at_x(scale.x0());
        let end = scale.pos_at_x(scale.x0() + scale.width());
        self.features
            .iter()
            .filter(move |feature| feature.end as f64 > start && (feature.start as f64) < end)
    }

    /// The strands a folded track has a row for, top to bottom, or `None` for
    /// one that is not folded at this zoom.
    fn folded(&self, scale: &Scale, theme: &Theme) -> Option<Vec<Strand>> {
        let cap = self.max_rows?;
        if self.layout(scale, theme).1 <= cap {
            return None;
        }
        let per_base = scale.px_per_bp();
        let (mut all, mut narrow) = (0usize, 0usize);
        let mut strands = [false; 3];
        for feature in self.in_view(scale) {
            all += 1;
            narrow += usize::from(feature.len() as f64 * per_base < NARROW);
            strands[lane(feature.strand)] = true;
        }
        (narrow * 2 > all).then(|| {
            [Strand::Forward, Strand::Reverse, Strand::Unknown]
                .into_iter()
                .filter(|strand| strands[lane(*strand)])
                .collect()
        })
    }

    /// Shades each row of a folded track by the share of each pixel its
    /// features cover, leaving out those wide enough to be drawn themselves.
    ///
    /// The share is of the pixel and not of the features: two that overlap
    /// cover what they cover together, so transcripts of one gene are no
    /// darker than the gene. A pixel holding features of several colours takes
    /// that of the one covering most of it.
    fn draw_shades(&self, ctx: &mut DrawContext<'_>, strands: &[Strand]) {
        let row_height = self.row_height * ctx.visual_scale;
        let pitch = row_height + self.row_gap * ctx.visual_scale;
        let per_base = ctx.scale.px_per_bp();
        // Whole pixels, so the edges of two neighbours are one edge.
        let from = ctx.band.x.floor();
        let columns = (ctx.band.right().ceil() - from).max(1.0) as usize;
        for (row, strand) in strands.iter().enumerate() {
            let mut spans: Vec<&Feature> = self
                .in_view(ctx.scale)
                .filter(|feature| {
                    feature.strand == *strand && (feature.len() as f64 * per_base) < DRAWN
                })
                .collect();
            spans.sort_by_key(|feature| (feature.start, feature.end));
            let mut colors: Vec<(String, Vec<f64>)> = Vec::new();
            let mut reach = 0u64;
            for feature in spans {
                let start = feature.start.max(reach);
                if feature.end <= start {
                    continue;
                }
                reach = feature.end;
                let color = self.color_of(feature, ctx.theme);
                let index = match colors.iter().position(|(seen, _)| *seen == color) {
                    Some(index) => index,
                    None => {
                        colors.push((color, vec![0.0; columns]));
                        colors.len() - 1
                    }
                };
                let left = (ctx.scale.x(start) - from).max(0.0);
                let right = (ctx.scale.x(feature.end) - from).min(columns as f64);
                let shares = &mut colors[index].1;
                let mut at = left.floor();
                while at < right {
                    shares[at as usize] += right.min(at + 1.0) - left.max(at);
                    at += 1.0;
                }
            }
            // In twentieths, so that a run of pixels alike is one mark.
            let shade = |column: usize| -> Option<(usize, u32)> {
                let all: f64 = colors.iter().map(|(_, shares)| shares[column]).sum();
                let most = (0..colors.len())
                    .max_by(|a, b| colors[*a].1[column].total_cmp(&colors[*b].1[column]))?;
                (all > 0.0).then(|| (most, ((all.min(1.0) * 20.0).ceil() as u32).max(3)))
            };
            let mut column = 0;
            while column < columns {
                let Some(run) = shade(column) else {
                    column += 1;
                    continue;
                };
                let start = column;
                while column < columns && shade(column) == Some(run) {
                    column += 1;
                }
                ctx.svg.rect_opacity(
                    from + start as f64,
                    ctx.band.y + row as f64 * pitch,
                    (column - start) as f64,
                    row_height,
                    &colors[run.0].0,
                    f64::from(run.1) / 20.0,
                );
            }
        }
    }

    /// The colour a feature is drawn in: its own, the track's, or its
    /// strand's.
    fn color_of(&self, feature: &Feature, theme: &Theme) -> String {
        feature
            .color
            .clone()
            .or_else(|| self.color.clone())
            .unwrap_or_else(|| strand_color(feature.strand, theme).to_string())
    }

    /// How many features are in view, as a sentence says it: `4,000 genes`.
    fn counted(&self, scale: &Scale) -> String {
        let count = self.in_view(scale).count();
        // A row of a BED file has no stated kind, and may be a peak.
        let gene = |feature: &Feature| feature.kind.is_some() && feature.is_genic();
        let genes = self.in_view(scale).all(gene);
        let noun = if genes { "genes" } else { "features" };
        format!("{} {noun}", group_thousands(count as u64))
    }

    /// The packing itself, with nothing remembered.
    fn pack(&self, scale: &Scale, theme: &Theme) -> (Vec<usize>, usize) {
        let mut rows = vec![0usize; self.features.len()];
        if self.features.is_empty() {
            return (rows, 1);
        }

        // The edges of the view as fractional positions rather than through
        // `Scale::bounds`, whose sum of the two overflows on a region running
        // to the top of the coordinate range. Every coordinate a genome uses is
        // far inside the range an f64 counts exactly.
        let view_start = scale.pos_at_x(scale.x0());
        let view_end = scale.pos_at_x(scale.x0() + scale.width());
        let mut order: Vec<usize> = (0..self.features.len())
            .filter(|&i| {
                self.features[i].end as f64 > view_start
                    && (self.features[i].start as f64) < view_end
            })
            .collect();
        order.sort_by_key(|&i| (self.features[i].start, self.features[i].end));

        // Horizontal breathing room between two features on the same row.
        let padding = 4.0;
        let mut row_ends = Rows::with_capacity(order.len());

        let view = (scale.x0(), scale.x0() + scale.width());
        for &i in &order {
            let feature = &self.features[i];
            let mut left = scale.x(feature.start);
            let mut right = scale.x(feature.end).max(left + 2.0);
            if self.show_names {
                if let Some(name) = &feature.name {
                    let width = text_width(name, theme.font_size);
                    // A name that does not fit inside is drawn beside the
                    // feature, so it has to be reserved here or the next
                    // feature will sit on top of it. Inside a gene model
                    // means inside its widest coding stretch in view, which
                    // is where `draw` puts it.
                    let (room, room_at) = match Self::model(feature, scale) {
                        Some(model) => (model.room, model.room_at),
                        None => {
                            let (l, r) = (left.max(view.0), right.min(view.1));
                            (r - l, (l + r) / 2.0)
                        }
                    };
                    let place = NamePlace::new(width, left, right, room, room_at, view);
                    if !place.over || place.to > right {
                        left = left.min(place.from);
                        right = right.max(place.to + 3.0);
                    }
                }
            }

            match row_ends.first_fit(left - padding) {
                Some(row) => {
                    row_ends.set(row, right);
                    rows[i] = row;
                }
                None => rows[i] = row_ends.push(right),
            }
        }

        (rows, row_ends.len().max(1))
    }
}

/// A stretch of an exon as it is drawn, in pixels, and whether it codes.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Piece {
    left: f64,
    right: f64,
    full: bool,
}

/// A feature drawn as a gene model, worked out in pixels at one zoom.
#[derive(Debug)]
struct Model {
    /// Each exon as it is drawn, left to right, cut where it starts or stops
    /// coding.
    exons: Vec<Vec<Piece>>,
    /// Where the line through the introns runs: the whole feature.
    line: (f64, f64),
    /// The widest stretch drawn at full height and in view, which is where a
    /// name fits inside the feature or does not, and its middle.
    room: f64,
    room_at: f64,
}

/// Pieces joined where they are drawn alike, and a piece under half a pixel
/// drawn as the one beside it, since a step nobody can see is only a longer
/// document.
fn settle(pieces: Vec<Piece>) -> Vec<Piece> {
    let mut out: Vec<Piece> = Vec::with_capacity(pieces.len());
    for piece in pieces {
        match out.last_mut() {
            Some(last) if last.full == piece.full || piece.right - piece.left < 0.5 => {
                last.right = piece.right;
            }
            Some(last) if last.right - last.left < 0.5 => {
                last.right = piece.right;
                last.full = piece.full;
            }
            _ => out.push(piece),
        }
    }
    out
}

/// Where a feature's name is written, worked out once for the packing and
/// the drawing so the room one reserves is the room the other uses.
#[derive(Debug, Clone, Copy, PartialEq)]
struct NamePlace {
    x: f64,
    anchor: Anchor,
    /// Over the feature's own fill, so it is written in the ink that reads
    /// on it rather than in the page's.
    over: bool,
    /// The pixels the name takes, for the packing.
    from: f64,
    to: f64,
}

impl NamePlace {
    /// Inside the feature when it fits in the room it has on the page, else
    /// beside it on whichever side the page has, else at the start of what
    /// shows.
    ///
    /// `left` and `right` are the feature's own pixel ends, which run past
    /// the view when the feature does; `room` and `room_at` are already cut
    /// to the view. Writing the name after `right` regardless put KAPPA3's
    /// 80,000 pixels into a 900 pixel figure when a 100 bp window sat inside
    /// the gene, and rpoC's at 1,182 when the gene ran off the right edge: in
    /// both the gene row came out with no name at all and the exit was 0.
    fn new(width: f64, left: f64, right: f64, room: f64, room_at: f64, view: (f64, f64)) -> Self {
        // A feature cut by an edge of the view takes its name inside with
        // half the margin, since the side it would go to instead costs it a
        // row: rpoC, 31 pixels of it in view beside rpoB, is named in it
        // rather than before it, on a row of its own. A feature in view
        // keeps the margin it always had.
        let cut = left < view.0 || right > view.1;
        let margin = if cut { 3.0 } else { 6.0 };
        if width + margin <= room {
            return NamePlace {
                x: room_at,
                anchor: Anchor::Middle,
                over: true,
                from: room_at - width / 2.0,
                to: room_at + width / 2.0,
            };
        }
        // A feature that ends in view keeps the place it always had where
        // the name fits after it, so no figure whose names all fit on the
        // page moves. Where the gap after it leaves too little room, the name
        // ends at the edge instead, which a face narrower than the width it is
        // measured at leaves more of the gap to. One that ends within a
        // name's width of the right edge wrote its name past the edge, where
        // the band's clip took all of it: a gene ending 5 bp before the end
        // of a 10 kb window was a box with no name, and the exit was 0.
        if right < view.1 && right + width <= view.1 {
            if right + 3.0 + width <= view.1 {
                return NamePlace {
                    x: right + 3.0,
                    anchor: Anchor::Start,
                    over: false,
                    from: right,
                    to: right + 3.0 + width,
                };
            }
            return NamePlace {
                x: view.1,
                anchor: Anchor::End,
                over: false,
                from: right,
                to: view.1,
            };
        }
        if left - 3.0 - width >= view.0 {
            return NamePlace {
                x: left - 3.0,
                anchor: Anchor::End,
                over: false,
                from: left - 3.0 - width,
                to: left,
            };
        }
        // At the start of what shows, drawn back from the right edge where
        // the name would run past it from there.
        let start = (left.max(view.0) + 3.0).min(view.1 - width).max(view.0);
        NamePlace {
            x: start,
            anchor: Anchor::Start,
            over: true,
            from: start,
            to: start + width,
        }
    }
}

impl FeatureTrack {
    /// The gene model `feature` is drawn as at this zoom, or `None` for a
    /// feature drawn as one piece.
    ///
    /// One piece is a feature with neither exons nor a coding stretch, and
    /// also one whose exons join into one on screen and code from end to end:
    /// an intron under a pixel is no gap on the page, and a gene too small to
    /// show one is the arrow it always was. Exons are cut to the feature,
    /// since the fields are public and a span outside it would be drawn over
    /// its neighbour's row room.
    fn model(feature: &Feature, scale: &Scale) -> Option<Model> {
        if feature.exons.is_empty() && feature.coding.is_empty() {
            return None;
        }
        let (start, end) = (feature.start, feature.end);
        let mut exons: Vec<(u64, u64)> = if feature.exons.is_empty() {
            vec![(start, end)]
        } else {
            feature
                .exons
                .iter()
                .map(|&(s, e)| (s.max(start), e.min(end)))
                .filter(|(s, e)| e > s)
                .collect()
        };
        if exons.is_empty() {
            return None;
        }
        exons.sort_unstable();
        let mut blocks: Vec<(u64, u64)> = Vec::with_capacity(exons.len());
        for (s, e) in exons {
            match blocks.last_mut() {
                Some(last) if scale.x(s) - scale.x(last.1) < 1.0 => last.1 = last.1.max(e),
                _ => blocks.push((s, e)),
            }
        }
        let mut coding = feature.coding.clone();
        coding.sort_unstable();

        let mut drawn = Vec::with_capacity(blocks.len());
        let view = (scale.x0(), scale.x0() + scale.width());
        let (mut room, mut room_at) = (0.0f64, 0.0f64);
        for &(s, e) in &blocks {
            let piece = |from: u64, to: u64, full: bool| Piece {
                left: scale.x(from),
                right: scale.x(to),
                full,
            };
            let mut pieces = Vec::new();
            if coding.is_empty() {
                pieces.push(piece(s, e, true));
            } else {
                let mut at = s;
                for &(from, to) in &coding {
                    let (from, to) = (from.max(s), to.min(e));
                    if to <= from {
                        continue;
                    }
                    if from > at {
                        pieces.push(piece(at, from, false));
                    }
                    pieces.push(piece(from, to, true));
                    at = to;
                }
                if at < e {
                    pieces.push(piece(at, e, false));
                }
            }
            let pieces = settle(pieces);
            // The room is measured on what is on the page: a coding exon
            // running off the window is only as wide as the part of it in
            // view, or a name centred on the whole of it lands outside the
            // canvas, which is where a 60 bp window put rpoB's, 5,000 pixels
            // right of a 900 pixel figure.
            for piece in pieces.iter().filter(|piece| piece.full) {
                let (l, r) = (piece.left.max(view.0), piece.right.min(view.1));
                if r - l > room {
                    room = r - l;
                    room_at = (l + r) / 2.0;
                }
            }
            drawn.push(pieces);
        }

        let (left, right) = (scale.x(start), scale.x(end));
        if let [pieces] = &drawn[..] {
            if let [only] = pieces[..] {
                if only.full && only.left - left < 0.5 && right - only.right < 0.5 {
                    return None;
                }
            }
        }
        Some(Model {
            exons: drawn,
            line: (left, right),
            room,
            room_at,
        })
    }

    /// Draws a gene model in the row whose top is `top`: the line through its
    /// introns with arrows along it, then each exon over the line, the coding
    /// stretches at the height of the row and the rest at half of it.
    ///
    /// The arrowhead is on the exon the transcript ends in, so a gene model
    /// points the way the arrow it replaces pointed, and the arrows along the
    /// introns say it again where the exons are too narrow to.
    fn draw_model(
        ctx: &mut DrawContext<'_>,
        feature: &Feature,
        model: &Model,
        top: f64,
        height: f64,
        color: &str,
    ) {
        let middle = top + height / 2.0;
        let edge = ctx.theme.tokens.hairline;
        // Only what is in the band is drawn. A gene of a megabase seen through
        // a window of a hundred bases is millions of pixels of line, and as
        // many arrows along it as would fit, every one of them cut off by the
        // clip and every one of them written into the document first.
        let (shown_from, shown_to) = (ctx.band.x - 1.0, ctx.band.right() + 1.0);
        let (line_from, line_to) = (model.line.0.max(shown_from), model.line.1.min(shown_to));
        if line_to > line_from {
            ctx.svg
                .line(line_from, middle, line_to, middle, color, edge);
        }

        // The arrows go where the line shows: between the exons, and between
        // the ends of the feature and its outermost exons where it runs on.
        let mut gaps = Vec::with_capacity(model.exons.len() + 1);
        let mut from = model.line.0;
        for pieces in &model.exons {
            if let (Some(first), Some(last)) = (pieces.first(), pieces.last()) {
                gaps.push((from, first.left));
                from = last.right;
            }
        }
        gaps.push((from, model.line.1));
        let gaps: Vec<(f64, f64)> = gaps
            .into_iter()
            .map(|(from, to)| (from.max(shown_from), to.min(shown_to)))
            .collect();
        let pointing = match feature.strand {
            Strand::Forward => 1.0,
            Strand::Reverse => -1.0,
            Strand::Unknown => 0.0,
        };
        if pointing != 0.0 {
            let (half_wide, half_tall) = (ctx.px(2.0), ctx.px(2.5).min(height * 0.3));
            let spacing = ctx.px(20.0);
            let mut d = String::new();
            for (from, to) in gaps {
                let gap = to - from;
                if gap < ctx.px(10.0) {
                    continue;
                }
                let count = (gap / spacing).floor().max(1.0) as usize;
                for k in 0..count {
                    let x = from + gap * (k as f64 + 0.5) / count as f64;
                    let back = x - half_wide * pointing;
                    let tip = x + half_wide * pointing;
                    d.push_str(&format!(
                        "M{} {}L{} {}L{} {}",
                        crate::svg::num(back),
                        crate::svg::num(middle - half_tall),
                        crate::svg::num(tip),
                        crate::svg::num(middle),
                        crate::svg::num(back),
                        crate::svg::num(middle + half_tall)
                    ));
                }
            }
            if !d.is_empty() {
                ctx.svg.path_stroked(&d, color, edge);
            }
        }

        let inset = edge / 2.0;
        let full = height / 2.0 - inset;
        let thin = height / 4.0;
        let ends_here = |index: usize| match feature.strand {
            Strand::Forward => index + 1 == model.exons.len(),
            Strand::Reverse => index == 0,
            Strand::Unknown => false,
        };
        for (index, pieces) in model.exons.iter().enumerate() {
            let (Some(first), Some(last)) = (pieces.first(), pieces.last()) else {
                continue;
            };
            if last.right < shown_from || first.left > shown_to {
                continue;
            }
            let half = |piece: &Piece| if piece.full { full } else { thin };
            let left = first.left + inset;
            let right = (last.right - inset).max(left);
            // A third of a short end piece, never more than the arrow of a
            // whole feature, as the arrow it replaces was sized.
            let head = if ends_here(index) {
                let piece = if feature.strand == Strand::Forward {
                    last
                } else {
                    first
                };
                ((piece.right - piece.left) * 0.35).min(ctx.theme.tokens.arrow_size)
            } else {
                0.0
            };
            let mut points = Vec::with_capacity(pieces.len() * 4 + 2);
            // The top edge left to right, stepping where coding starts or
            // stops, then the bottom edge back.
            for (i, piece) in pieces.iter().enumerate() {
                let y = middle - half(piece);
                let x0 = if i == 0 { left } else { piece.left };
                let x1 = if i + 1 == pieces.len() {
                    right
                } else {
                    piece.right
                };
                if i == 0 && feature.strand == Strand::Reverse && head > 1.0 {
                    points.push((x0, middle));
                    points.push((x0 + head, y));
                } else {
                    points.push((x0, y));
                }
                if i + 1 == pieces.len() && feature.strand == Strand::Forward && head > 1.0 {
                    points.push((x1 - head, y));
                    points.push((x1, middle));
                } else {
                    points.push((x1, y));
                }
            }
            for (i, piece) in pieces.iter().enumerate().rev() {
                let y = middle + half(piece);
                let x0 = if i == 0 { left } else { piece.left };
                let x1 = if i + 1 == pieces.len() {
                    right
                } else {
                    piece.right
                };
                if i + 1 == pieces.len() && feature.strand == Strand::Forward && head > 1.0 {
                    points.push((x1 - head, y));
                } else {
                    points.push((x1, y));
                }
                if i == 0 && feature.strand == Strand::Reverse && head > 1.0 {
                    points.push((x0 + head, y));
                } else {
                    points.push((x0, y));
                }
            }
            if right - left >= ctx.px(4.0) {
                ctx.svg
                    .polygon_edged(&points, &wash(color, ctx.theme), color, edge);
            } else {
                ctx.svg.polygon(&points, color);
            }
        }
    }
}

/// The lowest row a feature fits on, in logarithmic time.
///
/// First fit means the lowest row index whose last occupied pixel is far enough
/// to the left, and finding it by walking the rows costs the feature count
/// times the row count: fifty thousand features took 0.09 seconds, a hundred
/// thousand 0.24, two hundred thousand 0.79 and four hundred thousand 2.88,
/// which quadruples on every doubling and is the shape of a square rather than
/// a line.
///
/// A heap keyed on the row ends would be faster and would answer a different
/// question. The ends are not sorted by row: a first feature running the whole
/// width takes row 0 and leaves its end far to the right, and a short second
/// feature opens row 1 ending far to the left. A heap would hand out row 1
/// where the scan hands out the first row that fits, and the two disagree about
/// which row a feature lands on, which is the picture.
///
/// So this is a segment tree over row index holding the smallest end in each
/// subtree, which answers "leftmost index whose end is small enough" directly
/// and keeps the scan's answer exactly. The same four sizes then took 0.06,
/// 0.11, 0.22 and 0.44 seconds, and every figure in `assets` came out byte for
/// byte as before.
struct Rows {
    /// Smallest end under each node, in a complete binary tree over `size`
    /// leaves. `f64::INFINITY` is a row that does not exist yet.
    min_end: Vec<f64>,
    size: usize,
    open: usize,
}

impl Rows {
    fn with_capacity(rows: usize) -> Self {
        let size = rows.max(1).next_power_of_two();
        Rows {
            min_end: vec![f64::INFINITY; size * 2],
            size,
            open: 0,
        }
    }

    /// The lowest existing row whose end leaves room to the left of `x`, or
    /// `None` when every open row is still occupied there.
    fn first_fit(&self, x: f64) -> Option<usize> {
        if self.min_end[1] > x {
            return None;
        }
        let mut node = 1;
        while node < self.size {
            node = if self.min_end[node * 2] <= x {
                node * 2
            } else {
                node * 2 + 1
            };
        }
        let row = node - self.size;
        (row < self.open).then_some(row)
    }

    fn set(&mut self, row: usize, end: f64) {
        let mut node = row + self.size;
        self.min_end[node] = end;
        while node > 1 {
            node /= 2;
            self.min_end[node] = self.min_end[node * 2].min(self.min_end[node * 2 + 1]);
        }
    }

    /// Opens the next row and puts `end` on it, answering which row that was.
    fn push(&mut self, end: f64) -> usize {
        let row = self.open;
        self.open += 1;
        self.set(row, end);
        row
    }

    fn len(&self) -> usize {
        self.open
    }
}

/// Which row of a folded track a strand is on, where every strand has one.
fn lane(strand: Strand) -> usize {
    match strand {
        Strand::Forward => 0,
        Strand::Reverse => 1,
        Strand::Unknown => 2,
    }
}

/// The scale a track asked about `region` at `px_per_bp` is drawn on, for
/// what does not depend on where the figure puts its left edge.
fn scale_of(region: &Region, px_per_bp: f64) -> Scale {
    Scale::new(region, 0.0, px_per_bp * region.len() as f64)
}

impl Track for FeatureTrack {
    fn noun(&self) -> &str {
        "annotated features"
    }

    fn height(&self, scale: &Scale) -> f64 {
        self.height_in(scale, &Theme::default())
    }

    /// The rows the features pack into with their names set in `theme`, which
    /// is the packing [`Track::draw`] makes. Counted in the default theme and
    /// drawn in the figure's, larger names took rows the band had no room for
    /// and half the genes of a figure for slides were clipped away.
    fn height_in(&self, scale: &Scale, theme: &Theme) -> f64 {
        let rows = match self.folded(scale, theme) {
            Some(strands) => strands.len(),
            None => self.layout(scale, theme).1,
        };
        rows as f64 * self.row_height + (rows.saturating_sub(1)) as f64 * self.row_gap
    }

    fn label(&self) -> Option<&str> {
        self.label.as_deref()
    }

    /// How to read a folded track, which looks like no annotation a reader has
    /// seen drawn gene by gene.
    fn footnotes(&self, region: &Region, px_per_bp: f64, theme: &Theme) -> Vec<String> {
        let scale = scale_of(region, px_per_bp);
        let Some(strands) = self.folded(&scale, theme) else {
            return Vec::new();
        };
        let rows = match strands.as_slice() {
            [_] => "",
            [Strand::Forward, Strand::Reverse] => ", the forward strand above the reverse",
            [Strand::Forward, Strand::Unknown] => ", the forward strand above those with none",
            [Strand::Reverse, _] => ", the reverse strand above those with none",
            _ => ", a row each for the forward strand, the reverse and none",
        };
        vec![format!(
            "{}{rows}; the darker a stretch, the more of it they cover",
            self.counted(&scale)
        )]
    }

    /// How close a place has to be for every feature to have its name again.
    fn notes(&self, region: &Region, px_per_bp: f64, theme: &Theme) -> Vec<String> {
        let scale = scale_of(region, px_per_bp);
        let (Some(_), Some(cap)) = (self.folded(&scale, theme), self.max_rows) else {
            return Vec::new();
        };
        let rows = self.layout(&scale, theme).1;
        // The rows grow with the span, so the span that fits is its share, to
        // two figures and rounded down.
        let span = region.len() as f64 * cap as f64 / rows as f64;
        let step = 10f64.powf(span.max(10.0).log10().floor() - 1.0);
        let what = if self.show_names { "names" } else { "draws" };
        vec![format!(
            "{} are too many to draw one by one at this width; a place of about {} bases \
             {what} each",
            self.counted(&scale),
            group_thousands(((span / step).floor() * step).max(1.0) as u64)
        )]
    }

    fn draw(&self, ctx: &mut DrawContext<'_>) {
        let band = ctx.band;
        let folded = self.folded(ctx.scale, ctx.theme);
        let rows = match &folded {
            Some(strands) => {
                self.draw_shades(ctx, strands);
                let row = |feature: &Feature| {
                    strands
                        .iter()
                        .position(|strand| *strand == feature.strand)
                        .unwrap_or(0)
                };
                self.features.iter().map(row).collect()
            }
            None => self.layout(ctx.scale, ctx.theme).0,
        };
        // Without an override, a feature takes the colour its strand takes
        // everywhere else on the sheet. Drawing every feature in one accent left
        // a reverse one wearing the colour that means forward in the pileup two
        // panels down, which is a quieter kind of wrong than a mislabelled axis
        // and just as misleading.
        let font = ctx.theme.font_size;
        let row_height = self.row_height * ctx.visual_scale;
        let row_gap = self.row_gap * ctx.visual_scale;

        for (i, feature) in self.features.iter().enumerate() {
            if feature.end <= ctx.region.start() || feature.start >= ctx.region.end() {
                continue;
            }

            let top = band.y + rows[i] as f64 * (row_height + row_gap);
            let bottom = top + row_height;
            let middle = (top + bottom) / 2.0;
            let left = ctx.scale.x(feature.start);
            let right = ctx.scale.x(feature.end).max(left + ctx.px(1.5));
            // Shaded into its row already.
            if folded.is_some() && ctx.scale.px_per_bp() * (feature.len() as f64) < DRAWN {
                continue;
            }
            let color = self.color_of(feature, ctx.theme);

            // A gene with a name is the thing a reader most wants to point at,
            // so every feature carries one: the arrow and its label are one
            // glyph and answer together.
            //
            // Except when the feature is thinner than a pixel. `right` is
            // floored so a short feature stays visible, but a floor is not a
            // width: across a whole genome several thousand genes are a smear
            // a pointer cannot resolve, and naming each one would put a title
            // on a mark nobody can hit.
            let pointable = ctx.scale.x(feature.end) - left >= 1.0;
            if pointable {
                ctx.svg.begin_titled(&feature_title(feature));
            }

            // A gene model draws itself; everything else is the one glyph
            // this track always drew, untouched, so no figure without exons
            // changes by a byte.
            let (body, room, room_at) = match Self::model(feature, ctx.scale) {
                Some(model) => {
                    Self::draw_model(ctx, feature, &model, top, row_height, &color);
                    (wash(&color, ctx.theme), model.room, model.room_at)
                }
                None => {
                    // The arrowhead eats a third of a short feature but never more
                    // than 8 pixels of a long one, so an interval stays a bar with a
                    // point rather than becoming a triangle.
                    let head = ((right - left) * 0.35).min(ctx.theme.tokens.arrow_size);
                    // The hue goes in the edge and a wash of it in the body, as it does
                    // for the genes of a locus. A gene is the largest filled shape on
                    // most figures, and at full saturation it outweighs the variants
                    // and the depth it is there to give a place to. A mark too narrow
                    // to show a body is all edge, so it keeps the full colour.
                    let body = if right - left >= ctx.px(4.0) {
                        wash(&color, ctx.theme)
                    } else {
                        color.clone()
                    };
                    let edge = ctx.theme.tokens.hairline;
                    let inset = edge / 2.0;
                    let (top_in, bottom_in) = (top + inset, bottom - inset);
                    let (left_in, right_in) = (left + inset, (right - inset).max(left + inset));
                    let outline: Option<Vec<(f64, f64)>> = match feature.strand {
                        Strand::Forward if head > 1.0 => Some(vec![
                            (left_in, top_in),
                            (right_in - head, top_in),
                            (right_in, middle),
                            (right_in - head, bottom_in),
                            (left_in, bottom_in),
                        ]),
                        Strand::Reverse if head > 1.0 => Some(vec![
                            (right_in, top_in),
                            (left_in + head, top_in),
                            (left_in, middle),
                            (left_in + head, bottom_in),
                            (right_in, bottom_in),
                        ]),
                        _ => None,
                    };
                    match outline {
                        Some(points) if body != color => {
                            ctx.svg.polygon_edged(&points, &body, &color, edge);
                        }
                        Some(points) => ctx.svg.polygon(&points, &body),
                        None if body != color => ctx.svg.rect_rounded_edged(
                            left,
                            top,
                            right - left,
                            row_height,
                            ctx.theme.corner_radius,
                            &body,
                            &color,
                            edge,
                        ),
                        None => ctx.svg.rect_rounded(
                            left,
                            top,
                            right - left,
                            row_height,
                            ctx.theme.corner_radius,
                            &body,
                        ),
                    }
                    let view = (ctx.scale.x0(), ctx.scale.x0() + ctx.scale.width());
                    let (l, r) = (left.max(view.0), right.min(view.1));
                    (body, r - l, (l + r) / 2.0)
                }
            };

            // One exit from here on, so the group opened above is closed
            // exactly once however the name turns out.
            if let (true, Some(name)) = (self.show_names, &feature.name) {
                let width = text_width(name, font);
                let baseline = middle + font * 0.35;
                let view = (ctx.scale.x0(), ctx.scale.x0() + ctx.scale.width());
                let place = NamePlace::new(width, left, right, room, room_at, view);
                // Beside a feature is room a folded row did not keep for it.
                if folded.is_some() && width + 6.0 > room {
                    if pointable {
                        ctx.svg.end_group();
                    }
                    continue;
                }
                let ink = if place.over {
                    contrast_ink(&body)
                } else {
                    &ctx.theme.foreground
                };
                ctx.svg
                    .text(place.x, baseline, name, ink, font, place.anchor);
            }

            if pointable {
                ctx.svg.end_group();
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::figure::Figure;
    use crate::region::Region;

    fn scale(region: &Region) -> Scale {
        Scale::new(region, 0.0, 1000.0)
    }

    #[test]
    fn zero_length_features_are_widened_to_one_base() {
        assert_eq!(Feature::new(100, 100).end, 101);
        assert_eq!(Feature::new(100, 50).end, 101);
        assert_eq!(Feature::new(100, 100).len(), 1);
    }

    #[test]
    fn strand_reads_bed_and_gff_symbols() {
        assert_eq!(Strand::from_symbol('+'), Strand::Forward);
        assert_eq!(Strand::from_symbol('-'), Strand::Reverse);
        assert_eq!(Strand::from_symbol('.'), Strand::Unknown);
        assert_eq!(Strand::from_symbol('?'), Strand::Unknown);
    }

    #[test]
    fn disjoint_features_share_one_row() {
        let region = Region::new("chr1", 0, 1000).unwrap();
        let track = FeatureTrack::new(vec![
            Feature::new(0, 100),
            Feature::new(300, 400),
            Feature::new(700, 800),
        ])
        .show_names(false);
        let (rows, count) = track.layout(&scale(&region), &Theme::default());
        assert_eq!(count, 1);
        assert_eq!(rows, vec![0, 0, 0]);
    }

    #[test]
    fn overlapping_features_stack_onto_extra_rows() {
        let region = Region::new("chr1", 0, 1000).unwrap();
        let track = FeatureTrack::new(vec![
            Feature::new(0, 500),
            Feature::new(100, 600),
            Feature::new(200, 700),
        ])
        .show_names(false);
        let (rows, count) = track.layout(&scale(&region), &Theme::default());
        assert_eq!(count, 3);
        assert_eq!(rows, vec![0, 1, 2]);
    }

    #[test]
    fn a_feature_that_fits_two_rows_takes_the_lower_one() {
        // The packing is first fit, so it hands out the lowest row index with
        // room, and it is not the same as handing out the row that emptied
        // soonest. The wide feature takes row 0 and leaves its end far to the
        // right; the short one opens row 1 and leaves its end far to the left.
        // The third fits on either, and first fit puts it back on row 0 while
        // anything keyed on the row ends would send it to row 1. The two are
        // different pictures, and this one is the picture.
        let region = Region::new("chr1", 0, 1000).unwrap();
        let track = FeatureTrack::new(vec![
            Feature::new(0, 900),
            Feature::new(10, 20),
            Feature::new(950, 960),
        ])
        .show_names(false);
        let (rows, count) = track.layout(&scale(&region), &Theme::default());
        assert_eq!(count, 2);
        assert_eq!(rows, vec![0, 1, 0]);
    }

    #[test]
    fn rows_are_assigned_in_input_order_not_sorted_order() {
        let region = Region::new("chr1", 0, 1000).unwrap();
        let track =
            FeatureTrack::new(vec![Feature::new(200, 700), Feature::new(0, 500)]).show_names(false);
        let (rows, count) = track.layout(&scale(&region), &Theme::default());
        assert_eq!(count, 2);
        // The leftmost feature takes row 0 even though it is listed second.
        assert_eq!(rows, vec![1, 0]);
    }

    #[test]
    fn labels_take_part_in_collision_detection() {
        let region = Region::new("chr1", 0, 1000).unwrap();
        let features = vec![
            Feature::new(0, 20).name("a_very_long_gene_name_here"),
            Feature::new(30, 50).name("another_long_gene_name"),
        ];
        let unnamed = FeatureTrack::new(features.clone()).show_names(false);
        let named = FeatureTrack::new(features);
        assert_eq!(unnamed.layout(&scale(&region), &Theme::default()).1, 1);
        assert_eq!(named.layout(&scale(&region), &Theme::default()).1, 2);
    }

    #[test]
    fn turning_names_off_repacks_without_counting_them() {
        // The builders hand back a new value carrying whatever the old one had
        // remembered, so the name flag is part of what a remembered packing
        // answers for. It is guarded here and not by clearing the packing in
        // the builder, because a second guard there would hide the loss of
        // this one.
        let region = Region::new("chr1", 0, 1000).unwrap();
        let features = vec![
            Feature::new(0, 20).name("a_very_long_gene_name_here"),
            Feature::new(30, 50).name("another_long_gene_name"),
        ];
        let named = FeatureTrack::new(features);
        assert_eq!(named.layout(&scale(&region), &Theme::default()).1, 2);
        let unnamed = named.show_names(false);
        assert_eq!(unnamed.layout(&scale(&region), &Theme::default()).1, 1);
    }

    #[test]
    fn a_larger_font_repacks_instead_of_reusing_the_remembered_rows() {
        // `height` packs against the default theme and `draw` packs against
        // the figure's own, so one track is asked twice with two font sizes and
        // has to answer each one. The font size is part of what the remembered
        // packing answers for.
        let region = Region::new("chr1", 0, 1000).unwrap();
        let track = FeatureTrack::new(vec![
            Feature::new(0, 20).name("a_very_long_gene_name_here"),
            Feature::new(300, 320).name("another_long_gene_name"),
        ]);
        let small = Theme::default();
        let large = Theme {
            font_size: 40.0,
            ..Theme::default()
        };
        assert_eq!(track.layout(&scale(&region), &small).1, 1);
        assert_eq!(track.layout(&scale(&region), &large).1, 2);
        // And back, so a hit on the first key is not a stale second answer.
        assert_eq!(track.layout(&scale(&region), &small).1, 1);
    }

    #[test]
    fn a_deeper_zoom_on_the_same_last_base_repacks() {
        // Both views end at the same base and are drawn at the same width, so
        // the first base in view is the only thing that separates them.
        let track = FeatureTrack::new(vec![Feature::new(900, 920), Feature::new(922, 940)])
            .show_names(false);
        let whole = Region::new("chr1", 0, 1000).unwrap();
        let tail = Region::new("chr1", 900, 1000).unwrap();
        assert_eq!(track.layout(&scale(&whole), &Theme::default()).1, 2);
        assert_eq!(track.layout(&scale(&tail), &Theme::default()).1, 1);
        assert_eq!(track.layout(&scale(&whole), &Theme::default()).1, 2);
    }

    #[test]
    fn a_wider_figure_repacks() {
        // The same region drawn wider spreads the features out, and no other
        // part of the key notices: both views start and end at the same base,
        // so the width has to be in there on its own.
        let region = Region::new("chr1", 0, 1000).unwrap();
        let track =
            FeatureTrack::new(vec![Feature::new(0, 20), Feature::new(22, 40)]).show_names(false);
        let narrow = Scale::new(&region, 0.0, 1000.0);
        let wide = Scale::new(&region, 0.0, 5000.0);
        assert_eq!(track.layout(&narrow, &Theme::default()).1, 2);
        assert_eq!(track.layout(&wide, &Theme::default()).1, 1);
        assert_eq!(track.layout(&narrow, &Theme::default()).1, 2);
    }

    #[test]
    fn a_different_view_repacks() {
        // Zooming changes every horizontal position, so the remembered packing
        // answers for the view it was computed in and no other.
        let wide = Region::new("chr1", 0, 1000).unwrap();
        let narrow = Region::new("chr1", 0, 100).unwrap();
        // Two bases apart, which is inside the four pixels of breathing room
        // at one pixel per base and clear of it at ten.
        let track =
            FeatureTrack::new(vec![Feature::new(0, 20), Feature::new(22, 40)]).show_names(false);
        assert_eq!(track.layout(&scale(&wide), &Theme::default()).1, 2);
        assert_eq!(track.layout(&scale(&narrow), &Theme::default()).1, 1);
        assert_eq!(track.layout(&scale(&wide), &Theme::default()).1, 2);
    }

    #[test]
    fn height_grows_with_the_number_of_rows() {
        let region = Region::new("chr1", 0, 1000).unwrap();
        let one = FeatureTrack::new(vec![Feature::new(0, 100)]).show_names(false);
        let two =
            FeatureTrack::new(vec![Feature::new(0, 500), Feature::new(100, 600)]).show_names(false);
        let s = scale(&region);
        assert_eq!(one.height(&s), 14.0);
        assert_eq!(two.height(&s), 14.0 * 2.0 + 3.0);
    }

    #[test]
    fn a_feature_off_the_left_edge_does_not_push_the_one_in_view_down_a_row() {
        // Three 10 bp features ending ten bases before the window opens are
        // never drawn, but their names reserved pixels that reached into it,
        // took rows 0 to 2 and left rpoB alone on row 3 under three empty ones.
        let region = Region::new("NC_000962.3", 761_000, 763_000).unwrap();
        let s = scale(&region);
        let visible = Feature::new(761_200, 762_400).name("rpoB");
        let mut all = vec![visible.clone()];
        all.extend((0..3u64).map(|i| {
            Feature::new(760_900 + i, 760_910 + i)
                .name("a_gene_with_a_very_long_name_indeed_xxxxxxxx")
        }));

        let alone = FeatureTrack::new(vec![visible]);
        let together = FeatureTrack::new(all);
        assert_eq!(alone.height(&s), 14.0);
        assert_eq!(together.height(&s), 14.0, "65.0 before the view filter");
        assert_eq!(together.layout(&s, &Theme::default()).0[0], 0);
    }

    #[test]
    fn a_feature_hanging_over_the_edge_still_takes_part_in_the_packing() {
        // Overlapping the view is enough to be packed, since the part of it on
        // screen is drawn and can be collided with.
        let region = Region::new("chr1", 1_000, 2_000).unwrap();
        let s = scale(&region);
        let track = FeatureTrack::new(vec![Feature::new(900, 1_500), Feature::new(1_200, 1_800)])
            .show_names(false);
        let (rows, count) = track.layout(&s, &Theme::default());
        assert_eq!(count, 2);
        assert_eq!(rows, vec![0, 1]);
    }

    #[test]
    fn a_feature_at_the_top_of_the_coordinate_range_keeps_the_end_it_was_given() {
        // `end.max(start + 1)` overflowed, so a record at u64::MAX aborted the
        // render instead of being drawn off screen.
        let feature = Feature::new(u64::MAX, u64::MAX);
        assert_eq!(feature.start, u64::MAX);
        assert_eq!(feature.end, u64::MAX);
        assert_eq!(
            span_label(u64::MAX, u64::MAX),
            "18,446,744,073,709,551,615 to 18,446,744,073,709,551,615"
        );
        let svg = Figure::new(Region::new("chr1", 0, 1000).unwrap())
            .push(FeatureTrack::new(vec![feature]))
            .to_svg();
        assert!(svg.contains("</svg>"));
    }

    #[test]
    fn a_region_running_to_the_top_of_the_coordinate_range_is_drawn_rather_than_refused() {
        // A guard rather than a closed defect: the new view filter reads the
        // edges off the scale as fractional positions, and `Scale::bounds`
        // adds its start to its span, which overflows at the top of the range.
        // Packing is not worth a panic, so the arithmetic has to be saturating.
        for (start, end) in [(0u64, u64::MAX), (1, u64::MAX), (u64::MAX - 10, u64::MAX)] {
            let region = Region::new("chr1", start, end).unwrap();
            let svg = Figure::new(region)
                .push(FeatureTrack::new(vec![Feature::new(start, start + 5)]))
                .to_svg();
            assert!(svg.contains("</svg>"), "{start}..{end}");
        }
    }

    #[test]
    fn an_empty_track_still_has_one_row_of_height() {
        let region = Region::new("chr1", 0, 1000).unwrap();
        let track = FeatureTrack::new(Vec::new());
        assert_eq!(track.height(&scale(&region)), 14.0);
    }

    #[test]
    fn a_span_is_quoted_the_way_the_ruler_prints_it() {
        // 0-based half-open in, 1-based inclusive out, grouped like the ticks.
        assert_eq!(span_label(759_806, 763_325), "759,807 to 763,325");
        assert_eq!(span_label(0, 1), "1 to 1");
        assert_eq!(span_label(99, 100), "100 to 100");
    }

    #[test]
    fn a_zero_length_span_still_reads_forwards() {
        // Written by hand as `start + 1 to end` this is `101 to 100`, a span
        // running backwards on a figure whose subject is direction. Four
        // tracks wrote it by hand and all four had the bug, which is why this
        // is the only span formatter left.
        assert_eq!(span_label(100, 100), "101 to 101");
        assert_eq!(span_label(0, 0), "1 to 1");
        // An end before the start collapses to the start rather than inverting.
        assert_eq!(span_label(100, 50), "101 to 101");
    }

    #[test]
    fn a_gene_is_named_by_its_name_its_span_and_its_strand() {
        let svg = Figure::new(Region::parse("NC_000962.3:759001-764000").unwrap())
            .show_region_label(false)
            .push(FeatureTrack::new(vec![Feature::new(759_806, 763_325)
                .name("rpoB")
                .strand(Strand::Forward)]))
            .to_svg();
        assert!(
            svg.contains("<title>rpoB, 759,807 to 763,325, forward</title>"),
            "{svg}"
        );
    }

    #[test]
    fn a_reverse_gene_says_so_and_a_strandless_one_says_nothing() {
        let render = |feature: Feature| {
            Figure::new(Region::new("chr1", 0, 2_000).unwrap())
                .show_region_label(false)
                .push(FeatureTrack::new(vec![feature]))
                .to_svg()
        };
        assert!(
            render(Feature::new(100, 900).name("katG").strand(Strand::Reverse))
                .contains("<title>katG, 101 to 900, reverse</title>")
        );
        // Unknown is drawn as a plain box because there is nothing to say, and
        // a tooltip reading `unknown` would be a claim the glyph does not make.
        assert!(
            render(Feature::new(100, 900).name("katG")).contains("<title>katG, 101 to 900</title>")
        );
    }

    #[test]
    fn a_feature_with_no_name_still_gets_its_span() {
        let svg = Figure::new(Region::new("chr1", 0, 2_000).unwrap())
            .show_region_label(false)
            .push(FeatureTrack::new(vec![
                Feature::new(100, 900).strand(Strand::Forward)
            ]))
            .to_svg();
        // The noun stands in for the missing name, so the tooltip still opens
        // on what it is rather than on a bare coordinate.
        assert!(
            svg.contains("<title>feature, 101 to 900, forward</title>"),
            "{svg}"
        );
    }

    #[test]
    fn a_feature_thinner_than_a_pixel_is_not_named() {
        // Two thousand genes across a bacterial genome are a smear a pointer
        // cannot resolve, and a title on each would be a title on a mark
        // nobody can hit as well as a quarter of the file.
        let genes: Vec<Feature> = (0..2_000)
            .map(|i| Feature::new(i * 2_000, i * 2_000 + 300).name(format!("g{i}")))
            .collect();
        let wide = Figure::new(Region::new("chr1", 0, 4_000_000).unwrap())
            .show_region_label(false)
            .push(FeatureTrack::new(genes.clone()).show_names(false))
            .to_svg();
        assert!(!wide.contains("<title>"), "a sub-pixel gene was named");

        // Zoomed in far enough to point at one, it is named again.
        let close = Figure::new(Region::new("chr1", 0, 20_000).unwrap())
            .show_region_label(false)
            .push(FeatureTrack::new(genes).show_names(false))
            .to_svg();
        assert!(close.contains("<title>g0, 1 to 300</title>"), "{close}");
    }

    #[test]
    fn every_group_a_feature_opens_is_closed_again() {
        let svg = Figure::new(Region::new("chr1", 0, 3_000).unwrap())
            .show_region_label(false)
            .push(FeatureTrack::new(vec![
                // Named and wide, named and narrow, and nameless.
                Feature::new(0, 900).name("wide").strand(Strand::Forward),
                Feature::new(1_000, 1_020)
                    .name("a_name_far_wider_than_its_feature")
                    .strand(Strand::Reverse),
                Feature::new(2_000, 2_800),
            ]))
            .to_svg();
        assert_eq!(
            svg.matches("<g").count(),
            svg.matches("</g>").count(),
            "{svg}"
        );
        assert_eq!(svg.matches("<title>").count(), 3);
    }

    /// A gene with three exons and two isoforms, coding from inside the first
    /// exon to inside the last.
    fn model() -> Feature {
        Feature::new(1_000, 9_000)
            .name("GENE1")
            .strand(Strand::Forward)
            .exons([(1_000, 1_500), (8_000, 9_000), (4_000, 4_500)])
            .coding([(1_200, 8_600)])
            .transcripts(2)
    }

    fn drawn(feature: Feature, region: Region) -> String {
        Figure::new(region)
            .show_region_label(false)
            .push(FeatureTrack::new(vec![feature]))
            .to_svg()
    }

    #[test]
    fn exons_are_sorted_joined_and_hold_the_feature_open() {
        let gene = Feature::new(500, 600).exons([(900, 1_000), (100, 200), (150, 300), (300, 350)]);
        assert_eq!(gene.exons, [(100, 350), (900, 1_000)]);
        assert_eq!((gene.start, gene.end), (100, 1_000));
        assert!(Feature::new(0, 10).exons([(5, 5)]).exons.is_empty());
    }

    #[test]
    fn a_gene_model_says_its_exons_its_transcripts_and_its_gene() {
        let svg = drawn(model(), Region::new("chr1", 0, 10_000).unwrap());
        assert!(
            svg.contains(
                "<title>GENE1, 1,001 to 9,000, forward, 3 exons from 2 transcripts</title>"
            ),
            "{svg}"
        );
        let transcript = Feature::new(1_000, 9_000)
            .name("GENE1-201")
            .gene("GENE1")
            .exons([(1_000, 1_500), (8_000, 9_000)]);
        let svg = drawn(transcript, Region::new("chr1", 0, 10_000).unwrap());
        assert!(
            svg.contains("<title>GENE1-201 (GENE1), 1,001 to 9,000, 2 exons</title>"),
            "{svg}"
        );
    }

    #[test]
    fn a_gene_model_is_exons_over_a_line_with_arrows_through_its_introns() {
        let svg = drawn(model(), Region::new("chr1", 0, 10_000).unwrap());
        // One box per exon, where a plain feature is one outline.
        assert_eq!(svg.matches("<polygon").count(), 3, "{svg}");
        // The line runs the length of the gene, under the exons.
        assert_eq!(svg.matches("<line").count(), 1, "{svg}");
        // Arrows along the introns, pointing the way the gene runs.
        let arrows = svg.split("<path d=\"").nth(1).expect("no arrows");
        assert!(arrows.starts_with('M'), "{arrows}");
        assert!(arrows.split('"').next().unwrap().matches('M').count() >= 4);
        // The first exon is untranslated for its first 200 bases, and drawn
        // at half the height there: its outline steps.
        let first = svg.split("<polygon points=\"").nth(1).unwrap();
        let ys: std::collections::BTreeSet<String> = first
            .split('"')
            .next()
            .unwrap()
            .split(' ')
            .filter_map(|pair| pair.split(',').nth(1).map(str::to_string))
            .collect();
        assert_eq!(ys.len(), 4, "the first exon has two heights: {first}");
    }

    #[test]
    fn a_gene_whose_introns_are_under_a_pixel_is_the_arrow_it_was() {
        // Two exons a base apart, across a whole chromosome.
        let gene = Feature::new(0, 2_000)
            .name("g")
            .strand(Strand::Forward)
            .exons([(0, 1_000), (1_001, 2_000)]);
        let plain = Feature::new(0, 2_000).name("g").strand(Strand::Forward);
        let region = Region::new("chr1", 0, 4_000_000).unwrap();
        assert_eq!(
            drawn(gene.clone(), region.clone()).replace(", 2 exons", ""),
            drawn(plain, region)
        );
        // Close enough to see the intron, it is drawn as one.
        let near = drawn(gene, Region::new("chr1", 900, 1_100).unwrap());
        assert_eq!(near.matches("<polygon").count(), 2, "{near}");
    }

    #[test]
    fn a_name_sits_inside_the_widest_coding_stretch_or_beside_the_gene() {
        let region = Region::new("chr1", 0, 10_000).unwrap();
        let x = |svg: &str, name: &str| -> f64 {
            let at = svg.find(&format!(">{name}</text>")).unwrap();
            let open = svg[..at].rfind("<text").unwrap();
            svg[open..at]
                .split("x=\"")
                .nth(1)
                .unwrap()
                .split('"')
                .next()
                .unwrap()
                .parse()
                .unwrap()
        };
        // The coding part of the last exon is the widest stretch drawn at
        // full height, and the name is centred on it, not on the introns.
        let svg = drawn(model(), region.clone());
        let at = x(&svg, "GENE1");
        assert!(at > 709.0 && at < 761.0, "{svg}");

        // A name too wide for any exon goes after the gene, where the page
        // has room for it, and the packing keeps the room for it there: a
        // feature just past the gene moves down a row for a long name and
        // not for one that fits inside. The window runs on past the gene,
        // since in one that ends 1 kb after it the name ran off the page.
        let long = "a_name_far_wider_than_any_exon";
        let mut gene = model();
        gene.name = Some(long.to_string());
        let wide = Region::new("chr1", 0, 14_000).unwrap();
        let svg = drawn(gene.clone(), wide.clone());
        let end = 16.0 + 866.0 * 9_000.0 / 14_000.0;
        let at = x(&svg, long);
        assert!(at > end, "{svg}");
        assert!(
            at + text_width(long, Theme::default().font_size) <= 882.0,
            "{svg}"
        );
        let next = Feature::new(9_100, 9_400).name("x");
        let scale = scale(&wide);
        let rows = |first: Feature| {
            FeatureTrack::new(vec![first, next.clone()])
                .pack(&scale, &Theme::default())
                .0
        };
        assert_eq!(rows(gene.clone()), [0, 1]);
        gene.name = Some("g".to_string());
        assert_eq!(rows(gene), [0, 0]);
    }

    #[test]
    fn a_name_lands_on_the_page_when_its_feature_runs_off_it() {
        // Where the name went, how it is anchored, and the band's pixels.
        let placed = |feature: Feature, region: Region| -> (f64, String, f64, f64) {
            let name = feature.name.clone().unwrap();
            let svg = drawn(feature, region);
            let attr = |from: usize, to: usize, key: &str| -> String {
                svg[from..to]
                    .split(&format!(" {key}=\""))
                    .nth(1)
                    .unwrap()
                    .split('"')
                    .next()
                    .unwrap()
                    .to_string()
            };
            // The track asks for no axis strip, so its clip is its band.
            let clip = svg.find("<clipPath").unwrap();
            let left: f64 = attr(clip, svg.len(), "x").parse().unwrap();
            let width: f64 = attr(clip, svg.len(), "width").parse().unwrap();
            let at = svg.find(&format!(">{name}</text>")).unwrap();
            let open = svg[..at].rfind("<text").unwrap();
            let x: f64 = attr(open, at, "x").parse().unwrap();
            (x, attr(open, at, "text-anchor"), left, left + width)
        };

        // Sixty bases inside a gene four kilobases long: the name was
        // centred on the whole gene, thousands of pixels off the page.
        let (x, anchor, from, to) = placed(
            Feature::new(759_806, 763_325)
                .name("rpoB")
                .strand(Strand::Forward),
            Region::new("chr", 761_109, 761_170).unwrap(),
        );
        assert_eq!(anchor, "middle");
        assert!((x - (from + to) / 2.0).abs() < 1.0, "{x} in {from}..{to}");

        // The same with a gene model whose one coding exon fills the window.
        let (x, _, from, to) = placed(
            Feature::new(1_000_000, 1_200_000)
                .name("KAPPA3")
                .exons([(1_000_000, 1_000_100), (1_100_000, 1_200_000)])
                .coding([(1_100_300, 1_200_000)]),
            Region::new("chr", 1_100_249, 1_100_350).unwrap(),
        );
        assert!(x > from && x < to, "{x} in {from}..{to}");

        // A gene starting near the right edge and running off it, with too
        // little of it in view for its name: the name goes before it, ending
        // where the gene starts, rather than after an end that is not drawn.
        let region = Region::new("chr", 0, 10_000).unwrap();
        let late = Feature::new(9_950, 14_000).name("a_long_gene_name");
        let (x, anchor, from, to) = placed(late.clone(), region.clone());
        assert_eq!(anchor, "end");
        assert!(x > from && x < to, "{x} in {from}..{to}");
        assert!(
            x < from + (to - from) * 0.995,
            "{x} is past the gene's start"
        );

        // A gene that ends in view, within a name's width of the right edge:
        // written after it, the name ran past the edge and the clip took all
        // of it. It goes before the gene instead, wholly on the page.
        let width = text_width("geneX", Theme::default().font_size);
        let edge = Feature::new(9_960, 9_995).name("geneX");
        let (x, anchor, from, to) = placed(edge, region.clone());
        assert_eq!(anchor, "end");
        assert!(
            x - width >= from && x <= to,
            "{x} - {width} in {from}..{to}"
        );
        // A gene ending a little closer to the edge than its name and the
        // gap after it: the name ends at the edge, still after the gene,
        // rather than moved before it onto a row of its own.
        let width = text_width("geneY", Theme::default().font_size);
        let per_px = 10_000.0 / (to - from);
        let end = 10_000 - ((width + 1.0) * per_px).round() as u64;
        let (x, anchor, from, to) =
            placed(Feature::new(end - 100, end).name("geneY"), region.clone());
        let right = from + (to - from) * end as f64 / 10_000.0;
        assert_eq!(anchor, "end");
        assert!((x - to).abs() < 1e-3, "{x} ends at {to}");
        assert!(
            x - width > right && x - width < right + 3.0,
            "{x} - {width} after {right}"
        );
        // And with no room before it either, at the start of what shows,
        // drawn back from the edge.
        let name = "a_name_wider_than_half_of_the_band_on_either_side_of_its_feature_in_this_view";
        let width = text_width(name, Theme::default().font_size);
        let (x, anchor, from, to) = placed(Feature::new(4_990, 5_010).name(name), region.clone());
        assert!(width + 3.0 > (to - from) / 2.0, "{width} of {from}..{to}");
        assert_eq!(anchor, "start");
        assert!(
            x >= from && x + width <= to,
            "{x} + {width} in {from}..{to}"
        );

        // And the packing keeps that room: a gene ending just before it
        // moves down a row for the name, as it would for one written after.
        let scale = scale(&region);
        let before = Feature::new(9_000, 9_700);
        let rows = FeatureTrack::new(vec![before.clone(), late])
            .pack(&scale, &Theme::default())
            .0;
        assert_eq!(rows, [0, 1]);
        let rows = FeatureTrack::new(vec![before, Feature::new(9_950, 14_000).name("g")])
            .pack(&scale, &Theme::default())
            .0;
        assert_eq!(rows, [0, 0]);

        // A cut feature takes its name inside with half the margin, rather
        // than a row of its own for the name before it: four and a half
        // pixels to spare, where a feature in view needs six.
        let width = text_width("rpoC", Theme::default().font_size);
        let span = width + 4.5;
        let (_, _, from, to) = placed(Feature::new(0, 10_000).name("g"), region.clone());
        let per_px = 10_000.0 / (to - from);
        let start = 10_000 - (span * per_px).round() as u64;
        let cut = Feature::new(start, 14_000).name("rpoC");
        let (x, anchor, _, to) = placed(cut.clone(), region.clone());
        assert_eq!(anchor, "middle");
        assert!(
            x > to - span && x < to,
            "{x} in the {span} pixels before {to}"
        );
        let packed = Scale::new(&region, from, to - from);
        let rows = FeatureTrack::new(vec![Feature::new(start - 400, start - 100), cut])
            .pack(&packed, &Theme::default())
            .0;
        assert_eq!(rows, [0, 0]);
        // In view, the same room is not enough.
        let inside = Feature::new(
            start - 2_000,
            start - 2_000 + (span * per_px).round() as u64,
        )
        .name("rpoC");
        let (_, anchor, _, _) = placed(inside, region);
        assert_eq!(anchor, "start");
    }

    #[test]
    fn a_gene_far_wider_than_the_window_draws_only_what_is_in_it() {
        // A megabase gene seen through a hundred bases of its intron: one
        // line across the band and the arrows that fit in it, not a million
        // pixels of them drawn and then clipped away.
        let gene = Feature::new(0, 1_000_000)
            .name("long")
            .strand(Strand::Reverse)
            .exons([(0, 100), (999_900, 1_000_000)]);
        let svg = drawn(gene, Region::new("chr1", 500_000, 500_100).unwrap());
        assert!(svg.len() < 6_000, "{} bytes", svg.len());
        assert_eq!(svg.matches("<line").count(), 1);
        assert_eq!(svg.matches("<polygon").count(), 0, "{svg}");
        let arrows = svg
            .split("<path d=\"")
            .nth(1)
            .unwrap()
            .split('"')
            .next()
            .unwrap();
        let count = arrows.matches('M').count();
        assert!((30..=50).contains(&count), "{count} arrows: {arrows}");
    }

    /// A thousand genes of 800 bases, one a kilobase, on both strands in turn.
    fn crowd() -> Vec<Feature> {
        (0..1_000)
            .map(|at| {
                let strand = if at % 2 == 0 {
                    Strand::Forward
                } else {
                    Strand::Reverse
                };
                Feature::new(at * 1_000, at * 1_000 + 800)
                    .name(format!("gene{at}"))
                    .kind("gene")
                    .strand(strand)
            })
            .collect()
    }

    #[test]
    fn features_too_many_to_name_fold_into_a_row_a_strand() {
        let whole = Region::new("chr1", 0, 1_000_000).unwrap();
        let theme = Theme::default();
        let per_base = 800.0 / whole.len() as f64;
        let track = FeatureTrack::new(crowd());
        assert_eq!(
            track.height_in(&scale_of(&whole, per_base), &theme),
            14.0 * 2.0 + 3.0
        );
        assert_eq!(
            Track::footnotes(&track, &whole, per_base, &theme),
            [
                "1,000 genes, the forward strand above the reverse; the darker a stretch, the \
              more of it they cover"
            ]
        );
        let svg = Figure::new(whole.clone()).push(track).to_svg();
        assert!(!svg.contains(">gene"), "a name in a folded row");

        // The place the note names is one where they are drawn by name again.
        let track = FeatureTrack::new(crowd());
        let note = Track::notes(&track, &whole, per_base, &theme).remove(0);
        let span: u64 = note
            .split("about ")
            .nth(1)
            .and_then(|rest| rest.split(' ').next())
            .map(|span| span.replace(',', "").parse().unwrap())
            .unwrap();
        let near = Region::new("chr1", 0, span).unwrap();
        let per_base = 800.0 / span as f64;
        assert!(Track::footnotes(&track, &near, per_base, &theme).is_empty());
        assert!(Track::notes(&track, &near, per_base, &theme).is_empty());
        let svg = Figure::new(near).push(track).to_svg();
        assert!(svg.contains(">gene0</text>"), "{span} bases still fold");

        // And a caller who wants every row has it.
        let every = FeatureTrack::new(crowd()).max_rows(None);
        let tall = every.height_in(&scale_of(&whole, 0.0008), &theme);
        assert!(tall > 500.0, "{tall}");
    }

    #[test]
    fn wide_features_that_overlap_keep_their_rows() {
        // Thirty transcripts of one gene say what they say in their rows.
        let region = Region::new("chr1", 0, 10_000).unwrap();
        let transcripts: Vec<Feature> = (0..30)
            .map(|at| Feature::new(at * 10, 9_000).name(format!("t{at}")))
            .collect();
        let track = FeatureTrack::new(transcripts);
        let theme = Theme::default();
        assert_eq!(
            track.height_in(&scale_of(&region, 0.08), &theme),
            30.0 * 14.0 + 29.0 * 3.0
        );
        assert!(Track::footnotes(&track, &region, 0.08, &theme).is_empty());
    }

    #[test]
    fn a_folded_row_is_as_dark_as_the_share_it_covers() {
        // Features a tenth of a pixel wide or less: they cover half of the
        // first stretch, all of the second, and a quarter of the third, there
        // twice over.
        let region = Region::new("chr1", 0, 300_000).unwrap();
        let mut features: Vec<Feature> = Vec::new();
        for (stretch, covered) in [(0, 50), (1, 100), (2, 25), (2, 25)] {
            features.extend((0..1_000).map(|at| {
                let start = stretch * 100_000 + at * 100;
                Feature::new(start, start + covered)
            }));
        }
        let track = FeatureTrack::new(features)
            .show_names(false)
            .max_rows(Some(1));
        let ink = strand_color(Strand::Unknown, &Theme::default()).to_string();
        let svg = Figure::new(region.clone()).push(track).to_svg();
        let shades: Vec<(f64, f64)> = svg
            .split("<rect ")
            .filter(|mark| mark.contains(&format!("fill=\"{ink}\"")))
            .map(|mark| {
                let read = |name: &str| -> Option<f64> {
                    let rest = mark.split(&format!("{name}=\"")).nth(1)?;
                    rest.split('"').next()?.parse().ok()
                };
                // A mark at full strength is written with no opacity.
                (read(" width").unwrap(), read("fill-opacity").unwrap_or(1.0))
            })
            .collect();
        let wide = |low: f64, high: f64| -> f64 {
            shades
                .iter()
                .filter(|(_, shade)| (low..=high).contains(shade))
                .map(|(width, _)| width)
                .sum()
        };
        // A third of what is marked at each; a pixel or two at the joins is
        // at none of them.
        let all = wide(0.0, 1.0);
        assert!(all > 700.0, "{all}");
        for (low, high) in [(0.45, 0.6), (0.9, 1.0), (0.2, 0.35)] {
            let third = wide(low, high);
            assert!((third - all / 3.0).abs() < 4.0, "{low}: {third} of {all}");
        }
    }

    #[test]
    fn a_coding_span_with_no_exons_draws_its_untranslated_ends_thinner() {
        let svg = drawn(
            Feature::new(1_000, 9_000)
                .name("g")
                .coding([(2_000, 8_000)]),
            Region::new("chr1", 0, 10_000).unwrap(),
        );
        assert_eq!(svg.matches("<polygon").count(), 1, "{svg}");
        // No introns, so no line under it and no arrows along one.
        assert!(!svg.contains("<path d=\"M"), "{svg}");
    }
}
