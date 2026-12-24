//! A small SVG writer: exactly the elements the tracks need, and no more.
//!
//! Output is plain SVG 1.1 with no scripts, no external references and no
//! embedded fonts, so it opens unchanged in a browser, in Inkscape and in
//! Illustrator, and it survives being pasted into a manuscript figure.
//!
//! Writing it by hand is what keeps the dependency list empty. A general SVG
//! library brings a document model, a namespace machinery and a release
//! schedule of its own, in exchange for elements no track here draws. What a
//! plotting backend is asked for is narrower than that and sharper in two
//! places: it has to measure its own text, and it has to be frugal with the
//! coordinates it writes, which are the bulk of a large figure.
//!
//! # A layout has to know how wide its text is
//!
//! Where a track label sits, whether a feature name fits inside its box and how
//! much gutter to reserve are all settled before a single element is written,
//! and there is no font engine here to ask. [`text_width`] answers from
//! Arial-compatible advance widths. The default stack starts with Liberation
//! Sans, then falls through Arial and Helvetica, so the answer stays exact on
//! Linux, Windows and macOS rather than depending on a generic fallback.
//! Nearly every track calls it, because a label that overruns the room reserved
//! for it is a label that gets clipped.
//!
//! # Nothing malformed leaves here
//!
//! Names come out of user files, so every string is written through [`escape`]
//! and every number through [`num`]: an `&` in a sequence name cannot break the
//! document, and a coordinate that came out `NaN` cannot reach the output as
//! one. A shape with a non-finite corner or a width of zero is dropped rather
//! than written, and [`SvgWriter::finish`] closes whatever groups a track left
//! open. None of that is a judgement call at the call site, which is the point:
//! there is one way out of the crate and it is this one.
//!
//! # What this writes is a contract
//!
//! A PDF is this writer's output read back by [`Pdf::from_svg`](crate::Pdf),
//! which reads the elements and attributes written here and names anything
//! else in a note. So a new element or attribute here is one the converter has
//! to learn, and a test that calls every method of [`SvgWriter`] and converts
//! the result fails, by the name of what it does not read, until it has.

use std::fmt::Write as _;

use crate::style::{LinePattern, Symbol};

/// Horizontal anchoring of a text label.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Anchor {
    /// `x` is the left edge of the text.
    Start,
    /// `x` is the centre of the text.
    Middle,
    /// `x` is the right edge of the text.
    End,
}

impl Anchor {
    fn as_str(self) -> &'static str {
        match self {
            Anchor::Start => "start",
            Anchor::Middle => "middle",
            Anchor::End => "end",
        }
    }
}

/// How a run of text is painted, bundled so the text calls stay narrow.
struct Ink<'a> {
    fill: &'a str,
    size: f64,
    anchor: Anchor,
}

/// Accumulates SVG elements and closes them into a finished document.
///
/// Tracks receive this through [`DrawContext`](crate::track::DrawContext) and
/// never build SVG strings themselves, which keeps escaping and number
/// formatting in one place.
#[derive(Debug, Default)]
pub struct SvgWriter {
    body: String,
    defs: String,
    id_prefix: String,
    next_id: usize,
    open_groups: usize,
    /// What the document as a whole is, for `<title>`.
    name: String,
    /// What it shows, for `<desc>`.
    description: String,
    /// The fades already defined, so a colour asked for twice is one gradient.
    fades: Vec<(String, String)>,
    /// What [`SvgWriter::keep_clear`] was handed, as left, top, width and
    /// height.
    clear: Vec<(f64, f64, f64, f64)>,
    /// The factor of the scaled group being written, or nought outside one.
    scaled: f64,
}

/// How a run of text is set, beyond its ink, size and anchor.
///
/// Everything here is optional, and the default is the document's own face at
/// its regular weight with no extra spacing.
#[derive(Debug, Clone, Copy, Default)]
pub struct TextStyle<'a> {
    /// A font stack to set this text in instead of the document's.
    pub family: Option<&'a str>,
    /// A numeric weight, such as 600 for semibold.
    pub weight: Option<u16>,
    /// Extra space after every letter, in ems.
    pub tracking: f64,
}

impl SvgWriter {
    /// An empty document.
    #[must_use]
    pub fn new() -> Self {
        SvgWriter::default()
    }

    /// Asks that nothing laid over the tracks once they are drawn cross the
    /// rectangle at `x`, `y`, `w` wide and `h` tall: the key a track writes
    /// at the top of its band, a name over a mark, or the numbers under a
    /// ruler's ticks. The dashed edges of a stretch the figure shades are
    /// drawn over every track, and one struck a selection scan's `p ≤ 0.05`
    /// out.
    pub fn keep_clear(&mut self, x: f64, y: f64, w: f64, h: f64) {
        if finite(&[x, y, w, h]) && w > 0.0 && h > 0.0 {
            // Kept in the document's own pixels, which is where whatever is
            // laid over the tracks is drawn.
            let factor = if self.scaled > 0.0 { self.scaled } else { 1.0 };
            self.clear
                .push((x * factor, y * factor, w * factor, h * factor));
        }
    }

    /// The rectangles [`SvgWriter::keep_clear`] was handed, in the order it
    /// was, as left, top, width and height.
    pub fn kept_clear(&self) -> &[(f64, f64, f64, f64)] {
        &self.clear
    }

    /// An empty document whose generated ids all begin with `prefix`.
    ///
    /// An id in SVG belongs to the whole document rather than to the element
    /// carrying it, and `url(#id)` resolves to the first match anywhere in it.
    /// Two documents nested into one sheet would therefore both claim
    /// `karyon-clip-0`, and the second one's clips would silently resolve to
    /// the first one's rectangle, cropping it to the wrong band.
    /// [`Panels`](crate::Panels) hands every figure its own prefix; a document
    /// standing on its own needs none.
    pub fn with_id_prefix(prefix: impl Into<String>) -> Self {
        SvgWriter {
            id_prefix: prefix.into(),
            ..SvgWriter::default()
        }
    }

    /// A paint that fades `color` from `top` opacity at the top of whatever
    /// it fills to `bottom` at its foot, returned as the `url(#...)` to fill
    /// with.
    ///
    /// What an area under a line wears. A flat wash is the same strength at
    /// the peak as at the baseline, and it is the baseline that carries the
    /// least: the eye reads the edge, and a fade puts the colour where the
    /// line is. The gradient runs over the box of the shape it fills, so one
    /// definition serves an area of any height, and a colour asked for again
    /// gets the one already written.
    pub fn fade_down(&mut self, color: &str, top: f64, bottom: f64) -> String {
        let key = format!("{color}|{}|{}", num(top), num(bottom));
        if let Some((_, paint)) = self.fades.iter().find(|(known, _)| *known == key) {
            return paint.clone();
        }
        let id = format!("{}karyon-fade-{}", self.id_prefix, self.next_id);
        self.next_id += 1;
        let _ = write!(
            self.defs,
            r#"<linearGradient id="{id}" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="{color}" stop-opacity="{}"/><stop offset="1" stop-color="{color}" stop-opacity="{}"/></linearGradient>"#,
            num(top.clamp(0.0, 1.0)),
            num(bottom.clamp(0.0, 1.0))
        );
        let paint = format!("url(#{id})");
        self.fades.push((key, paint.clone()));
        paint
    }

    /// The next unused id, carrying whatever prefix this document was given.
    fn next_clip_id(&mut self) -> String {
        let id = format!("{}karyon-clip-{}", self.id_prefix, self.next_id);
        self.next_id += 1;
        id
    }

    /// A filled rectangle.
    pub fn rect(&mut self, x: f64, y: f64, w: f64, h: f64, fill: &str) {
        self.rect_opacity(x, y, w, h, fill, 1.0);
    }

    /// A filled rectangle with a fill opacity between 0 and 1.
    pub fn rect_opacity(&mut self, x: f64, y: f64, w: f64, h: f64, fill: &str, opacity: f64) {
        if w <= 0.0 || h <= 0.0 || !finite(&[x, y, w, h]) {
            return;
        }
        let _ = write!(
            self.body,
            r#"<rect x="{}" y="{}" width="{}" height="{}" fill="{}""#,
            num(x),
            num(y),
            num(w),
            num(h),
            fill
        );
        self.push_opacity("fill-opacity", opacity);
        self.body.push_str("/>");
    }

    /// A filled rectangle with rounded corners.
    ///
    /// The radius is clamped to half the smaller side, so a short bar becomes a
    /// lozenge rather than losing its geometry to an oversized corner.
    pub fn rect_rounded(&mut self, x: f64, y: f64, w: f64, h: f64, radius: f64, fill: &str) {
        self.rect_rounded_opacity(x, y, w, h, radius, fill, 1.0);
    }

    /// A filled rounded rectangle with explicit fill opacity.
    #[allow(clippy::too_many_arguments)]
    pub fn rect_rounded_opacity(
        &mut self,
        x: f64,
        y: f64,
        w: f64,
        h: f64,
        radius: f64,
        fill: &str,
        opacity: f64,
    ) {
        if w <= 0.0 || h <= 0.0 || !finite(&[x, y, w, h, radius]) {
            return;
        }
        let radius = radius.min(w / 2.0).min(h / 2.0).max(0.0);
        if radius <= 0.05 {
            return self.rect_opacity(x, y, w, h, fill, opacity);
        }
        let _ = write!(
            self.body,
            r#"<rect x="{}" y="{}" width="{}" height="{}" rx="{}" fill="{}""#,
            num(x),
            num(y),
            num(w),
            num(h),
            num(radius),
            fill
        );
        self.push_opacity("fill-opacity", opacity);
        self.body.push_str("/>");
    }

    /// A filled circle with a ring in the surface colour around it.
    ///
    /// The ring is what keeps overlapping markers legible: two dots on top of
    /// each other read as two dots rather than one blob, and a dot sitting on
    /// its own stem stays a dot. It is spacing, not decoration, which is why it
    /// wears the page colour rather than a darker shade of the mark.
    pub fn circle_ringed(&mut self, cx: f64, cy: f64, r: f64, fill: &str, ring: &str, width: f64) {
        if r <= 0.0 || !finite(&[cx, cy, r]) {
            return;
        }
        if width > 0.0 && ring != "none" {
            self.circle(cx, cy, r + width, ring);
        }
        self.circle(cx, cy, r, fill);
    }

    /// A straight line.
    pub fn line(&mut self, x1: f64, y1: f64, x2: f64, y2: f64, stroke: &str, width: f64) {
        self.line_pattern(x1, y1, x2, y2, stroke, width, LinePattern::Solid);
    }

    /// A straight line with a colour-independent stroke pattern.
    #[allow(clippy::too_many_arguments)]
    pub fn line_pattern(
        &mut self,
        x1: f64,
        y1: f64,
        x2: f64,
        y2: f64,
        stroke: &str,
        width: f64,
        pattern: LinePattern,
    ) {
        if !finite(&[x1, y1, x2, y2]) {
            return;
        }
        let _ = write!(
            self.body,
            r#"<line x1="{}" y1="{}" x2="{}" y2="{}" stroke="{}" stroke-width="{}""#,
            num(x1),
            num(y1),
            num(x2),
            num(y2),
            stroke,
            num(width)
        );
        self.push_pattern(pattern);
        self.body.push_str("/>");
    }

    /// A filled circle.
    pub fn circle(&mut self, cx: f64, cy: f64, r: f64, fill: &str) {
        if r <= 0.0 || !finite(&[cx, cy, r]) {
            return;
        }
        let _ = write!(
            self.body,
            r#"<circle cx="{}" cy="{}" r="{}" fill="{}"/>"#,
            num(cx),
            num(cy),
            num(r),
            fill
        );
    }

    /// A categorical point, whose shape can carry identity alongside colour.
    pub fn symbol(&mut self, cx: f64, cy: f64, r: f64, symbol: Symbol, fill: &str) {
        if r <= 0.0 || !finite(&[cx, cy, r]) {
            return;
        }
        match symbol {
            Symbol::Circle => self.circle(cx, cy, r, fill),
            Symbol::Square => self.rect(cx - r, cy - r, r * 2.0, r * 2.0, fill),
            Symbol::Diamond => self.polygon(
                &[(cx, cy - r), (cx + r, cy), (cx, cy + r), (cx - r, cy)],
                fill,
            ),
            Symbol::Triangle => self.polygon(
                &[
                    (cx, cy - r),
                    (cx + r * 0.95, cy + r * 0.75),
                    (cx - r * 0.95, cy + r * 0.75),
                ],
                fill,
            ),
        }
    }

    /// A categorical point separated from overlapping marks by a surface ring.
    #[allow(clippy::too_many_arguments)]
    pub fn symbol_ringed(
        &mut self,
        cx: f64,
        cy: f64,
        r: f64,
        symbol: Symbol,
        fill: &str,
        ring: &str,
        width: f64,
    ) {
        if width > 0.0 && ring != "none" {
            self.symbol(cx, cy, r + width, symbol, ring);
        }
        self.symbol(cx, cy, r, symbol, fill);
    }

    /// A filled polygon through `points`.
    pub fn polygon(&mut self, points: &[(f64, f64)], fill: &str) {
        if points.len() < 3 {
            return;
        }
        let Some(list) = point_list(points) else {
            return;
        };
        let _ = write!(self.body, r#"<polygon points="{list}" fill="{fill}"/>"#);
    }

    /// A filled polygon with an edge of its own, in one element.
    ///
    /// The caller insets the points by half the edge when the outer boundary
    /// has to stay where an unedged polygon would put it.
    pub fn polygon_edged(&mut self, points: &[(f64, f64)], fill: &str, stroke: &str, width: f64) {
        if points.len() < 3 || !finite(&[width]) {
            return;
        }
        let Some(list) = point_list(points) else {
            return;
        };
        let _ = write!(
            self.body,
            r#"<polygon points="{list}" fill="{fill}" stroke="{stroke}" stroke-width="{}" stroke-linejoin="round"/>"#,
            num(width)
        );
    }

    /// An open stroked polyline through `points`.
    pub fn polyline(&mut self, points: &[(f64, f64)], stroke: &str, width: f64) {
        self.polyline_pattern(points, stroke, width, LinePattern::Solid);
    }

    /// An open stroked polyline with a colour-independent pattern.
    pub fn polyline_pattern(
        &mut self,
        points: &[(f64, f64)],
        stroke: &str,
        width: f64,
        pattern: LinePattern,
    ) {
        if points.len() < 2 {
            return;
        }
        let Some(list) = point_list(points) else {
            return;
        };
        let _ = write!(
            self.body,
            r#"<polyline points="{}" fill="none" stroke="{}" stroke-width="{}" stroke-linejoin="round""#,
            list,
            stroke,
            num(width)
        );
        self.push_pattern(pattern);
        self.body.push_str("/>");
    }

    /// A filled rounded rectangle with an edge of its own, in one element.
    ///
    /// The stroke is centred on the geometry, so the box is inset by half the
    /// edge to keep the outer boundary where an unedged box of the same size
    /// would put it.
    #[allow(clippy::too_many_arguments)]
    pub fn rect_rounded_edged(
        &mut self,
        x: f64,
        y: f64,
        w: f64,
        h: f64,
        radius: f64,
        fill: &str,
        stroke: &str,
        width: f64,
    ) {
        if w <= 0.0 || h <= 0.0 || !finite(&[x, y, w, h, radius, width]) {
            return;
        }
        let inset = (width / 2.0).min(w / 2.0).min(h / 2.0).max(0.0);
        let (x, y, w, h) = (x + inset, y + inset, w - 2.0 * inset, h - 2.0 * inset);
        let radius = (radius - inset).min(w / 2.0).min(h / 2.0).max(0.0);
        let _ = write!(
            self.body,
            r#"<rect x="{}" y="{}" width="{}" height="{}""#,
            num(x),
            num(y),
            num(w.max(0.0)),
            num(h.max(0.0)),
        );
        if radius > 0.05 {
            let _ = write!(self.body, r#" rx="{}""#, num(radius));
        }
        let _ = write!(
            self.body,
            r#" fill="{}" stroke="{}" stroke-width="{}"/>"#,
            fill,
            stroke,
            num(width)
        );
    }

    /// An outlined rectangle with no fill.
    pub fn rect_outline(&mut self, x: f64, y: f64, w: f64, h: f64, stroke: &str, width: f64) {
        if w <= 0.0 || h <= 0.0 || !finite(&[x, y, w, h]) {
            return;
        }
        let _ = write!(
            self.body,
            r#"<rect x="{}" y="{}" width="{}" height="{}" fill="none" stroke="{}" stroke-width="{}"/>"#,
            num(x),
            num(y),
            num(w),
            num(h),
            stroke,
            num(width)
        );
    }

    /// An outlined path with no fill, for a shape that contains other shapes.
    pub fn path_stroked(&mut self, d: &str, stroke: &str, width: f64) {
        self.path_stroked_pattern(d, stroke, width, LinePattern::Solid);
    }

    /// An outlined path with a colour-independent stroke pattern.
    pub fn path_stroked_pattern(
        &mut self,
        d: &str,
        stroke: &str,
        width: f64,
        pattern: LinePattern,
    ) {
        if d.is_empty() {
            return;
        }
        let _ = write!(
            self.body,
            r#"<path d="{}" fill="none" stroke="{}" stroke-width="{}""#,
            d,
            stroke,
            num(width)
        );
        self.push_pattern(pattern);
        self.body.push_str("/>");
    }

    /// Opens a group clipped to an arbitrary path, for shapes a rectangle
    /// cannot describe. Pair it with [`SvgWriter::end_group`].
    pub fn begin_clip_path(&mut self, d: &str) {
        let id = self.next_clip_id();
        let _ = write!(
            self.defs,
            r#"<clipPath id="{id}"><path d="{d}"/></clipPath>"#
        );
        let _ = write!(self.body, r#"<g clip-path="url(#{id})">"#);
        self.open_groups += 1;
    }

    /// A filled path from a ready-made `d` attribute.
    pub fn path(&mut self, d: &str, fill: &str, opacity: f64) {
        if d.is_empty() {
            return;
        }
        let _ = write!(self.body, r#"<path d="{d}" fill="{fill}""#);
        self.push_opacity("fill-opacity", opacity);
        self.body.push_str("/>");
    }

    /// A text label. `y` is the text baseline, not its centre or its top.
    pub fn text(&mut self, x: f64, y: f64, content: &str, fill: &str, size: f64, anchor: Anchor) {
        self.write_text(x, y, content, Ink { fill, size, anchor }, false);
    }

    /// A text label set in another face, weight or spacing than the document's.
    #[allow(clippy::too_many_arguments)]
    pub fn text_styled(
        &mut self,
        x: f64,
        y: f64,
        content: &str,
        fill: &str,
        size: f64,
        anchor: Anchor,
        style: TextStyle<'_>,
    ) {
        if content.is_empty() || size <= 0.0 || !finite(&[x, y, size]) {
            return;
        }
        let _ = write!(
            self.body,
            r#"<text x="{}" y="{}" fill="{}" font-size="{}" text-anchor="{}""#,
            num(x),
            num(y),
            fill,
            num(size),
            anchor.as_str()
        );
        if let Some(family) = style.family {
            let _ = write!(self.body, r#" font-family="{}""#, escape(family));
        }
        if let Some(weight) = style.weight {
            let _ = write!(self.body, r#" font-weight="{weight}""#);
        }
        if style.tracking.is_finite() && style.tracking != 0.0 {
            let _ = write!(self.body, r#" letter-spacing="{}em""#, num(style.tracking));
        }
        let _ = write!(self.body, ">{}</text>", escape(content));
    }

    /// A bold text label, for titles and for letters that must read at speed.
    pub fn text_bold(
        &mut self,
        x: f64,
        y: f64,
        content: &str,
        fill: &str,
        size: f64,
        anchor: Anchor,
    ) {
        self.write_text(x, y, content, Ink { fill, size, anchor }, true);
    }

    /// A text label with a halo of `halo` behind its letters, for a label
    /// that has to stay legible over marks it cannot move out of the way of.
    ///
    /// Written as two elements, the halo stroked under the letters and the
    /// letters over it, rather than with `paint-order`, which SVG 1.1 does not
    /// have and some editors still ignore.
    #[allow(clippy::too_many_arguments)]
    pub fn text_haloed(
        &mut self,
        x: f64,
        y: f64,
        content: &str,
        fill: &str,
        halo: &str,
        size: f64,
        anchor: Anchor,
        bold: bool,
    ) {
        if content.is_empty() || size <= 0.0 || !finite(&[x, y, size]) {
            return;
        }
        let _ = write!(
            self.body,
            r#"<text x="{}" y="{}" fill="{halo}" stroke="{halo}" stroke-width="{}" stroke-linejoin="round" font-size="{}" text-anchor="{}" aria-hidden="true""#,
            num(x),
            num(y),
            num((size * 0.28).max(1.5)),
            num(size),
            anchor.as_str()
        );
        if bold {
            self.body.push_str(r#" font-weight="bold""#);
        }
        let _ = write!(self.body, ">{}</text>", escape(content));
        self.write_text(x, y, content, Ink { fill, size, anchor }, bold);
    }

    fn write_text(&mut self, x: f64, y: f64, content: &str, ink: Ink<'_>, bold: bool) {
        // A track that derives its label size from the theme can arrive here
        // with a size at or below zero, and `font-size` is a length SVG does
        // not allow to be negative. Dropping matches `glyph`, and the element
        // would have drawn nothing anyway.
        if content.is_empty() || ink.size <= 0.0 || !finite(&[x, y, ink.size]) {
            return;
        }
        let _ = write!(
            self.body,
            r#"<text x="{}" y="{}" fill="{}" font-size="{}" text-anchor="{}""#,
            num(x),
            num(y),
            ink.fill,
            num(ink.size),
            ink.anchor.as_str()
        );
        if bold {
            self.body.push_str(r#" font-weight="bold""#);
        }
        let _ = write!(self.body, ">{}</text>", escape(content));
    }

    /// A single glyph stretched to fill an exact box.
    ///
    /// This is what a sequence logo is made of, and it is the one place where
    /// text has to obey a geometry rather than a font size. `width` is enforced
    /// with `textLength`, so the renderer does the horizontal fitting and the
    /// result does not depend on this crate guessing font metrics. Height comes
    /// from the caller choosing `font_size` against the cap height ratio of the
    /// theme, and `baseline` is the bottom of the box.
    ///
    /// Symbols with descenders (`g`, `y`, `p`) hang below the baseline by
    /// design; a logo of uppercase letters sits exactly in its box.
    pub fn glyph(
        &mut self,
        x: f64,
        baseline: f64,
        width: f64,
        font_size: f64,
        content: &str,
        fill: &str,
    ) {
        if content.is_empty() || width <= 0.0 || font_size <= 0.0 || !finite(&[x, baseline]) {
            return;
        }
        let _ = write!(
            self.body,
            r#"<text x="{}" y="{}" font-size="{}" fill="{}" textLength="{}" lengthAdjust="spacingAndGlyphs" font-weight="bold">{}</text>"#,
            num(x),
            num(baseline),
            num(font_size),
            fill,
            num(width),
            escape(content)
        );
    }

    /// A text label turned about its own anchor point.
    ///
    /// `degrees` runs clockwise, so -90 stands a label on end reading upwards,
    /// which is how a column gets a caption wider than the column.
    pub fn text_rotated(
        &mut self,
        at: (f64, f64),
        degrees: f64,
        content: &str,
        fill: &str,
        size: f64,
        anchor: Anchor,
    ) {
        let (x, y) = at;
        // Same reason as `write_text`: `font-size` is a length that cannot be
        // negative, and this path writes its own.
        if content.is_empty() || size <= 0.0 || !finite(&[x, y, degrees, size]) {
            return;
        }
        let _ = write!(
            self.body,
            r#"<text x="0" y="0" transform="translate({} {}) rotate({})" fill="{}" font-size="{}" text-anchor="{}">{}</text>"#,
            num(x),
            num(y),
            num(degrees),
            fill,
            num(size),
            anchor.as_str(),
            escape(content)
        );
    }

    /// Opens a group clipped to a rectangle. Pair it with [`SvgWriter::end_group`].
    pub fn begin_clip(&mut self, x: f64, y: f64, w: f64, h: f64) {
        let id = self.next_clip_id();
        let _ = write!(
            self.defs,
            r#"<clipPath id="{}"><rect x="{}" y="{}" width="{}" height="{}"/></clipPath>"#,
            id,
            num(x),
            num(y),
            num(w.max(0.0)),
            num(h.max(0.0))
        );
        let _ = write!(self.body, r#"<g clip-path="url(#{id})">"#);
        self.open_groups += 1;
    }

    /// Opens a group everything in which is drawn `factor` times as large,
    /// from the top left corner of the document, closed by
    /// [`SvgWriter::end_scaled`]. A factor of one writes nothing, so a figure
    /// at the plain scale is the document it would be without the group.
    pub(crate) fn begin_scaled(&mut self, factor: f64) {
        self.scaled = factor;
        if factor != 1.0 {
            // Six decimals rather than the three of a length: this one is
            // multiplied by a coordinate, and the last of three decimals is
            // half a pixel at the far end of a wide figure.
            let written = format!("{factor:.6}");
            let written = written.trim_end_matches('0').trim_end_matches('.');
            let _ = write!(self.body, r#"<g transform="scale({written})">"#);
            self.open_groups += 1;
        }
    }

    /// Closes the group [`SvgWriter::begin_scaled`] opened.
    pub(crate) fn end_scaled(&mut self) {
        if self.scaled != 1.0 {
            self.end_group();
        }
        self.scaled = 0.0;
    }

    /// Opens a group carrying a tooltip, closed by [`SvgWriter::end_group`].
    ///
    /// A `<title>` as the first child of a group is what a browser shows when a
    /// pointer rests anywhere inside it, and what a screen reader announces.
    /// That is SVG 1.1 and not an extension: it needs no script, nothing is
    /// fetched to render it, and Inkscape and Illustrator both keep it, so a
    /// figure that gains one has given up none of what it promised.
    ///
    /// A group rather than a `<title>` inside the shape, because most glyphs
    /// here are more than one shape. A gene is an arrow and its name, a variant
    /// is a stem and a head, and a tooltip on half of one is worse than none.
    ///
    /// An empty `text` opens a plain group, so a caller with nothing to say
    /// stays balanced against its own [`SvgWriter::end_group`] without paying
    /// for an empty element.
    ///
    /// ```
    /// use karyon::SvgWriter;
    ///
    /// let mut svg = SvgWriter::new();
    /// svg.begin_titled("rpoB, 759,807 to 763,325, forward");
    /// svg.rect(10.0, 10.0, 100.0, 12.0, "#0072b2");
    /// svg.end_group();
    ///
    /// let out = svg.finish(200.0, 40.0, "#ffffff", "Helvetica");
    /// assert!(out.contains("<title>rpoB, 759,807 to 763,325, forward</title>"));
    /// ```
    pub fn begin_titled(&mut self, text: &str) {
        if text.is_empty() {
            self.body.push_str("<g>");
        } else {
            let _ = write!(self.body, "<g><title>{}</title>", escape(text));
        }
        self.open_groups += 1;
    }

    /// The same group, but transparent to the pointer.
    ///
    /// A `<title>` resolves to the innermost group under the pointer, so a
    /// translucent shape drawn over data takes every hover inside its own
    /// footprint and the data underneath can never be reached. That is the
    /// wrong way round when the shape on top is decoration: the region marker
    /// on an ideogram says where the figure is looking, and the bands beneath
    /// it are what a reader is pointing at.
    ///
    /// `pointer-events="none"` hands the hover back to the shapes below while
    /// leaving the title where a screen reader still finds it, which is why
    /// this is a group attribute rather than a dropped title.
    ///
    /// ```
    /// use karyon::SvgWriter;
    ///
    /// let mut svg = SvgWriter::new();
    /// svg.begin_titled_inert("region shown, 1 to 1,000");
    /// svg.rect(10.0, 10.0, 100.0, 12.0, "#d7263d");
    /// svg.end_group();
    ///
    /// let out = svg.finish(200.0, 40.0, "#ffffff", "Helvetica");
    /// assert!(out.contains(r#"<g pointer-events="none">"#));
    /// ```
    pub fn begin_titled_inert(&mut self, text: &str) {
        self.body.push_str(r#"<g pointer-events="none">"#);
        if !text.is_empty() {
            let _ = write!(self.body, "<title>{}</title>", escape(text));
        }
        self.open_groups += 1;
    }

    /// Names the document as a whole, for its `<title>` and `<desc>`.
    ///
    /// These are the first two children of the root element, which is where a
    /// screen reader looks and what a browser shows as the tooltip of the
    /// figure itself. Passing an empty string for either leaves that element
    /// out rather than writing an empty one.
    pub fn describe(&mut self, name: &str, description: &str) {
        self.name = name.to_string();
        self.description = description.to_string();
    }

    /// Closes the innermost open group.
    pub fn end_group(&mut self) {
        if self.open_groups == 0 {
            return;
        }
        self.open_groups -= 1;
        self.body.push_str("</g>");
    }

    /// Wraps everything written so far into a standalone SVG document.
    #[must_use = "the finished document is returned and nothing else holds it"]
    pub fn finish(
        mut self,
        width: f64,
        height: f64,
        background: &str,
        font_family: &str,
    ) -> String {
        while self.open_groups > 0 {
            self.end_group();
        }
        // The header is small and the body can be tens of megabytes, so the
        // header is built on its own and the body is kept where it is. Writing
        // the header into a fresh buffer and then copying the body in after it
        // held two whole copies of the document at once, which on a fifty
        // megabyte figure is fifty megabytes of peak nobody needed.
        let mut out = String::with_capacity(self.defs.len() + 512);
        // `role="img"` and `aria-labelledby` are what make an assistive
        // technology read the title and the description instead of walking
        // several thousand rectangles that mean nothing one at a time.
        let title_id = format!("{}karyon-title", self.id_prefix);
        let desc_id = format!("{}karyon-desc", self.id_prefix);
        let mut labels = String::new();
        if !self.name.is_empty() {
            labels.push_str(&title_id);
        }
        if !self.description.is_empty() {
            if !labels.is_empty() {
                labels.push(' ');
            }
            labels.push_str(&desc_id);
        }
        let accessible = if labels.is_empty() {
            String::new()
        } else {
            format!(r#" role="img" aria-labelledby="{labels}""#)
        };
        let _ = write!(
            out,
            r#"<svg xmlns="http://www.w3.org/2000/svg" width="{}" height="{}" viewBox="0 0 {} {}" font-family="{}"{}>"#,
            num(width),
            num(height),
            num(width),
            num(height),
            escape(font_family),
            accessible
        );
        // First two children, which is where the specification puts them.
        if !self.name.is_empty() {
            let _ = write!(
                out,
                r#"<title id="{}">{}</title>"#,
                title_id,
                escape(&self.name)
            );
        }
        if !self.description.is_empty() {
            let _ = write!(
                out,
                r#"<desc id="{}">{}</desc>"#,
                desc_id,
                escape(&self.description)
            );
        }
        if !self.defs.is_empty() {
            let _ = write!(out, "<defs>{}</defs>", self.defs);
        }
        if background != "none" {
            let _ = write!(
                out,
                r#"<rect x="0" y="0" width="{}" height="{}" fill="{}"/>"#,
                num(width),
                num(height),
                background
            );
        }
        // The body is moved rather than copied, and the header is pushed in
        // front of it. `insert_str` shifts the body inside its own allocation
        // whenever the spare capacity a growing `String` already has is enough
        // for the header, which for a header of a few hundred bytes it almost
        // always is.
        let mut document = std::mem::take(&mut self.body);
        document.reserve(out.len() + 6);
        document.insert_str(0, &out);
        document.push_str("</svg>");
        document
    }

    /// The definitions and the elements written so far, without the wrapper.
    ///
    /// [`Panels`](crate::Panels) has to interleave text of its own with
    /// figures it did not draw, so it takes the pieces and assembles the
    /// document itself rather than splicing into a finished one.
    pub(crate) fn into_parts(mut self) -> (String, String) {
        while self.open_groups > 0 {
            self.end_group();
        }
        (self.defs, self.body)
    }

    fn push_opacity(&mut self, attr: &str, opacity: f64) {
        if opacity < 1.0 && opacity.is_finite() {
            let _ = write!(self.body, r#" {}="{}""#, attr, num(opacity.max(0.0)));
        }
    }

    fn push_pattern(&mut self, pattern: LinePattern) {
        if let Some(dashes) = pattern.dasharray() {
            let _ = write!(self.body, r#" stroke-dasharray="{dashes}""#);
        }
    }
}

/// Formats a coordinate compactly: at most three decimals, no trailing zeros.
///
/// SVG files of a genome-wide figure are mostly digits, so this is the single
/// biggest lever on output size.
#[must_use]
pub fn num(v: f64) -> String {
    if !v.is_finite() {
        return "0".to_string();
    }
    // Scaling by a thousand overflows to infinity above `f64::MAX / 1000`, and
    // `format!` would then write the literal `inf` into the document. A finite
    // value that large has an ulp far wider than one, so it is already an
    // integer and rounding it to three decimals is the identity.
    let scaled = v * 1000.0;
    let rounded = if scaled.is_finite() {
        scaled.round() / 1000.0
    } else {
        v
    };
    if rounded == rounded.trunc() && rounded.abs() < 1e15 {
        format!("{}", rounded as i64)
    } else {
        format!("{rounded}")
    }
}

/// A number rounded to `decimals` places, written for a person to read.
///
/// This existed five times over, once per module that wanted it, and exactly
/// one of the five had learnt that a value can be `NaN`. That is what a copy
/// costs: a fix reaches the copy the bug was found in and stops there.
///
/// It differs from [`num`] in three ways, and each is the difference between
/// an attribute and a sentence. The rounding is the caller's rather than the
/// page's. A value past two to the fifty-third is written as an exponent,
/// because `format!` spelling one out in full produces three hundred digits of
/// which sixteen were measured. And a value that is not a number says so
/// rather than becoming nought: an attribute has no way to write `NaN` and a
/// shape has to go somewhere, but a label has a reader, and telling them
/// nothing was measured is different from telling them nought was.
#[must_use]
pub fn text_rounded(value: f64, decimals: u32) -> String {
    if !value.is_finite() {
        return format!("{value}");
    }
    const EXACT_INTEGERS: f64 = (1u64 << 53) as f64;
    if value.abs() >= EXACT_INTEGERS {
        return format!("{value:e}");
    }
    let factor = 10f64.powi(decimals as i32);
    let rounded = (value * factor).round() / factor;
    if rounded == rounded.trunc() {
        format!("{}", rounded as i64)
    } else {
        format!("{rounded}")
    }
}

/// A number at whatever precision it has, written for a person to read.
///
/// The sibling of [`text_rounded`] for the case where rounding would be a lie:
/// a latitude the caller supplied is theirs to however many places they gave
/// it, and quietly dropping the fourth would move the sample. The two guards
/// are the same, and the reason for the upper one is sharper here, since
/// nothing rounds first: `f64::MAX` reaches the page as three hundred and nine
/// digits unless something stops it.
#[must_use]
pub fn text_exact(value: f64) -> String {
    if !value.is_finite() {
        return format!("{value}");
    }
    const EXACT_INTEGERS: f64 = (1u64 << 53) as f64;
    const READABLE_FLOOR: f64 = 1e-3;
    let magnitude = value.abs();
    if magnitude != 0.0 && !(READABLE_FLOOR..EXACT_INTEGERS).contains(&magnitude) {
        return format!("{value:e}");
    }
    value.to_string()
}

/// Escapes the five XML metacharacters, and drops the characters XML has no
/// way to write at all.
///
/// Sequence names and feature names come from user files and routinely contain
/// `&` and `<`, so nothing reaches the output without passing through here.
///
/// A name that carries a stray control byte is a harder case than an `&`: XML
/// 1.0 §2.2 admits only tab, newline and carriage return below `U+0020`, and a
/// numeric character reference cannot encode the others either. Such a
/// character is dropped, because the alternative is a document no parser will
/// open over a byte that would have drawn nothing.
#[must_use]
pub fn escape(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    for c in text.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            // Outside XML 1.0's `Char` production, so not writable at all.
            // Surrogates need no arm here: a Rust `str` cannot hold one.
            c if (c < '\u{20}' && c != '\t' && c != '\n' && c != '\r')
                || c == '\u{fffe}'
                || c == '\u{ffff}' => {}
            _ => out.push(c),
        }
    }
    out
}

/// Advance width of a string, used to reserve room and to decide whether a
/// label fits where it is going.
///
/// The default font stack leads with Inter and falls back to Liberation Sans,
/// Arial and Helvetica, and the page that draws the text decides which of them
/// it has. So each character is measured as the wider of the two designs, and
/// text never runs past the room made for it in whichever one draws it; in the
/// narrower one it has a little room to spare. Measured one character at a
/// time rather than with one flat width, because a flat width under-reserves
/// for a run of capitals by about a fifth, which is precisely what a column of
/// sample accessions is, and a label that overruns its room gets clipped.
///
/// The faces it is measured against include Helvetica and Arial, whose
/// widths Liberation Sans shares, so it is never narrower than the face a PDF
/// sets the text in either. Beyond printable ASCII the
/// characters karyon writes itself, such as the ellipsis, the multiplication
/// sign and omega, have widths of their own. Any other falls back to six
/// tenths of an em, a little wider than most accented lowercase letters draw
/// at the regular weight. An accented capital draws wider than that, an `Ö`
/// at 778 thousandths in Helvetica, and so does a lowercase one set bold, at
/// 611 in Helvetica-Bold, so those are measured short.
///
/// Text set in a heavier weight is measured with [`text_width_strong`], and
/// numbers in the monospaced stack with [`mono_width`].
#[must_use]
pub fn text_width(text: &str, font_size: f64) -> f64 {
    measure(text, font_size, false)
}

/// [`text_width`] for text set semibold or bold, which is wider in Inter.
///
/// Titles and track names are set heavier than the numbers around them, and
/// measured as the light weight they ran up to a twentieth past their room.
/// Never narrower than Helvetica-Bold, whose widths Arial Bold and
/// Liberation Sans Bold share, the face a PDF sets a bold label in.
#[must_use]
pub fn text_width_strong(text: &str, font_size: f64) -> f64 {
    measure(text, font_size, true)
}

/// Advance width of a string in the monospaced stack: six tenths of an em a
/// character, which JetBrains Mono, Liberation Mono and Menlo all share.
#[must_use]
pub fn mono_width(text: &str, font_size: f64) -> f64 {
    0.6 * font_size * text.chars().count() as f64
}

fn measure(text: &str, font_size: f64, strong: bool) -> f64 {
    let per_mille: f64 = text.chars().map(|c| f64::from(advance(c, strong))).sum();
    per_mille / 1000.0 * font_size
}

/// The width one character is measured at, in thousandths of an em.
fn advance(c: char, strong: bool) -> u16 {
    let index = c as u32;
    if (32..127).contains(&index) {
        let widths = if strong {
            &STRONG_WIDTHS
        } else {
            &REGULAR_WIDTHS
        };
        return widths[index as usize - 32];
    }
    match BEYOND_ASCII.iter().find(|(known, _, _)| *known == c) {
        Some((_, regular, bold)) => {
            if strong {
                *bold
            } else {
                *regular
            }
        }
        None => 600,
    }
}

/// `text` at the largest size down to `smallest` that fits `room`, and only
/// then cut short with an ellipsis at that size.
///
/// A category inside a coloured cell is read as a word or not at all, and a
/// point less type costs far less than the end of the word: "Wastewat…" beside
/// "Human" is a figure that looks broken.
#[must_use]
pub fn fit_text_shrinking(text: &str, room: f64, font_size: f64, smallest: f64) -> (String, f64) {
    let smallest = smallest.min(font_size);
    let mut size = font_size;
    while size > smallest && text_width(text, size) > room {
        size = (size - 0.5).max(smallest);
    }
    (fit_text(text, room, size), size)
}

/// Fits visible text to `room`, using one ellipsis while preserving the full
/// source string for callers to expose through a tooltip or accessible label.
#[must_use]
pub fn fit_text(text: &str, room: f64, font_size: f64) -> String {
    if font_size <= 0.0 {
        return String::new();
    }
    fit_text_by(text, room, |candidate| text_width(candidate, font_size))
}

/// [`fit_text`] for text measured some other way: set heavier, spaced out or
/// in the monospaced stack, where the regular measure would say it fits when
/// it does not.
pub fn fit_text_by(text: &str, room: f64, measure: impl Fn(&str) -> f64) -> String {
    if text.is_empty() || room <= 0.0 {
        return String::new();
    }
    if measure(text) <= room {
        return text.to_string();
    }
    let ellipsis = "\u{2026}";
    if measure(ellipsis) > room {
        return String::new();
    }
    let mut chars: Vec<char> = text.chars().collect();
    while !chars.is_empty() {
        chars.pop();
        let mut candidate: String = chars.iter().collect();
        candidate.push_str(ellipsis);
        if measure(&candidate) <= room {
            return candidate;
        }
    }
    ellipsis.to_string()
}

/// Advance widths for printable ASCII, in thousandths of an em, starting at
/// the space character: for each, the wider of Helvetica (which Arial and
/// Liberation Sans share) and Inter at its regular weight. Inter's were
/// measured in a browser from the font the documentation site serves, one
/// character at a time at 1000 pixels.
const REGULAR_WIDTHS: [u16; 95] = [
    281, 288, 466, 633, 642, 982, 667, 300, 365, 365, 501, 662, 288, 460, 288,
    360, // ' ' to '/'
    631, 556, 610, 618, 646, 593, 620, 566, 619, 620, 288, 302, 662, 662, 662,
    556, // '0' to '?'
    1015, 690, 667, 730, 722, 667, 611, 778, 743, 278, 571, 672, 565, 903, 753,
    778, // '@' to 'O'
    667, 778, 722, 667, 646, 744, 690, 985, 682, 679, 629, 365, 360, 365, 471,
    556, // 'P' to '_'
    333, 562, 612, 571, 612, 583, 370, 613, 591, 242, 242, 549, 242, 876, 591,
    600, // '`' to 'o'
    612, 612, 376, 528, 327, 591, 562, 818, 546, 562, 552, 426, 333, 426, 662, // 'p' to '~'
];

/// As [`REGULAR_WIDTHS`], with Inter's semibold widths and Helvetica-Bold's in
/// the running as well. The site asks for Inter at 400 and 700 only, so a
/// semibold is drawn at 700, and those are the widths measured. Helvetica-Bold,
/// whose widths Arial Bold shares, is what a PDF sets bold text in, and it is
/// the widest of them for nine characters, `& ? B K L ^ i j l`: measured
/// without it, "Bill" set bold ran a twentieth past its room and "?" nearly a
/// tenth.
const STRONG_WIDTHS: [u16; 95] = [
    281, 338, 552, 649, 655, 1015, 722, 339, 377, 377, 559, 679, 334, 468, 334,
    388, // ' ' to '/'
    674, 556, 630, 645, 676, 622, 650, 581, 651, 650, 334, 343, 679, 679, 679,
    611, // '0' to '?'
    1016, 747, 722, 740, 722, 667, 611, 778, 747, 281, 584, 722, 611, 932, 762,
    778, // '@' to 'O'
    667, 778, 722, 667, 668, 744, 747, 1038, 738, 731, 664, 377, 388, 377, 584,
    556, // 'P' to '_'
    365, 581, 630, 588, 630, 596, 398, 632, 623, 278, 278, 580, 278, 912, 622,
    613, // '`' to 'o'
    630, 630, 407, 560, 366, 623, 600, 850, 580, 602, 573, 469, 372, 469, 679, // 'p' to '~'
];

/// The characters beyond ASCII that karyon writes itself, each with its width
/// at the regular weight and set strong, in thousandths of an em.
///
/// Each is the widest of Inter (at 400, and at the 700 a semibold is drawn
/// at), of Arial as a browser draws it, which is also how wide Liberation
/// Sans draws it in a PDF, and of the face a PDF set it in before it embedded
/// Liberation: Helvetica or Helvetica-Bold for the five WinAnsi has, and
/// Symbol, which has no bold, for omega, the three relations and the arrow.
/// Arial is the widest for the middle dot, 333 where Helvetica's is 278, for
/// the arrow, and for omega set bold. Inter's were measured as the ASCII
/// tables were, in a browser at 1000 pixels from the font the documentation
/// site serves; that font leaves out the relations and the arrow, which were
/// measured from the same font cut down to them. Given the 600 any other
/// character is, a label cut short could run four tenths of an em past its
/// room, since Helvetica and Arial draw the ellipsis a whole em wide, and an
/// arrow or an omega could overrun as well.
pub(crate) const BEYOND_ASCII: [(char, u16, u16); 10] = [
    ('\u{00b2}', 442, 460),   // superscript two: Inter, Inter
    ('\u{00b7}', 333, 334),   // middle dot: Arial, Inter
    ('\u{00d7}', 662, 679),   // multiplication sign: Inter, Inter
    ('\u{03c9}', 805, 845),   // omega: Inter, Arial
    ('\u{2013}', 556, 556),   // en dash: Helvetica, Helvetica-Bold
    ('\u{2026}', 1000, 1002), // ellipsis: Helvetica, Inter
    ('\u{2192}', 1000, 1000), // rightwards arrow: Arial, Arial
    ('\u{2248}', 662, 679),   // almost equal to: Inter, Inter
    ('\u{2264}', 662, 679),   // less than or equal to: Inter, Inter
    ('\u{2265}', 662, 679),   // greater than or equal to: Inter, Inter
];

/// A number inside a range, or a fallback when it is not a number at all.
///
/// Two of these existed, one in the tree track and one in the map, differing
/// only in whether the upper end was named. Almost every setting a drawing
/// takes is a length, an angle or a fraction, and none of those has a sensible
/// reading for `NaN`: this is the one answer to what happens then, so a setter
/// says what it accepts in one line rather than deciding it privately.
///
/// ```
/// use karyon::svg::finite_within;
///
/// assert_eq!(finite_within(0.5, 0.0, 1.0, 0.25), 0.5);
/// assert_eq!(finite_within(9.0, 0.0, 1.0, 0.25), 1.0);
/// assert_eq!(finite_within(f64::NAN, 0.0, 1.0, 0.25), 0.25);
/// ```
#[must_use]
pub fn finite_within(value: f64, minimum: f64, maximum: f64, fallback: f64) -> f64 {
    if value.is_finite() {
        value.clamp(minimum, maximum)
    } else {
        fallback
    }
}

fn finite(values: &[f64]) -> bool {
    values.iter().all(|v| v.is_finite())
}

fn point_list(points: &[(f64, f64)]) -> Option<String> {
    let mut list = String::with_capacity(points.len() * 12);
    for (x, y) in points {
        if !x.is_finite() || !y.is_finite() {
            return None;
        }
        if !list.is_empty() {
            list.push(' ');
        }
        let _ = write!(list, "{},{}", num(*x), num(*y));
    }
    Some(list)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_number_a_reader_sees_does_not_run_to_three_hundred_digits() {
        // `num` writes a coordinate and stays plain on purpose. The same
        // function was writing scale bar and support labels, where a value
        // past 2^53 came out as the formatter's full expansion. Below that the
        // two have to agree to the byte, or every committed figure moves.
        for ordinary in [0.0, -0.0, 0.1, 1.0, -12.3456, 1e14, 9.007e15_f64 - 1e9] {
            assert_eq!(text_rounded(ordinary, 3), num(ordinary), "at {ordinary}");
        }
        for extreme in [f64::MAX, f64::MIN, 1e300, -1e300] {
            let text = text_rounded(extreme, 3);
            let longest = text
                .split(|c: char| !c.is_ascii_digit())
                .map(str::len)
                .max()
                .unwrap_or(0);
            assert!(longest <= 20, "{extreme} came out as {text}");
        }
        // A label says what it got. `num` writes "0" because an attribute
        // cannot spell NaN; a reader can be told.
        assert_eq!(text_rounded(f64::NAN, 2), "NaN");
        assert_eq!(text_exact(f64::NAN), "NaN");
        // The four copies this replaced all rounded the same way.
        // 1.005 is not 1.005 in binary, it is a shade under, so it rounds down.
        assert_eq!(text_rounded(1.005, 2), "1");
        assert_eq!(text_rounded(1.006, 2), "1.01");
        assert_eq!(text_rounded(3.0, 2), "3");
        assert_eq!(text_exact(40.4168), "40.4168");
    }

    #[test]
    fn numbers_lose_their_trailing_zeros() {
        assert_eq!(num(10.0), "10");
        assert_eq!(num(10.5), "10.5");
        assert_eq!(num(1.0 / 3.0), "0.333");
        assert_eq!(num(-0.0001), "0");
    }

    #[test]
    fn non_finite_numbers_never_reach_the_output() {
        assert_eq!(num(f64::NAN), "0");
        assert_eq!(num(f64::INFINITY), "0");
    }

    #[test]
    fn a_finite_number_too_large_to_scale_is_still_written_as_a_number() {
        // `v * 1000.0` overflows above f64::MAX / 1000 = 1.7976931348623157e305,
        // and the literal `inf` is not an SVG number.
        for v in [f64::MAX, 1e308, -1e308, 1.8e305, -1.8e305] {
            let out = num(v);
            assert!(!out.contains("inf"), "num({v}) = {out}");
            assert!(out.parse::<f64>().is_ok(), "num({v}) = {out}");
        }
        assert_eq!(num(1e308).len(), 309);
        // One ulp below the threshold keeps the answer it always gave.
        assert_eq!(num(1.7976931348623156e305).len(), 306);
    }

    #[test]
    fn escaping_covers_every_xml_metacharacter() {
        assert_eq!(escape(r#"a&b<c>d"e'f"#), "a&amp;b&lt;c&gt;d&quot;e&apos;f");
    }

    #[test]
    fn a_control_character_in_a_name_is_dropped_rather_than_written() {
        // XML 1.0 has no way to write these, escaped or not, so a name that
        // carries one would otherwise produce a document no parser will open.
        assert_eq!(escape("a\u{1}b"), "ab");
        assert_eq!(escape("rpoB\u{0}\u{7}\u{b}\u{c}\u{1b}"), "rpoB");
        assert_eq!(escape("a\u{fffe}b\u{ffff}c"), "abc");
        // Tab, newline and carriage return are characters, and so is everything
        // from U+0020 up.
        assert_eq!(escape("a\tb\nc\rd"), "a\tb\nc\rd");
        assert_eq!(escape("gene\u{200f}\u{1f9ec}"), "gene\u{200f}\u{1f9ec}");
    }

    #[test]
    fn a_font_size_at_or_below_zero_draws_nothing_instead_of_a_negative_length() {
        // A track that derives its label size from the theme can reach -1 from
        // a theme font size of 0, and `font-size` is not allowed to be negative.
        let mut svg = SvgWriter::new();
        svg.text(10.0, 10.0, "depth", "#6b7280", -1.0, Anchor::End);
        svg.text_bold(10.0, 10.0, "title", "#6b7280", 0.0, Anchor::Start);
        svg.text_rotated(
            (10.0, 10.0),
            -90.0,
            "column",
            "#6b7280",
            -3.0,
            Anchor::Middle,
        );
        svg.text(10.0, 10.0, "nan", "#6b7280", f64::NAN, Anchor::Start);
        let out = svg.finish(20.0, 20.0, "none", "sans-serif");
        assert!(!out.contains("<text"), "{out}");
        // A positive size still writes its element.
        let mut svg = SvgWriter::new();
        svg.text(10.0, 10.0, "depth", "#6b7280", 1.0, Anchor::End);
        let out = svg.finish(20.0, 20.0, "none", "sans-serif");
        assert!(out.contains(r#"font-size="1""#), "{out}");
    }

    #[test]
    fn text_content_is_escaped() {
        let mut svg = SvgWriter::new();
        svg.text(0.0, 0.0, "gene<A&B>", "#000", 10.0, Anchor::Start);
        let out = svg.finish(10.0, 10.0, "#fff", "sans-serif");
        assert!(out.contains("gene&lt;A&amp;B&gt;"));
        assert!(!out.contains("gene<A"));
    }

    #[test]
    fn a_corner_radius_cannot_outgrow_its_rectangle() {
        let mut svg = SvgWriter::new();
        svg.rect_rounded(0.0, 0.0, 10.0, 4.0, 20.0, "#000");
        let out = svg.finish(20.0, 20.0, "none", "sans-serif");
        // Half the shorter side, not the twenty that was asked for.
        assert!(out.contains(r#"rx="2""#), "{out}");
    }

    #[test]
    fn a_zero_radius_falls_back_to_a_plain_rectangle() {
        let mut svg = SvgWriter::new();
        svg.rect_rounded(0.0, 0.0, 10.0, 4.0, 0.0, "#000");
        let out = svg.finish(20.0, 20.0, "none", "sans-serif");
        assert!(out.contains("<rect"));
        assert!(!out.contains("rx="));
    }

    #[test]
    fn a_ringed_marker_draws_the_ring_underneath() {
        let mut svg = SvgWriter::new();
        svg.circle_ringed(10.0, 10.0, 4.0, "#111111", "#ffffff", 2.0);
        let out = svg.finish(20.0, 20.0, "none", "sans-serif");
        let ring = out.find("#ffffff").unwrap();
        let fill = out.find("#111111").unwrap();
        assert!(ring < fill, "the ring has to be painted first");
        assert!(out.contains(r#"r="6""#), "ring radius is r + width");
    }

    #[test]
    fn a_ring_can_be_turned_off() {
        let mut svg = SvgWriter::new();
        svg.circle_ringed(10.0, 10.0, 4.0, "#111111", "none", 2.0);
        let out = svg.finish(20.0, 20.0, "none", "sans-serif");
        assert_eq!(out.matches("<circle").count(), 1);
    }

    #[test]
    fn symbols_and_patterns_do_not_rely_on_colour_alone() {
        let mut svg = SvgWriter::new();
        svg.symbol(4.0, 4.0, 2.0, Symbol::Square, "#111111");
        svg.line_pattern(0.0, 8.0, 8.0, 8.0, "#111111", 1.0, LinePattern::Dashed);
        let out = svg.finish(10.0, 10.0, "none", "sans-serif");
        assert!(out.contains("<rect"));
        assert!(out.contains(r#"stroke-dasharray="6 4""#));
    }

    #[test]
    fn fitted_text_keeps_whole_labels_and_ellipsizes_long_ones() {
        assert_eq!(fit_text("rpoB", 100.0, 12.0), "rpoB");
        assert!(fit_text("a long feature name", 40.0, 12.0).ends_with('\u{2026}'));
        assert_eq!(fit_text("rpoB", 0.0, 12.0), "");
    }

    #[test]
    fn titled_groups_expose_the_exact_label_to_assistive_technology() {
        let mut svg = SvgWriter::new();
        svg.begin_titled("gene <A&B>");
        svg.circle(5.0, 5.0, 2.0, "#111111");
        svg.end_group();
        let out = svg.finish(10.0, 10.0, "none", "sans-serif");
        assert!(out.contains("<title>gene &lt;A&amp;B&gt;</title>"));
    }

    #[test]
    fn degenerate_shapes_are_skipped() {
        let mut svg = SvgWriter::new();
        svg.rect(0.0, 0.0, 0.0, 10.0, "#000");
        svg.rect(0.0, 0.0, f64::NAN, 10.0, "#000");
        svg.circle(0.0, 0.0, -1.0, "#000");
        svg.polygon(&[(0.0, 0.0), (1.0, 1.0)], "#000");
        svg.polyline(&[(0.0, f64::NAN), (1.0, 1.0)], "#000", 1.0);
        let out = svg.finish(10.0, 10.0, "none", "sans-serif");
        assert!(!out.contains("<rect"), "{out}");
        assert!(!out.contains("<circle"));
        assert!(!out.contains("<polygon"));
        assert!(!out.contains("<polyline"));
    }

    #[test]
    fn unclosed_groups_are_closed_on_finish() {
        let mut svg = SvgWriter::new();
        svg.begin_clip(0.0, 0.0, 10.0, 10.0);
        svg.begin_clip(1.0, 1.0, 5.0, 5.0);
        let out = svg.finish(10.0, 10.0, "#fff", "sans-serif");
        assert_eq!(out.matches("<g ").count(), 2);
        assert_eq!(out.matches("</g>").count(), 2);
        assert!(out.ends_with("</svg>"));
    }

    #[test]
    fn text_width_is_never_narrower_than_either_face_draws_it() {
        // Measured in a browser at font-size 9: Arial with getComputedTextLength,
        // Inter from its advance widths. The measure is the wider of the two, so
        // a label never runs past its room in either, and it is not much wider
        // than that, or the room reserved would be wasted.
        for (text, arial, inter) in [
            ("ERR5001", 39.015, 37.359),
            ("SNP distance", 54.522, 56.979),
        ] {
            let width = text_width(text, 9.0);
            let wider = f64::max(arial, inter);
            assert!(width >= wider - 0.01, "{text}: {width} against {wider}");
            assert!(width <= wider * 1.05, "{text}: {width} against {wider}");
        }
        // Capitals are far wider than lowercase, which is the whole reason for
        // the table: one flat factor clips a column of accessions.
        assert!(text_width("MMMM", 10.0) > text_width("iiii", 10.0) * 3.0);
    }

    #[test]
    fn beyond_ascii_is_the_widest_face_that_draws_it() {
        // Measured in Chrome with canvas measureText at 1000 pixels: Inter at
        // 400 and at 700, where the site's semibold is drawn, then Arial at
        // the same two; last the widths Adobe gives the face a PDF set each
        // in before it embedded Liberation, Helvetica and Helvetica-Bold, or
        // Symbol from omega on.
        let measured = [
            (
                '\u{2026}',
                [864.258, 1001.889, 1000.0, 1000.0, 1000.0, 1000.0],
            ),
            ('\u{2013}', [500.0, 500.0, 556.152, 556.152, 556.0, 556.0]),
            (
                '\u{00b2}',
                [441.895, 459.823, 333.008, 333.008, 333.0, 333.0],
            ),
            (
                '\u{00d7}',
                [661.621, 678.759, 583.984, 583.984, 584.0, 584.0],
            ),
            (
                '\u{00b7}',
                [288.086, 333.963, 333.008, 333.008, 278.0, 278.0],
            ),
            (
                '\u{03c9}',
                [804.688, 833.690, 780.762, 844.727, 686.0, 686.0],
            ),
            (
                '\u{2264}',
                [661.621, 678.759, 548.828, 548.828, 549.0, 549.0],
            ),
            (
                '\u{2265}',
                [661.621, 678.759, 548.828, 548.828, 549.0, 549.0],
            ),
            (
                '\u{2248}',
                [661.621, 678.759, 548.828, 548.828, 549.0, 549.0],
            ),
            ('\u{2192}', [954.102, 954.102, 1000.0, 1000.0, 987.0, 987.0]),
        ];
        assert_eq!(measured.len(), BEYOND_ASCII.len());
        for (c, [inter, inter_bold, arial, arial_bold, pdf, pdf_bold]) in measured {
            let text = c.to_string();
            let regular = [inter, arial, pdf].into_iter().fold(0.0, f64::max);
            let strong = [regular, inter_bold, arial_bold, pdf_bold]
                .into_iter()
                .fold(0.0, f64::max);
            // The widest, rounded to a thousandth of an em: never narrower
            // than a face that may draw it, and no wider than that one.
            let width = text_width(&text, 1000.0);
            assert!(
                (width - regular).abs() <= 0.5,
                "{c}: {width} against {regular}"
            );
            let width = text_width_strong(&text, 1000.0);
            assert!(
                (width - strong).abs() <= 0.5,
                "{c}: {width} set strong against {strong}"
            );
        }
        // A label cut short keeps room for an ellipsis a whole em wide, as
        // Helvetica draws one, so this one gives up its full stop too.
        assert_eq!(
            fit_text("NC_000962.3 read depth", 84.0, 12.0),
            "NC_000962\u{2026}"
        );
    }

    #[test]
    fn an_unknown_character_reserves_too_much_rather_than_too_little() {
        assert!(text_width("ñ", 10.0) > text_width("n", 10.0));
        assert_eq!(text_width("", 10.0), 0.0);
    }

    #[test]
    fn an_id_prefix_keeps_two_documents_from_claiming_the_same_id() {
        let one = {
            let mut svg = SvgWriter::with_id_prefix("p0-");
            svg.begin_clip(0.0, 0.0, 10.0, 10.0);
            svg.finish(10.0, 10.0, "none", "sans-serif")
        };
        let two = {
            let mut svg = SvgWriter::with_id_prefix("p1-");
            svg.begin_clip(0.0, 0.0, 10.0, 10.0);
            svg.finish(10.0, 10.0, "none", "sans-serif")
        };
        assert!(one.contains(r#"id="p0-karyon-clip-0""#), "{one}");
        assert!(two.contains(r#"id="p1-karyon-clip-0""#), "{two}");
        // Nested into one document these would otherwise collide, and the
        // second one's clip would resolve to the first one's rectangle.
        assert!(!two.contains("p0-"));
    }

    #[test]
    fn transparent_background_writes_no_page_rect() {
        let svg = SvgWriter::new();
        let out = svg.finish(10.0, 10.0, "none", "sans-serif");
        assert!(!out.contains("<rect"));
    }
}
