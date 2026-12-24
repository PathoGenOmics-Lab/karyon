//! The six reading frames, with their stops and their open stretches.
//!
//! [`OrfTrack`] is handed a stretch of sequence and the coordinate its first
//! base sits at, and works out everything it draws from those two: no
//! annotation goes in and none is needed. [`OrfTrack::stops`] and
//! [`OrfTrack::orfs`] hand back the same findings as numbers, for a caller who
//! wants to act on them rather than look at them.
//!
//! # Six lanes around a line
//!
//! Six lanes: three above a line for the frames read left to right, three below
//! for the frames read right to left off the other strand. A stop codon is a
//! tick across its lane and an open reading frame is the bar between two of
//! them. Nothing outside molecular biology looks like this, and it is what you
//! look at to decide whether an unannotated stretch of sequence is coding, and
//! which way round.
//!
//! # What counts as open
//!
//! A run of codons with no stop in it, at least [`OrfTrack::min_codons`] long.
//! Nothing about a start codon enters that definition, and whether one is
//! required is a separate question with a separate switch,
//! [`OrfTrack::require_start`], which is off unless you ask for it. So by
//! default the six lanes are a map of stop codons and the gaps between them.
//!
//! # The frames are not the strands
//!
//! Frame `-1` is read from the far end of the sequence given, not from the far
//! end of the chromosome. Hand this the sequence of the region on display and
//! the reverse frames are the reverse frames of that region, which is what a
//! reader assumes and what every ORF finder does.

use std::collections::BTreeMap;

use crate::scale::Scale;
use crate::svg::{text_width, Anchor};
use crate::theme::{mix, wash, Theme};
use crate::track::axis::group_thousands;
use crate::track::feature::span_label;
use crate::track::{DrawContext, Track};

/// One open reading frame.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub struct Orf {
    /// First base, 0-based, in the coordinates the track was given.
    pub start: u64,
    /// One past the last base.
    pub end: u64,
    /// Which frame it is in: 1, 2 or 3 forward, -1, -2 or -3 reverse.
    pub frame: i8,
}

impl Orf {
    /// How many codons long it is.
    pub fn codons(&self) -> u64 {
        (self.end - self.start) / 3
    }

    /// Whether it is read off the reverse strand.
    pub fn is_reverse(&self) -> bool {
        self.frame < 0
    }
}

/// The six reading frames of a stretch of sequence.
///
/// ```
/// use karyon::{Figure, OrfTrack, Region};
///
/// // A stretch with a long open frame in it.
/// let mut seq = b"ATG".to_vec();
/// seq.extend(std::iter::repeat(b'A').take(300));
/// seq.extend(b"TAA");
///
/// let track = OrfTrack::new(0, seq).min_codons(20);
/// assert!(!track.orfs().is_empty());
///
/// let svg = Figure::new(Region::new("plasmid", 0, 306).unwrap())
///     .push(track.label("frames"))
///     .to_svg();
/// assert!(svg.contains("<rect"));
/// ```
#[derive(Debug, Clone)]
#[must_use = "a track draws nothing until it is pushed into a figure"]
pub struct OrfTrack {
    start: u64,
    seq: Vec<u8>,
    label: Option<String>,
    lane_height: f64,
    lane_gap: f64,
    min_codons: u64,
    require_start: bool,
    forward_color: Option<String>,
    reverse_color: Option<String>,
    show_frames: bool,
}

impl OrfTrack {
    /// A track over `seq`, whose first base is at `start`.
    pub fn new(start: u64, seq: impl Into<Vec<u8>>) -> Self {
        OrfTrack {
            start,
            seq: seq.into(),
            label: None,
            lane_height: 9.0,
            lane_gap: 2.0,
            min_codons: 30,
            require_start: false,
            forward_color: None,
            reverse_color: None,
            show_frames: true,
        }
    }

    /// Sets the text shown in the left gutter.
    pub fn label(mut self, label: impl Into<String>) -> Self {
        self.label = Some(label.into());
        self
    }

    /// Sets the height of one frame lane.
    pub fn lane_height(mut self, height: f64) -> Self {
        self.lane_height = height.max(2.0);
        self
    }

    /// Sets the gap between lanes.
    pub fn lane_gap(mut self, gap: f64) -> Self {
        self.lane_gap = gap.max(0.0);
        self
    }

    /// Sets how many codons a stretch needs before it counts as open.
    ///
    /// Thirty by default. In random sequence a stop turns up every twenty-one
    /// codons or so, so a shorter floor fills all six lanes with stretches that
    /// are open by chance and say nothing.
    pub fn min_codons(mut self, codons: u64) -> Self {
        self.min_codons = codons.max(1);
        self
    }

    /// Requires an open frame to begin at a start codon.
    ///
    /// `ATG`, `GTG` and `TTG`. `ATG` is the common one everywhere, and the other
    /// two begin real genes often enough in bacteria, archaea and organelle
    /// genomes to be worth counting. Off by default:
    /// the first thing a six frame map is read for is where the stops are not,
    /// and insisting on a start hides a frame that is open but whose beginning
    /// is off the left of the view.
    pub fn require_start(mut self, require: bool) -> Self {
        self.require_start = require;
        self
    }

    /// Sets the colours of the forward and reverse lanes.
    pub fn colors(mut self, forward: impl Into<String>, reverse: impl Into<String>) -> Self {
        self.forward_color = Some(forward.into());
        self.reverse_color = Some(reverse.into());
        self
    }

    /// Draws or hides the frame numbers in the left of each lane.
    pub fn show_frames(mut self, show: bool) -> Self {
        self.show_frames = show;
        self
    }

    /// The sequence.
    pub fn sequence(&self) -> &[u8] {
        &self.seq
    }

    /// Every stop codon, as its position and its frame.
    #[must_use]
    pub fn stops(&self) -> Vec<(u64, i8)> {
        let mut stops = Vec::new();
        for offset in 0..3usize {
            for (position, codon) in self.codons(offset, false) {
                if is_stop(&codon) {
                    stops.push((position, (offset + 1) as i8));
                }
            }
            for (position, codon) in self.codons(offset, true) {
                if is_stop(&codon) {
                    stops.push((position, -((offset + 1) as i8)));
                }
            }
        }
        stops.sort_unstable();
        stops
    }

    /// Every open reading frame, in every frame.
    #[must_use]
    pub fn orfs(&self) -> Vec<Orf> {
        let mut orfs = Vec::new();
        for offset in 0..3usize {
            for reverse in [false, true] {
                let frame = if reverse {
                    -((offset + 1) as i8)
                } else {
                    (offset + 1) as i8
                };
                orfs.extend(self.frame_orfs(offset, reverse, frame));
            }
        }
        orfs.sort_by_key(|orf| (orf.start, orf.frame));
        orfs
    }

    /// The open stretches of one frame.
    fn frame_orfs(&self, offset: usize, reverse: bool, frame: i8) -> Vec<Orf> {
        let codons = self.codons(offset, reverse);
        let mut orfs = Vec::new();
        let mut open: Option<u64> = None;
        let mut started = !self.require_start;

        for (position, codon) in &codons {
            if is_stop(codon) {
                if let Some(from) = open.take() {
                    if started {
                        // The run ends at the codon before this stop in the
                        // order the frame is walked, so the tick bounds the bar
                        // rather than being drawn over by it. No underflow:
                        // `open` was Some, so at least one codon precedes the
                        // stop in walk order.
                        let before = if reverse {
                            position.saturating_add(3)
                        } else {
                            *position - 3
                        };
                        let (start, end) = span(from, before, reverse);
                        push_orf(&mut orfs, start, end, frame, self.min_codons);
                    }
                }
                started = !self.require_start;
                continue;
            }
            if open.is_none() && (!self.require_start || is_start(codon)) {
                open = Some(*position);
                started = true;
            }
        }
        // A frame still open at the end of the sequence is still an answer: the
        // gene runs off the edge of what was handed in.
        if let (Some(from), true) = (open, started) {
            let last = codons.last().map_or(from, |(position, _)| *position);
            let (start, end) = span(from, last, reverse);
            push_orf(&mut orfs, start, end, frame, self.min_codons);
        }
        orfs
    }

    /// The codons of one frame, each as the position of its first base in the
    /// coordinates the track was given.
    ///
    /// A reverse frame is walked from the far end, so its codons come back in
    /// descending order and each position is where the codon starts on the
    /// forward strand.
    fn codons(&self, offset: usize, reverse: bool) -> Vec<(u64, [u8; 3])> {
        let len = self.seq.len();
        let mut out = Vec::new();
        if len < offset + 3 {
            return out;
        }
        if reverse {
            let mut end = len - offset;
            while end >= 3 {
                let at = end - 3;
                let codon = [
                    complement(self.seq[end - 1]),
                    complement(self.seq[end - 2]),
                    complement(self.seq[at]),
                ];
                out.push((self.start.saturating_add(at as u64), codon));
                end -= 3;
            }
        } else {
            let mut at = offset;
            while at + 3 <= len {
                let codon = [self.seq[at], self.seq[at + 1], self.seq[at + 2]];
                out.push((self.start.saturating_add(at as u64), codon));
                at += 3;
            }
        }
        out
    }

    /// Where a frame's lane sits inside the band, top first.
    fn lane(&self, frame: i8, band_y: f64) -> f64 {
        // Frames run +3, +2, +1 down to the midline and then -1, -2, -3 below
        // it, so the two strands mirror each other about the line.
        let index = match frame {
            3 => 0,
            2 => 1,
            1 => 2,
            -1 => 3,
            -2 => 4,
            _ => 5,
        } as f64;
        band_y + index * (self.lane_height + self.lane_gap)
    }
}

/// A frame as it is written, `+1` through `-3`.
///
/// One function for the lane labels and for the tooltips, so a reader who
/// hovers a bar in the lane marked `-2` is told `-2` and not `frame 4`.
fn frame_label(frame: i8) -> String {
    if frame > 0 {
        format!("+{frame}")
    } else {
        format!("{frame}")
    }
}

/// What a reader hovering one open reading frame is told.
///
/// Which frame it is in comes first, because six lanes of bars are otherwise
/// distinguished only by height on the page. Then the span, then how long it
/// is in codons, which is the number the [`OrfTrack::min_codons`] floor is set
/// against and the one that says whether a stretch is worth believing.
///
/// A stop codon gets none of this. It is a one pixel tick, there is nothing
/// there to point at, and there are hundreds of them in any real sequence.
fn orf_title(orf: &Orf) -> String {
    let codons = orf.codons();
    format!(
        "frame {}, {}, {} codon{}",
        frame_label(orf.frame),
        span_label(orf.start, orf.end),
        group_thousands(codons),
        if codons == 1 { "" } else { "s" }
    )
}

/// A codon that ends translation.
fn is_stop(codon: &[u8; 3]) -> bool {
    matches!(
        [
            codon[0].to_ascii_uppercase(),
            codon[1].to_ascii_uppercase(),
            codon[2].to_ascii_uppercase()
        ],
        [b'T', b'A', b'A'] | [b'T', b'A', b'G'] | [b'T', b'G', b'A']
    )
}

/// A codon a gene may begin at, in the genomes that use more than `ATG`.
fn is_start(codon: &[u8; 3]) -> bool {
    matches!(
        [
            codon[0].to_ascii_uppercase(),
            codon[1].to_ascii_uppercase(),
            codon[2].to_ascii_uppercase()
        ],
        [b'A', b'T', b'G'] | [b'G', b'T', b'G'] | [b'T', b'T', b'G']
    )
}

/// The complement of a base, leaving anything unexpected alone.
fn complement(base: u8) -> u8 {
    match base.to_ascii_uppercase() {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' | b'U' => b'A',
        other => other,
    }
}

/// The forward-strand span of a stretch walked in either direction.
///
/// `from` and `to` are the first and the last codon of the run, each written as
/// the position of its own first base on the forward strand. They mean the same
/// thing in both directions, so the caller never has to know which end of the
/// span the walk started at.
fn span(from: u64, to: u64, reverse: bool) -> (u64, u64) {
    if reverse {
        (to.min(from), from.max(to).saturating_add(3))
    } else {
        (from, to.saturating_add(3))
    }
}

fn push_orf(orfs: &mut Vec<Orf>, start: u64, end: u64, frame: i8, min_codons: u64) {
    if end > start && (end - start) / 3 >= min_codons {
        orfs.push(Orf { start, end, frame });
    }
}

/// How many marks a pixel wide each pixel column of each lane holds, for one
/// to be drawn in it.
struct Columns(BTreeMap<(i64, i8), usize>);

impl Columns {
    /// The columns `marks` fall in, each an x and a frame.
    fn of(marks: &[(f64, i8)]) -> Self {
        let mut held = BTreeMap::new();
        for (x, frame) in marks {
            *held.entry((x.round() as i64, *frame)).or_insert(0) += 1;
        }
        Columns(held)
    }

    /// Where the mark at `x` is drawn, or `None` where its column has one
    /// already: where it is, alone in its column, and on the column's own x
    /// where it stands for several, since the first of each at its own
    /// fraction of a pixel left gaps between columns that are full.
    fn take(&mut self, x: f64, frame: i8) -> Option<f64> {
        let column = x.round();
        let held = self.0.remove(&(column as i64, frame))?;
        Some(if held == 1 { x } else { column })
    }
}

impl Track for OrfTrack {
    fn noun(&self) -> &str {
        "the six reading frames"
    }

    fn height(&self, _scale: &Scale) -> f64 {
        6.0 * self.lane_height + 5.0 * self.lane_gap
    }

    fn label(&self) -> Option<&str> {
        self.label.as_deref()
    }

    fn y_axis_width(&self, theme: &Theme) -> f64 {
        if !self.show_frames {
            return 0.0;
        }
        let size = (theme.font_size - 3.0).min(self.lane_height);
        text_width("+3", size) + 8.0
    }

    fn draw(&self, ctx: &mut DrawContext<'_>) {
        let band = ctx.band;
        let forward = self
            .forward_color
            .clone()
            .unwrap_or_else(|| ctx.theme.color(0).to_string());
        let reverse = self
            .reverse_color
            .clone()
            .unwrap_or_else(|| ctx.theme.color(1).to_string());
        let rule = mix(ctx.theme.surface(), &ctx.theme.rule, 0.75);

        // A lane of its own for every frame, empty or not: six lanes is the
        // shape, and hiding the empty ones would say there were fewer frames.
        for frame in [3i8, 2, 1, -1, -2, -3] {
            let top = self.lane(frame, band.y);
            ctx.svg.rect(
                band.x,
                top + self.lane_height / 2.0 - 0.5,
                band.w,
                1.0,
                &rule,
            );
        }

        // Stops first, so an open frame is drawn between them rather than over
        // them: the ticks are what bound it.
        //
        // One to a pixel column of a lane, as the ticks of a variant track
        // are: a tick carries no height and no tooltip, so a second one in
        // its column adds a line to the document and nothing to the picture.
        // A megabase holds ninety-four thousand stops and the six lanes of
        // eight hundred pixels have four thousand eight hundred columns, and a
        // bacterial genome was drawn in forty-two megabytes.
        //
        // And none past the ends of the band, where a sequence longer than
        // the window has the rest of its own.
        let off = |from: f64, to: f64| to < band.x || from > band.right();
        let stops: Vec<(f64, i8)> = self
            .stops()
            .into_iter()
            .map(|(position, frame)| (ctx.scale.x_center(position.saturating_add(1)), frame))
            .filter(|(x, _)| !off(x - 0.5, x + 0.5))
            .collect();
        let mut columns = Columns::of(&stops);
        for (x, frame) in stops {
            let Some(x) = columns.take(x, frame) else {
                continue;
            };
            let top = self.lane(frame, band.y);
            let color = if frame < 0 { &reverse } else { &forward };
            ctx.svg.rect(
                x - 0.5,
                top,
                1.0,
                self.lane_height,
                &mix(ctx.theme.surface(), color, 0.55),
            );
        }

        // The wash and the edge around it are one open frame and answer a
        // pointer once. Floored to a pixel from less than one it is a mark
        // nobody can rest on, so it goes unnamed, and with no name and one
        // width it is a tick, folded as one.
        let pointable = |orf: &Orf| ctx.scale.x(orf.end) - ctx.scale.x(orf.start) >= 1.0;
        let orfs: Vec<Orf> = self
            .orfs()
            .into_iter()
            .filter(|orf| {
                let x0 = ctx.scale.x(orf.start);
                !off(x0, ctx.scale.x(orf.end).max(x0 + 1.0))
            })
            .collect();
        let slivers: Vec<(f64, i8)> = orfs
            .iter()
            .filter(|orf| !pointable(orf))
            .map(|orf| (ctx.scale.x(orf.start), orf.frame))
            .collect();
        let mut columns = Columns::of(&slivers);
        for orf in orfs {
            let top = self.lane(orf.frame, band.y);
            let pointable = pointable(&orf);
            let mut x0 = ctx.scale.x(orf.start);
            if !pointable {
                let Some(x) = columns.take(x0, orf.frame) else {
                    continue;
                };
                x0 = x;
            }
            let x1 = ctx.scale.x(orf.end).max(x0 + 1.0);
            let color = if orf.is_reverse() { &reverse } else { &forward };
            if pointable {
                ctx.svg.begin_titled(&orf_title(&orf));
            }
            ctx.svg.rect_rounded(
                x0,
                top,
                x1 - x0,
                self.lane_height,
                ctx.theme.corner_radius,
                &wash(color, ctx.theme),
            );
            ctx.svg.rect_outline(
                x0 + 0.4,
                top + 0.4,
                (x1 - x0 - 0.8).max(0.2),
                (self.lane_height - 0.8).max(0.2),
                color,
                0.9,
            );
            if pointable {
                ctx.svg.end_group();
            }
        }

        if self.show_frames && ctx.axis.w > 0.0 {
            let size = (ctx.theme.font_size - 3.0).min(self.lane_height);
            for frame in [3i8, 2, 1, -1, -2, -3] {
                let top = self.lane(frame, band.y);
                let text = frame_label(frame);
                // In the strip rather than in the plotting area. Written at the
                // left of the band they sat on top of whatever open frame
                // reached the edge of the view, which is most of them.
                ctx.svg.text(
                    ctx.axis.right() - 4.0,
                    top + self.lane_height / 2.0 + size * 0.35,
                    &text,
                    &ctx.theme.muted,
                    size,
                    Anchor::End,
                );
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::figure::Figure;
    use crate::region::Region;

    /// A start, ninety-nine codons of alanine, then a stop, in frame +1.
    fn coding() -> Vec<u8> {
        let mut seq = b"ATG".to_vec();
        seq.extend(std::iter::repeat(b'G').take(297));
        seq.extend(b"TAA");
        seq
    }

    fn region(len: u64) -> Region {
        Region::new("plasmid", 0, len).unwrap()
    }

    #[test]
    fn a_stop_is_found_in_the_frame_it_is_in() {
        // TAA at offset 300, which is frame +1 since 300 is a multiple of three.
        let track = OrfTrack::new(0, coding());
        let stops = track.stops();
        assert!(stops.contains(&(300, 1)), "{stops:?}");
        assert!(!stops.iter().any(|(_, frame)| *frame == 2));
    }

    #[test]
    fn every_stop_codon_counts() {
        for stop in [b"TAA", b"TAG", b"TGA"] {
            let mut seq = b"AAA".to_vec();
            seq.extend(stop);
            let track = OrfTrack::new(0, seq);
            assert!(
                track.stops().iter().any(|(position, _)| *position == 3),
                "{} was not a stop",
                String::from_utf8_lossy(stop)
            );
        }
        // And a codon that is not one is not one.
        assert!(OrfTrack::new(0, b"AAATTT".to_vec())
            .stops()
            .iter()
            .all(|(_, frame)| *frame != 1));
    }

    #[test]
    fn an_open_frame_is_the_stretch_between_two_stops() {
        let track = OrfTrack::new(0, coding()).min_codons(50);
        let orfs = track.orfs();
        let plus_one: Vec<&Orf> = orfs.iter().filter(|orf| orf.frame == 1).collect();
        assert_eq!(plus_one.len(), 1, "{orfs:?}");
        assert_eq!(plus_one[0].start, 0);
        assert_eq!(plus_one[0].end, 300);
        assert_eq!(plus_one[0].codons(), 100);
        assert!(!plus_one[0].is_reverse());
    }

    #[test]
    fn a_short_stretch_is_not_an_open_frame() {
        // In random sequence a stop turns up every twenty-one codons or so, so
        // a low floor fills all six lanes with stretches open by chance.
        let track = OrfTrack::new(0, coding()).min_codons(200);
        assert!(track.orfs().iter().all(|orf| orf.frame != 1));
        assert!(!OrfTrack::new(0, coding()).min_codons(50).orfs().is_empty());
    }

    #[test]
    fn requiring_a_start_changes_where_a_frame_opens() {
        // GGG for twenty codons, then ATG, then more, then a stop.
        let mut seq = std::iter::repeat(b'G').take(60).collect::<Vec<u8>>();
        seq.extend(b"ATG");
        seq.extend(std::iter::repeat(b'C').take(150));
        seq.extend(b"TGA");

        let loose = OrfTrack::new(0, seq.clone()).min_codons(10);
        let strict = OrfTrack::new(0, seq).min_codons(10).require_start(true);
        let first = |track: &OrfTrack| {
            track
                .orfs()
                .into_iter()
                .find(|orf| orf.frame == 1)
                .map(|orf| orf.start)
        };
        assert_eq!(first(&loose), Some(0), "opens where the sequence does");
        assert_eq!(first(&strict), Some(60), "opens at the methionine");
    }

    #[test]
    fn every_bacterial_start_codon_counts() {
        for start in [b"ATG", b"GTG", b"TTG"] {
            let mut seq = start.to_vec();
            seq.extend(std::iter::repeat(b'C').take(150));
            seq.extend(b"TAA");
            let track = OrfTrack::new(0, seq).min_codons(10).require_start(true);
            assert!(
                track
                    .orfs()
                    .iter()
                    .any(|orf| orf.frame == 1 && orf.start == 0),
                "{} did not open a frame",
                String::from_utf8_lossy(start)
            );
        }
    }

    #[test]
    fn the_reverse_frames_are_read_off_the_other_strand() {
        // TTA on the forward strand is TAA read backwards on the reverse one.
        let mut seq = b"TTA".to_vec();
        seq.extend(std::iter::repeat(b'C').take(300));
        let track = OrfTrack::new(0, seq);
        assert!(
            track.stops().iter().any(|(_, frame)| *frame < 0),
            "no stop on the reverse strand"
        );
        // And nothing on the forward one, since TTA and CCC are not stops.
        assert!(track.stops().iter().all(|(_, frame)| *frame < 0));
    }

    #[test]
    fn a_frame_still_open_at_the_end_is_still_an_answer() {
        // No stop at all: the gene runs off the edge of what was handed in.
        let seq: Vec<u8> = std::iter::repeat(b'A').take(600).collect();
        let track = OrfTrack::new(0, seq).min_codons(50);
        assert!(track.orfs().iter().any(|orf| orf.frame == 1));
    }

    /// The reverse complement of `seq`.
    fn reverse_complement(seq: &[u8]) -> Vec<u8> {
        seq.iter().rev().map(|base| complement(*base)).collect()
    }

    #[test]
    fn a_reverse_frame_orf_stops_before_the_stop_that_bounds_it() {
        // The reverse complement is thirty codons, then a stop, then five more,
        // so frame -1 holds exactly one stop, at forward bases 15 to 18.
        let mut rc = Vec::new();
        rc.extend(std::iter::repeat(b'A').take(90));
        rc.extend(b"TAA");
        rc.extend(std::iter::repeat(b'A').take(15));
        let seq = reverse_complement(&rc);

        let track = OrfTrack::new(0, seq).min_codons(1);
        assert_eq!(track.stops(), vec![(15, -1)]);
        let mut spans: Vec<(u64, u64, u64)> = track
            .orfs()
            .into_iter()
            .filter(|orf| orf.frame == -1)
            .map(|orf| (orf.start, orf.end, orf.codons()))
            .collect();
        spans.sort_unstable();
        // The run below the stop keeps the codon at 0, and the run above it
        // begins past the stop rather than on top of it.
        assert_eq!(spans, vec![(0, 15, 5), (18, 108, 30)]);
    }

    #[test]
    fn the_reverse_frames_of_a_sequence_are_the_forward_frames_of_its_complement() {
        // Three stops scattered across all three reverse frames, plus a run off
        // each end, so every branch of the walk is exercised.
        let mut rc = Vec::new();
        rc.extend(std::iter::repeat(b'A').take(30));
        rc.extend(b"TAAC");
        rc.extend(std::iter::repeat(b'C').take(50));
        rc.extend(b"TGAGG");
        rc.extend(std::iter::repeat(b'G').take(60));
        rc.extend(b"TAG");
        rc.extend(std::iter::repeat(b'T').take(41));
        let len = rc.len() as u64;
        let seq = reverse_complement(&rc);

        let mut reverse: Vec<(i8, u64, u64)> = OrfTrack::new(0, seq)
            .min_codons(1)
            .orfs()
            .into_iter()
            .filter(|orf| orf.is_reverse())
            .map(|orf| (orf.frame, orf.start, orf.end))
            .collect();
        // The same frames read forwards off the complement, reflected back
        // through the length of the sequence.
        let mut mirrored: Vec<(i8, u64, u64)> = OrfTrack::new(0, rc)
            .min_codons(1)
            .orfs()
            .into_iter()
            .filter(|orf| !orf.is_reverse())
            .map(|orf| (-orf.frame, len - orf.end, len - orf.start))
            .collect();
        reverse.sort_unstable();
        mirrored.sort_unstable();
        assert!(!mirrored.is_empty());
        assert_eq!(reverse, mirrored);
    }

    #[test]
    fn the_track_is_six_lanes_whether_or_not_they_hold_anything() {
        let scale = Scale::new(&region(300), 0.0, 800.0);
        let track = OrfTrack::new(0, coding()).lane_height(10.0).lane_gap(2.0);
        assert_eq!(track.height(&scale), 6.0 * 10.0 + 5.0 * 2.0);

        let svg = Figure::new(region(306))
            .show_region_label(false)
            .push(OrfTrack::new(0, coding()))
            .to_svg();
        for frame in ["+1", "+2", "+3", "-1", "-2", "-3"] {
            assert!(svg.contains(&format!(">{frame}</text>")), "missing {frame}");
        }
    }

    #[test]
    fn the_frame_numbers_take_a_strip_rather_than_the_plot() {
        // Written at the left of the band they sat on top of whatever open
        // frame reached the edge of the view, which is most of them.
        let theme = Theme::light();
        let track = OrfTrack::new(0, coding());
        assert!(track.y_axis_width(&theme) > 0.0);
        assert_eq!(track.clone().show_frames(false).y_axis_width(&theme), 0.0);
    }

    #[test]
    fn the_two_strands_mirror_each_other_about_the_line() {
        let track = OrfTrack::new(0, coding());
        let top = |frame: i8| track.lane(frame, 0.0);
        // Forward frames count down to the line, reverse frames away from it.
        assert!(top(3) < top(2) && top(2) < top(1));
        assert!(top(1) < top(-1));
        assert!(top(-1) < top(-2) && top(-2) < top(-3));
    }

    #[test]
    fn an_open_frame_is_named_by_its_frame_its_span_and_its_length() {
        // A start, ninety-nine codons and a stop, all in frame +1.
        let svg = Figure::new(region(306))
            .show_region_label(false)
            .push(OrfTrack::new(0, coding()).min_codons(50))
            .to_svg();
        assert!(
            svg.contains("<title>frame +1, 1 to 300, 100 codons</title>"),
            "{svg}"
        );
    }

    #[test]
    fn a_reverse_frame_wears_the_sign_its_lane_is_labelled_with() {
        // A reader who hovers a bar in the lane marked -2 has to be told -2.
        let mut seq = b"TTA".to_vec();
        seq.extend(std::iter::repeat(b'C').take(600));
        let svg = Figure::new(region(603))
            .show_region_label(false)
            .push(OrfTrack::new(0, seq).min_codons(50))
            .to_svg();
        let frames: Vec<&str> = ["-1", "-2", "-3"]
            .into_iter()
            .filter(|frame| svg.contains(&format!("<title>frame {frame}, ")))
            .collect();
        assert!(!frames.is_empty(), "{svg}");
        for frame in frames {
            assert!(svg.contains(&format!(">{frame}</text>")), "no lane {frame}");
        }
    }

    /// The mark of several stops stands on its column, and the mark of one
    /// where the stop is.
    #[test]
    fn a_mark_alone_in_its_column_stays_where_it_is() {
        let marks = [(10.4, 1), (9.7, 1), (10.4, 2), (11.6, 1)];
        let mut columns = Columns::of(&marks);
        let drawn: Vec<Option<f64>> = marks
            .iter()
            .map(|(x, frame)| columns.take(*x, *frame))
            .collect();
        assert_eq!(drawn, [Some(10.0), None, Some(10.4), Some(11.6)]);
    }

    #[test]
    fn a_stop_tick_is_not_worth_a_tooltip() {
        // A stop is one pixel wide, there is nothing there to point at, and
        // there are far more of them than there are open stretches: only the
        // open stretches are named.
        let mut seq = coding();
        seq.extend(b"TAATAGTGATAATAGTGA");
        let track = OrfTrack::new(0, seq.clone()).min_codons(50);
        let orfs = track.orfs().len();
        assert!(
            track.stops().len() > orfs,
            "the fixture itself has too few stops"
        );

        let svg = Figure::new(region(seq.len() as u64))
            .show_region_label(false)
            .push(track)
            .to_svg();
        assert_eq!(svg.matches("<title>").count(), orfs, "{svg}");
        assert_eq!(svg.matches("<g").count(), svg.matches("</g>").count());
    }

    /// Past a pixel a codon the stops of a lane land on each other, and so do
    /// the open frames under a pixel wide. One is drawn to a column of a lane,
    /// every column that held one still holds one, and where the stops are
    /// apart every one of them is drawn.
    #[test]
    fn marks_fold_onto_their_pixel_column() {
        // A linear congruential sequence: every codon turns up, at random.
        let mut state = 7u32;
        let seq: Vec<u8> = (0..240_000)
            .map(|_| {
                state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                b"ACGT"[(state >> 24) as usize % 4]
            })
            .collect();
        // Each mark's column and lane, by its left edge and its top.
        let marks = |svg: &str, height: &str| -> Vec<(i64, String)> {
            svg.split("<rect ")
                .filter(|rect| rect.contains(&format!("width=\"1\" height=\"{height}\"")))
                .map(|rect| {
                    let value = |name: &str| {
                        let from = rect.find(name).unwrap() + name.len();
                        rect[from..from + rect[from..].find('"').unwrap()].to_string()
                    };
                    let x: f64 = value("x=\"").parse().unwrap();
                    ((x + 0.5).round() as i64, value(" y=\""))
                })
                .collect()
        };
        let drawn = |track: OrfTrack, end: u64| {
            Figure::new(region(end))
                .show_region_label(false)
                .push(track.lane_height(9.0))
                .to_svg()
        };
        let track = || OrfTrack::new(0, seq.clone());

        let distinct = |marks: &[(i64, String)]| {
            let columns: std::collections::BTreeSet<_> = marks.iter().collect();
            columns.len()
        };

        // Five stops to a column of a lane, and no open frame of the 5,000
        // codons asked for, so the ticks are all there is.
        let stops = track().stops();
        let ticks = marks(&drawn(track().min_codons(5_000), 240_000), "9");
        assert_eq!(ticks.len(), distinct(&ticks), "two ticks in one column");
        assert!(stops.len() > 4 * ticks.len(), "{}", stops.len());
        let last = ticks.iter().map(|(column, _)| *column).max().unwrap();
        let first = ticks.iter().map(|(column, _)| *column).min().unwrap();
        let room = 6 * usize::try_from(last - first + 1).unwrap();
        assert!(ticks.len() * 100 > room * 97, "{} of {room}", ticks.len());

        // Open frames of eight codons, none a pixel wide, fold the same way:
        // a column of a lane holds one of them and one tick at the most.
        let short = marks(&drawn(track().min_codons(8), 240_000), "9");
        assert!(track().min_codons(8).orfs().len() > ticks.len());
        assert!(short.len() > ticks.len() && short.len() <= 2 * distinct(&short));

        // Zoomed in, each stop of the window is a tick of its own.
        let near = marks(&drawn(track().min_codons(5_000), 300), "9");
        let inside = stops.iter().filter(|(at, _)| at + 1 < 300).count();
        assert_eq!(near.len(), inside);
    }

    #[test]
    fn one_codon_is_not_one_codons() {
        let orf = Orf {
            start: 0,
            end: 3,
            frame: 1,
        };
        assert_eq!(orf_title(&orf), "frame +1, 1 to 3, 1 codon");
        let long = Orf {
            start: 0,
            end: 6_000,
            frame: -3,
        };
        assert_eq!(orf_title(&long), "frame -3, 1 to 6,000, 2,000 codons");
    }

    #[test]
    fn an_open_frame_thinner_than_a_pixel_is_not_named() {
        let svg = Figure::new(region(4_000_000))
            .show_region_label(false)
            .push(OrfTrack::new(0, coding()).min_codons(50))
            .to_svg();
        assert!(!svg.contains("<title>"), "{svg}");
    }

    #[test]
    fn an_empty_sequence_draws_the_lanes_and_nothing_else() {
        let svg = Figure::new(region(100))
            .show_region_label(false)
            .push(OrfTrack::new(0, Vec::new()).label("frames"))
            .to_svg();
        assert!(svg.starts_with("<svg "));
        assert!(!svg.contains("NaN"));
        assert!(OrfTrack::new(0, Vec::new()).orfs().is_empty());
        assert!(OrfTrack::new(0, b"AT".to_vec()).stops().is_empty());
    }
}
