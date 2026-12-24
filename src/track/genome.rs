//! The sequences of a [`Genome`], drawn as the axis they are.
//!
//! A ruler of global coordinates under a concatenated genome would number a
//! coordinate system nothing else uses: nobody has ever quoted a position as
//! "1,437,902 bases into the assembly". This track is what goes there instead,
//! and it answers the two questions that ruler could not, which sequence a mark
//! is on and where that sequence ends.
//!
//! # Two shades rather than a colour each
//!
//! The blocks alternate between a darker and a paler mix of one hue. An
//! assembly has more sequences than any palette has colours, and what a reader
//! needs from the bar is the joins, which two shades mark exactly as well as
//! two hundred colours would. It also leaves the hues in the figure to the
//! tracks carrying data, where they mean something.
//!
//! # A name that does not fit is counted, not dropped
//!
//! A name is written only where its block is wide enough to hold it, and how
//! many went unwritten is printed inside the bar. A row of unlabelled blocks
//! otherwise looks like a row of labelled ones with the labels forgotten, and
//! a reader has no way to tell which of the two they are looking at.
//! [`GenomeTrack::named`] is that count before anything is drawn, for deciding
//! whether the figure is wide enough to be worth drawing.

use crate::genome::Genome;
use crate::scale::Scale;
use crate::svg::{text_width, Anchor};
use crate::theme::{mix, Theme};
use crate::track::axis::group_thousands;
use crate::track::{DrawContext, Track};

/// The sequence bar of a genome-wide figure.
///
/// ```
/// use karyon::{Figure, Genome, GenomeTrack};
///
/// let genome = Genome::new([("chr1", 900_000u64), ("chr2", 600_000), ("chr3", 500_000)]);
/// let svg = Figure::new(genome.region())
///     .push(GenomeTrack::new(genome).label("assembly"))
///     .to_svg();
/// assert!(svg.contains("chr1"));
/// ```
#[derive(Debug, Clone)]
#[must_use = "a track draws nothing until it is pushed into a figure"]
pub struct GenomeTrack {
    genome: Genome,
    label: Option<String>,
    height: f64,
    color: Option<String>,
    show_names: bool,
    min_name_width: f64,
}

impl GenomeTrack {
    /// A bar of the sequences in `genome`.
    pub fn new(genome: Genome) -> Self {
        GenomeTrack {
            genome,
            label: None,
            height: 22.0,
            color: None,
            show_names: true,
            min_name_width: 4.0,
        }
    }

    /// Sets the text shown in the left gutter.
    pub fn label(mut self, label: impl Into<String>) -> Self {
        self.label = Some(label.into());
        self
    }

    /// Sets the band height in pixels.
    pub fn height(mut self, height: f64) -> Self {
        self.height = height.max(6.0);
        self
    }

    /// Sets the colour the alternating blocks are shaded from.
    pub fn color(mut self, color: impl Into<String>) -> Self {
        self.color = Some(color.into());
        self
    }

    /// Draws or hides the sequence names.
    pub fn show_names(mut self, show: bool) -> Self {
        self.show_names = show;
        self
    }

    /// Sets how much room a name needs before it is written.
    ///
    /// An assembly of two hundred contigs has two hundred names and room for
    /// perhaps twelve. The ones that do not fit are left out rather than
    /// overprinted, and [`GenomeTrack::named`] says how many were written.
    pub fn min_name_width(mut self, pixels: f64) -> Self {
        self.min_name_width = pixels.max(0.0);
        self
    }

    /// The genome.
    pub fn genome(&self) -> &Genome {
        &self.genome
    }

    /// How many sequence names fit at this scale, and how many did not.
    pub fn named(&self, scale: &Scale, theme: &Theme) -> (usize, usize) {
        let length = self.genome.spans().last().map_or(0, |(_, _, end)| *end);
        let (written, _) = self.written(scale, theme, scale.x(length));
        let named = written.iter().filter(|written| **written).count();
        (named, written.len() - named)
    }

    /// Which names are written, and what is said of the others at the right
    /// end of the bar, which ends at `right`.
    ///
    /// The count lies over the last blocks, so a name it would cover is left
    /// out and counted with the rest. Where the whole sentence would cover one,
    /// the number alone is written, over fewer.
    fn written(&self, scale: &Scale, theme: &Theme, right: f64) -> (Vec<bool>, Option<String>) {
        let size = theme.font_size - 1.0;
        let spans = self.genome.spans();
        if !self.show_names {
            return (vec![false; spans.len()], None);
        }
        // Where each name that its block has room for ends.
        let ends: Vec<Option<f64>> = spans
            .iter()
            .map(|(name, start, end)| {
                let (x0, x1) = (scale.x(*start), scale.x(*end));
                let width = text_width(name, size);
                (x1 - x0 >= width + self.min_name_width).then_some((x0 + x1 + width) / 2.0)
            })
            .collect();
        let unnamed = ends.iter().filter(|end| end.is_none()).count();
        if unnamed == 0 {
            return (vec![true; ends.len()], None);
        }
        let clear = |note: &str| right - 2.0 * NOTE_INSET - text_width(note, size - 1.0);
        let under = |note: &str| {
            ends.iter()
                .flatten()
                .filter(|end| **end > clear(note))
                .count()
        };
        let whole = format!("+{unnamed} unlabelled");
        if under(&whole) == 0 {
            return (ends.iter().map(Option::is_some).collect(), Some(whole));
        }
        // A longer number may cover one more name, which makes it no shorter.
        let mut count = unnamed;
        let mut note = format!("+{count}");
        while unnamed + under(&note) > count {
            count = unnamed + under(&note);
            note = format!("+{count}");
        }
        let edge = clear(&note);
        let written = ends
            .iter()
            .map(|end| end.is_some_and(|end| end <= edge))
            .collect();
        (written, Some(note))
    }
}

/// How far inside the end of the bar the count of unwritten names stands.
const NOTE_INSET: f64 = 4.0;

impl Track for GenomeTrack {
    fn noun(&self) -> &str {
        "a genome's sequences end to end"
    }

    fn height(&self, _scale: &Scale) -> f64 {
        self.height
    }

    fn label(&self) -> Option<&str> {
        self.label.as_deref()
    }

    fn draw(&self, ctx: &mut DrawContext<'_>) {
        let band = ctx.band;
        let hue = self
            .color
            .clone()
            .unwrap_or_else(|| ctx.theme.muted.clone());
        // Alternating rather than one colour per sequence: an assembly has more
        // contigs than any palette has colours, and what a reader needs from
        // the bar is where one ends and the next starts, which two shades say
        // as well as two hundred would.
        let shades = [
            mix(ctx.theme.surface(), &hue, 0.30),
            mix(ctx.theme.surface(), &hue, 0.16),
        ];
        let size = ctx.theme.font_size - 1.0;
        let bar = self.height.min(band.h);
        let top = band.y + (band.h - bar) / 2.0;

        let (written, note) = self.written(ctx.scale, ctx.theme, band.right());
        for (index, (name, start, end)) in self.genome.spans().into_iter().enumerate() {
            let x0 = ctx.scale.x(start);
            let x1 = ctx.scale.x(end).max(x0 + 0.5);
            // The name and the length, which are the two questions the bar
            // exists to answer, and no coordinates: the global axis a block
            // sits on is a coordinate system nobody quotes, which is the
            // reason this track is here instead of a ruler.
            //
            // A block thinner than a pixel is not something a pointer can
            // rest on, so an assembly of thousands of contigs pays nothing.
            let titled = x1 - x0 >= 1.0 && !name.is_empty();
            if titled {
                ctx.svg
                    .begin_titled(&format!("{name}, {} bp", group_thousands(end - start)));
            }
            ctx.svg
                .rect(x0, top, x1 - x0, bar, &shades[index % shades.len()]);

            if written[index] {
                ctx.svg.text(
                    (x0 + x1) / 2.0,
                    top + bar / 2.0 + size * 0.35,
                    name,
                    &ctx.theme.foreground,
                    size,
                    Anchor::Middle,
                );
            }
            if titled {
                ctx.svg.end_group();
            }
        }

        if let Some(note) = note {
            // A bar of unlabelled blocks looks like a bar of labelled ones
            // with the labels forgotten. Saying how many is the difference.
            // Inside the bar, because the band is what the track is clipped to
            // and a line above it is a line nobody sees.
            ctx.svg.text(
                band.right() - NOTE_INSET,
                top + bar / 2.0 + (size - 1.0) * 0.35,
                &note,
                &ctx.theme.muted,
                size - 1.0,
                Anchor::End,
            );
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::figure::Figure;

    fn genome() -> Genome {
        Genome::new([("chr1", 900_000u64), ("chr2", 600_000), ("chr3", 500_000)])
    }

    #[test]
    fn every_sequence_gets_a_block_and_they_alternate() {
        let svg = Figure::new(genome().region())
            .show_region_label(false)
            .push(GenomeTrack::new(genome()))
            .to_svg();
        let theme = Theme::light();
        let dark = mix(theme.surface(), &theme.muted, 0.30);
        let pale = mix(theme.surface(), &theme.muted, 0.16);
        assert_eq!(svg.matches(&dark).count(), 2, "chr1 and chr3");
        assert_eq!(svg.matches(&pale).count(), 1, "chr2");
    }

    #[test]
    fn names_are_written_where_they_fit() {
        let svg = Figure::new(genome().region())
            .show_region_label(false)
            .push(GenomeTrack::new(genome()))
            .to_svg();
        for name in ["chr1", "chr2", "chr3"] {
            assert!(svg.contains(&format!(">{name}</text>")), "missing {name}");
        }
    }

    /// The count of the names left out lies over the last blocks, and was
    /// written across the names of the ones that did have room.
    #[test]
    fn the_count_of_unnamed_sequences_covers_no_name() {
        let theme = Theme::light();
        let size = theme.font_size - 1.0;
        // Room for each name but one, in the middle, at every width.
        let genome = Genome::new((1..=12).map(|index| {
            let length = if index == 5 { 5_000u64 } else { 100_000 };
            (format!("chr{index}"), length)
        }));
        let mut short = false;
        for width in (300..1_200).step_by(20) {
            let right = f64::from(width);
            let scale = Scale::new(&genome.region(), 0.0, right);
            let track = GenomeTrack::new(genome.clone());
            let (written, note) = track.written(&scale, &theme, right);
            let note = note.expect("one name never fits");
            let starts = right - NOTE_INSET - text_width(&note, size - 1.0);
            for ((name, start, end), written) in genome.spans().into_iter().zip(&written) {
                let ends = (scale.x(start) + scale.x(end) + text_width(name, size)) / 2.0;
                assert!(!written || ends < starts, "{name} under {note} at {width}");
            }
            let unnamed = written.iter().filter(|written| !**written).count();
            assert!(note.starts_with(&format!("+{unnamed}")), "{note}");
            assert_eq!(track.named(&scale, &theme), (12 - unnamed, unnamed));
            short |= !note.contains("unlabelled");
        }
        assert!(
            short,
            "the number alone is written where the sentence covers a name"
        );
    }

    #[test]
    fn contigs_too_narrow_to_name_are_counted_rather_than_overprinted() {
        // Two hundred contigs and room for a handful of names.
        let many = Genome::new((0..200).map(|index| (format!("contig_{index}"), 20_000u64)));
        let theme = Theme::light();
        let scale = Scale::new(&many.region(), 0.0, 800.0);
        let track = GenomeTrack::new(many);
        let (written, unnamed) = track.named(&scale, &theme);
        assert_eq!(written, 0, "four pixels each");
        assert_eq!(unnamed, 200);

        let svg = Figure::new(track.genome().region())
            .show_region_label(false)
            .push(GenomeTrack::new(track.genome().clone()))
            .to_svg();
        assert!(svg.contains("+200 unlabelled"), "a silent drop is a lie");
        // And it is inside the band, not on the line above it that the clip
        // would take away.
        let at = svg.find("+200 unlabelled").unwrap();
        let head = &svg[..at];
        let y: f64 = head[head.rfind("y=\"").unwrap() + 3..]
            .split('"')
            .next()
            .unwrap()
            .parse()
            .unwrap();
        let clip_top: f64 = svg[svg.find("<clipPath").unwrap()..]
            .split("y=\"")
            .nth(1)
            .unwrap()
            .split('"')
            .next()
            .unwrap()
            .parse()
            .unwrap();
        assert!(y > clip_top, "the count sits above the band at {y}");
    }

    #[test]
    fn a_block_names_its_sequence_and_how_long_it_is() {
        let svg = Figure::new(genome().region())
            .show_region_label(false)
            .push(GenomeTrack::new(genome()))
            .to_svg();
        assert!(svg.contains("<title>chr1, 900,000 bp</title>"), "{svg}");
        assert!(svg.contains("<title>chr2, 600,000 bp</title>"));
        assert!(svg.contains("<title>chr3, 500,000 bp</title>"));
        assert_eq!(svg.matches("<title>").count(), 3);
        assert_eq!(svg.matches("<g>").count(), 3);
    }

    #[test]
    fn a_block_thinner_than_a_pixel_is_not_named() {
        // Two thousand contigs across the figure is under half a pixel each,
        // which is nothing a pointer can rest on.
        let many = Genome::new((0..2_000).map(|index| (format!("contig_{index}"), 20_000u64)));
        let svg = Figure::new(many.region())
            .show_region_label(false)
            .push(GenomeTrack::new(many))
            .to_svg();
        assert!(!svg.contains("<title>"), "{svg}");
    }

    #[test]
    fn turning_names_off_does_not_leave_the_count_behind() {
        let svg = Figure::new(genome().region())
            .show_region_label(false)
            .push(GenomeTrack::new(genome()).show_names(false))
            .to_svg();
        assert!(!svg.contains("unlabelled"));
        assert!(!svg.contains(">chr1</text>"));
    }

    #[test]
    fn an_empty_genome_draws_nothing_and_does_not_panic() {
        let empty = Genome::new(Vec::<(String, u64)>::new());
        let svg = Figure::new(empty.region())
            .show_region_label(false)
            .push(GenomeTrack::new(empty).label("assembly"))
            .to_svg();
        assert!(svg.starts_with("<svg "));
        assert!(!svg.contains("NaN"));
    }
}
