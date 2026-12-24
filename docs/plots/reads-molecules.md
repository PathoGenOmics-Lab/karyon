---
description: >-
  Plots that keep the evidence one molecule at a time: read pileups, split
  reads, methylation by molecule, splice junctions and nanopore signal.
---

# Reads and molecules

Plots that keep the evidence one molecule at a time, before reads are
collapsed into depth, a call or an average per site.
{ .k-lead }

## How to choose

| Your question | Plot | Build it with |
|:--|:--|:--|
| Does a call hold up in the reads behind it? | [Read pileup](../tracks/reads-molecules.md#pileuptrack) | `PileupTrack`, `--pileup` |
| Did one molecule align to several places, and in what order? | [Split reads](../tracks/reads-molecules.md#splitreadtrack) | `SplitReadTrack`, `--split-reads` |
| Are the methylated sites on the same molecules, or scattered across them? | [Methylation by molecule](../tracks/reads-molecules.md#bisulfitetrack) | `BisulfiteTrack`, `--bisulfite` |
| How many reads crossed each intron? | [Splice junctions](../tracks/reads-molecules.md#junctiontrack) | `JunctionTrack`, `--junctions` |
| What did the current look like before basecalling? | [Nanopore signal](../tracks/reads-molecules.md#squiggletrack) | `SquiggleTrack`, `--squiggle` |

## Plots

<div class="k-plots" markdown>

-   [![Reads packed into rows and coloured by strand, with a mismatch that lines up across several of them](../assets/cards/pileup.svg){ .k-light .k-card width="400" height="196" loading="lazy" }![Reads packed into rows and coloured by strand, with a mismatch that lines up across several of them](../assets/cards/pileup-dark.svg){ .k-dark .k-card width="400" height="196" loading="lazy" }](../tracks/reads-molecules.md#pileuptrack)

    **[Read pileup](../tracks/reads-molecules.md#pileuptrack)**
    Reads placed by their real CIGAR and packed into rows, with mismatches found against the reference and the reads past the row limit counted on the band.

-   [![Six reads each aligned in pieces that thin lines join, above a depth profile that rises where the inserted element is](../assets/cards/split-reads.svg){ .k-light .k-card width="400" height="259" loading="lazy" }![Six reads each aligned in pieces that thin lines join, above a depth profile that rises where the inserted element is](../assets/cards/split-reads-dark.svg){ .k-dark .k-card width="400" height="259" loading="lazy" }](../tracks/reads-molecules.md#splitreadtrack)

    **[Split reads](../tracks/reads-molecules.md#splitreadtrack)**
    One row per molecule and one bar per alignment, joined in the order the molecule ran, with any step back down the reference drawn under the row.

-   [![Fourteen molecules, one to a row, filled circles for methylated CpGs and open circles for the rest](../assets/cards/bisulfite.svg){ .k-light .k-card width="400" height="234" loading="lazy" }![Fourteen molecules, one to a row, filled circles for methylated CpGs and open circles for the rest](../assets/cards/bisulfite-dark.svg){ .k-dark .k-card width="400" height="234" loading="lazy" }](../tracks/reads-molecules.md#bisulfitetrack)

    **[Methylation by molecule](../tracks/reads-molecules.md#bisulfitetrack)**
    One row per read, a filled circle where a site is methylated, an open one where it is not and nothing where the read did not reach, so two alleles show as stripes.

-   [![Arcs between three exons labelled with read counts, the longest skipping the middle one, above the depth of the reads](../assets/cards/junctions.svg){ .k-light .k-card width="400" height="250" loading="lazy" }![Arcs between three exons labelled with read counts, the longest skipping the middle one, above the depth of the reads](../assets/cards/junctions-dark.svg){ .k-dark .k-card width="400" height="250" loading="lazy" }](../tracks/reads-molecules.md#junctiontrack)

    **[Splice junctions](../tracks/reads-molecules.md#junctiontrack)**
    One arc per intron, weighted and labelled by the reads that crossed it; arcs sit in lanes, so their height means nothing.

-   [![The current of one nanopore read, stepping between levels](../assets/start/card-signal.svg){ .k-light .k-card width="400" height="156" loading="lazy" }![The current of one nanopore read, stepping between levels](../assets/start/card-signal-dark.svg){ .k-dark .k-card width="400" height="156" loading="lazy" }](../tracks/reads-molecules.md#squiggletrack)

    **[Nanopore signal](../tracks/reads-molecules.md#squiggletrack)**
    Raw current against sample number, an envelope of the extremes when zoomed out and the samples themselves when zoomed in; a move table adds the called bases.

</div>

## Related

<div class="grid cards" markdown>

-   **[Signal and sequence](signal-sequence.md)**

    After the reads have become depth or a methylated fraction per site.

-   **[Variation and association](variation-association.md)**

    After the evidence has become a call.

-   **[File formats](../guide/formats.md)**

    BAM and SAM and its `SA` tag, STAR junction tables and Bismark extractor
    files, and how a CRAM comes in through `samtools`.

-   **[Recipes](../recipes.md)**

    Complete programs that stack several tracks into one figure.

</div>
