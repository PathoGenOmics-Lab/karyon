---
description: >-
  Plots for a value or a symbol at every position: read depth, statistics in
  windows, methylation by strand, reference bases, logos and attribution.
---

# Signal and sequence

Plots for a value or a symbol at every position: read depth, a statistic in
windows, methylation by strand, the reference bases, sequence logos and
per-base model attribution.
{ .k-lead }

## How to choose

Decide first what zero means for your values: the floor they rise from, as for
depth; a line they fall either side of, as for a statistic in windows; or
nothing at all, as for bases and letters.

| Your question | Plot | Build it with |
|:--|:--|:--|
| How much is there at each base, counting up from zero? | [Coverage](../tracks/signal-sequence.md#coveragetrack) | `CoverageTrack`, `--coverage` |
| Which side of its baseline does each window fall on? | [Windowed statistic](../tracks/signal-sequence.md#windowtrack) | `WindowTrack`, `--windows` |
| How methylated is each site, strand by strand? | [Methylation by strand](../tracks/signal-sequence.md#methylationtrack) | `MethylationTrack`, `--methylation` |
| What are the reference bases here? | [Reference sequence](../tracks/signal-sequence.md#sequencetrack) | `SequenceTrack`, `--sequence` |
| What does a motif look like across aligned sequences? | [Sequence logo](../tracks/signal-sequence.md#logotrack) | `LogoTrack`, `--logo` |
| Which bases did a model rely on, and in which direction? | [Per-base attribution](../tracks/signal-sequence.md#dynseqtrack) | `DynseqTrack`, `--dynseq` with `--with-sequence` |

## Plots

<div class="k-plots" markdown>

-   [![Read depth of two samples along a chromosome, the first with a stretch no read covers and a stretch at twice the depth](../assets/start/card-coverage.svg){ .k-light .k-card width="400" height="226" loading="lazy" }![Read depth of two samples along a chromosome, the first with a stretch no read covers and a stretch at twice the depth](../assets/start/card-coverage-dark.svg){ .k-dark .k-card width="400" height="226" loading="lazy" }](../tracks/signal-sequence.md#coveragetrack)

    **[Coverage](../tracks/signal-sequence.md#coveragetrack)**
    One value per base drawn up from a floor of zero, each pixel column showing its maximum, or its minimum when you are hunting dropouts.

-   [![pN/pS and GC skew in windows, each drawn either side of its own baseline with a colour for each side](../assets/cards/windows.svg){ .k-light .k-card width="400" height="184" loading="lazy" }![pN/pS and GC skew in windows, each drawn either side of its own baseline with a colour for each side](../assets/cards/windows-dark.svg){ .k-dark .k-card width="400" height="184" loading="lazy" }](../tracks/signal-sequence.md#windowtrack)

    **[Windowed statistic](../tracks/signal-sequence.md#windowtrack)**
    A statistic per window drawn either side of the line it is read against, such as pN/pS, GC skew or Tajima's D.

-   [![Methylation at GATC sites around an origin of replication, forward strand above the line and reverse below, where the origin stands near zero](../assets/cards/methylation.svg){ .k-light .k-card width="400" height="153" loading="lazy" }![Methylation at GATC sites around an origin of replication, forward strand above the line and reverse below, where the origin stands near zero](../assets/cards/methylation-dark.svg){ .k-dark .k-card width="400" height="153" loading="lazy" }](../tracks/signal-sequence.md#methylationtrack)

    **[Methylation by strand](../tracks/signal-sequence.md#methylationtrack)**
    The methylated fraction at each site with each strand in its own lane, calls from too few reads dropped and counted, and the rest faded by depth.

-   [![Thirty-five bases as coloured letters, with three variant calls under the ones they change](../assets/start/card-sequence.svg){ .k-light .k-card width="400" height="151" loading="lazy" }![Thirty-five bases as coloured letters, with three variant calls under the ones they change](../assets/start/card-sequence-dark.svg){ .k-dark .k-card width="400" height="151" loading="lazy" }](../tracks/signal-sequence.md#sequencetrack)

    **[Reference sequence](../tracks/signal-sequence.md#sequencetrack)**
    The bases as letters when there is room, coloured blocks when there is not, and a prompt to zoom in once they are too thin to draw.

-   [![One motif drawn as information in bits, and as enrichment above the line with depletion below it](../assets/cards/logo.svg){ .k-light .k-card width="400" height="232" loading="lazy" }![One motif drawn as information in bits, and as enrichment above the line with depletion below it](../assets/cards/logo-dark.svg){ .k-dark .k-card width="400" height="232" loading="lazy" }](../tracks/signal-sequence.md#logotrack)

    **[Sequence logo](../tracks/signal-sequence.md#logotrack)**
    A motif from aligned sequences or a weight matrix, scored as probability, information or enrichment against a background, with depletion hanging below the line.

-   [![Four columns scored three ways: log odds puts the weight on the missing letter, divergence and difference on the frequent ones](../assets/cards/logo-scores.svg){ .k-light .k-card width="400" height="288" loading="lazy" }![Four columns scored three ways: log odds puts the weight on the missing letter, divergence and difference on the frequent ones](../assets/cards/logo-scores-dark.svg){ .k-dark .k-card width="400" height="288" loading="lazy" }](../tracks/signal-sequence.md#logotrack)

    **[Logo scores compared](../tracks/signal-sequence.md#logotrack)**
    Seven scores to choose from, and the choice decides which column reads loudest, not only how the logo looks.

-   [![One motif from five sequences, from the same five shrunk to almost nothing, and from five hundred](../assets/cards/logo-stability.svg){ .k-light .k-card width="400" height="288" loading="lazy" }![One motif from five sequences, from the same five shrunk to almost nothing, and from five hundred](../assets/cards/logo-stability-dark.svg){ .k-dark .k-card width="400" height="288" loading="lazy" }](../tracks/signal-sequence.md#logotrack)

    **[Stabilised logo](../tracks/signal-sequence.md#logotrack)**
    Each column shrunk towards the background, more when it rests on fewer sequences, so five sequences do not look as certain as five hundred.

-   [![A sequence logo whose symbols are three-letter amino acid codes](../assets/cards/logo-protein.svg){ .k-light .k-card width="400" height="216" loading="lazy" }![A sequence logo whose symbols are three-letter amino acid codes](../assets/cards/logo-protein-dark.svg){ .k-dark .k-card width="400" height="216" loading="lazy" }](../tracks/signal-sequence.md#logotrack)

    **[Logo of any alphabet](../tracks/signal-sequence.md#logotrack)**
    Symbols are strings, so three-letter residue codes and k-mers stack the way bases do.

-   [![A promoter where each base is a letter sized by its score, a motif standing tall and four bases below the line](../assets/cards/dynseq.svg){ .k-light .k-card width="400" height="216" loading="lazy" }![A promoter where each base is a letter sized by its score, a motif standing tall and four bases below the line](../assets/cards/dynseq-dark.svg){ .k-dark .k-card width="400" height="216" loading="lazy" }](../tracks/signal-sequence.md#dynseqtrack)

    **[Per-base attribution](../tracks/signal-sequence.md#dynseqtrack)**
    One signed score per base drawn as the base itself: tall where the model relied on it, hanging below the line where it pulled the prediction down.

</div>

## Related

<div class="grid cards" markdown>

-   **[Reads and molecules](reads-molecules.md)**

    Methylation one read at a time, raw nanopore current, and the reads behind
    a depth profile.

-   **[Variation and association](variation-association.md)**

    When a position carries a call rather than a value.

-   **[Annotation and coordinates](annotation-coordinates.md)**

    Genes, reading frames and rulers to put under a signal.

-   **[File formats](../guide/formats.md)**

    What bedGraph, `samtools depth` and bedMethyl are read as, and which
    convention each one counts positions in.

</div>
