---
description: >-
  Plots that name what lies along a sequence and how to read positions on it:
  gene models, transcription units, reading frames, rulers and keys.
---

# Annotation and coordinates

Plots that name what lies along a sequence and show how to read positions on
it: gene models, transcription units, reading frames, rulers in bases or
codons, and a key to the colours.
{ .k-lead }

## How to choose

| Your question | Plot | Build it with |
|:--|:--|:--|
| Where are the genes, exons, repeats or primers? | [Features](../tracks/annotation.md#featuretrack) | `FeatureTrack`, `--features` |
| Which genes share one transcript, and where does it start and stop? | [Transcription units](../tracks/annotation.md#transcriptionunittrack) | `TranscriptionUnitTrack`, Rust only |
| Could an unannotated stretch be coding, and on which strand? | [Six reading frames](../tracks/annotation.md#orftrack) | `OrfTrack`, `--orfs` |
| Which position is this, as a genome browser would number it? | [Coordinate ruler](../tracks/scales-keys.md#axistrack) | `AxisTrack`, added at the bottom by `plot()` and by the command line; `--axis` places it |
| Which residue is this, as in S450L or V600E? | [Codon ruler](../tracks/scales-keys.md#codontrack) | `CodonTrack`, `--codons` |
| What do the colours and shapes stand for? | [Legend](../tracks/scales-keys.md#legendtrack) | `LegendTrack`, Rust only |

## Plots

<div class="k-plots" markdown>

-   [![The genes of a plasmid as arrows, blue on the forward strand and pink on the reverse, packed into two rows over a ruler](../assets/start/card-features.svg){ .k-light .k-card width="400" height="97" loading="lazy" }![The genes of a plasmid as arrows, blue on the forward strand and pink on the reverse, packed into two rows over a ruler](../assets/start/card-features-dark.svg){ .k-dark .k-card width="400" height="97" loading="lazy" }](../tracks/annotation.md#featuretrack)

    **[Features](../tracks/annotation.md#featuretrack)**
    Intervals from BED or GFF3 packed into as few rows as the zoom allows, with strand shown by an arrowhead and by the strand colours the other tracks use.

-   [![Three transcription units over a gene cluster, each a bent arrow at its start site with a hairpin or a bar at its end, above the gene models](../assets/cards/transcripts.svg){ .k-light .k-card width="400" height="201" loading="lazy" }![Three transcription units over a gene cluster, each a bent arrow at its start site with a hairpin or a bar at its end, above the gene models](../assets/cards/transcripts-dark.svg){ .k-dark .k-card width="400" height="201" loading="lazy" }](../tracks/annotation.md#transcriptionunittrack)

    **[Transcription units](../tracks/annotation.md#transcriptionunittrack)**
    One RNA from its start site through its leader to its terminator, so the genes in a feature track beneath it read as transcribed together.

-   [![A gene above its six reading frames, stop codons as ticks and open stretches as bars, the forward frames in blue and the reverse in pink](../assets/start/card-orfs.svg){ .k-light .k-card width="400" height="202" loading="lazy" }![A gene above its six reading frames, stop codons as ticks and open stretches as bars, the forward frames in blue and the reverse in pink](../assets/start/card-orfs-dark.svg){ .k-dark .k-card width="400" height="202" loading="lazy" }](../tracks/annotation.md#orftrack)

    **[Six reading frames](../tracks/annotation.md#orftrack)**
    Stops and open stretches in all six frames, worked out from the sequence alone; requiring a start codon is a separate switch, off by default.

-   [![Two genes above a ruler with round labels in kilobases](../assets/start/card-ruler.svg){ .k-light .k-card width="400" height="97" loading="lazy" }![Two genes above a ruler with round labels in kilobases](../assets/start/card-ruler-dark.svg){ .k-dark .k-card width="400" height="97" loading="lazy" }](../tracks/scales-keys.md#axistrack)

    **[Coordinate ruler](../tracks/scales-keys.md#axistrack)**
    Round, 1-based tick labels in one unit for the whole ruler: the numbers you would type into a genome browser.

-   [![Variant calls over fourteen codons of a gene, the codons numbered and translated beneath the bases](../assets/start/card-codons.svg){ .k-light .k-card width="400" height="246" loading="lazy" }![Variant calls over fourteen codons of a gene, the codons numbered and translated beneath the bases](../assets/start/card-codons-dark.svg){ .k-dark .k-card width="400" height="246" loading="lazy" }](../tracks/scales-keys.md#codontrack)

    **[Codon ruler](../tracks/scales-keys.md#codontrack)**
    Codons numbered and translated along a coding sequence, counting from the far end on the reverse strand, so a change can be named by its residue.

-   [![Six elements along a sequence in three colours, and a legend under them naming the exon, the repeat and the enhancer](../assets/cards/legend.svg){ .k-light .k-card width="400" height="108" loading="lazy" }![Six elements along a sequence in three colours, and a legend under them naming the exon, the repeat and the enhancer](../assets/cards/legend-dark.svg){ .k-dark .k-card width="400" height="108" loading="lazy" }](../tracks/scales-keys.md#legendtrack)

    **[Legend](../tracks/scales-keys.md#legendtrack)**
    A key as a band of its own, placed where you push it and wrapped onto another row rather than dropping an entry.

</div>

## Related

<div class="grid cards" markdown>

-   **[Signal and sequence](signal-sequence.md)**

    The measurements an annotation sits beside.

-   **[Variation and association](variation-association.md)**

    Calls that land inside genes and codons.

-   **[Whole genomes and maps](whole-genomes-geography.md)**

    Where the locus sits in its chromosome or its assembly.

-   **[Coordinates](../how-it-works/coordinates.md)**

    Why positions are 0-based inside karyon and 1-based wherever a reader
    sees them.

</div>
