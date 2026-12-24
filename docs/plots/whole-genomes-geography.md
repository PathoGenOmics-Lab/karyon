---
description: >-
  Plots beyond one locus: where a window sits in its chromosome, a signal
  across a whole assembly, a circular genome and where samples were taken.
---

# Whole genomes and maps

Plots for context beyond one locus: where a window sits in its chromosome, a
signal across a whole assembly, a circular genome from end to end, and where
samples were taken.
{ .k-lead }

## How to choose

| Your question | Plot | Build it with |
|:--|:--|:--|
| Where in the chromosome is the window I am showing? | [Ideogram](../tracks/whole-genome.md#ideogramtrack) | `IdeogramTrack`, `--ideogram` |
| How does a signal run across every contig of an assembly? | [Whole assembly](../tracks/whole-genome.md#genometrack) | `GenomeTrack` over a `Genome`, or a scan, depth, windows or copy number file with no place |
| What does a circular chromosome or plasmid look like all the way round? | [Circular genome](../guide/plot.md) | `Rings`, `--circular` |
| Where were the samples taken, and what moved between places? | [Map](../guide/maps.md) | `Map`, Rust only |

A circular genome and a map are drawings rather than tracks: each has a
coordinate system of its own, and a `Panels` sheet puts them beside a figure.
For a tree around a map, see [phylogeny and clades](phylogeny-clades.md).

## Plots

<div class="k-plots" markdown>

-   [![A banded chromosome with a marker on the stretch shown under it, which holds two genes](../assets/cards/ideogram.svg){ .k-light .k-card width="400" height="144" loading="lazy" }![A banded chromosome with a marker on the stretch shown under it, which holds two genes](../assets/cards/ideogram-dark.svg){ .k-dark .k-card width="400" height="144" loading="lazy" }](../tracks/whole-genome.md#ideogramtrack)

    **[Ideogram](../tracks/whole-genome.md#ideogramtrack)**
    The whole chromosome across the plot with a marker on the region in view, banded from a UCSC cytoBand table.

-   [![A chromosome as a bare outline with a marker on the stretch shown under it, which holds one gene](../assets/cards/ideogram-bare.svg){ .k-light .k-card width="400" height="116" loading="lazy" }![A chromosome as a bare outline with a marker on the stretch shown under it, which holds one gene](../assets/cards/ideogram-bare-dark.svg){ .k-dark .k-card width="400" height="116" loading="lazy" }](../tracks/whole-genome.md#ideogramtrack)

    **[Bare ideogram](../tracks/whole-genome.md#ideogramtrack)**
    An outline for the sequences with no bands to draw, such as bacteria, plasmids, organelles, viruses and draft assemblies, which still shows where the window is.

-   [![An association scan across every contig of a draft assembly, the contigs beneath as alternating blocks](../assets/cards/assembly.svg){ .k-light .k-card width="400" height="192" loading="lazy" }![An association scan across every contig of a draft assembly, the contigs beneath as alternating blocks](../assets/cards/assembly-dark.svg){ .k-dark .k-card width="400" height="192" loading="lazy" }](../tracks/whole-genome.md#genometrack)

    **[Whole assembly](../tracks/whole-genome.md#genometrack)**
    Every sequence of an assembly laid end to end as named blocks, so any track can run across all of them on one axis.

-   [![A bacterial chromosome as concentric rings of genes on both strands and GC skew, with two genes named](../assets/cards/circular.svg){ .k-light .k-card width="400" height="400" loading="lazy" }![A bacterial chromosome as concentric rings of genes on both strands and GC skew, with two genes named](../assets/cards/circular-dark.svg){ .k-dark .k-card width="400" height="400" loading="lazy" }](../guide/plot.md)

    **[Circular genome](../guide/plot.md)**
    Position as an angle, with rings for features, markers, signals and a ruler, and chords across the middle for rearrangements.

-   [![Sampling sites on a globe, coded by continent in colour and shape, with arrows between four of them](../assets/cards/map.svg){ .k-light .k-card width="400" height="236" loading="lazy" }![Sampling sites on a globe, coded by continent in colour and shape, with arrows between four of them](../assets/cards/map-dark.svg){ .k-dark .k-card width="400" height="236" loading="lazy" }](../guide/maps.md)

    **[Map](../guide/maps.md)**
    Locations and flows you supply under an equirectangular, Mercator or orthographic projection; a coordinate off the Earth is counted, never moved.

</div>

## Related

<div class="grid cards" markdown>

-   **[Maps](../guide/maps.md)**

    Projections, flows, locations that cannot be drawn, and a tree around a
    map.

-   **[The Rust API](../guide/plot.md)**

    `Genome`, `Rings` and `Panels`, and how a figure is put together.

-   **[Phylogeny and clades](phylogeny-clades.md)**

    A circular tree framing a map, with its tips linked to where they were
    sampled.

-   **[Comparisons and alignments](comparisons-alignments.md)**

    One genome against another, rather than one genome in context.

</div>
