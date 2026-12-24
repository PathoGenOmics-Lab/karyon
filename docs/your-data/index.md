---
title: What do you have?
description: Pick the kind of data you have, and see the command that draws it and the figure it makes.
hide:
  - toc
---

# What do you have?

Find your files. Each page has the command, the figure it draws, and buttons
that draw it other ways.
{ .k-lead }

<div class="k-plots" markdown>

-   [![Reads, calls and genes](../assets/start/card-reads.svg){ .k-light .k-card width="400" height="310" loading="lazy" }![Reads, calls and genes](../assets/start/card-reads-dark.svg){ .k-dark .k-card width="400" height="310" loading="lazy" }](reads.md)

    **[Reads, calls and genes](reads.md)**
    Depth, variants and genes over one place.

    `.bam` `.vcf` `.gff3`
    { .k-ext }

-   [![An association scan](../assets/start/card-scan.svg){ .k-light .k-card width="400" height="152" loading="lazy" }![An association scan](../assets/start/card-scan-dark.svg){ .k-dark .k-card width="400" height="152" loading="lazy" }](scan.md)

    **[An association scan](scan.md)**
    A table from PLINK, REGENIE, SAIGE or another tool.

    `.assoc` `.regenie` `.glm.linear`
    { .k-ext }

-   [![A tree and its samples](../assets/start/card-folded.svg){ .k-light .k-card width="400" height="310" loading="lazy" }![A tree and its samples](../assets/start/card-folded-dark.svg){ .k-dark .k-card width="400" height="310" loading="lazy" }](tree.md)

    **[A tree and its samples](tree.md)**
    A phylogeny, with what you know about each sample.

    `.nwk` `.treefile`
    { .k-ext }

-   [![An alignment and its tree](../assets/start/card-alignment.svg){ .k-light .k-card width="400" height="260" loading="lazy" }![An alignment and its tree](../assets/start/card-alignment-dark.svg){ .k-dark .k-card width="400" height="260" loading="lazy" }](alignment.md)

    **[An alignment and its tree](alignment.md)**
    Aligned sequences, in the order of their tree.

    `.fasta` `.aln`
    { .k-ext }

-   [![Two assemblies](../assets/start/card-assemblies.svg){ .k-light .k-card width="400" height="204" loading="lazy" }![Two assemblies](../assets/start/card-assemblies-dark.svg){ .k-dark .k-card width="400" height="204" loading="lazy" }](assemblies.md)

    **[Two assemblies](assemblies.md)**
    How two assemblies line up.

    `.paf`
    { .k-ext }

-   [![A whole sequence](../assets/start/card-genome.svg){ .k-light .k-card width="400" height="226" loading="lazy" }![A whole sequence](../assets/start/card-genome-dark.svg){ .k-dark .k-card width="400" height="226" loading="lazy" }](genome.md)

    **[A whole sequence](genome.md)**
    Depth or copy number along whole chromosomes, or as a circle.

    `.bedgraph` `.bw` `.cns`
    { .k-ext }

-   [![A plasmid drawn round](../assets/start/card-plasmid.svg){ .k-light .k-card width="400" height="400" loading="lazy" }![A plasmid drawn round](../assets/start/card-plasmid-dark.svg){ .k-dark .k-card width="400" height="400" loading="lazy" }](plasmid.md)

    **[A plasmid or circular genome](plasmid.md)**
    An annotated plasmid, its genes as arrows on a ring.

    `.gff3` `.fa`
    { .k-ext }

-   [![A heatmap of many samples](../assets/start/card-heatmap.svg){ .k-light .k-card width="400" height="334" loading="lazy" }![A heatmap of many samples](../assets/start/card-heatmap-dark.svg){ .k-dark .k-card width="400" height="334" loading="lazy" }](samples.md)

    **[A heatmap of many samples](samples.md)**
    One value per sample and window, in the order of a tree.

    `.tsv`
    { .k-ext }

-   [![Genotypes of many samples](../assets/start/card-genotypes.svg){ .k-light .k-card width="400" height="268" loading="lazy" }![Genotypes of many samples](../assets/start/card-genotypes-dark.svg){ .k-dark .k-card width="400" height="268" loading="lazy" }](genotypes.md)

    **[Genotypes of many samples](genotypes.md)**
    Who carries which allele, a row per sample.

    `.vcf` `.bcf`
    { .k-ext }

-   [![Pairs of positions](../assets/start/card-pairs.svg){ .k-light .k-card width="400" height="284" loading="lazy" }![Pairs of positions](../assets/start/card-pairs-dark.svg){ .k-dark .k-card width="400" height="284" loading="lazy" }](pairs.md)

    **[Pairs of positions](pairs.md)**
    Linkage, Hi-C contacts or scores between sites.

    `.ld` `.hic` `.bedpe`
    { .k-ext }

-   [![Counts over time](../assets/start/card-time.svg){ .k-light .k-card width="400" height="342" loading="lazy" }![Counts over time](../assets/start/card-time-dark.svg){ .k-dark .k-card width="400" height="342" loading="lazy" }](time.md)

    **[Counts over time](time.md)**
    Lineages or mutations over time, and an estimate beside them.

    `.tsv` `.csv`
    { .k-ext }

-   [![Selection along a gene](../assets/start/card-selection.svg){ .k-light .k-card width="400" height="216" loading="lazy" }![Selection along a gene](../assets/start/card-selection-dark.svg){ .k-dark .k-card width="400" height="216" loading="lazy" }](selection.md)

    **[Selection along a gene](selection.md)**
    A test at each codon, from HyPhy or a table of your own.

    `.csv` `.tsv`
    { .k-ext }

-   [![A nanopore signal](../assets/start/card-signal.svg){ .k-light .k-card width="400" height="156" loading="lazy" }![A nanopore signal](../assets/start/card-signal-dark.svg){ .k-dark .k-card width="400" height="156" loading="lazy" }](signal.md)

    **[A nanopore signal](signal.md)**
    The raw current of a read.

    `.slow5`
    { .k-ext }

</div>

- **Not sure which?** [Open your files in the
  playground](../playground.md#your-own-files), and it picks for you.
- **Another file?** [File formats](../guide/formats.md) has every one karyon
  reads, and the [gallery](../plots/index.md) every figure it draws.
- **Have your figure?** [Size it for a paper](paper.md).
- **Nothing drawn?** Find [the message you got](troubles.md).
