---
description: >-
  Plots for calls and their patterns across samples: variants, genotypes, copy
  number, variable sites, association scans, linkage and selection.
---

# Variation and association

Plots for calls and the patterns they make across samples: point and
structural variants, the genotypes of a cohort, copy number, variable sites,
genotype matrices and heatmaps, association scans, linkage and other pairs,
and site-wise selection.
{ .k-lead }

## How to choose

Choose by what carries the result: one position, two breakpoints, a fitted
segment, a variable column, a cell for each sample and site, or one test per
position.

| Your question | Plot | Build it with |
|:--|:--|:--|
| Where are the calls, and how strong is each one? | [Point variants](../tracks/variation.md#varianttrack) | `VariantTrack`, `--variants` |
| Which two positions does a rearrangement join? | [Structural variants](../tracks/variation.md#structuraltrack) | `StructuralTrack`, `--structural` |
| How many copies are there, and has one allele been lost? | [Copy number](../tracks/variation.md#copynumbertrack) | `CopyNumberTrack`, `--copy-number`, with `--ploidy` |
| Which sites tell closely related samples apart? | [Variable sites](../tracks/variation.md#snptrack) | `SnpTrack`, `--snps` |
| Which call does each sample carry, from a VCF? | [Genotypes by sample](../tracks/variation.md#genotypetrack) | `GenotypeTrack`, `--genotypes` |
| Which samples carry what, site by site? | [Genotype matrix](../tracks/variation.md#matrixtrack) | `MatrixTrack`, `--matrix` |
| Which samples lost or gained a stretch, window by window? | [Heatmap of samples](../tracks/variation.md#matrixtrack) | `MatrixTrack::windows`, `--heatmap` |
| Where does a scan cross its significance line? | [Association scan](../tracks/variation.md#manhattantrack) | `ManhattanTrack`, `--manhattan` |
| Which markers of a peak travel with its strongest? | [Scan coloured by linkage](../tracks/variation.md#manhattantrack) | `ManhattanTrack::linkage`, `--manhattan` with `--ld` |
| Which variants are inherited together, or which places are in contact? | [Pairs of positions](../tracks/variation.md#pairtrack) | `PairTrack`, `--pairs` |
| Which codons are under selection, and in which direction? | [Site-wise selection](../tracks/variation.md#selectiontrack) | `SelectionTrack`, `--selection` |

## Plots

<div class="k-plots" markdown>

-   [![Variant calls as lollipops coloured by consequence and as tall as their frequency, above a gene](../assets/start/card-variants.svg){ .k-light .k-card width="400" height="193" loading="lazy" }![Variant calls as lollipops coloured by consequence and as tall as their frequency, above a gene](../assets/start/card-variants-dark.svg){ .k-dark .k-card width="400" height="193" loading="lazy" }](../tracks/variation.md#varianttrack)

    **[Point variants](../tracks/variation.md#varianttrack)**
    Point events as lollipops whose height is a value, or as plain ticks when there are too many for heads, with categories coloured in the order they first appear.

-   [![Twelve samples beside their tree, a short grey bar where a sample has the reference and a dark one where it carries the other allele](../assets/start/card-genotypes.svg){ .k-light .k-card width="400" height="268" loading="lazy" }![Twelve samples beside their tree, a short grey bar where a sample has the reference and a dark one where it carries the other allele](../assets/start/card-genotypes-dark.svg){ .k-dark .k-card width="400" height="268" loading="lazy" }](../tracks/variation.md#genotypetrack)

    **[Genotypes by sample](../tracks/variation.md#genotypetrack)**
    The call of each sample at each site of a VCF, a row per sample and each call at its position, with sites closer than a cell pooled a pixel at a time.

-   [![Structural calls as arcs between their breakpoints, above a depth profile that falls to nothing in the deletion and doubles in the duplication](../assets/cards/structural.svg){ .k-light .k-card width="400" height="257" loading="lazy" }![Structural calls as arcs between their breakpoints, above a depth profile that falls to nothing in the deletion and doubles in the duplication](../assets/cards/structural-dark.svg){ .k-dark .k-card width="400" height="257" loading="lazy" }](../tracks/variation.md#structuraltrack)

    **[Structural variants](../tracks/variation.md#structuraltrack)**
    Each call as an arc between its two breakpoints, heavier with more supporting reads; a coverage track beneath shows whether the depth agrees.

-   [![The copy number of a tumour along its chromosomes, gains in pink, losses in blue and lost heterozygosity in green](../assets/start/card-copies.svg){ .k-light .k-card width="400" height="198" loading="lazy" }![The copy number of a tumour along its chromosomes, gains in pink, losses in blue and lost heterozygosity in green](../assets/start/card-copies-dark.svg){ .k-dark .k-card width="400" height="198" loading="lazy" }](../tracks/variation.md#copynumbertrack)

    **[Copy number](../tracks/variation.md#copynumbertrack)**
    Fitted segments drawn at their level on a ladder of whole copies, loss of heterozygosity in a lane of its own, and balanced wherever you say it is.

-   [![Eight isolates beside their tree and the variable sites of their alignment, only the letters that differ shown, with a count at each row](../assets/cards/snps.svg){ .k-light .k-card width="400" height="209" loading="lazy" }![Eight isolates beside their tree and the variable sites of their alignment, only the letters that differ shown, with a count at each row](../assets/cards/snps-dark.svg){ .k-dark .k-card width="400" height="209" loading="lazy" }](../tracks/variation.md#snptrack)

    **[Variable sites](../tracks/variation.md#snptrack)**
    Only the columns that vary, evenly spaced and each labelled with its position; a tree beside the rows lines a clade's shared changes up into a block.

-   [![Ten samples by sixteen sites as a grid, dark where a sample carries the variant and grey where there is no call](../assets/cards/matrix.svg){ .k-light .k-card width="400" height="235" loading="lazy" }![Ten samples by sixteen sites as a grid, dark where a sample carries the variant and grey where there is no call](../assets/cards/matrix-dark.svg){ .k-dark .k-card width="400" height="235" loading="lazy" }](../tracks/variation.md#matrixtrack)

    **[Genotype matrix](../tracks/variation.md#matrixtrack)**
    One row per sample and one cell per site at its real coordinate, where a sample without the allele, a sample never typed and a stretch with no site all look different.

-   [![Eight samples by eighteen genes in the order of their tree, each side of it missing one island of genes](../assets/cards/presence.svg){ .k-light .k-card width="400" height="252" loading="lazy" }![Eight samples by eighteen genes in the order of their tree, each side of it missing one island of genes](../assets/cards/presence-dark.svg){ .k-dark .k-card width="400" height="252" loading="lazy" }](../tracks/variation.md#matrixtrack)

    **[Presence and absence by descent](../tracks/variation.md#matrixtrack)**
    The same matrix sorted by a tree drawn beside it, which turns a speckle into blocks a clade carries.

-   [![An association scan across twelve chromosomes with two towers above the dashed threshold line](../assets/start/card-scan.svg){ .k-light .k-card width="400" height="152" loading="lazy" }![An association scan across twelve chromosomes with two towers above the dashed threshold line](../assets/start/card-scan-dark.svg){ .k-dark .k-card width="400" height="152" loading="lazy" }](../tracks/variation.md#manhattantrack)

    **[Association scan](../tracks/variation.md#manhattantrack)**
    One point per test, a threshold you set and the points above it ringed; laid over a `Genome`, the scan runs across a whole assembly.

-   [![The peak of a scan, each marker coloured by its linkage with the strongest, a purple diamond with its name](../assets/start/card-linkage.svg){ .k-light .k-card width="400" height="218" loading="lazy" }![The peak of a scan, each marker coloured by its linkage with the strongest, a purple diamond with its name](../assets/start/card-linkage-dark.svg){ .k-dark .k-card width="400" height="218" loading="lazy" }](../tracks/variation.md#manhattantrack)

    **[Scan coloured by linkage](../tracks/variation.md#manhattantrack)**
    A peak as LocusZoom draws one: every marker coloured by its r² with the lead in five bins, so a second signal beside the first stands out in the blues of weak linkage.

-   [![Forty samples as rows of cells along a chromosome, one clade missing a stretch and three samples carrying another twice](../assets/start/card-heatmap.svg){ .k-light .k-card width="400" height="334" loading="lazy" }![Forty samples as rows of cells along a chromosome, one clade missing a stretch and three samples carrying another twice](../assets/start/card-heatmap-dark.svg){ .k-dark .k-card width="400" height="334" loading="lazy" }](../tracks/variation.md#matrixtrack)

    **[Heatmap of samples](../tracks/variation.md#matrixtrack)**
    A value per sample per window, each sample read against its own usual value, in the order of a tree.

-   [![A triangle under a gene in which each pair of variants is a cell coloured by its linkage, with three dark blocks of variants inherited together](../assets/start/card-pairs.svg){ .k-light .k-card width="400" height="285" loading="lazy" }![A triangle under a gene in which each pair of variants is a cell coloured by its linkage, with three dark blocks of variants inherited together](../assets/start/card-pairs-dark.svg){ .k-dark .k-card width="400" height="285" loading="lazy" }](../tracks/variation.md#pairtrack)

    **[Pairs of positions](../tracks/variation.md#pairtrack)**
    Linkage or contacts as a triangle hung under the axis, and a few pairs far apart as arcs.

-   [![The evidence for selection at each site of a gene, two stretches of sites above the threshold, with the two rates beneath](../assets/start/card-selection.svg){ .k-light .k-card width="400" height="216" loading="lazy" }![The evidence for selection at each site of a gene, two stretches of sites above the threshold, with the two rates beneath](../assets/start/card-selection-dark.svg){ .k-dark .k-card width="400" height="216" loading="lazy" }](../tracks/variation.md#selectiontrack)

    **[Site-wise selection](../tracks/variation.md#selectiontrack)**
    Evidence, as a p-value or a posterior, in one tier and the signed log2(ω) effect in another, so a significant purifying site still reads as purifying.

</div>

## Related

<div class="grid cards" markdown>

-   **[Reads and molecules](reads-molecules.md)**

    The reads and molecules behind a call.

-   **[Phylogeny and clades](phylogeny-clades.md)**

    Calls read on a tree, and spans painted onto the clades that carry them.

-   **[Annotation and coordinates](annotation-coordinates.md)**

    The genes and codons a call lands in.

-   **[Whole genomes and maps](whole-genomes-geography.md)**

    A whole assembly laid end to end under a genome-wide scan.

</div>
