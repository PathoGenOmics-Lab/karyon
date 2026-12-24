---
description: >-
  Plots that compare sequences: multiple alignments column by column, domain
  architectures, dot plots, synteny ribbons and gene neighbourhoods.
---

# Comparisons and alignments

Plots that compare two or more sequences without losing orientation:
alignments column by column, domain architectures, dotplots, synteny ribbons
and gene neighbourhoods.
{ .k-lead }

## How to choose

| Your question | Plot | Build it with |
|:--|:--|:--|
| Where do aligned sequences disagree, column by column? | [Multiple alignment](../tracks/comparison.md#msatrack) | `MsaTrack`, `--msa` |
| Which domains does each protein carry, and in what order? | [Domain architectures](../tracks/comparison.md#domaintrack) | `DomainTrack`, `--domains` |
| What shape is the rearrangement between two sequences? | [Dotplot](../tracks/comparison.md#dotplottrack) | `DotplotTrack`, `--dotplot` |
| Where did each block of one sequence go in the other, in a band that stacks with the rest? | [Synteny ribbons](../tracks/comparison.md#syntenytrack) | `SyntenyTrack`, `--synteny` |
| What does one genome's locus have that another's lacks? | [Gene neighbourhoods](../tracks/comparison.md#locustrack) | `LocusTrack`, `--loci` with `--links` |

The dotplot and the ribbons take the same alignment blocks, so the same PAF
file can be drawn either way. For two trees over the same taxa, use a
[tanglegram](phylogeny-clades.md).

## Plots

<div class="k-plots" markdown>

-   [![Twenty columns of an alignment beside its tree, every letter shown and only the ones that differ coloured](../assets/start/card-alignment.svg){ .k-light .k-card width="400" height="260" loading="lazy" }![Twenty columns of an alignment beside its tree, every letter shown and only the ones that differ coloured](../assets/start/card-alignment-dark.svg){ .k-dark .k-card width="400" height="260" loading="lazy" }](../tracks/comparison.md#msatrack)

    **[Multiple alignment](../tracks/comparison.md#msatrack)**
    Rows over alignment columns with only the disagreements painted, against the consensus or a row you name.

-   [![Twenty-two columns of a protein alignment across five strains, every residue coloured by its chemical class, with one gap](../assets/cards/msa-protein.svg){ .k-light .k-card width="400" height="140" loading="lazy" }![Twenty-two columns of a protein alignment across five strains, every residue coloured by its chemical class, with one gap](../assets/cards/msa-protein-dark.svg){ .k-dark .k-card width="400" height="140" loading="lazy" }](../tracks/comparison.md#msatrack)

    **[Protein alignment](../tracks/comparison.md#msatrack)**
    Every residue shown and coloured by one of six physicochemical classes.

-   [![Four proteins beside their tree, each with a sensor and a kinase domain, two of them with one or two repeats between](../assets/cards/domains.svg){ .k-light .k-card width="400" height="163" loading="lazy" }![Four proteins beside their tree, each with a sensor and a kinase domain, two of them with one or two repeats between](../assets/cards/domains-dark.svg){ .k-dark .k-card width="400" height="163" loading="lazy" }](../tracks/comparison.md#domaintrack)

    **[Domain architectures](../tracks/comparison.md#domaintrack)**
    Domains, motifs or repeats as labelled intervals, one protein per row and one colour per label; a tree beside the rows makes a gain or a loss read by clade.

-   [![Two assemblies as a dotplot: a broken blue diagonal, and one pink stretch running the other way where the sequence is turned round](../assets/start/card-dotplot.svg){ .k-light .k-card width="400" height="284" loading="lazy" }![Two assemblies as a dotplot: a broken blue diagonal, and one pink stretch running the other way where the sequence is turned round](../assets/start/card-dotplot-dark.svg){ .k-dark .k-card width="400" height="284" loading="lazy" }](../tracks/comparison.md#dotplottrack)

    **[Dotplot](../tracks/comparison.md#dotplottrack)**
    Alignment blocks as diagonals on two axes: an inversion is an anti-diagonal, and a translocation is a diagonal that has slid sideways.

-   [![Two assemblies joined by ribbons, straight where they agree, crossed and pink where a stretch is turned round](../assets/start/card-assemblies.svg){ .k-light .k-card width="400" height="204" loading="lazy" }![Two assemblies joined by ribbons, straight where they agree, crossed and pink where a stretch is turned round](../assets/start/card-assemblies-dark.svg){ .k-dark .k-card width="400" height="204" loading="lazy" }](../tracks/comparison.md#syntenytrack)

    **[Synteny ribbons](../tracks/comparison.md#syntenytrack)**
    The same blocks as ribbons between two bars, compact enough to stack under coverage and genes; an inversion is a twist.

-   [![One gene cluster in three genomes, genes as arrows joined by grey identity ribbons, with five genes in blue that the third genome has lost](../assets/cards/loci.svg){ .k-light .k-card width="400" height="258" loading="lazy" }![One gene cluster in three genomes, genes as arrows joined by grey identity ribbons, with five genes in blue that the third genome has lost](../assets/cards/loci-dark.svg){ .k-dark .k-card width="400" height="258" loading="lazy" }](../tracks/comparison.md#locustrack)

    **[Gene neighbourhoods](../tracks/comparison.md#locustrack)**
    One row per genome, genes as arrows and identity ribbons to the row below; genes with no match are outlined, because the absence is usually the finding.

</div>

## Related

<div class="grid cards" markdown>

-   **[Variation and association](variation-association.md)**

    Only the variable sites, when most of an alignment agrees.

-   **[Phylogeny and clades](phylogeny-clades.md)**

    Alignments and domains sorted by a tree, and two trees face to face.

-   **[Whole genomes and maps](whole-genomes-geography.md)**

    Context across a whole chromosome or assembly.

-   **[File formats](../guide/formats.md)**

    How PAF, aligned FASTA and InterProScan tables are read.

</div>
