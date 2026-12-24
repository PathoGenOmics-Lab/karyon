---
description: >-
  Plots that put a tree beside the evidence: annotated trees in several
  layouts, tanglegrams, spans painted onto clades and a tree around a map.
---

# Phylogeny and clades

Plots that put a tree beside the evidence: annotated trees in several layouts,
two trees face to face, genomic spans painted onto clades, and a tree around a
map. karyon draws the tree you give it; it does not infer one.
{ .k-lead }

## How to choose

| Your question | Plot | Build it with |
|:--|:--|:--|
| What does the tree say, with its support and metadata beside it? | [Annotated tree](../tracks/phylogeny.md#treetrack) | `TreeTrack`, `--tree` |
| Where do two trees over the same taxa disagree? | [Tanglegram](../tracks/phylogeny.md#tanglegramtrack) | `TanglegramTrack`, `--tanglegram` with `--against` |
| Which clades carry a genomic span, and is it one event? | [Clade blocks](../tracks/phylogeny.md#cladetrack) | `CladeTrack`, `--clades` with `--with-tree` |
| Where were the tips sampled? | [Tree around a map](../guide/maps.md) | `PhyloMap`, Rust only |

To sort rows of sites, genes, residues or domains by a tree, hand the tree to
`SnpTrack`, `MatrixTrack`, `MsaTrack` or `DomainTrack` with `.tree()`: their
plots are under [variation](variation-association.md) and
[comparisons](comparisons-alignments.md).

## Plots

<div class="k-plots" markdown>

-   [![A tree with its clades folded to triangles, each named by a tip and the count of the rest, and a strip of lineages beside it](../assets/start/card-folded.svg){ .k-light .k-card width="400" height="310" loading="lazy" }![A tree with its clades folded to triangles, each named by a tip and the count of the rest, and a strip of lineages beside it](../assets/start/card-folded-dark.svg){ .k-dark .k-card width="400" height="310" loading="lazy" }](../tracks/phylogeny.md#treetrack)

    **[Annotated tree](../tracks/phylogeny.md#treetrack)**
    A phylogram, cladogram or time tree with metadata aligned to its tips, branches coloured by a trait and clades collapsed without changing the tree.

-   [![Forty samples as a circular tree inside a ring coloured by lineage](../assets/start/card-circular-tree.svg){ .k-light .k-card width="400" height="468" loading="lazy" }![Forty samples as a circular tree inside a ring coloured by lineage](../assets/start/card-circular-tree-dark.svg){ .k-dark .k-card width="400" height="468" loading="lazy" }](../tracks/phylogeny.md#treetrack)

    **[Circular and radial trees](../tracks/phylogeny.md#treetrack)**
    The same tree as a full circle, a partial fan or radiating inwards, with metadata as rings; the topology and the order of the tips stay the same.

-   [![The same forty samples as an unrooted tree inside a ring coloured by lineage](../assets/start/card-unrooted-tree.svg){ .k-light .k-card width="400" height="468" loading="lazy" }![The same forty samples as an unrooted tree inside a ring coloured by lineage](../assets/start/card-unrooted-tree-dark.svg){ .k-dark .k-card width="400" height="468" loading="lazy" }](../tracks/phylogeny.md#treetrack)

    **[Unrooted trees and datasets](../tracks/phylogeny.md#treetrack)**
    An unrooted layout centred on the topology rather than on the root the file happened to use, with strips, bars, binary marks and symbols as datasets.

-   [![A tree of six samples with the support written at each clade, a mutation over two of its branches and a scale bar](../assets/cards/support.svg){ .k-light .k-card width="400" height="224" loading="lazy" }![A tree of six samples with the support written at each clade, a mutation over two of its branches and a scale bar](../assets/cards/support-dark.svg){ .k-dark .k-card width="400" height="224" loading="lazy" }](../tracks/phylogeny.md#treetrack)

    **[Support, events and scale bars](../tracks/phylogeny.md#treetrack)**
    Support as symbols or labels above a threshold, each branch's own events written along it, and a scale bar in branch-length units.

-   [![A tree of six samples rooted half way along its longest path, a diamond marking the root](../assets/cards/rooting.svg){ .k-light .k-card width="400" height="224" loading="lazy" }![A tree of six samples rooted half way along its longest path, a diamond marking the root](../assets/cards/rooting-dark.svg){ .k-dark .k-card width="400" height="224" loading="lazy" }](../tracks/phylogeny.md#treetrack)

    **[Rooting choices](../tracks/phylogeny.md#treetrack)**
    Reroot at a node, on an outgroup checked for monophyly or at the midpoint, with the new root marked.

-   [![A tree with a bubble at each ancestor for its isolates, a bar at each tip for the hosts, and a band behind one clade](../assets/cards/glyphs.svg){ .k-light .k-card width="400" height="232" loading="lazy" }![A tree with a bubble at each ancestor for its isolates, a bar at each tip for the hosts, and a band behind one clade](../assets/cards/glyphs-dark.svg){ .k-dark .k-card width="400" height="232" loading="lazy" }](../tracks/phylogeny.md#treetrack)

    **[Node glyphs and clade highlights](../tracks/phylogeny.md#treetrack)**
    Bubbles, pies, donuts or stacked bars on nodes and a band or sector behind a clade; a missing value draws no glyph rather than a zero.

-   [![Two trees of the same eight samples face to face, their tips joined across the middle, two of them in the place of each other](../assets/cards/tanglegram.svg){ .k-light .k-card width="400" height="238" loading="lazy" }![Two trees of the same eight samples face to face, their tips joined across the middle, two of them in the place of each other](../assets/cards/tanglegram-dark.svg){ .k-dark .k-card width="400" height="238" loading="lazy" }](../tracks/phylogeny.md#tanglegramtrack)

    **[Tanglegram](../tracks/phylogeny.md#tanglegramtrack)**
    Two trees facing each other with every shared tip joined; untangling rotates clades to remove crossings but never changes either tree.

-   [![Three deletions as blocks across the rows of a tree, one of them cut where a sample still has the stretch](../assets/cards/clades.svg){ .k-light .k-card width="400" height="240" loading="lazy" }![Three deletions as blocks across the rows of a tree, one of them cut where a sample still has the stretch](../assets/cards/clades-dark.svg){ .k-dark .k-card width="400" height="240" loading="lazy" }](../tracks/phylogeny.md#cladetrack)

    **[Clade blocks](../tracks/phylogeny.md#cladetrack)**
    A genomic span painted across the clade that carries it, with any row inside the span that does not carry it cut out, so a scattered set never passes for a clade.

-   [![A circular tree around a globe, with a line from each outbreak to the place it was sampled in](../assets/cards/tree-map.svg){ .k-light .k-card width="528" height="376" loading="lazy" }![A circular tree around a globe, with a line from each outbreak to the place it was sampled in](../assets/cards/tree-map-dark.svg){ .k-dark .k-card width="528" height="376" loading="lazy" }](../guide/maps.md)

    **[Tree around a map](../guide/maps.md)**
    A circular tree framing a map, its tips linked to the locations you supply, place by place or sample by sample; nothing about migration is inferred.

</div>

## Related

<div class="grid cards" markdown>

-   **[Evolution and surveillance](evolution-surveillance.md)**

    Ancestral states and selection on the same trees, and trajectories and
    lineage counts through time.

-   **[Variation and association](variation-association.md)**

    Variable sites and genotype matrices sorted by a tree.

-   **[Phylogenetics](../guide/phylogenetics.md)**

    Reading trees and their annotations, dates, layouts, rooting and
    collapsing.

-   **[Tree viewer](../tree.md)**

    Open a tree in the browser and explore it, from a handful of tips to a
    million.

</div>
