---
title: A tree and its samples
description: Draw a Newick tree with strips of what you know about each sample beside its tips.
---

# A tree and its samples

You have a tree (Newick) and a sample sheet: a table with the sample names in
its first column, and a column for each thing you know about them.

```bash
karyon tree.nwk --traits samples.tsv --columns lineage,country -o tree.svg
```

<figure class="k-start" markdown>
![A tree of forty samples with a strip of lineage colours and a column of country symbols beside the tips, and a key underneath](../assets/start/tree.svg){ .k-light width="720" height="738" }
![The same figure on the dark page](../assets/start/tree-dark.svg){ .k-dark width="720" height="738" }
</figure>

<div class="k-changes" markdown>

The same files, drawn another way:

- **Colour the branches** `karyon tree.nwk --traits samples.tsv --columns lineage,country --color-by lineage -o tree.svg`
  By any column of the sheet.
- **Colour the tips** `karyon tree.nwk --traits samples.tsv --columns lineage,country --tip-color-by host -o tree.svg`
  A point and a name each, by any column of the sheet.
- **As a circle** `karyon tree.nwk --traits samples.tsv --columns lineage,country --projection circular -o tree.svg`
  The strips become rings.
- **Support values** `karyon tree.nwk --traits samples.tsv --columns lineage,country --support-style labels --threshold 70 -o tree.svg`
  Those of 70 and over.
- **Fold a large tree** `karyon tree.nwk --traits samples.tsv --columns lineage,country --max-rows 20 -o tree.svg`
  Clades are closed until the tree fits in that many rows.
- **One clade** `karyon tree.nwk --traits samples.tsv --columns lineage,country --focus S26,S27 -o tree.svg`
  The smallest clade that holds both samples.
- **Your own colours** `karyon tree.nwk --traits samples.tsv --columns lineage,country --colors 'lineage=L1:#1b9e77,L2:#d95f02,L3:#7570b3,L4:#e7298a' -o tree.svg`
  A colour for each value of a column.

</div>

Each column you name is a strip beside the tips, and the key underneath says
which colour is which. A column with more values than colours uses shapes as
well, unless you give it colours of its own. Beside a tree too large for shapes
to be seen, it uses paler and darker shades. A tree needs no place.

## Files and options

- **Example files**: [tree.nwk](../data/tree.nwk) and
  [samples.tsv](../data/samples.tsv).
- **Every option**: `karyon help tree`, or the
  [command line reference](../guide/cli.md).
- **In Rust**: the same figure, and others a tree takes, in
  [Phylogenetics](../guide/phylogenetics.md#from-your-files-to-a-figure).
