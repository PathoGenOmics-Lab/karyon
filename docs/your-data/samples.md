---
title: A heatmap of many samples
description: Draw the depth, copy number or methylation of many samples in windows along a genome, in the order of a tree.
---

# A heatmap of many samples

You have a value for many samples in windows along a genome: a depth, a copy
number, a methylation level.

```bash
karyon NC_000962.3 --heatmap depths.tsv --relative \
  --with-tree tree.nwk --label depth -o samples.svg
```

<figure class="k-start" markdown>
![Forty samples in the order of a tree, each a row of cells along the chromosome, pale where the depth is usual: one clade has a blue cell where it lost a stretch, and three samples a pink one where they carry a stretch twice](../assets/start/heatmap.svg){ .k-light width="720" height="602" }
![The same figure on the dark page](../assets/start/heatmap-dark.svg){ .k-dark width="720" height="602" }
</figure>

<div class="k-changes" markdown>

The same table, drawn another way:

- **The values as they are** `karyon NC_000962.3 --heatmap depths.tsv --with-tree tree.nwk --label depth -o samples.svg`
  Leave out `--relative`.
- **Add the sample sheet** `karyon NC_000962.3 --heatmap depths.tsv --relative --with-tree tree.nwk --label depth --traits samples.tsv -o samples.svg`
  What you know about each sample, beside its row.
- **Thinner rows** `karyon NC_000962.3 --heatmap depths.tsv --relative --row-height 6 --with-tree tree.nwk --label depth -o samples.svg`
  In pixels.
- **Zoom in** `karyon NC_000962.3:1,300,000-1,600,000 --heatmap depths.tsv --relative --with-tree tree.nwk --label depth -o samples.svg`
  One stretch of the genome.
- **Fix the colours** `karyon NC_000962.3 --heatmap depths.tsv --relative --max 3 --with-tree tree.nwk --label depth -o samples.svg`
  The gain ends at three times the usual depth, so several figures can be compared.
- **Shade the loss** `karyon NC_000962.3 --heatmap depths.tsv --relative --with-tree tree.nwk --label depth --shade NC_000962.3:1,400,001-1,500,000=lost -o samples.svg`
  Down the whole figure.

</div>

One row per sample and one cell per window, in the order of the tree.
`--relative` reads each sample against its own median, so 1× is its usual depth
and is pale. A loss is blue and a gain is pink. Here one clade lost a stretch,
and three samples carry another twice.

## Your table

A sequence, a start and an end, then one column per sample, named in the
header. `bedtools` writes it:

```bash
bedtools unionbedg -header -names S01 S02 S03 -i S01.bg S02.bg S03.bg > depths.tsv
```

- **Also read**: what deepTools' `multiBigwigSummary --outRawCounts` writes, and
  a long table with a sequence, a start, an end, a sample and its value to a row.
- **Log ratios**: write `--center 0` in place of `--relative`.
- **Every sequence**: leave out the place, and all the table names are drawn end
  to end.
- **Where the figure ends**: a table does not say how long its sequence is, so
  the figure ends where the table does, and karyon says so when that may be
  short of the end. You can write the span yourself, as
  `NC_000962.3:1-4,411,532`.
- **What you know about each sample**, its lineage or its country, is another
  file, [a sample sheet](../guide/formats.md#the-sample-sheet).

## Files and options

- **Example files**: [depths.tsv](../data/depths.tsv),
  [tree.nwk](../data/tree.nwk) and [samples.tsv](../data/samples.tsv).
- **Every option**: `karyon help heatmap`, or the
  [command line reference](../guide/cli.md).
