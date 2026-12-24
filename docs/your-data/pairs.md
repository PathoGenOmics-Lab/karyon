---
title: Pairs of positions
description: Draw linkage between variants, contacts between the bins of a genome, or scores between sites, as a triangle or as arcs.
---

# Pairs of positions

You have a value for pairs of positions: linkage between variants, contacts
from a Hi-C map, or scores between sites.

```bash
karyon rpoB genes.gff3 linkage.ld -o pairs.svg
```

<figure class="k-start" markdown>
![A gene with thirty-six variants under it, and under them a triangle in which each pair of variants is a cell coloured by its linkage: three dark triangles where variants are inherited together](../assets/start/pairs.svg){ .k-light width="720" height="386" }
![The same figure on the dark page](../assets/start/pairs-dark.svg){ .k-dark width="720" height="386" }
</figure>

<div class="k-changes" markdown>

The same files, drawn another way:

- **As arcs** `karyon rpoB genes.gff3 linkage.ld --style arcs -o pairs.svg`
  A few pairs are drawn as arcs by themselves. `--style triangle` asks for the triangle.
- **Only strong pairs** `karyon rpoB genes.gff3 linkage.ld --threshold 0.5 -o pairs.svg`
  Those of 0.5 and over.
- **Show weak ones** `karyon rpoB genes.gff3 linkage.ld --max 0.5 -o pairs.svg`
  The colours end at an r² of 0.5, not 1.
- **Ruler in between** `karyon rpoB genes.gff3 --axis linkage.ld -o pairs.svg`
  `--axis` stands where the ruler goes.
- **Over the calls** `karyon rpoB genes.gff3 calls.vcf.gz --pairs epistasis.tsv -o pairs.svg`
  Scores between a few sites, from a table of your own.

</div>

Each pair of variants is a cell, half way between them and as deep as they are
far apart. Its colour is its r², from 0 to 1. Variants inherited together are
the dark triangles.

## Your file

- **Linkage**: the `.ld` table PLINK's `--r2` writes. Add `--ld-window-r2 0` to
  keep the weak pairs, which a complete triangle needs.
- **A contact map**: a `.hic`, from Juicer or hictk, named as it is:
  `karyon chr1:20,000,001-22,000,000 contacts.hic`. Contacts fall by orders of
  magnitude, so try `--log`.
- **Loops, or a cooler file**: BEDPE, as loop callers and `cooler dump --join`
  write it.
- **Anything else**: a table headed `pos1`, `pos2` and a value, its positions
  counted from 1.

<details class="k-more" markdown>
<summary>More on contact maps</summary>

- karyon reads a `.hic` at the finest of its resolutions that cuts the place
  into 250 bins or fewer, and names it in a note. `--resolution 10000` picks
  another that the file holds.
- The raw counts are drawn, with none of the file's normalisations.
- A cell the file does not list is left blank, not drawn as zero.
- A `.cool` is drawn with `--pairs <(cooler dump --join -r REGION map.cool)`.
  Name a `.mcool` on its own, and karyon answers with the steps for it.

</details>

## Files and options

- **Example files**: [linkage.ld](../data/linkage.ld) and
  [epistasis.tsv](../data/epistasis.tsv).
- **Every option**: `karyon help pairs`, or the
  [command line reference](../guide/cli.md).
