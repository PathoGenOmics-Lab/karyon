---
title: When it does not draw
description: What karyon says when a figure does not come out, what it means and what to write instead.
---

# When it does not draw

When karyon cannot draw a figure, it writes one line that says why, and no
file. Find yours below. The names and numbers will be your own.

## It cannot find the place

**`there is no file genes.gff; did you mean genes.gff3?`**
{ #no-file }

The name is not in this folder. karyon offers the nearest one that is. If the
file is somewhere else, write its folder too, as `data/genes.gff3`, or go to it
first with `cd`.

**`is drawn over a place, and the first argument is the place`**
{ #no-place }

The files do not say which sequence to draw. Put a gene, a region or the name of
a sequence before them:

```bash
karyon rpoB genes.gff3 -o rpoB.svg
```

**`no gene and no sequence is called rpoB`**
{ #no-gene }

Nothing on the line names a gene. Add the annotation that does:

```bash
karyon rpoB reads.bam genes.gff3 -o rpoB.svg
```

If the annotation is there, the gene goes by another name in it, and karyon
suggests the nearest. `grep -i rpob genes.gff3` shows how the file writes it.

**`no variants in NC_000962.3:761000-763000, though the file holds 7 on chr1`**
{ #names }

Your files give one sequence two names. Say that they are the same:

```bash
karyon NC_000962.3:761,000-763,000 calls.vcf.gz --rename chr1=NC_000962.3 -o calls.svg
```

Write the file's name first and the figure's second. The same goes for `1` and
`chr1`, and for several at once: `--rename 1=chr1,2=chr2`.

**`no variants in NC_000962.3:1-1000, though the file holds 7 on NC_000962.3`**
{ #empty }

The name is right and the place is empty. Draw the whole sequence to see where
the data is, with its name alone as the place.

**`is a BAM, which is drawn over a place`**
{ #bam }

A sequence of over ten million bases is not counted whole. Name a gene, a region
or a sequence before the file. For the depth of a whole genome, count the reads
in windows first:

```bash
mosdepth --by 100000 sample reads.bam
karyon sample.regions.bed.gz -o depth.svg
```

## It cannot tell what a file is

**`its name does not say what it holds; put its track before it`**
{ #which-track }

A `.tsv`, `.csv` or `.txt` could be anything. Put the kind of track in front, as
`--manhattan scan.tsv`. [What do you have?](index.md) shows the one for your
data, and the [playground](../playground.md#your-own-files) lists the ones that
read a file you open in it.

**`has no column called linage; it has lineage, country, year, host`**
{ #column }

The name after `--columns` has to be one in the header, and karyon lists them.

**`2 tips have no row in the sheet: S02, S01`**
{ #tips }

The figure is drawn, with those two left blank. Their names differ between the
tree and the sheet, often by a suffix such as `.fasta` or a space.

## The figure is not what you expected

| You see | Why, and what to write |
|:--|:--|
| Bars where you wanted each variant | there are too many for a mark each at this width: a shorter place, or `--style lollipop` |
| Depth where you wanted reads | a BAM named alone is drawn as its depth: `--pileup reads.bam` |
| Blocks of colour, not letters | the bases are too narrow at this width: zoom in, or add the `--width` that karyon says |
| Names cut short, or left out | too little room: a larger `--width`, or a shorter place |
| Two samples that look equally deep | each has a scale of its own: `--same-scale` |
| Fewer rows than samples | rows past a limit are folded, and the figure says so: `--max-rows all` |
| An option that is refused | options go right after the file they describe: `reads.bam --height 100` |

## It is slow

An index lets karyon read the place you asked for and nothing else. Make one
beside the file, once:

| File | Write |
|:--|:--|
| BAM | `samtools index reads.bam` |
| VCF | `bgzip calls.vcf && tabix -p vcf calls.vcf.gz` |
| GFF3, sorted by position | `bgzip genes.gff3 && tabix -p gff genes.gff3.gz` |

Make it again whenever the file changes. karyon says so when an index is older
than its file.

## None of these

The command line guide [shows more of the messages](../guide/cli.md#when-something-fails),
each with the line that causes it. If yours is not there or makes no sense,
[open an issue](https://github.com/PathoGenOmics-Lab/karyon/issues/new/choose)
with the command and the line it wrote.
