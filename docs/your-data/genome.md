---
title: A whole sequence
description: >-
  Draw read depth along a whole chromosome for one sample or several, across
  every chromosome at once with its copy number, or round it as a circle.
---

# A whole sequence

You have the depth of your reads in windows along a whole chromosome, as
bedGraph, for one sample or several.

```bash
karyon NC_000962.3 sampleA.bedgraph sampleB.bedgraph --same-scale -o genome.svg
```

<figure class="k-start" markdown>
![The depth of two samples along a whole chromosome in 10 kb windows, on one scale: the first drops to nothing over one stretch and doubles over another, the second is level throughout and deeper than the first](../assets/start/genome.svg){ .k-light width="720" height="256" }
![The same figure on the dark page](../assets/start/genome-dark.svg){ .k-dark width="720" height="256" }
</figure>

<div class="k-changes" markdown>

The same files, drawn another way:

- **Zoom into the gap** `karyon NC_000962.3:1,400,000-1,560,000 sampleA.bedgraph sampleB.bedgraph --same-scale -o genome.svg`
  The stretch with no reads.
- **A log scale** `karyon NC_000962.3 sampleA.bedgraph --log sampleB.bedgraph --log --same-scale -o genome.svg`
  `--log` after each file it is for.
- **A scale each** `karyon NC_000962.3 sampleA.bedgraph sampleB.bedgraph -o genome.svg`
  Leave out `--same-scale`. Two rows as tall may then be depths far apart.
- **Fix the top** `karyon NC_000962.3 sampleA.bedgraph --max 150 sampleB.bedgraph --max 150 -o genome.svg`
  To match a figure drawn apart from this one.
- **Shade the gap** `karyon NC_000962.3 sampleA.bedgraph sampleB.bedgraph --same-scale --shade NC_000962.3:1,450,001-1,510,000=deletion -o genome.svg`
  Down every row, with the name after `=` over it.

</div>

The place is the sequence, by its name, and each file is a row. The first
sample drops to nothing where it has lost a stretch, and doubles where it
carries one twice. `--same-scale` puts both on one scale, so the same height is
the same depth.

## Your file

- **From a BAM**, count the reads in windows, then draw
  `sample.regions.bed.gz`: `mosdepth --by 10000 sample reads.bam`
- **A bigWig** is drawn as it is: `sampleA.bw` in place of `sampleA.bedgraph`.
- **Where the figure ends**: a bedGraph does not say how long its sequence is,
  so the figure ends where the files do, and karyon says so when that may be
  short of the end. You can write the span yourself, as
  `NC_000962.3:1-4,411,532`.

## Every sequence at once

Leave out the place, and the files are drawn across every chromosome they name,
end to end. Here, the depth in windows and the copy number of one sample:

```bash
karyon tumour.bedgraph --label depth tumour.cns --ploidy 2 --label copies -o copies.svg
```

<figure class="k-start" markdown>
![A sample's depth in windows and its copy number across twelve chromosomes in alternating shades, each named under them: the depth rises over a gain on the second half of chromosome 3 and over all of 11, stands up in a tower over an amplification on 5, and falls over losses on 8 and 9, and the copies step the same way on a ladder of whole copies, with the loss of one allele marked along its foot on 7, 8 and 9 and a stretch with no copies on 12, and a key under them naming the thick grey bar of the total copies, the thin one of the minor allele and each colour](../assets/start/genome-copies.svg){ .k-light width="720" height="253" }
![The same figure on the dark page](../assets/start/genome-copies-dark.svg){ .k-dark width="720" height="253" }
</figure>

<div class="k-changes" markdown>

The same files, drawn another way:

- **One chromosome** `karyon 5 tumour.bedgraph tumour.cns --ploidy 2 -o copies.svg`
  Name it first, as the files do.
- **Shade a stretch** `karyon tumour.bedgraph --label depth tumour.cns --ploidy 2 --label copies --shade 5:12,000,001-13,500,000=amplified -o copies.svg`
  Down both rows.
- **With a scan** `karyon trait.assoc tumour.bedgraph --label depth tumour.cns --ploidy 2 --label copies -o copies.svg`
  An association table over the same chromosomes. Where files name them differently, add `--rename 1=chr1`.

</div>

- **The thick grey bar** is the total number of copies, and the thin one the
  minor allele.
- **The colours** are a gain, a loss and a stretch with no copies left.
- **The lane along the foot** says where one allele was lost. On 7 the other
  allele took its place, which the depth alone cannot show.

`tumour.bedgraph` is the depth `mosdepth --by 500000` counts, and `tumour.cns`
the segments `cnvkit.py call` writes. `--ploidy 2` says that two copies are
balanced. Without it, karyon takes that from the file, and says so.

## As a circle

A chromosome with no ends can be drawn as a circle. Each file is a ring, the
first outermost:

```bash
karyon NC_000962.3 --circular genes.gff3 calls.vcf.gz \
  sampleA.bedgraph sampleB.bedgraph --same-scale -o circle.svg
```

<figure class="k-start" markdown>
![The chromosome drawn as a circle, its name and length in the middle and a ruler round the outside from 0 at the top: two genes and seven calls together near 760 kb on the outer rings, and two rings of depth inside them, the first dipping inwards over a stretch near 1.5 Mb and standing outwards over one near 3.15 Mb, the second level all the way round; the key underneath names the four rings, outside in, and what their colours mean](../assets/start/circle.svg){ .k-light width="720" height="800" }
![The same figure on the dark page](../assets/start/circle-dark.svg){ .k-dark width="720" height="800" }
</figure>

<div class="k-changes" markdown>

The same files, drawn another way:

- **No key** `karyon NC_000962.3 --circular genes.gff3 calls.vcf.gz sampleA.bedgraph sampleB.bedgraph --same-scale --no-legend -o circle.svg`
  Only the circle.
- **Name a ring** `karyon NC_000962.3 --circular genes.gff3 calls.vcf.gz sampleA.bedgraph --label depth sampleB.bedgraph --same-scale -o circle.svg`
  `--label` goes right after its file.
- **Move the ruler in** `karyon NC_000962.3 --circular genes.gff3 calls.vcf.gz --axis sampleA.bedgraph sampleB.bedgraph --same-scale -o circle.svg`
  `--axis` stands where the ruler goes, and `--no-axis` leaves it out.
- **Along a line** `karyon NC_000962.3 genes.gff3 calls.vcf.gz sampleA.bedgraph sampleB.bedgraph --same-scale -o circle.svg`
  Leave out `--circular`.

</div>

- **The genes** sit on the outer half of their ring for the forward strand, and
  on the inner half for the reverse.
- **The calls** are coloured by their consequence.
- **The depths** stand either side of their median. The stretch the first sample
  lost dips inwards, and the one it carries twice stands out.

A circle closes where the sequence ends, so one of the files has to say where
that is: a VCF with its `##contig` line, as here, a FASTA, a BAM or a GFF3 with
its `##sequence-region`. A FASTA adds a ring of its GC skew too, and
`--structural sv.vcf` draws a chord for each join. A plasmid has
[a page of its own](plasmid.md).

## Files and options

- **Example files**: [sampleA.bedgraph](../data/sampleA.bedgraph),
  [sampleB.bedgraph](../data/sampleB.bedgraph),
  [tumour.bedgraph](../data/tumour.bedgraph),
  [tumour.cns](../data/tumour.cns), [genes.gff3](../data/genes.gff3) and
  [calls.vcf.gz](../data/calls.vcf.gz).
- **Every option**: `karyon help coverage`, `karyon help copy-number`, or the
  [command line reference](../guide/cli.md#a-whole-sequence-as-a-circle).
