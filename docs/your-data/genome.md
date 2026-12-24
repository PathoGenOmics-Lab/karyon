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

The place is the whole sequence, by its name, and each file is a row. The first
sample drops to nothing where it has lost a stretch and doubles where it
carries one twice. `--same-scale` reads both off one scale, so the same height
is the same depth: the second sample was sequenced deeper, which a scale of its
own would hide.

A bedGraph does not say how long its sequence is, so the figure ends where the
files do. Where the last window is cut short of the others, as it is here, that
is the end of the sequence. Where it is not, karyon says how far it drew, and
you can write the span yourself, as `NC_000962.3:1-4,411,532`.

## Change it

| To | Write |
|:--|:--|
| Zoom into the stretch with no reads | `NC_000962.3:1,400,000-1,560,000`{ data-try="NC_000962.3:1,400,000-1,560,000 sampleA.bedgraph sampleB.bedgraph --same-scale" } in place of `NC_000962.3` |
| A log scale for the depth | `sampleA.bedgraph --log`{ data-try="NC_000962.3 sampleA.bedgraph --log sampleB.bedgraph --log --same-scale" } |
| Each sample on a scale of its own | leave out `--same-scale`{ data-try="NC_000962.3 sampleA.bedgraph sampleB.bedgraph" } |
| Pin the top of a sample's scale, to match a figure drawn apart | `sampleA.bedgraph --max 150`{ data-try="NC_000962.3 sampleA.bedgraph --max 150 sampleB.bedgraph --max 150" } |
| Shade the stretch the first sample lost, down every row | `--shade NC_000962.3:1,450,001-1,510,000=deletion`{ data-try="NC_000962.3 sampleA.bedgraph sampleB.bedgraph --same-scale --shade NC_000962.3:1,450,001-1,510,000=deletion" } |
| Make depth windows from a BAM | `mosdepth --by 10000 sample reads.bam`, then draw `sample.regions.bed.gz`, read a window at a time through the `.csi` mosdepth writes beside it |
| Draw a bigWig, as deepTools or UCSC's tools write one | `sampleA.bw` in place of `sampleA.bedgraph`: it says how long each sequence is, and a whole one is read from the summary it keeps at that scale |

## Every sequence at once

With no place, the depth in windows and the segments a copy-number caller
fitted are drawn across every chromosome they name, end to end, in the order
chromosomes are counted, each named under them:

```bash
karyon tumour.bedgraph --label depth tumour.cns --ploidy 2 --label copies -o copies.svg
```

<figure class="k-start" markdown>
![A sample's depth in windows and its copy number across twelve chromosomes in alternating shades, each named under them: the depth rises over a gain on the second half of chromosome 3 and over all of 11, stands up in a tower over an amplification on 5, and falls over losses on 8 and 9, and the copies step the same way on a ladder of whole copies, with the loss of one allele marked along its foot on 7, 8 and 9 and a stretch with no copies on 12, and a key under them naming the thick grey bar of the total copies, the thin one of the minor allele and each colour](../assets/start/genome-copies.svg){ .k-light width="720" height="253" }
![The same figure on the dark page](../assets/start/genome-copies-dark.svg){ .k-dark width="720" height="253" }
</figure>

`tumour.bedgraph` is the depth `mosdepth --by 500000` counts, and `tumour.cns`
the segments `cnvkit.py call` writes. The copies are read on a ladder of whole
numbers, with balanced at `--ploidy 2`:

- **The thick grey bar** is the total, and the thinner one the minor allele.
- **The colours** are a gain, a loss and a stretch with no copies left.
- **The lane along the foot** says where one allele was lost. On 8 and 9 it went
  with its copy. On 7 the other allele is doubled in its place, which the depth
  cannot show, since the copies there still add up to two.

Neither file says how long the chromosomes are, so each is as long as the
furthest either reaches on it. A chromosome a depth file has no row on is a gap
in its line, not a depth of nought.

| To | Write |
|:--|:--|
| Draw one chromosome alone | `5`{ data-try="5 tumour.bedgraph tumour.cns --ploidy 2" } in front, as `karyon 5 tumour.bedgraph tumour.cns --ploidy 2` |
| Take where balanced sits from the file | leave out `--ploidy 2`: the calls are split between two alleles, so balanced is two, and karyon says so |
| Draw a BAM's depth this way | `mosdepth --by 500000 tumour reads.bam`, then `tumour.regions.bed.gz` in place of `tumour.bedgraph`; a BAM itself needs a place |
| Shade the amplification, down both tracks | `--shade 5:12,000,001-13,500,000=amplified`{ data-try="tumour.bedgraph --label depth tumour.cns --ploidy 2 --label copies --shade 5:12,000,001-13,500,000=amplified" } |
| Lay a scan over the same chromosomes | `trait.assoc` in front, from [the scan page](scan.md); `--rename 1=chr1` where the files call a chromosome differently |
| Draw a bigWig across the genome | `tumour.bw` in place of `tumour.bedgraph`: each chromosome as long as it says, read from the summary it keeps at that scale |

## As a circle

A chromosome with no ends can be drawn as one: the same two depths, with the
annotation and the calls, each a ring round the whole sequence, the first
outermost:

```bash
karyon NC_000962.3 --circular genes.gff3 calls.vcf.gz sampleA.bedgraph \
  sampleB.bedgraph --same-scale -o circle.svg
```

<figure class="k-start" markdown>
![The chromosome drawn as a circle, its name and length in the middle and a ruler round the outside from 0 at the top: two genes and seven calls together near 760 kb on the outer rings, and two rings of depth inside them, the first dipping inwards over a stretch near 1.5 Mb and standing outwards over one near 3.15 Mb, the second level all the way round; the key underneath names the four rings, outside in, and what their colours mean](../assets/start/circle.svg){ .k-light width="720" height="800" }
![The same figure on the dark page](../assets/start/circle-dark.svg){ .k-dark width="720" height="800" }
</figure>

A circle closes where its sequence ends, so one of the files has to say where
that is: here the `##contig` line of `calls.vcf.gz`. A FASTA, a BAM or a GFF3's
`##sequence-region` would do as well.

- **The genes** sit on the outer half of their ring for the forward strand and
  the inner half for the reverse.
- **The calls** are coloured by their consequence.
- **The depths** are read either side of their median: the stretch the first
  sample lost dips inside its line, and the one it carries twice stands outside.
  `--same-scale` puts both rings on one reach.

The key names each ring from the outside in, and so does a ring when you point
at it. A plasmid drawn from its annotation alone, its genes as arrows, has [a
page of its own](plasmid.md).

| To | Write |
|:--|:--|
| Leave out the key under the circle | `--no-legend`{ data-try="NC_000962.3 --circular genes.gff3 calls.vcf.gz sampleA.bedgraph sampleB.bedgraph --same-scale --no-legend" } |
| Name a ring | `--label depth`{ data-try="NC_000962.3 --circular genes.gff3 calls.vcf.gz sampleA.bedgraph --label depth sampleB.bedgraph --same-scale" } after its file |
| Move the ruler in among the rings, or leave it out | `--axis`{ data-try="NC_000962.3 --circular genes.gff3 calls.vcf.gz --axis sampleA.bedgraph sampleB.bedgraph --same-scale" } where it should go, or `--no-axis` |
| Draw a reference's GC skew as a ring | the chromosome's FASTA among the files, as `H37Rv.fa` |
| Draw structural calls, with a chord across the middle for each join | `--structural sv.vcf` |
| Draw the same files along the chromosome | leave out `--circular`{ data-try="NC_000962.3 genes.gff3 calls.vcf.gz sampleA.bedgraph sampleB.bedgraph --same-scale" } |

The example files: [sampleA.bedgraph](../data/sampleA.bedgraph),
[sampleB.bedgraph](../data/sampleB.bedgraph),
[tumour.bedgraph](../data/tumour.bedgraph),
[tumour.cns](../data/tumour.cns), [genes.gff3](../data/genes.gff3) and
[calls.vcf.gz](../data/calls.vcf.gz). Every option: `karyon help coverage`,
`karyon help copy-number` and `karyon help all`, or the
[command line reference](../guide/cli.md#a-whole-sequence-as-a-circle).
