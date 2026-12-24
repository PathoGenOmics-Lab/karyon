---
title: Reads, calls and genes
description: Draw the depth of a BAM, the calls of a VCF and the genes of a GFF3 over one place.
---

# Reads, calls and genes

You have aligned reads (a BAM with its `.bai`), variant calls (a VCF) and an
annotation (GFF3 or GTF).

```bash
karyon rpoB reads.bam genes.gff3 calls.vcf.gz -o rpoB.svg
```

<figure class="k-start" markdown>
![The depth of the reads over the gene rpoB, the gene as an arrow, and seven calls as lollipops](../assets/start/reads.svg){ .k-light width="720" height="277" }
![The same figure on the dark page](../assets/start/reads-dark.svg){ .k-dark width="720" height="277" }
</figure>

<div class="k-changes" markdown>

The same files, drawn another way:

- **See the reads** `karyon rpoB --pileup reads.bam genes.gff3 calls.vcf.gz -o rpoB.svg`
  A BAM named alone is drawn as its depth. `--pileup` before it draws the reads.
- **Zoom to the bases** `karyon NC_000962.3:761,100-761,200 --pileup reads.bam ref.fa -o rpoB.svg`
  The place can be a region, and a FASTA adds the reference under the reads.
- **Number the codons** `karyon NC_000962.3:761,081-761,200 reads.bam genes.gff3 calls.vcf.gz ref.fa --codons -o rpoB.svg`
  They are counted from the gene's CDS in `genes.gff3`, and show once zoomed in.
- **A wider place** `karyon NC_000962.3:755,000-770,000 reads.bam genes.gff3 calls.vcf.gz -o rpoB.svg`
  A sequence, a colon, and the first and last base.
- **Two genes** `karyon rpoB rpoC reads.bam genes.gff3 calls.vcf.gz -o rpoB.svg`
  Name as many as you like. Each has a panel of its own.
- **Side by side** `karyon rpoB rpoC reads.bam genes.gff3 calls.vcf.gz --panel-columns 2 -o rpoB.svg`
  The panels, two to a line.
- **Shade a stretch** `karyon rpoB reads.bam genes.gff3 calls.vcf.gz --shade NC_000962.3:761,082-761,162=RRDR -o rpoB.svg`
  It goes through every row, with the name after `=` written over it.
- **A taller row** `karyon rpoB reads.bam --height 100 genes.gff3 calls.vcf.gz -o rpoB.svg`
  An option for one row goes right after its file.
- **Rename a row** `karyon rpoB reads.bam genes.gff3 calls.vcf.gz --label 'variant calls' -o rpoB.svg`
  Without a label, a row is called what its file is.
- **One colour** `karyon rpoB reads.bam genes.gff3 calls.vcf.gz --color '#8b0000' -o rpoB.svg`
  Each consequence keeps its shape, for up to four of them in view.

</div>

## What you see

- **reads depth**: how many reads cover each base. The dip is a stretch no
  read covers.
- **genes**: each gene once, with its name and its direction.
- **calls**: each variant at its position, as tall as its allele frequency.

The colour of a call is its consequence, which snpEff, `bcftools csq` and
Ensembl VEP write in the `ANN`, `BCSQ` or `CSQ` field. In a VCF with none, it
says a substitution from an insertion or a deletion.

## Files and options

- **Example files**: [reads.bam](../data/reads.bam),
  [reads.bam.bai](../data/reads.bam.bai), [genes.gff3](../data/genes.gff3),
  [calls.vcf.gz](../data/calls.vcf.gz),
  [calls.vcf.gz.tbi](../data/calls.vcf.gz.tbi) and [ref.fa](../data/ref.fa).
- **Large files**: keep the `.bai` and the `.tbi` beside them. karyon reads one
  gene through its index, so a whole genome's files draw about as fast as these.
- **Every option**: `karyon help coverage`, or the
  [command line reference](../guide/cli.md).
