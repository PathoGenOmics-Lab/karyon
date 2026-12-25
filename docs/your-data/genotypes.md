---
title: Genotypes of many samples
description: Draw the call of every sample at every site of a cohort's VCF, a row per sample, under the genes and in the order of a tree.
---

# Genotypes of many samples

You have one VCF of many samples, and want to see which of them carry which
allele, site by site.

```bash
karyon rpoB genes.gff3 --genotypes cohort.vcf.gz \
  --with-tree tree.nwk --traits samples.tsv --columns lineage -o genotypes.svg
```

<figure class="k-start" markdown>
![Forty samples ordered by a phylogeny beside them, each a row of calls across rpoB: short grey bars where a sample has the reference, dark cells where it carries the other allele, the dark cells forming blocks down the clades of the tree, and a strip naming each sample's lineage](../assets/start/genotypes.svg){ .k-light width="720" height="732" }
![The same figure on the dark page](../assets/start/genotypes-dark.svg){ .k-dark width="720" height="732" }
</figure>

<div class="k-changes" markdown>

The same files, drawn another way:

- **A few samples** `karyon rpoB genes.gff3 --genotypes cohort.vcf.gz --sample S07,S01,S12 -o genotypes.svg`
  In the order you write them.
- **Thinner rows** `karyon rpoB genes.gff3 --genotypes cohort.vcf.gz --row-height 6 --with-tree tree.nwk --traits samples.tsv --columns lineage -o genotypes.svg`
  In pixels.
- **The whole sheet** `karyon rpoB genes.gff3 --genotypes cohort.vcf.gz --with-tree tree.nwk --traits samples.tsv -o genotypes.svg`
  Without `--columns`, every column of the sample sheet is a strip.
- **Add the calls** `karyon rpoB genes.gff3 cohort.vcf.gz --genotypes cohort.vcf.gz --with-tree tree.nwk --traits samples.tsv --columns lineage -o genotypes.svg`
  The same VCF named alone is a row of lollipops, one per site.
- **The whole sequence** `karyon NC_000962.3:1-4,411,532 genes.gff3 --genotypes cohort.vcf.gz --with-tree tree.nwk --traits samples.tsv --columns lineage -o genotypes.svg`
  Sites too close to have a cell each share one, and the figure says how many.

</div>

Each row is a sample, in the order of the tree, and each cell a site at its
position under the gene.

- **The reference** is a short grey bar.
- **The other allele** is a cell in the ink of the text: dark on a light page,
  light on a dark one. A heterozygous call is a mid grey.
- **No call** is a pale cell.

Point at a cell to read its call. Where sites share a cell, karyon names a
narrower place that draws them apart.

## Your file

- **To make one**: `bcftools merge` joins single-sample VCFs, and joint callers
  such as GATK's GenotypeGVCFs write one.
- **A large one**: compress it with `bgzip` and index it with
  `tabix -p vcf cohort.vcf.gz`. karyon then reads only the place you asked for.
  A BCF is read the same way through its `.csi`.
- **A large cohort**: every sample is drawn, up to 1,200, in rows that get
  shorter as there are more. Past about a hundred, the rows have no names; write
  `--row-height 11` to name each.

## Files and options

- **Example files**: [cohort.vcf.gz](../data/cohort.vcf.gz),
  [tree.nwk](../data/tree.nwk) and [samples.tsv](../data/samples.tsv).
- **Every option**: `karyon help genotypes`, or the
  [command line reference](../guide/cli.md).
