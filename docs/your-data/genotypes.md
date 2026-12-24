---
title: Genotypes of many samples
description: Draw the call of every sample at every site of a cohort's VCF, a row per sample, under the genes and in the order of a tree.
---

# Genotypes of many samples

You have a VCF of many samples, as a joint caller or `bcftools merge` writes
one, and want to see which samples carry which allele, site by site.

```bash
karyon rpoB genes.gff3 --genotypes cohort.vcf.gz --with-tree tree.nwk \
  --traits samples.tsv --columns lineage -o genotypes.svg
```

<figure class="k-start" markdown>
![Forty samples ordered by a phylogeny beside them, each a row of calls across rpoB: short grey bars where a sample has the reference, dark cells where it carries the other allele, the dark cells forming blocks down the clades of the tree, and a strip naming each sample's lineage](../assets/start/genotypes.svg){ .k-light width="720" height="732" }
![The same figure on the dark page](../assets/start/genotypes-dark.svg){ .k-dark width="720" height="732" }
</figure>

Each row is a sample and each cell a site, at its position under the gene. The
rows are in the order of the tree, so the alleles a clade shares are blocks
rather than a speckle.

- **The reference** is a short grey bar.
- **The other allele** is a cell in the ink of the text, dark on a light page
  and light on a dark one. A diploid's heterozygous call is a mid grey between
  the two.
- **No call** is a pale cell.

Point at a cell to read its call, and at a row for the sample's count of them.

Sites too close to have a cell each share one. It is cut into a stripe a site,
the first on top, or shaded by the share of alternate calls where there are
more sites than the row has pixels. The figure and the terminal both say how
many cells do, and name a window that draws them apart, as
`NC_000962.3:762,701-763,700` for this one.

## Your file

- **A cohort's VCF**, with the `#CHROM` line that names the samples: from
  `bcftools merge` of single-sample VCFs, or from a joint caller such as
  GATK's GenotypeGVCFs or DeepVariant with GLnexus. `GT` is what is read, from
  wherever it is among the keys.
- **A big one**: compress it with `bgzip` and index it with
  `tabix -p vcf cohort.vcf.gz`, and the `.tbi` beside it is read for the rows
  over the place and the header that names the samples, with no other row of
  the file read. A BCF is read as it is, through the `.csi` that
  `bcftools index cohort.bcf` writes beside it, and its samples are the ones
  its header names.
- **Named on its own**, a VCF or a BCF is drawn as its calls, one lollipop
  per site, and a cohort's says that `--genotypes` draws its samples.

## Change it

| To | Write |
|:--|:--|
| A few samples, in this order | `--sample S07,S01,S12`{ data-try="rpoB genes.gff3 --genotypes cohort.vcf.gz --sample S07,S01,S12" } |
| More than forty rows | `--max-rows 200`, or `--max-rows all` |
| Thinner rows | `--row-height 6`{ data-try="rpoB genes.gff3 --genotypes cohort.vcf.gz --row-height 6 --with-tree tree.nwk --traits samples.tsv --columns lineage" } |
| What is known about each sample, beside the rows | `--traits samples.tsv`{ data-try="rpoB genes.gff3 --genotypes cohort.vcf.gz --with-tree tree.nwk --traits samples.tsv" }, with `--columns` to choose |
| The calls over them as lollipops | `cohort.vcf.gz`{ data-try="rpoB genes.gff3 cohort.vcf.gz --genotypes cohort.vcf.gz --with-tree tree.nwk --traits samples.tsv --columns lineage" } as well, before `--genotypes` |
| A whole sequence | `NC_000962.3:1-4,411,532`{ data-try="NC_000962.3:1-4,411,532 genes.gff3 --genotypes cohort.vcf.gz --with-tree tree.nwk --traits samples.tsv --columns lineage" } as the place |

The example files: [cohort.vcf.gz](../data/cohort.vcf.gz), with
[tree.nwk](../data/tree.nwk) and [samples.tsv](../data/samples.tsv). Every
option: `karyon help genotypes`, or the
[command line reference](../guide/cli.md).
