---
title: An alignment and its tree
description: Draw a multiple sequence alignment with its rows in the order of a tree, and the tree beside them.
---

# An alignment and its tree

You have an alignment (FASTA, every record the same length) and, if you like, a
tree of the same samples (Newick).

```bash
karyon --msa aln.fasta --with-tree tree.nwk -o alignment.svg
```

<figure class="k-start" markdown>
![Forty rows of a 300-column alignment in the order of the tree drawn beside them, with a coloured mark wherever a sample differs from the consensus, and a key to the colours of the four bases](../assets/start/alignment.svg){ .k-light width="720" height="642" }
![The same figure on the dark page](../assets/start/alignment-dark.svg){ .k-dark width="720" height="642" }
</figure>

<div class="k-changes" markdown>

The same files, drawn another way:

- **Only what varies** `karyon --snps aln.fasta --with-tree tree.nwk -o alignment.svg`
  The columns where every sample agrees are left out.
- **Every base** `karyon --msa aln.fasta --style all --with-tree tree.nwk -o alignment.svg`
  Not only the differences.
- **Against one sample** `karyon --msa aln.fasta --compare-to S01 --with-tree tree.nwk -o alignment.svg`
  The differences from that sample, not from the consensus.
- **Add the lineage** `karyon --msa aln.fasta --with-tree tree.nwk --traits samples.tsv --columns lineage -o alignment.svg`
  Any column of a sample sheet, as a strip beside the rows.
- **Zoom in** `karyon aln.fasta:100-160 --msa aln.fasta --with-tree tree.nwk -o alignment.svg`
  Columns 100 to 160. The place is the file's name, a colon and the columns.

</div>

Each row is a sample, in the order of the tree. A cell is coloured where the
sample differs from the consensus, and the key names the colours. An alignment
needs no place: it is drawn over all its columns.

## Files and options

- **Example files**: [aln.fasta](../data/aln.fasta),
  [tree.nwk](../data/tree.nwk) and [samples.tsv](../data/samples.tsv).
- **Every option**: `karyon help msa`, or the
  [command line reference](../guide/cli.md).
- **In Rust**: [a few lines](../guide/phylogenetics.md#put-an-alignment-in-the-order-of-the-tree).
