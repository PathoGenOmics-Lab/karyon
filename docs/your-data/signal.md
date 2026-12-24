---
title: A nanopore signal
description: Draw the raw current of a nanopore read, from a SLOW5 file.
---

# A nanopore signal

You have the raw current of nanopore reads, as a SLOW5 file.

```bash
karyon reads.slow5 -o signal.svg
```

<figure class="k-start" markdown>
![The current of one read over 2,400 samples, stepping between levels from about 60 to 125 picoamperes](../assets/start/signal.svg){ .k-light width="720" height="156" }
![The same figure on the dark page](../assets/start/signal-dark.svg){ .k-dark width="720" height="156" }
</figure>

<div class="k-changes" markdown>

The same file, drawn another way:

- **Another read** `karyon reads.slow5 --read read_2 -o signal.svg`
  By its name. Without one, the first of the file is drawn.
- **Add the bases** `karyon reads.slow5 --with-moves moves.sam -o signal.svg`
  Each base over the current it was called from, from the basecaller's SAM or BAM.
- **Part of the read** `karyon sample:1-500 reads.slow5 -o signal.svg`
  The place is `sample`, a colon and the samples.
- **Another colour** `karyon reads.slow5 --color '#d55e00' -o signal.svg`
  Any colour, as a hex code.

</div>

The ruler counts samples, and the current is in picoamperes. The read is named
in the margin, and the command says how many others the file holds.

## Your file

- **BLOW5** is the same in binary. `slow5tools view` writes it as SLOW5.
- **Plain numbers**, one sample after another, are read too, as picoamperes.
- **The bases** need the basecaller's move table, which Dorado writes with
  `--emit-moves`. A base too narrow for its letter is a dot, and karyon says how
  to letter them all.

## Files and options

- **Example files**: [reads.slow5](../data/reads.slow5), and
  [moves.sam](../data/moves.sam) for the bases.
- **Every option**: `karyon help squiggle`, or the
  [command line reference](../guide/cli.md).
