---
title: Two assemblies
description: Draw how two assemblies of a genome line up, from a PAF alignment, as ribbons or as a dot plot.
---

# Two assemblies

You have an alignment of one assembly against another, in PAF, as `minimap2`
writes it.

```bash
karyon asm1_chr1 assemblies.paf -o assemblies.svg
```

<figure class="k-start" markdown>
![Two assemblies of one chromosome joined by ribbons: straight ribbons where they agree, a crossed pink pair where a stretch is turned round, and crossing ribbons where a stretch has moved](../assets/start/assemblies.svg){ .k-light width="720" height="234" }
![The same figure on the dark page](../assets/start/assemblies-dark.svg){ .k-dark width="720" height="234" }
</figure>

<div class="k-changes" markdown>

The same file, drawn another way:

- **As a dot plot** `karyon asm1_chr1 --dotplot assemblies.paf -o assemblies.svg`
  One assembly along each side.
- **Zoom in** `karyon asm1_chr1:100,000-300,000 assemblies.paf -o assemblies.svg`
  A stretch of the first assembly, and where it went in the second.

</div>

The place is a sequence of the first assembly, as the PAF names it. Each ribbon
joins a stretch to where it aligns in the second one. A pink ribbon that
crosses itself is a stretch turned round.

If you have the two assemblies and no PAF yet, this makes it:

```bash
minimap2 -x asm5 first.fa second.fa > assemblies.paf
```

## Files and options

- **Example file**: [assemblies.paf](../data/assemblies.paf).
- **Every option**: `karyon help synteny`, or the
  [command line reference](../guide/cli.md).
