---
title: A plasmid or circular genome
description: Draw a plasmid, an organelle genome or another sequence with no ends as a circle, its genes as arrows on a ring, from its annotation alone.
---

# A plasmid or circular genome

You have a plasmid, or another sequence with no ends, and its annotation as
GFF3, as Bakta or Prokka writes it.

```bash
karyon pEX1 --circular pEX1.gff3 -o plasmid.svg
```

<figure class="k-start" markdown>
![The plasmid drawn as a circle, its name and length in the middle and a ruler round the outside from 0 at the top: five genes as arcs ending in a point, repA, tetA and mobA on the outer half pointing clockwise and bla and tetR on the inner half pointing back, tetR and tetA pointing away from each other, and two short arcs with no point in a muted ink for the origins of replication and of transfer; the key underneath names the ring genes and what its colours mean](../assets/start/plasmid.svg){ .k-light width="720" height="751" }
![The same figure on the dark page](../assets/start/plasmid-dark.svg){ .k-dark width="720" height="751" }
</figure>

<div class="k-changes" markdown>

The same files, drawn another way:

- **Add the GC skew** `karyon pEX1 --circular pEX1.gff3 pEX1.fa -o plasmid.svg`
  A second ring from the sequence. The skew turns over at the origin of replication.
- **One colour** `karyon pEX1 --circular pEX1.gff3 --color '#6a3d9a' -o plasmid.svg`
  For every gene.
- **No names** `karyon pEX1 --circular pEX1.gff3 --no-names -o plasmid.svg`
  Point at a gene to read its name.
- **No key** `karyon pEX1 --circular pEX1.gff3 --no-legend -o plasmid.svg`
  Only the circle.
- **Another title** `karyon pEX1 --circular pEX1.gff3 --title 'pEX1, a plasmid' -o plasmid.svg`
  Written in the middle.
- **Rename the ring** `karyon pEX1 --circular pEX1.gff3 --label annotation -o plasmid.svg`
  The key names each ring.
- **Along a line** `karyon pEX1 pEX1.gff3 -o plasmid.svg`
  Leave out `--circular`.
- **One stretch** `karyon pEX1:3,000-5,500 pEX1.gff3 -o plasmid.svg`
  A stretch is drawn along a line, with no `--circular`.

</div>

The place is the sequence, by its name. It starts at the top and runs
clockwise.

- **A gene** is an arc that ends in a point. The outer half of the ring is the
  forward strand, and the inner half the reverse.
- **Anything else** in the annotation, here the origins of replication and of
  transfer, is an arc with no point.

The circle closes where the sequence ends. The annotation's `##sequence-region`
line says where that is, and so does a FASTA of the sequence. Add calls or depth
after the annotation, and each file is one more ring inside, as in
[a whole sequence](genome.md#as-a-circle).

## Files and options

- **Example files**: [pEX1.gff3](../data/pEX1.gff3) and
  [pEX1.fa](../data/pEX1.fa).
- **Every option**: `karyon help features`, or the
  [command line reference](../guide/cli.md#a-whole-sequence-as-a-circle).
