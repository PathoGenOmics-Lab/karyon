---
title: An association scan
description: Draw a genome-wide association table as a Manhattan plot, with its significance line.
---

# An association scan

You have a table from an association tool: PLINK, PLINK 2, REGENIE, SAIGE,
GEMMA, BOLT-LMM or the GWAS Catalog.

```bash
karyon 1 gwas.assoc --threshold genome-wide -o scan.svg
```

<figure class="k-start" markdown>
![A scan along chromosome 1, flat except for one peak whose markers rise above the dashed line at p = 5e-8](../assets/start/scan.svg){ .k-light width="720" height="185" }
![The same figure on the dark page](../assets/start/scan-dark.svg){ .k-dark width="720" height="185" }
</figure>

The place, `1`, is the chromosome as the table names it. Each marker is as
high as `-log10` of its p-value, and the dashed line is p = 5e-8.

## Change it

| To | Write |
|:--|:--|
| Zoom into the peak | `1:700,000-820,000`{ data-try="1:700,000-820,000 gwas.assoc --threshold genome-wide" } in place of `1` |
| Draw the line elsewhere | `--threshold 1e-5`{ data-try="1 gwas.assoc --threshold 1e-5" } |
| Add the genes under the peak | `NC_000962.3:700,000-820,000 gwas.assoc --threshold genome-wide genes.gff3 --rename 1=NC_000962.3`{ data-try="NC_000962.3:700,000-820,000 gwas.assoc --threshold genome-wide genes.gff3 --rename 1=NC_000962.3" } |

`--rename` is for a table that names the chromosome `1` where the annotation
calls it `NC_000962.3`.

## Every chromosome at once

With no place, the table is drawn across every chromosome it names, end to
end, in the order they are counted, each named under the scan:

```bash
karyon trait.assoc --threshold genome-wide -o genome.svg
```

<figure class="k-start" markdown>
![A scan across twelve chromosomes in alternating shades, each named under it, flat except for two towers, on chromosomes 3 and 9, that rise above the dashed line at p = 5e-8](../assets/start/genome-scan.svg){ .k-light width="720" height="152" }
![The same figure on the dark page](../assets/start/genome-scan-dark.svg){ .k-dark width="720" height="152" }
</figure>

Each chromosome is as long as its furthest marker, since a table says where
its markers are and not how long the chromosomes run, and the shades alternate
so a tower is read against the chromosome it stands on. Name one to draw it
alone, as `karyon 3 trait.assoc`. A depth, windows or a segment table named
beside the scan is laid over the same chromosomes, as `karyon trait.assoc
tumour.bedgraph`, with the files of [a whole sequence](genome.md#every-sequence-at-once).

## Colour a peak by linkage

Zoomed into the peak, each marker coloured by its linkage with the strongest,
as LocusZoom draws one, with the recombination rate laid over it:

```bash
karyon 1:661,000-861,000 gwas.assoc --ld lead.ld --threshold genome-wide \
  --with-recombination genetic_map.txt -o locus.svg
```

<figure class="k-start" markdown>
![The markers of the peak coloured by their r-squared with the strongest in five bins, navy and light blue at the edges, green and orange up the sides and red at the top, the strongest a purple diamond labelled with its name, three at the far end that the linkage file has no r-squared for drawn grey, and behind them a recombination rate with two hotspots, read off a scale on the right](../assets/start/locus.svg){ .k-light width="720" height="230" }
![The same figure on the dark page](../assets/start/locus-dark.svg){ .k-dark width="720" height="230" }
</figure>

`lead.ld` is PLINK's linkage of the lead with its neighbours, and the lead is
called by the name the scan gives it:

```bash
plink --bfile cohort --r2 --ld-snp snp00342 --ld-window-kb 100 \
  --ld-window 99999 --ld-window-r2 0 --out lead
```

The colours are LocusZoom's five bins of r², from navy under 0.2 to red at 0.8
and over, with the lead a purple diamond.

`genetic_map.txt` is a genetic map as HapMap writes one. `--with-recombination`
lays it over the scan, read off the scale on the right; named on its own, it is
a track under the scan instead. Where the whole window lies inside one interval
of the map, its rate is a flat line, and karyon says so under the track, since
it reads as a rate measured flat.

The example files: [gwas.assoc](../data/gwas.assoc),
[trait.assoc](../data/trait.assoc), [lead.ld](../data/lead.ld) and
[genetic_map.txt](../data/genetic_map.txt). Every option:
`karyon help manhattan`, or the [command line reference](../guide/cli.md).
