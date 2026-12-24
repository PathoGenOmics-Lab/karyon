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

<div class="k-changes" markdown>

The same table, drawn another way:

- **Zoom into the peak** `karyon 1:700,000-820,000 gwas.assoc --threshold genome-wide -o scan.svg`
  The chromosome, a colon, and the first and last base.
- **Move the line** `karyon 1 gwas.assoc --threshold 1e-5 -o scan.svg`
  Any p-value. `genome-wide` is 5e-8.
- **Add the genes** `karyon NC_000962.3:700,000-820,000 gwas.assoc --threshold genome-wide genes.gff3 --rename 1=NC_000962.3 -o scan.svg`
  The table calls the chromosome `1` and the annotation `NC_000962.3`. `--rename` says they are the same.

</div>

The place, `1`, is the chromosome as the table names it. Each marker is as high
as `-log10` of its p-value, and the dashed line is p = 5e-8.

## Every chromosome at once

Leave out the place, and the table is drawn across every chromosome it names,
end to end:

```bash
karyon trait.assoc --threshold genome-wide -o genome.svg
```

<figure class="k-start" markdown>
![A scan across twelve chromosomes in alternating shades, each named under it, flat except for two towers, on chromosomes 3 and 9, that rise above the dashed line at p = 5e-8](../assets/start/genome-scan.svg){ .k-light width="720" height="152" }
![The same figure on the dark page](../assets/start/genome-scan-dark.svg){ .k-dark width="720" height="152" }
</figure>

<div class="k-changes" markdown>

The same table, drawn another way:

- **One chromosome** `karyon 3 trait.assoc --threshold genome-wide -o genome.svg`
  Name it as the table does.
- **With the depth** `karyon trait.assoc --threshold genome-wide tumour.bedgraph -o genome.svg`
  Depth in windows, or copy number, is laid over the same chromosomes.

</div>

The shades alternate so that you can tell which chromosome a tower stands on.
Each one is as long as its furthest marker, since a table does not say how long
the chromosomes are.

## Colour a peak by linkage

Each marker is coloured by its linkage with the strongest one, as LocusZoom
draws it, with the recombination rate over it:

```bash
karyon 1:661,000-861,000 gwas.assoc --ld lead.ld \
  --threshold genome-wide --with-recombination genetic_map.txt -o locus.svg
```

<figure class="k-start" markdown>
![The markers of the peak coloured by their r-squared with the strongest in five bins, navy and light blue at the edges, green and orange up the sides and red at the top, the strongest a purple diamond labelled with its name, three at the far end that the linkage file has no r-squared for drawn grey, and behind them a recombination rate with two hotspots, read off a scale on the right](../assets/start/locus.svg){ .k-light width="720" height="230" }
![The same figure on the dark page](../assets/start/locus-dark.svg){ .k-dark width="720" height="230" }
</figure>

<div class="k-changes" markdown>

The same peak, drawn another way:

- **Only the linkage** `karyon 1:661,000-861,000 gwas.assoc --ld lead.ld --threshold genome-wide -o locus.svg`
  Without the genetic map.
- **The rate below** `karyon 1:661,000-861,000 gwas.assoc --ld lead.ld --threshold genome-wide genetic_map.txt -o locus.svg`
  The genetic map named on its own is a row under the scan.

</div>

The strongest marker is the purple diamond. The others go from navy, under an
r² of 0.2, to red, at 0.8 and over. A marker the linkage file does not have is
grey. PLINK writes that file:

```bash
plink --bfile cohort --r2 --ld-snp snp00342 --ld-window-kb 100 \
  --ld-window 99999 --ld-window-r2 0 --out lead
```

`genetic_map.txt` is a genetic map as HapMap writes one, and its rate is read
off the scale on the right. If the whole window falls inside one interval of
the map, the rate is a flat line, and karyon says so under the row.

## Files and options

- **Example files**: [gwas.assoc](../data/gwas.assoc),
  [trait.assoc](../data/trait.assoc), [lead.ld](../data/lead.ld) and
  [genetic_map.txt](../data/genetic_map.txt).
- **Every option**: `karyon help manhattan`, or the
  [command line reference](../guide/cli.md).
