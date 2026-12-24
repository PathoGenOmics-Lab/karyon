---
title: Counts over time
description: Draw how often each lineage or mutation was seen over time, with an estimate such as a reproductive number under it.
---

# Counts over time

You have counts per week from a surveillance programme, or of mutations per
passage from an evolution experiment, and perhaps an estimate over the same
time: a reproductive number, a population size.

```bash
karyon --frequencies lineages.tsv \
  --phylodynamics reproduction.tsv --threshold 1 -o time.svg
```

<figure class="k-start" markdown>
![Four lineages over thirty weeks stacked to 100%, the first fading as two others rise in turn, and under them a reproductive number with its interval crossing a dashed line at 1](../assets/start/time.svg){ .k-light width="720" height="342" }
![The same figure on the dark page](../assets/start/time-dark.svg){ .k-dark width="720" height="342" }
</figure>

No place is named: the tables are their own place, and the ruler counts their
weeks. Each week's lineages fill the band to 100%, and under them is the
estimate, with its interval and a dashed line at 1.

The estimate is called what the table's header calls it, here `mean`, with
`lower to upper` for the band. A header that names the quantity says more: a
column called `Rt` titles the axis `Rt`, and EpiEstim's `Mean(R)` titles it `R`.

## Your tables

One row per group per time, under a header:

```text
week    lineage  count  total
1       A        106    124
1       B.1      6      124
```

The columns are found by their names, whatever their order, and tabs, commas or
spaces separate them:

| Column | Called |
|:--|:--|
| The time | `week`, `day`, `month`, `year` or `time` |
| The group | `lineage`, `mutation` or `variant` |
| The counts | `count` and `total` |
| The estimate | `mean`, `median` or `estimate` |
| Its interval | `lower` and `upper` |

A time is a number, as week 12 or year 2015. A skyline in decimal years, as
BEAST writes one, is drawn as the continuous time it is.

## Change it

| To | Write |
|:--|:--|
| A line per group, each read against the whole | `--style line`{ data-try="--frequencies lineages.tsv --style line --phylodynamics reproduction.tsv --threshold 1" } after the counts |
| Some of the weeks | `week:10-30`{ data-try="week:10-30 --frequencies lineages.tsv --phylodynamics reproduction.tsv --threshold 1" } as the place, before the files |
| A population size on a log scale | `--phylodynamics skyline.tsv --log` |
| Only the counts, or only the estimate | <span data-try="--frequencies lineages.tsv">leave the other file out</span> |

The example files: [lineages.tsv](../data/lineages.tsv) and
[reproduction.tsv](../data/reproduction.tsv). Every option:
`karyon help frequencies` and `karyon help phylodynamics`, or the
[command line reference](../guide/cli.md).
