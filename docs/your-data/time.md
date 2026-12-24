---
title: Counts over time
description: Draw how often each lineage or mutation was seen over time, with an estimate such as a reproductive number under it.
---

# Counts over time

You have counts per week from surveillance, or per passage from an evolution
experiment, and perhaps an estimate over the same time, such as a reproductive
number.

```bash
karyon --frequencies lineages.tsv \
  --phylodynamics reproduction.tsv --threshold 1 -o time.svg
```

<figure class="k-start" markdown>
![Four lineages over thirty weeks stacked to 100%, the first fading as two others rise in turn, and under them a reproductive number with its interval crossing a dashed line at 1](../assets/start/time.svg){ .k-light width="720" height="342" }
![The same figure on the dark page](../assets/start/time-dark.svg){ .k-dark width="720" height="342" }
</figure>

<div class="k-changes" markdown>

The same tables, drawn another way:

- **A line per group** `karyon --frequencies lineages.tsv --style line --phylodynamics reproduction.tsv --threshold 1 -o time.svg`
  Each lineage read against the whole.
- **Some of the weeks** `karyon week:10-30 --frequencies lineages.tsv --phylodynamics reproduction.tsv --threshold 1 -o time.svg`
  The place is `week`, a colon and the weeks.
- **Only the counts** `karyon --frequencies lineages.tsv -o time.svg`
  Leave out the estimate.
- **Only the estimate** `karyon --phylodynamics reproduction.tsv --threshold 1 -o time.svg`
  Leave out the counts.

</div>

Each week's lineages fill the band to 100%. Under them is the estimate, with its
interval and a dashed line at 1. No place is needed: the ruler counts the weeks
of the tables.

## Your tables

One row per group per time, under a header:

```text
week    lineage  count  total
1       A        106    124
1       B.1      6      124
```

The columns are found by name, in any order, split by tabs, commas or spaces:

| Column | Called |
|:--|:--|
| The time | `week`, `day`, `month`, `year` or `time` |
| The group | `lineage`, `mutation` or `variant` |
| The counts | `count` and `total` |
| The estimate | `mean`, `median` or `estimate` |
| Its interval | `lower` and `upper` |

- **A time** is a number, as week 12 or year 2015.5. A skyline from BEAST, in
  decimal years, is read too. Add `--log` for a population size.
- **The name of the estimate** is its column's: call it `Rt`, and the axis says
  `Rt`.

## Files and options

- **Example files**: [lineages.tsv](../data/lineages.tsv) and
  [reproduction.tsv](../data/reproduction.tsv).
- **Every option**: `karyon help frequencies` and `karyon help phylodynamics`,
  or the [command line reference](../guide/cli.md).
