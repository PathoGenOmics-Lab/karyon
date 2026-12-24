---
title: Selection along a gene
description: Draw a test of selection at each site of a gene, from HyPhy or a table of your own.
---

# Selection along a gene

You have a test of selection at each codon of a gene: HyPhy's FEL or MEME, a
site model from PAML, or a table of your own.

```bash
karyon --selection fel.csv -o selection.svg
```

<figure class="k-start" markdown>
![Three hundred sites of a gene: above, the evidence at each, with two stretches of sites rising past p = 0.05 as diamonds, their site numbers written over them; below, each site's omega, most below 1 and those same sites well above it](../assets/start/selection.svg){ .k-light width="720" height="216" }
![The same figure on the dark page](../assets/start/selection-dark.svg){ .k-dark width="720" height="216" }
</figure>

<div class="k-changes" markdown>

The same table, drawn another way:

- **A stricter line** `karyon --selection fel.csv --threshold 0.01 -o selection.svg`
  Any p-value. It is 0.05 unless you say.
- **Some of the sites** `karyon site:50-200 --selection fel.csv -o selection.svg`
  The place is `site`, a colon and the codons.

</div>

- **Above** is the evidence at each site, as `-log10` of its p-value. Sites at
  p ≤ 0.05 are diamonds, with their numbers.
- **Below** is its direction. ω, which is dN/dS, goes up from 1 for diversifying
  selection and down for purifying.

A ratio past 8, or under an eighth, is drawn open at that end of the scale.

## Your table

- **HyPhy's CSV** is read as it is.
- **Any other table** names its columns in a header: `site` or `codon`, the
  rates as `alpha` and `beta`, `dS` and `dN` or `omega`, and a `p-value` or a
  `posterior`.
- **Posteriors**, from FUBAR or a Bayes empirical Bayes, are known by their
  header. `--threshold 0.95` moves their line.

## Files and options

- **Example file**: [fel.csv](../data/fel.csv).
- **Every option**: `karyon help selection`, or the
  [command line reference](../guide/cli.md).
