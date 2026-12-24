---
template: home.html
title: Genome figures where every row lines up
description: >-
  karyon stacks coverage, genes, variants, reads or a phylogeny over one
  shared coordinate axis, from Rust or the command line, as one SVG or PDF.
hide:
  - navigation
  - toc
---

<section class="kh-section k-live" markdown>

<div class="kh-head" markdown>

## Name a place, then your files

Each file is a row, and the rows share one ruler. This is karyon running in the
page: drag the figure along the genome, or zoom, and the command follows.
</div>

<div class="k-stage">
  <div class="k-stage-head">
    <span class="k-stage-name" data-karyon-name>karyon, drawn in advance</span>
    <span class="k-stage-hint" data-karyon-hint></span>
    <span class="k-stage-keys">
      <button type="button" class="k-key" data-karyon-out disabled>Zoom out</button>
      <button type="button" class="k-key" data-karyon-in disabled>Zoom in</button>
      <button type="button" class="k-key" data-karyon-reset disabled>Reset</button>
    </span>
  </div>
  <pre class="k-stage-command" data-karyon-command><code>karyon NC_000962.3:761,000-762,999 depth.bg genes.gff3 calls.vcf</code></pre>
  <div class="k-stage-plot" data-karyon-plot>
    <img class="k-light" src="assets/start/live.svg" alt="Three rows over two kilobases: a depth profile with a dropout in it, the rpoB gene running off both edges with its resistance determining region on the row beneath it, and variant lollipops coloured by consequence, over a coordinate ruler" width="1000" height="294">
    <img class="k-dark" src="assets/start/live-dark.svg" alt="Three rows over two kilobases: a depth profile with a dropout in it, the rpoB gene running off both edges with its resistance determining region on the row beneath it, and variant lollipops coloured by consequence, over a coordinate ruler" width="1000" height="294">
  </div>
  <p class="k-stage-status" data-karyon-status aria-live="polite">Drawn in advance from the command above. It becomes interactive once the program has loaded.</p>
</div>

<details class="k-files k-more" markdown>
<summary>The three input files</summary>

These are the files the command reads, written out in full. Move the window
somewhere none of them has data and the command answers the way it would in a
terminal, for example `no variants in the region`, instead of drawing an empty
figure.

<div class="k-file" markdown>
<p class="k-file-name">depth.bg</p>
<pre data-karyon-file="depth.bg"><code>NC_000962.3 756999 759999 62
NC_000962.3 759999 760999 58
NC_000962.3 760999 761899 57
NC_000962.3 761899 762029 3
NC_000962.3 762029 763999 60
NC_000962.3 763999 766999 54</code></pre>
</div>

<div class="k-file" markdown>
<p class="k-file-name">genes.gff3</p>
<pre data-karyon-file="genes.gff3"><code>##gff-version 3
NC_000962.3 . gene 759807 763325 . + . Name=rpoB
NC_000962.3 . gene 761082 761162 . + . Name=RRDR</code></pre>
</div>

<div class="k-file" markdown>
<p class="k-file-name">calls.vcf</p>
<pre data-karyon-file="calls.vcf"><code>NC_000962.3 760106 . C T . . AF=0.09;ANN=T|synonymous_variant|LOW|rpoB
NC_000962.3 761052 . C T . . AF=0.12;ANN=T|synonymous_variant|LOW|rpoB
NC_000962.3 761109 . G T . . AF=0.98;ANN=T|missense_variant|MODERATE|rpoB
NC_000962.3 761139 . C T . . AF=0.55;ANN=T|missense_variant|MODERATE|rpoB
NC_000962.3 761155 . T C . . AF=1.00;ANN=C|missense_variant|MODERATE|rpoB
NC_000962.3 761156 . C T . . AF=0.21;ANN=T|synonymous_variant|LOW|rpoB
NC_000962.3 761606 . G A . . AF=0.07;ANN=A|synonymous_variant|LOW|rpoB
NC_000962.3 762206 . C T . . AF=0.15;ANN=T|synonymous_variant|LOW|rpoB</code></pre>
</div>

</details>

</section>

<section class="kh-section" markdown>

<div class="kh-head" markdown>

## What do you have?

Pick your data, and copy the command that draws it.
</div>

<div class="k-plots kh-cards" markdown>

-   [![Reads, calls and genes](assets/start/card-reads.svg){ .k-light .k-card width="400" height="310" loading="lazy" }![Reads, calls and genes](assets/start/card-reads-dark.svg){ .k-dark .k-card width="400" height="310" loading="lazy" }](your-data/reads.md)

    **[Reads, calls and genes](your-data/reads.md)**
    Depth, variants and genes over one place.

    `.bam` `.vcf` `.gff3`
    { .k-ext }

-   [![An association scan](assets/start/card-scan.svg){ .k-light .k-card width="400" height="152" loading="lazy" }![An association scan](assets/start/card-scan-dark.svg){ .k-dark .k-card width="400" height="152" loading="lazy" }](your-data/scan.md)

    **[An association scan](your-data/scan.md)**
    A table from PLINK, REGENIE, SAIGE or another tool.

    `.assoc` `.regenie` `.glm.linear`
    { .k-ext }

-   [![A tree and its samples](assets/start/card-folded.svg){ .k-light .k-card width="400" height="310" loading="lazy" }![A tree and its samples](assets/start/card-folded-dark.svg){ .k-dark .k-card width="400" height="310" loading="lazy" }](your-data/tree.md)

    **[A tree and its samples](your-data/tree.md)**
    A phylogeny, with what you know about each sample.

    `.nwk` `.treefile`
    { .k-ext }

-   [![An alignment and its tree](assets/start/card-alignment.svg){ .k-light .k-card width="400" height="260" loading="lazy" }![An alignment and its tree](assets/start/card-alignment-dark.svg){ .k-dark .k-card width="400" height="260" loading="lazy" }](your-data/alignment.md)

    **[An alignment and its tree](your-data/alignment.md)**
    Aligned sequences, in the order of their tree.

    `.fasta` `.aln`
    { .k-ext }

-   [![Two assemblies](assets/start/card-assemblies.svg){ .k-light .k-card width="400" height="204" loading="lazy" }![Two assemblies](assets/start/card-assemblies-dark.svg){ .k-dark .k-card width="400" height="204" loading="lazy" }](your-data/assemblies.md)

    **[Two assemblies](your-data/assemblies.md)**
    How two assemblies line up.

    `.paf`
    { .k-ext }

-   [![A whole sequence](assets/start/card-genome.svg){ .k-light .k-card width="400" height="226" loading="lazy" }![A whole sequence](assets/start/card-genome-dark.svg){ .k-dark .k-card width="400" height="226" loading="lazy" }](your-data/genome.md)

    **[A whole sequence](your-data/genome.md)**
    Depth or copy number along whole chromosomes, or as a circle.

    `.bedgraph` `.bw` `.cns`
    { .k-ext }

</div>

<p class="kh-cards--more" markdown>[More kinds of data](your-data/index.md){ .md-button } [Every kind of figure](plots/index.md){ .md-button }</p>

</section>

<section class="kh-section" markdown>

<div class="kh-head" markdown>

## Three ways to use it
</div>

<div class="kh-ways" markdown>

<div class="kh-way" markdown>

### In your browser

Open your files and save the figure as SVG, PDF or PNG. Nothing to install.

[Open the playground](playground.md)
</div>

<div class="kh-way" markdown>

### In a terminal

One command reads your files, of any size, and writes the figure.

[Install it in three steps](start.md)
</div>

<div class="kh-way" markdown>

### From Rust

The same figures from your own program, with no other crate to pull in.

[Write a first program](getting-started/quickstart.md)
</div>

</div>

</section>

<section class="kh-cite" markdown>

Using karyon in a paper? Cite the version you used: the
[citation page](about/citation.md) has the reference. Built at I²SysBio,
University of Valencia-CSIC, and the FISABIO Joint Research Unit Infection and
Public Health, Valencia, Spain.

</section>

<script src="assets/karyon-wasm.js" defer></script>
<script src="assets/karyon-live.js" defer></script>
