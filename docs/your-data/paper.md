---
title: A figure for a paper
description: Size a figure to a journal's column, write it as PDF with its fonts embedded, and get a PNG or an editable SVG from the same command.
---

# A figure for a paper

You have the figure you want, and a journal that asks for a width, a format and
embedded fonts. All three are in the last words of the command.

```bash
karyon rpoB reads.bam genes.gff3 calls.vcf.gz --width 692 -o rpoB.pdf
```

That is a PDF 183 mm wide, two columns of most journals, with every font in it.

## Choose the width

Draw at the size the figure is printed at, and never scale it afterwards: the
letters are then the size you chose rather than whatever the scaling left. A
pixel is three quarters of a point, so a millimetre is 3.78 pixels.

| Printed at | Write |
|:--|:--|
| 89 mm, one column | `--width 336` |
| 120 mm, a column and a half | `--width 454` |
| 183 mm, two columns | `--width 692` |

The labels are about 8 points at any width, inside what journals ask for. A
narrow figure has less room for data beside its labels, so shorten the names of
the rows with `--label`. Where a tree and its strips leave the data hardly any,
karyon says so and names a width that does.

## Choose the format

| For | Write |
|:--|:--|
| Submission, print, LaTeX | `-o rpoB.pdf`: vectors, with the fonts embedded |
| Inkscape, Illustrator, a web page | `-o rpoB.svg`: every label is text you can edit |
| Word, PowerPoint, a system that takes images | `pdftoppm -png -singlefile -r 300 rpoB.pdf rpoB`, or 600 for print |

With nothing installed, the [playground](../playground.md#your-own-files) opens
your files and saves all three.

`pdffonts rpoB.pdf` lists the fonts, with `yes` under `emb` for each. That is
the check a journal's own system makes.

## Make several figures agree

| To | Write |
|:--|:--|
| Put samples on one scale in one figure | `--same-scale` |
| Match the scale of another figure | `--max 150` after the file, the same in both |
| Give a group the same colour everywhere | `--colors 'lineage=L1:#1b9e77,L2:#d95f02'` |
| Leave out the place at the top right | `--no-region-label` |
| Match a poster or a slide | `--background '#f4f1ea'`, or `--theme dark` |

## Say how it was made

`karyon --version` prints the version for your methods, and [Cite
karyon](../about/citation.md) has the reference. Keep the command beside the
figure: the same command, files and version write the same file, byte for byte.
