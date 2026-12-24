#!/bin/sh
# Draws the figures the "Start here" and "Your data" pages show, from the
# files in this folder, with exactly the commands those pages print. Each is
# drawn twice, for the light page and the dark one.
#
#   sh docs/data/draw.sh path/to/karyon
#   sh docs/data/draw.sh path/to/karyon pdf some/folder
#
# The second form draws the same figures with the same commands as PDF, into
# a folder of its own, for CI to read back with Ghostscript and poppler. It
# goes through the command line's own `-o`, which is the way a reader of the
# site gets one; no PDF is committed.
set -e
karyon="${1:-karyon}"
kind="${2:-svg}"
here="$(cd "$(dirname "$0")" && pwd)"
out="$here/../assets/start"
if [ "$kind" = pdf ]; then
  mkdir -p "${3:?a folder to draw the PDFs into}"
  out="$(cd "$3" && pwd)"
fi
mkdir -p "$out"
cd "$here"
# Each is drawn on the colour of the page it sits on, light or dark, so it is
# part of the page rather than a picture laid on it, and is what the program
# in the page draws from the same command once it arrives: a test in the
# playground holds the two to one figure.
draw() {
  name="$1"; shift
  if [ "$kind" = pdf ]; then
    "$karyon" "$@" --width 720 --background '#fbfaff' -o "$out/$name.pdf"
    "$karyon" "$@" --width 720 --theme dark --background '#0d0822' -o "$out/$name-dark.pdf"
    return
  fi
  "$karyon" "$@" --width 720 --background '#fbfaff' 2>/dev/null > "$out/$name.svg"
  "$karyon" "$@" --width 720 --theme dark --background '#0d0822' 2>/dev/null > "$out/$name-dark.svg"
}
draw reads rpoB reads.bam genes.gff3 calls.vcf.gz
draw scan 1 gwas.assoc --threshold genome-wide
draw genome-scan trait.assoc --threshold genome-wide
draw tree tree.nwk --traits samples.tsv --columns lineage,country
draw alignment --msa aln.fasta --with-tree tree.nwk
draw assemblies asm1_chr1 assemblies.paf
draw genome NC_000962.3 sampleA.bedgraph sampleB.bedgraph --same-scale
draw genome-copies tumour.bedgraph --label depth tumour.cns --ploidy 2 --label copies
draw circle NC_000962.3 --circular genes.gff3 calls.vcf.gz sampleA.bedgraph \
  sampleB.bedgraph --same-scale
draw plasmid pEX1 --circular pEX1.gff3
draw locus 1:661,000-861,000 gwas.assoc --ld lead.ld --threshold genome-wide \
  --with-recombination genetic_map.txt
draw heatmap NC_000962.3 --heatmap depths.tsv --relative --with-tree tree.nwk --label depth
draw pairs rpoB genes.gff3 linkage.ld
draw genotypes rpoB genes.gff3 --genotypes cohort.vcf.gz --with-tree tree.nwk \
  --traits samples.tsv --columns lineage
draw time --frequencies lineages.tsv --phylodynamics reproduction.tsv --threshold 1
draw selection --selection fel.csv
draw signal reads.slow5

# The same figures for the cards that link to those pages, drawn at the width
# of a card. Cropped or shrunk from the page's own, a card showed half a gene
# or letters too small to read. The gallery's other cards are drawn by
# `examples/cards.rs`.
card() {
  name="$1"; shift
  if [ "$kind" = pdf ]; then return; fi
  "$karyon" "$@" --no-region-label --width 400 --background '#fbfaff' \
    2>/dev/null > "$out/card-$name.svg"
  "$karyon" "$@" --no-region-label --width 400 --theme dark --background '#0d0822' \
    2>/dev/null > "$out/card-$name-dark.svg"
}
card reads rpoB reads.bam genes.gff3 calls.vcf.gz
card scan trait.assoc --threshold genome-wide
card assemblies asm1_chr1 assemblies.paf
card genome NC_000962.3 sampleA.bedgraph sampleB.bedgraph --same-scale
card plasmid pEX1 --circular pEX1.gff3 --no-legend
card pairs rpoB genes.gff3 linkage.ld
card time --frequencies lineages.tsv --phylodynamics reproduction.tsv --threshold 1
card selection --selection fel.csv
card signal reads.slow5
card frames rpoB genes.gff3 --codons --orfs ref.fa
card folded tree.nwk --traits samples.tsv --columns lineage --max-rows 14
card features pEX1 pEX1.gff3
card orfs rpoB genes.gff3 --orfs ref.fa
card ruler NC_000962.3:759,000-764,000 genes.gff3
card codons NC_000962.3:761,121-761,162 calls.vcf.gz genes.gff3 ref.fa --codons
card coverage NC_000962.3 sampleA.bedgraph sampleB.bedgraph
card sequence NC_000962.3:761,130-761,165 --sequence ref.fa calls.vcf.gz
card variants rpoB calls.vcf.gz genes.gff3
card genotypes NC_000962.3:760,900-761,300 --genotypes cohort.vcf.gz --with-tree tree.nwk \
  --max-rows 12
card copies tumour.cns --ploidy 2
card linkage 1:661,000-861,000 gwas.assoc --ld lead.ld --threshold genome-wide
card heatmap NC_000962.3 --heatmap depths.tsv --relative --row-height 5 --no-names
card alignment aln:1-20 --msa aln.fasta --with-tree tree.nwk --max-rows 14
card dotplot asm1_chr1 --dotplot assemblies.paf
card circular-tree tree.nwk --projection circular --traits samples.tsv --columns lineage \
  --no-legend
card unrooted-tree tree.nwk --projection unrooted --traits samples.tsv --columns lineage \
  --no-legend
card phylodynamics --phylodynamics reproduction.tsv --threshold 1
card frequencies --frequencies lineages.tsv

# The figure of the home page, until the program in the page draws it: the
# page's own command over the three files written out in it, on the colour of
# the frame it sits in.
if [ "$kind" = pdf ]; then exit; fi
page="$here/../index.md"
live="$(mktemp -d)"
awk -v dir="$live" '
  /data-karyon-file="/ {
    file = $0
    sub(/.*data-karyon-file="/, "", file)
    sub(/".*/, "", file)
    sub(/.*<code>/, "")
  }
  file {
    last = ($0 ~ /<\/code>/)
    sub(/<\/code>.*/, "")
    print > (dir "/" file)
    if (last) file = ""
  }
' "$page"
set -- $(sed -n 's/.*data-karyon-command><code>karyon \(.*\)<\/code>.*/\1/p' "$page")
cd "$live"
"$karyon" "$@" --width 1000 --background '#ffffff' > "$out/live.svg"
"$karyon" "$@" --width 1000 --theme dark --background '#140c31' > "$out/live-dark.svg"
cd "$here"
rm -r "$live"
