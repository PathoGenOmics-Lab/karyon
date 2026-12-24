// The bridge every page runs the program through, checked where it rewrites
// a command. Plain node, no framework and no install, like the canvas beside
// it. Run it with `node tests/karyon-wasm.test.js`.

const path = require("path");
const assert = require("assert");

// The bridge sets itself on `self`, as a page and a worker both have one, and
// asks nothing else of where it runs until a figure is drawn.
globalThis.self = globalThis;
require(path.join(__dirname, "..", "docs", "assets", "karyon-wasm.js"));
const karyon = self.karyon;

// A drag rewrites the place where it stands. It rewrote the first stretch of
// the command spelled like it, so a --shade written before the place, on the
// same stretch, was what moved, and the figure stayed where it was.
assert.strictEqual(
  karyon.retarget("--shade chr1:1,001-2,000=x chr1:1,001-2,000 d.bg", 1501, 2500),
  "--shade chr1:1,001-2,000=x chr1:1,501-2,500 d.bg"
);
assert.strictEqual(
  karyon.panned("--shade chr1:1-1,000 chr1:1-1,000 d.bg", -0.5),
  "--shade chr1:1-1,000 chr1:501-1,500 d.bg"
);

// The rest of the command is left as it was written, quotes and all, and a
// quoted place is rewritten without its quotes.
assert.strictEqual(
  karyon.retarget("chr1:1-1,000 d.bg --title 'a figure'", 101, 1100),
  "chr1:101-1,100 d.bg --title 'a figure'"
);
assert.strictEqual(karyon.retarget("'chr1:1-1,000' d.bg", 101, 1100), "chr1:101-1,100 d.bg");

// A value that looks like a place is never the place.
assert.strictEqual(
  karyon.retarget("--label chr1:5-9 chr1:1-1,000 d.bg", 101, 1100),
  "--label chr1:5-9 chr1:101-1,100 d.bg"
);

// A flag may be written with its value on it, `--width=720`, which the command
// line reads as it reads two words, and so does everything here.
const joined = "chr1:1-1,000 --coverage=d.bg --style=area --label='a b' --variants c.vcf --style tick";
assert.strictEqual(karyon.flagOf(joined, "--style", "--coverage"), "area");
assert.strictEqual(karyon.flagOf(joined, "--style", "--variants"), "tick");
assert.strictEqual(karyon.flagOf(joined, "--label", "--coverage"), "a b");
assert.strictEqual(karyon.flagOf(joined, "--height", "--coverage"), null);
assert.ok(karyon.hasFlag("d.bg --same-scale --width=720", "--width"));
assert.ok(!karyon.hasFlag(joined, "--label", "--variants"));
assert.strictEqual(
  karyon.setFlag(joined, "--style", "line", "--coverage"),
  "chr1:1-1,000 --coverage=d.bg --style line '--label=a b' --variants c.vcf --style tick"
);
assert.strictEqual(
  karyon.setFlag(joined, "--style", null, "--variants"),
  "chr1:1-1,000 --coverage=d.bg --style=area '--label=a b' --variants c.vcf"
);
assert.strictEqual(
  karyon.retarget("--label=chr1:5-9 chr1:1-1,000 d.bg", 101, 1100),
  "--label=chr1:5-9 chr1:101-1,100 d.bg"
);
assert.strictEqual(
  karyon.retarget("--shade=chr1:5-9=x chr1:1-1,000 d.bg", 101, 1100),
  "--shade=chr1:5-9=x chr1:101-1,100 d.bg"
);

// A command put back together is copied into a terminal, so what a shell
// reads as something else keeps its quotes, and reads back as the same words.
assert.strictEqual(
  karyon.setFlag("chr1 d.bg --color '#8b0000'", "--log", true),
  "chr1 d.bg --color '#8b0000' --log"
);
for (const word of ["a b", "#8b0000", "it's", "a'b\"c", "$HOME", "x;y", "<(z)", "", "'"]) {
  assert.deepStrictEqual(karyon.words(karyon.join(["one", word, "two"])), ["one", word, "two"]);
}

// A place is written where the first one stands, and before everything where
// there is none; a word is a place where it is no file the page holds.
const held = ["reads.bam", "genes.gff3"];
assert.deepStrictEqual(karyon.places("rpoB rpoC reads.bam --label rpoD", held), ["rpoB", "rpoC"]);
assert.strictEqual(
  karyon.setPlace("--title x rpoB reads.bam", "chr1:1-9", held),
  "--title x chr1:1-9 reads.bam"
);
assert.strictEqual(karyon.setPlace("reads.bam", "rpoB", held), "rpoB reads.bam");
assert.strictEqual(karyon.setPlace("rpoB reads.bam", "", held), "reads.bam");
assert.strictEqual(karyon.setPlace("", "rpoB", held), "rpoB");

// The track a file is drawn by is the flag before it, or none, and changing
// it takes the old track's own options with it and leaves the figure's.
const line = "rpoB reads.bam --height 80 --title 'a b' --features genes.gff3 --no-names";
assert.strictEqual(karyon.drawnBy(line, "reads.bam"), "");
assert.strictEqual(karyon.drawnBy(line, "genes.gff3"), "--features");
assert.strictEqual(karyon.drawnBy(line, "calls.vcf"), null);
assert.strictEqual(karyon.drawnBy("--coverage=reads.bam", "reads.bam"), "--coverage");
assert.strictEqual(karyon.drawnBy("tree.nwk --traits s.tsv", "s.tsv"), null);
assert.strictEqual(
  karyon.setDrawnBy(line, "reads.bam", "--pileup"),
  "rpoB --pileup reads.bam --title 'a b' --features genes.gff3 --no-names"
);
assert.strictEqual(
  karyon.setDrawnBy(line, "genes.gff3", null),
  "rpoB reads.bam --height 80 --title 'a b'"
);
assert.strictEqual(
  karyon.setDrawnBy("rpoB reads.bam", "calls.vcf", "--variants"),
  "rpoB reads.bam --variants calls.vcf"
);

console.log("karyon-wasm: the place is rewritten where it stands, and every flag in either form");
