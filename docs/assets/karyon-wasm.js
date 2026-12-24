// The bridge to the program, shared by every page that runs it.
//
// The protocol is written down in playground/src/lib.rs and repeated here only
// where the code would otherwise be a row of magic offsets: one buffer in and
// one buffer out, every number a little-endian u32, every string UTF-8.
//
// One copy, because there are two pages that run the program and two copies of
// a protocol are two things that drift. No framework and no build step: the
// crate has no dependencies, and a page that needed a bundler to demonstrate a
// program that needs nothing would be making the wrong point.

// Every page that shows a figure loads this, and a page that runs the program
// as well loads it again beside its own script. The second copy keeps the
// first, so the program is fetched once and every script on the page shares it.
self.karyon = self.karyon || (function () {
  "use strict";

  // Worked out from where this script itself was loaded from, rather than
  // written down. The site is served from a sub-path on GitHub Pages and from
  // the root on a laptop, and a page under a folder resolves a bare relative
  // path against the folder rather than against the site.
  //
  // Two homes, because this also runs inside a worker, where there is no
  // document to ask: a worker knows its own URL instead, and the wasm sits
  // beside it either way.
  var here = "";
  if (typeof document !== "undefined" && document.currentScript) {
    here = document.currentScript.src;
  } else if (typeof self !== "undefined" && self.location) {
    here = self.location.href;
  }
  function sibling(name) {
    return here ? here.replace(/[^/]*$/, name) : name;
  }
  var WASM = sibling("karyon_playground.wasm");
  // The PDF writer, a module of its own that is fetched when a PDF is asked
  // for: it carries the faces a PDF embeds, which nothing else here needs.
  var PDF = sibling("karyon_pdf.wasm");

  // The example files the pages print commands over, which the site publishes
  // beside its assets folder, under data/.
  var DATA = here ? here.replace(/assets\/[^/]*$/, "data/") : "data/";

  var wasm = null;
  var arriving = null;
  var encoder = new TextEncoder();
  var decoder = new TextDecoder();

  // Below sixty bases the ruler has nothing left to label.
  var MIN_SPAN = 60;
  // And above this the parser refuses the region, because a per-base track
  // keeps eight bytes a base and a `Vec` on a 32-bit target cannot address
  // more. It is the same number as `MAX_SPAN` in src/cli/args.rs and has to
  // stay so: a wheel that can reach a span the program will not draw is a
  // wheel that stops working partway round.
  var MAX_SPAN = 268435455;

  function module(url) {
    return fetch(url)
      .then(function (response) {
        if (!response.ok) throw new Error(response.status + " fetching the program");
        return response.arrayBuffer();
      })
      // `instantiate` rather than `instantiateStreaming`, which needs the file
      // to arrive as application/wasm and fails outright when a host serves it
      // as something else.
      .then(function (bytes) { return WebAssembly.instantiate(bytes, {}); })
      .then(function (built) { return built.instance.exports; });
  }

  function load() {
    if (arriving) return arriving;
    arriving = module(WASM).then(function (exports) { return adopt(exports); });
    return arriving;
  }

  // The program, handed over rather than fetched, which is how a test that
  // reads it from disk runs the same bridge a page does.
  function adopt(exports) {
    wasm = exports;
    return wasm;
  }

  function ready() {
    return wasm !== null;
  }

  // ---------------------------------------------------------------- command

  // A command line, not a shell. Quoting is handled because a title has spaces
  // in it and every example in the documentation shows one; everything else a
  // shell does is a shell's business and is not reimplemented here.
  function words(text) {
    return pieces(text).map(function (piece) { return piece.word; });
  }

  // The same words, each with where it starts and ends in the text, its
  // quotes included, so one word can be rewritten where it stands. Rewriting
  // the first stretch of text spelled like it moved a `--shade` written before
  // the place with the place's own spelling, and left the place where it was.
  function pieces(text) {
    var out = [];
    var word = "";
    var quote = null;
    var started = false;
    var from = 0;
    for (var i = 0; i < text.length; i++) {
      var c = text[i];
      if (quote) {
        if (c === quote) quote = null;
        else { word += c; started = true; }
      } else if (c === '"' || c === "'") {
        if (!started) from = i;
        quote = c;
        started = true;
      } else if (c === "\\" && text[i + 1] === "\n") {
        i++;
      } else if (/\s/.test(c)) {
        if (started) {
          out.push({ word: word, from: from, to: i });
          word = "";
          started = false;
        }
      } else {
        if (!started) from = i;
        word += c;
        started = true;
      }
    }
    if (started) out.push({ word: word, from: from, to: text.length });
    return out;
  }

  var LOCUS = /^(.+):([\d,]+)-([\d,]+)$/;

  // The flag a word is, whether or not its value is written onto it with an
  // `=`, as `--width=720` and `-o=fig.svg` may be, or nothing for a word that
  // is no flag. A page that knew only the two-word form took `--width=720` for
  // a flag it had never heard of, wrote a second `--width` after it, and the
  // program refused the pair.
  function flagIn(word) {
    var m = /^(--[a-z][a-z-]*|-o)(?:=|$)/.exec(word);
    return m ? m[1] : null;
  }

  // Whether a flag's value is on the word itself.
  function holdsValue(word) {
    var flag = flagIn(word);
    return flag !== null && word.length > flag.length;
  }

  // Where a flag is written, in either form, from `from` up to `to`.
  function whereIs(argv, flag, from, to) {
    for (var i = from || 0; i < (to === undefined ? argv.length : to); i++) {
      if (flagIn(argv[i]) === flag) return i;
    }
    return -1;
  }

  // The flags that stand on their own. Every other flag takes the word
  // after it, and that word is not the region however much it looks like one:
  // `--label 'chr1:5-9'` written before the locus was read as the locus, and a
  // drag then rewrote the label and left the figure where it was.
  var ALONE = ["--axis", "--circular", "--codons", "--counts", "--fade-by-mapq",
               "--isoforms", "--log", "--no-axis", "--no-counts", "--no-legend",
               "--no-names", "--no-region-label", "--no-scale-bar", "--relative",
               "--same-scale"];

  // The flags that open a track. Everything between one of these and the next
  // describes that track, which is what makes a command a stack rather than a
  // set of settings, and it is the only way to tell one track's `--style` from
  // another's.
  //
  // Written out rather than worked out, and the reason is worth having. The
  // structural test is that a track flag is a `--word` followed by a file, and
  // this page knows its own file names, but `--traits`, `--with-tree`,
  // `--against`, `--links` and `--with-sequence` all take a file and describe
  // the track before them rather than opening one. So that reading needs a
  // list of its own exceptions, which is a second copy of a fact exactly as
  // this is, and a worse one: when it falls behind, a modifier is mistaken for
  // a track, a segment ends early, and a control quietly reads a flag off the
  // wrong track. When this list falls behind, a Rust test fails by name.
  //
  // That test is `the_playground_knows_every_track_the_parser_does` in
  // src/cli/args.rs, and it reads this file and compares both directions, the
  // way the help text and `Kind::ALL` are already held together.
  var TRACKS = [
    "--coverage", "--copy-number", "--dynseq", "--junctions", "--sequence",
    "--features", "--variants", "--genotypes", "--windows", "--manhattan",
    "--recombination", "--tree",
    "--msa", "--snps", "--ideogram", "--matrix", "--heatmap", "--pileup",
    "--synteny", "--dotplot", "--orfs", "--logo", "--tanglegram",
    "--clades", "--loci", "--methylation", "--structural", "--pairs",
    "--split-reads",
    "--bisulfite", "--domains", "--frequencies", "--phylodynamics",
    "--selection", "--squiggle", "--axis", "--codons",
  ];

  // The flags that describe the figure, and sit anywhere on the line. A test
  // in src/cli/args.rs holds this list to the parser's, as it does the others.
  var FIGURE = ["--background", "--circular", "--colors", "--no-axis",
                "--no-legend", "--no-region-label", "--output",
                "--panel-columns", "--rename", "--same-scale", "--shade",
                "--theme", "--title", "--width", "-o"];

  /// Where the words describing one track begin and end.
  ///
  /// `after` names the track a modifier belongs to, and the modifier can only
  /// be the one written between that track's flag and the next track's. Two
  /// tracks in a command may carry the same modifier with different values,
  /// and without this every helper below found whichever came first.
  ///
  /// `null` where no track was named, which is what a figure option passes,
  /// and then the whole command is the segment.
  ///
  /// A track that was named and is not in the command is an empty segment
  /// rather than the whole of it. The reader can delete a track by hand while
  /// its control is still on the page, and answering with some other track's
  /// value would be the same mistake this function exists to stop.
  function segment(argv, after) {
    if (!after) return null;
    var from = whereIs(argv, after);
    if (from < 0) return [0, 0];
    var to = argv.length;
    for (var i = from + 1; i < argv.length; i++) {
      if (TRACKS.indexOf(flagIn(argv[i])) >= 0) {
        to = i;
        break;
      }
    }
    return [from, to];
  }

  // The region a command names, which is its one positional word.
  function locus(text) {
    var argv = pieces(text);
    for (var i = 0; i < argv.length; i++) {
      var word = argv[i].word;
      if (word.charAt(0) === "-" && word !== "-") {
        if (ALONE.indexOf(word) < 0 && !holdsValue(word)) i++;
        continue;
      }
      var m = LOCUS.exec(word);
      if (m) {
        return {
          word: word,
          seq: m[1],
          // 1-based inclusive, which is what a person reads and types.
          start: parseInt(m[2].replace(/,/g, ""), 10),
          end: parseInt(m[3].replace(/,/g, ""), 10),
          // Where the word stands in the text.
          from: argv[i].from,
          to: argv[i].to,
        };
      }
    }
    return null;
  }

  function grouped(n) {
    return String(n).replace(/\B(?=(\d{3})+(?!\d))/g, ",");
  }

  // Rewrites the region a command names, leaving the rest of it alone.
  //
  // The span asked for is kept and the window is slid, rather than the start
  // being clamped where it is and the end left where it was. Clamping alone
  // made a drag towards the first base of a sequence shrink the window: from
  // `chr1:1-1,000` five drags gave 700, 490, 343, 240 and 168 bases, so the
  // figure zoomed itself in while the reader was only moving it sideways.
  function retarget(text, start, end) {
    var where = locus(text);
    if (!where) return text;
    start = Math.round(start);
    end = Math.round(end);
    var span = Math.min(MAX_SPAN, Math.max(MIN_SPAN, end - start + 1));
    if (start < 1) start = 1;
    end = start + span - 1;
    var place = where.seq + ":" + grouped(start) + "-" + grouped(end);
    return text.slice(0, where.from) + place + text.slice(where.to);
  }

  // Moves the window by a fraction of its own span, which is what a drag of
  // that fraction of the figure's width comes to.
  function panned(text, fraction) {
    var where = locus(text);
    if (!where) return text;
    var bases = (where.end - where.start + 1) * fraction;
    return retarget(text, where.start - bases, where.end - bases);
  }

  // Multiplies the span, holding `at` (0 to 1 across the figure) still, so
  // zooming reads as magnifying what is under the pointer rather than as
  // jumping somewhere near it.
  function zoomed(text, factor, at) {
    var where = locus(text);
    if (!where) return text;
    var span = where.end - where.start + 1;
    var next = Math.min(MAX_SPAN, Math.max(MIN_SPAN, span * factor));
    var anchor = where.start + at * span;
    return retarget(text, anchor - at * next, anchor - at * next + next - 1);
  }

  // Clamps a region to the stretch a set of files actually covers.
  //
  // A window taken past the data comes back as the program's own refusal,
  // which is right when someone typed it and wrong when they were turning a
  // control: a control that can be put somewhere there is nothing to see is a
  // control that looks broken. So a control that knows its data says so, and
  // this keeps the window inside it.
  function within(text, bounds) {
    if (!bounds) return text;
    var where = locus(text);
    if (!where) return text;
    var room = bounds.to - bounds.from + 1;
    var span = Math.min(where.end - where.start + 1, room);
    // The floor is the example's own, measured against its own files: the
    // narrowest window that still draws wherever it is put. A track refuses a
    // window with nothing of its own in it, which is right, and a control that
    // can be turned to a window like that is a control that looks broken.
    if (bounds.min) span = Math.min(room, Math.max(span, bounds.min));
    var start = where.start;
    if (start < bounds.from) start = bounds.from;
    if (start + span - 1 > bounds.to) start = bounds.to - span + 1;
    return retarget(text, start, start + span - 1);
  }

  // ------------------------------------------------------------------ flags
  //
  // A control is a flag with a value, so setting one is rewriting one word of
  // the command and leaving every other word alone. The command stays the
  // thing that decides, and a reader watching it can see what a control did.

  /// The value a flag was given on the track `after` names, or null.
  function flagOf(text, flag, after) {
    var argv = words(text);
    var span = segment(argv, after) || [0, argv.length];
    var at = whereIs(argv, flag, span[0], span[1]);
    if (at < 0) return null;
    if (holdsValue(argv[at])) return argv[at].slice(flag.length + 1);
    return at + 1 < argv.length ? argv[at + 1] : "";
  }

  /// Whether the track `after` names carries this flag.
  function hasFlag(text, flag, after) {
    var argv = words(text);
    var span = segment(argv, after) || [0, argv.length];
    return whereIs(argv, flag, span[0], span[1]) >= 0;
  }

  /// Sets, replaces or removes a flag and its value.
  ///
  /// `value` of `null` takes the flag out, `true` puts it in on its own, and a
  /// string puts it in with that after it. A flag that describes a track is
  /// written next to the one it describes rather than at the end, since where
  /// a word sits is what binds it in this grammar.
  function setFlag(text, flag, value, after) {
    var argv = words(text);
    var alone = ALONE.indexOf(flag) >= 0;

    // Taken out of the track it belongs to rather than out of the command.
    // Removing the first one in the command deleted a coverage track's
    // `--style area` on the way to setting a variants track's `--style tick`,
    // and left both controls reading the same word back.
    var span = segment(argv, after) || [0, argv.length];
    var at = whereIs(argv, flag, span[0], span[1]);
    if (at >= 0) argv.splice(at, alone || holdsValue(argv[at]) ? 1 : 2);
    if (value === null || value === false) return join(argv);

    var piece = alone || value === true ? [flag] : [flag, String(value)];

    // A modifier describes the track before it, so where it goes is not a
    // detail: appended to the end, `--aggregate` landed on whichever track
    // happened to be last and the program refused it, correctly, as meaning
    // nothing to a variants track.
    var anchor = after ? whereIs(argv, after) : -1;
    if (anchor < 0) return join(argv.concat(piece));

    var into = anchor + (ALONE.indexOf(after) >= 0 || holdsValue(argv[anchor]) ? 1 : 2);
    argv.splice.apply(argv, [into, 0].concat(piece));
    return join(argv);
  }

  /// Puts a command back together, quoting what a shell would read as
  /// something else: a space, and a `#`, a `*` or a `$` among others. The
  /// command is copied from here into a terminal, where `--color #8b0000`
  /// with its quotes gone is a flag and a comment.
  function join(argv) {
    return argv.map(quoted).join(" ");
  }

  function quoted(word) {
    if (word !== "" && !/[\s'"\\#$&;|<>()*?!`~[\]{}]/.test(word)) return word;
    if (word.indexOf("'") < 0) return "'" + word + "'";
    if (!/["$`\\]/.test(word)) return '"' + word + '"';
    // Both kinds of quote in one word: each `'` is written between two
    // stretches quoted the other way, which `words` reads back as one word.
    return word.split("'").map(function (part) { return part && "'" + part + "'"; }).join('"\'"');
  }

  // ------------------------------------------------------------ the place
  //
  // A command's words that are no flag and no flag's value: its places, and
  // the files it names on their own. Only the page knows which words are
  // files, so it says.

  function loose(text) {
    var argv = pieces(text);
    var out = [];
    for (var i = 0; i < argv.length; i++) {
      var word = argv[i].word;
      if (word.charAt(0) === "-" && word !== "-") {
        if (ALONE.indexOf(word) < 0 && !holdsValue(word)) i++;
        continue;
      }
      out.push(argv[i]);
    }
    return out;
  }

  // The places a command names, as it writes them.
  function places(text, names) {
    return loose(text)
      .map(function (piece) { return piece.word; })
      .filter(function (word) { return names.indexOf(word) < 0; });
  }

  // Writes a place in place of the first one a command names, before every
  // other word where it names none, and takes it out where the place is "".
  function setPlace(text, place, names) {
    var first = loose(text).filter(function (piece) {
      return names.indexOf(piece.word) < 0;
    })[0];
    var word = place ? quoted(place) : "";
    if (!first) return word ? word + (text ? " " + text : "") : text;
    var rest = text.slice(first.to);
    return text.slice(0, first.from) + word + (word ? rest : rest.replace(/^\s+/, ""));
  }

  // The words that make one file's track: the flag that opens it, or none
  // where the file is named on its own, the file, and the options after it.
  // `[from, to, flag]`, or null for a file the command does not draw.
  function trackOf(argv, name) {
    for (var i = 0; i < argv.length; i++) {
      var word = argv[i];
      var flag = flagIn(word);
      if (flag === null) {
        if (word === name) return [i, endOf(argv, i + 1), ""];
        continue;
      }
      var value = holdsValue(word) ? word.slice(flag.length + 1) : argv[i + 1];
      var opens = TRACKS.indexOf(flag) >= 0;
      if (opens && value === name) return [i, endOf(argv, i + (holdsValue(word) ? 1 : 2)), flag];
      if (ALONE.indexOf(flag) < 0 && !holdsValue(word)) i++;
    }
    return null;
  }

  // Where the options of a track end: at the next track, or the next word
  // that is no flag, which is a file named on its own.
  function endOf(argv, from) {
    var i = from;
    while (i < argv.length) {
      var flag = flagIn(argv[i]);
      if (flag === null || TRACKS.indexOf(flag) >= 0) return i;
      i += ALONE.indexOf(flag) >= 0 || holdsValue(argv[i]) ? 1 : 2;
    }
    return argv.length;
  }

  // The flag a file is drawn by: "" where it is named on its own, and null
  // where the command does not draw it.
  function drawnBy(text, name) {
    var found = trackOf(words(text), name);
    return found ? found[2] : null;
  }

  // Draws a file by another track, or not at all where `flag` is null. The
  // options written for the old track go with it, since they were its own;
  // a figure option among them is kept.
  function setDrawnBy(text, name, flag) {
    var argv = words(text);
    var found = trackOf(argv, name);
    var piece = flag === null ? [] : flag ? [flag, name] : [name];
    if (!found) return join(argv.concat(piece));
    var kept = [];
    for (var i = found[0]; i < found[1]; i++) {
      var word = flagIn(argv[i]);
      if (word === null || TRACKS.indexOf(word) >= 0) continue;
      var many = ALONE.indexOf(word) >= 0 || holdsValue(argv[i]) ? 1 : 2;
      if (FIGURE.indexOf(word) >= 0) kept = kept.concat(argv.slice(i, i + many));
      i += many - 1;
    }
    argv.splice.apply(argv, [found[0], found[1] - found[0]].concat(piece, kept));
    return join(argv);
  }

  // Material writes the palette onto `body`, and a figure drawn light on a dark
  // page is not a figure with a light theme, it is a hole in the page.
  function dark() {
    if (typeof document === "undefined" || !document.body) return false;
    return document.body.getAttribute("data-md-color-scheme") === "slate";
  }

  // ----------------------------------------------------------------- buffers

  function pack(argv, list) {
    var parts = [];
    var total = 0;
    function u32(n) {
      var b = new Uint8Array(4);
      new DataView(b.buffer).setUint32(0, n, true);
      parts.push(b);
      total += 4;
    }
    // A file's body is text a page holds, or the bytes it fetched, which may
    // be a BAM as much as a FASTA and go across as they are.
    function str(s) {
      var bytes = s instanceof Uint8Array ? s : encoder.encode(s);
      u32(bytes.length);
      parts.push(bytes);
      total += bytes.length;
    }
    u32(argv.length);
    argv.forEach(str);
    u32(list.length);
    list.forEach(function (file) { str(file.name); str(file.body); });

    var out = new Uint8Array(total);
    var at = 0;
    parts.forEach(function (part) { out.set(part, at); at += part.length; });
    return out;
  }

  // Runs one command line over a list of `{name, body}` files.
  //
  // Answers `{ok, body, ms}`: a figure, or the sentence the command would print
  // at a shell. A refusal is an ordinary outcome and not an exception.
  function run(command, list, room) {
    if (!wasm) return { ok: false, body: "the program has not arrived", ms: 0 };
    var argv = words(command);
    // Two things a page knows and the command does not: how wide the figure has
    // room to be, and which way the page is running. Both are supplied only
    // where the command did not say, so writing either one overrules the page
    // rather than fighting it.
    // A floor of 320 was above every phone, so the one reader who most needed
    // the figure drawn to fit got the 900 pixel default squashed by CSS to
    // about a third of it instead. Nothing here has to guard the low end:
    // `Figure::width` raises a width that would leave no plotting area to the
    // smallest one that does, so the only value worth refusing is a pane that
    // has not been laid out yet.
    if (whereIs(argv, "--width") < 0 && room > 0) {
      argv = argv.concat(["--width", String(Math.round(room))]);
    }
    if (whereIs(argv, "--theme") < 0 && dark()) {
      argv = argv.concat(["--theme", "dark"]);
    }

    var input = pack(argv, list);
    var started = performance.now();
    var inPtr = wasm.alloc(input.length);
    new Uint8Array(wasm.memory.buffer, inPtr, input.length).set(input);

    // A trap is not an error the program returned, it is the program stopping,
    // and it escaped to nobody: both callers had already written the new
    // command down before drawing, so the page went on showing the previous
    // figure, the previous region and the previous timing underneath a region
    // it had never drawn. Caught here, it becomes an ordinary refusal, which
    // both callers already know how to show.
    var outPtr;
    try {
      outPtr = wasm.render(inPtr, input.length);
    } catch (error) {
      wasm.dealloc(inPtr, input.length);
      return {
        ok: false,
        body: "the program stopped on this command (" + error.message + ")",
        ms: performance.now() - started,
      };
    }
    wasm.dealloc(inPtr, input.length);

    // `memory.buffer` is detached and replaced whenever wasm grows its heap,
    // so it is read again here rather than reused from above.
    var view = new DataView(wasm.memory.buffer);
    var ok = view.getUint8(outPtr) === 1;
    var len = view.getUint32(outPtr + 1, true);
    var body = decoder.decode(new Uint8Array(wasm.memory.buffer, outPtr + 5, len));
    wasm.dealloc(outPtr, 5 + len);
    return { ok: ok, body: body, ms: performance.now() - started };
  }

  // What a terminal would have printed beside the figure the last call drew, a
  // line at a time: that a BAM is drawn as its depth, that the bases are too
  // narrow for their letters and how wide a figure letters them.
  function notes() {
    if (!wasm || !wasm.notes) return [];
    var answer = call("notes", new Uint8Array(0));
    var said = decoder.decode(answer.bytes);
    return said ? said.split("\n") : [];
  }

  // Looks over the files a reader opened. Answers `{ok, files, sequences,
  // genes, command}`: each file's `role` (named where its name says its track,
  // track where it needs its flag, sheet, index or unknown), the `flag` that
  // draws it and the `others` that could, each sequence's name and
  // length, the genes the annotation names, and the words of a command line
  // that draws the files together, none where nothing in them can be drawn.
  function opened(list) {
    if (!wasm) return { ok: false, body: "the program has not arrived" };
    var answer = call("opened", pack([], list));
    var told = decoder.decode(answer.bytes);
    if (!answer.ok) return { ok: false, body: told };
    var out = { ok: true, files: [], sequences: [], genes: [], command: [] };
    told.split("\n").forEach(function (line) {
      var words = line.split("\t");
      if (words[0] === "file") {
        out.files.push({ name: words[1], role: words[2], flag: words[3], others: words.slice(4) });
      } else if (words[0] === "sequence") {
        out.sequences.push({ name: words[1], length: Number(words[2]) });
      } else if (words[0] === "gene") {
        out.genes.push(words[1]);
      } else if (words[0] === "word") {
        out.command.push(words[1]);
      }
    });
    return out;
  }

  var printer = null;

  // The PDF of a figure this page drew, as the command line writes one with
  // `-o figure.pdf`: a promise of its bytes.
  function pdf(svg) {
    if (!printer) {
      printer = module(PDF);
      // One that did not arrive is asked for again next time.
      printer.catch(function () { printer = null; });
    }
    return printer.then(function (exports) {
      var answer = callIn(exports, "pdf", encoder.encode(svg));
      if (!answer.ok) throw new Error(decoder.decode(answer.bytes));
      return answer.bytes;
    });
  }

  // Calls `then` whenever the reader changes the site's light or dark setting,
  // which Material does by rewriting an attribute rather than by reloading.
  function onScheme(then) {
    if (typeof document === "undefined" || !document.body) return;
    new MutationObserver(then).observe(document.body, {
      attributes: true,
      attributeFilter: ["data-md-color-scheme"],
    });
  }

  // How many tips a figure accounts for, read back out of the SVG it wrote.
  //
  // Here rather than in the pages that want it, for the reason the protocol is
  // here: it is a fact about what the program prints, and a second copy of one
  // of those is a thing that drifts. A row is either a tip, or a folded clade
  // saying how many it stands for.
  function tipsAccountedFor(svg) {
    var total = 0;
    var pieces = svg.split("<text");
    for (var i = 1; i < pieces.length; i++) {
      var at = pieces[i].indexOf(">");
      if (at < 0) continue;
      var body = pieces[i].slice(at + 1).split("<")[0].trim();
      var more = / \+([\d,]+) more$/.exec(body);
      if (more) {
        total += Number(more[1].replace(/,/g, "")) + 1;
        continue;
      }
      var held = / \(([\d,]+) tips?\)$/.exec(body);
      if (held) {
        total += Number(held[1].replace(/,/g, ""));
        continue;
      }
      if (body && !/^[\d.,]+$/.test(body)) total += 1;
    }
    return total;
  }

  // The coordinates a phylogeny is drawn at, rather than a drawing of it.
  //
  // A million tip tree has no SVG a browser will move under a hand, so a viewer
  // of that size asks for the numbers and keeps a camera of its own. They are
  // the numbers the figures are drawn from, so it is one layout seen two ways
  // and not two layouts.
  //
  // The shape of the buffer is written down in playground/src/lib.rs, beside
  // the code that fills it.
  function positions(name, body, cladogram, rootless, sheet) {
    if (!wasm) return { ok: false, body: "the program has not arrived" };
    var parts = [];
    var total = 0;
    function u32(n) {
      var b = new Uint8Array(4);
      new DataView(b.buffer).setUint32(0, n, true);
      parts.push(b);
      total += 4;
    }
    function str(text) {
      var bytes = encoder.encode(text);
      u32(bytes.length);
      parts.push(bytes);
      total += bytes.length;
    }
    str(name);
    str(body);
    u32(cladogram ? 1 : 0);
    u32(rootless ? 1 : 0);
    str(sheet && sheet.name ? sheet.name : "");
    str(sheet && sheet.body ? sheet.body : "");
    var input = new Uint8Array(total);
    var at = 0;
    parts.forEach(function (part) {
      input.set(part, at);
      at += part.length;
    });

    var into = wasm.alloc(input.length);
    new Uint8Array(wasm.memory.buffer, into, input.length).set(input);
    var out = wasm.layout(into, input.length);
    wasm.dealloc(into, input.length);

    var head = new Uint8Array(wasm.memory.buffer, out, 5);
    var ok = head[0] === 1;
    var view = new DataView(wasm.memory.buffer, out);
    if (!ok) {
      var len = view.getUint32(1, true);
      var message = decoder.decode(new Uint8Array(wasm.memory.buffer, out + 5, len));
      wasm.dealloc(out, 5 + len);
      return { ok: false, body: message };
    }

    var count = view.getUint32(1, true);
    var base = out + 5;
    // Copied out of the program's memory rather than pointed at it: the next
    // call may grow that memory, and a view onto a buffer that has moved reads
    // as an empty array with no error anywhere.
    function floats(offset) {
      return new Float32Array(wasm.memory.buffer.slice(base + offset, base + offset + count * 4));
    }
    function words(offset) {
      return new Uint32Array(wasm.memory.buffer.slice(base + offset, base + offset + count * 4));
    }
    var x = floats(0);
    var y = floats(count * 4);
    var parent = words(count * 8);
    var start = words(count * 12);
    var length = words(count * 16);
    var blobAt = base + count * 20;
    var blob = view.getUint32(blobAt - out, true);
    var names = new Uint8Array(wasm.memory.buffer.slice(blobAt + 4, blobAt + 4 + blob));
    // The order to read the terminals in, which only the rootless layout sends:
    // it has no rows for the page to sort by, so if this does not come over the
    // wire the page has no way to work it out.
    var tipsAt = blobAt + 4 + blob;
    var tips = view.getUint32(tipsAt - out, true);
    var order = tips
      ? new Uint32Array(wasm.memory.buffer.slice(tipsAt + 4, tipsAt + 4 + tips * 4))
      : new Uint32Array(0);

    // The trait columns, resolved by the crate. One block per column: the key,
    // the label, the levels with a colour for each scheme, and one level per
    // node. The shape is written down in playground/src/lib.rs beside the code
    // that fills it.
    var walk = tipsAt + 4 + tips * 4;
    function word() {
      var len = view.getUint32(walk - out, true);
      walk += 4;
      var text = decoder.decode(new Uint8Array(wasm.memory.buffer, walk, len));
      walk += len;
      return text;
    }
    var columns = view.getUint32(walk - out, true);
    walk += 4;
    var strips = [];
    for (var column = 0; column < columns; column++) {
      var key = word();
      var label = word();
      var many = view.getUint32(walk - out, true);
      walk += 4;
      var levels = [];
      for (var level = 0; level < many; level++) {
        levels.push({ value: word(), light: word(), dark: word(), symbol: word() });
      }
      var of = new Uint32Array(wasm.memory.buffer.slice(walk, walk + count * 4));
      walk += count * 4;
      strips.push({ key: key, label: label, levels: levels, of: of });
    }
    wasm.dealloc(out, walk - out);
    return {
      ok: true,
      count: count,
      x: x,
      y: y,
      parent: parent,
      start: start,
      length: length,
      names: names,
      order: order,
      rootless: !!rootless,
      strips: strips,
    };
  }

  // ----------------------------------------------------------- the figures

  // One call into the program over the framing every export shares: a buffer
  // in, and a buffer out that starts with whether it worked and how long the
  // rest is. Answers `{ok, bytes, ms}`, the bytes copied out of the program's
  // memory before it is freed.
  function call(exported, input) {
    return callIn(wasm, exported, input);
  }

  function callIn(module, exported, input) {
    var started = performance.now();
    var into = module.alloc(Math.max(input.length, 1));
    new Uint8Array(module.memory.buffer, into, input.length).set(input);
    var out;
    try {
      out = module[exported](into, input.length);
    } catch (error) {
      module.dealloc(into, Math.max(input.length, 1));
      return {
        ok: false,
        bytes: encoder.encode("the program stopped (" + error.message + ")"),
        ms: performance.now() - started,
      };
    }
    module.dealloc(into, Math.max(input.length, 1));
    var view = new DataView(module.memory.buffer);
    var ok = view.getUint8(out) === 1;
    var len = view.getUint32(out + 1, true);
    var bytes = new Uint8Array(module.memory.buffer.slice(out + 5, out + 5 + len));
    module.dealloc(out, 5 + len);
    return { ok: ok, bytes: bytes, ms: performance.now() - started };
  }

  function packed(write) {
    var parts = [];
    var total = 0;
    var into = {
      u32: function (n) {
        var b = new Uint8Array(4);
        new DataView(b.buffer).setUint32(0, n, true);
        parts.push(b);
        total += 4;
      },
      str: function (text) {
        var bytes = encoder.encode(text);
        into.u32(bytes.length);
        parts.push(bytes);
        total += bytes.length;
      },
    };
    write(into);
    var out = new Uint8Array(total);
    var at = 0;
    parts.forEach(function (part) {
      out.set(part, at);
      at += part.length;
    });
    return out;
  }

  // Draws one of the committed figures, named by its file under assets/
  // without the `.svg`, the way `opts` asks: `theme` light or dark, `width` in
  // pixels or 0 for its own, `region` or "" for its own, and an id `prefix`.
  // Answers `{ok, body, ms}` as `run` does.
  function figure(name, opts) {
    if (!wasm) return { ok: false, body: "the program has not arrived", ms: 0 };
    opts = opts || {};
    var input = packed(function (into) {
      into.str(name);
      into.str(opts.theme || (dark() ? "dark" : "light"));
      into.str(opts.background || "");
      into.u32(Math.max(0, Math.round(opts.width || 0)));
      into.str(opts.region || "");
      into.str(opts.prefix || "");
    });
    var answer = call("figure", input);
    return { ok: answer.ok, body: decoder.decode(answer.bytes), ms: answer.ms };
  }

  // Whether a committed figure is drawn over genomic coordinates, and which.
  // Answers `{ok, moves, region}`, or `{ok: false, body}` naming what is wrong.
  function figureRegion(name) {
    if (!wasm) return { ok: false, body: "the program has not arrived" };
    var answer = call("figure_region", packed(function (into) { into.str(name); }));
    if (!answer.ok) return { ok: false, body: decoder.decode(answer.bytes) };
    var view = new DataView(answer.bytes.buffer);
    var moves = answer.bytes[0] === 1;
    var len = view.getUint32(1, true);
    var region = decoder.decode(answer.bytes.subarray(5, 5 + len));
    return { ok: true, moves: moves, region: region };
  }

  // One buffer after another.
  function joined(first, second) {
    var out = new Uint8Array(first.length + second.length);
    out.set(first, 0);
    out.set(second, first.length);
    return out;
  }

  // Draws a command line over files a page fetched, the way `opts` asks, as
  // `figure` draws a committed figure: `argv` is the command's words without
  // `karyon`, and `list` the `{name, body}` files, a body text or bytes.
  // Answers `{ok, body, ms}` as `run` does.
  function command(argv, list, opts) {
    if (!wasm) return { ok: false, body: "the program has not arrived", ms: 0 };
    opts = opts || {};
    var input = joined(pack(argv, list), packed(function (into) {
      into.str(opts.theme || (dark() ? "dark" : "light"));
      into.str(opts.background || "");
      into.u32(Math.max(0, Math.round(opts.width || 0)));
      into.str(opts.region || "");
      into.str(opts.prefix || "");
    }));
    var answer = call("command", input);
    return { ok: answer.ok, body: decoder.decode(answer.bytes), ms: answer.ms };
  }

  // Whether a command line's figure runs along a genome, and over what,
  // answered as `figureRegion` answers for a committed figure.
  function commandRegion(argv, list) {
    if (!wasm) return { ok: false, body: "the program has not arrived" };
    var answer = call("command_region", pack(argv, list));
    if (!answer.ok) return { ok: false, body: decoder.decode(answer.bytes) };
    var view = new DataView(answer.bytes.buffer);
    var moves = answer.bytes[0] === 1;
    var len = view.getUint32(1, true);
    var region = decoder.decode(answer.bytes.subarray(5, 5 + len));
    return { ok: true, moves: moves, region: region };
  }

  // The files a command line reads, each once, as the program's own parser
  // names them: `{ok, files}`, or `{ok: false, body}` saying why the command
  // is not one.
  function commandFiles(argv) {
    if (!wasm) return { ok: false, body: "the program has not arrived" };
    // The command line as `run` packs it; the empty file list after it is
    // not read.
    var answer = call("command_files", pack(argv, []));
    if (!answer.ok) return { ok: false, body: decoder.decode(answer.bytes) };
    var view = new DataView(answer.bytes.buffer);
    var count = view.getUint32(0, true);
    var at = 4;
    var files = [];
    for (var i = 0; i < count; i++) {
      var len = view.getUint32(at, true);
      files.push(decoder.decode(answer.bytes.subarray(at + 4, at + 4 + len)));
      at += 4 + len;
    }
    return { ok: true, files: files };
  }

  // Where an example file a page's command names is published.
  function data(name) {
    return DATA + encodeURIComponent(name).replace(/%2F/g, "/");
  }

  // The playground, opened on a command over those example files.
  function playground(text) {
    return (here ? here.replace(/assets\/[^/]*$/, "") : "") + "playground/#draw=" + encodeURIComponent(text);
  }

  return {
    load: load,
    adopt: adopt,
    playground: playground,
    opened: opened,
    notes: notes,
    pdf: pdf,
    figure: figure,
    figureRegion: figureRegion,
    command: command,
    commandRegion: commandRegion,
    commandFiles: commandFiles,
    data: data,
    positions: positions,
    tipsAccountedFor: tipsAccountedFor,
    ready: ready,
    run: run,
    words: words,
    locus: locus,
    grouped: grouped,
    retarget: retarget,
    panned: panned,
    zoomed: zoomed,
    within: within,
    flagOf: flagOf,
    hasFlag: hasFlag,
    setFlag: setFlag,
    places: places,
    setPlace: setPlace,
    drawnBy: drawnBy,
    setDrawnBy: setDrawnBy,
    join: join,
    dark: dark,
    onScheme: onScheme,
    MIN_SPAN: MIN_SPAN,
    MAX_SPAN: MAX_SPAN,
  };
})();
