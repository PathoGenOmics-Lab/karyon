---
description: >-
  Open your own files and get a figure, or write a karyon command and watch
  what it draws, in your browser, with nothing to install and nothing uploaded.
hide:
  - navigation
  - toc
---

<link rel="stylesheet" href="../stylesheets/playground.css">

# Playground

Open your own files and get a figure, or write a karyon command and watch what
it draws, with nothing to install. This page runs the same program as the
command line, compiled to WebAssembly.
{ .k-lead }

<div id="karyon-playground" markdown="0">
  <noscript>
    <p><strong>This page needs JavaScript.</strong> Everything it does is done in
    your browser, so there is nothing for it to fall back to. The same commands
    run in a terminal: see <a href="../guide/cli/">Command line</a>.</p>
  </noscript>
</div>

<div class="pg-app" id="pg-app" hidden markdown="0">
  <div class="pg-bar">
    <div class="pg-group">
      <button class="pg-btn" id="pg-open" type="button" title="Read here in the page and sent nowhere">Open your files</button>
      <input type="file" id="pg-picked" multiple hidden>
      <button class="pg-btn" id="pg-examples" type="button" aria-haspopup="dialog" aria-expanded="false">Examples</button>
    </div>
    <div class="pg-group">
      <button class="pg-btn pg-primary" id="pg-draw" type="button">Draw</button>
      <label class="pg-toggle"><input type="checkbox" id="pg-live"> Interactive</label>
    </div>
    <div class="pg-spacer"></div>
    <div class="pg-group">
      <button class="pg-btn" id="pg-reset" type="button" title="Back to the command this began with">Reset</button>
      <button class="pg-btn" id="pg-layout" type="button" title="Side by side or stacked">Layout</button>
      <button class="pg-btn" id="pg-full" type="button" title="Fill the screen">Full screen</button>
    </div>
    <div class="pg-group" role="group" aria-label="Save the figure">
      <span class="pg-group-name" aria-hidden="true">Save</span>
      <button class="pg-btn" id="pg-svg" type="button" title="To edit in Inkscape or Illustrator" aria-label="Save as SVG">SVG</button>
      <button class="pg-btn" id="pg-pdf" type="button" title="For a paper, with its letters embedded" aria-label="Save as PDF">PDF</button>
      <button class="pg-btn" id="pg-png" type="button" title="For a slide, at three times the size on screen" aria-label="Save as PNG">PNG</button>
    </div>
  </div>

  <div class="pg-panes" id="pg-panes">
    <section class="pg-editor" aria-label="Input">
      <div class="pg-row">
        <label class="pg-legend" for="pg-command">Command</label>
        <button class="pg-link" id="pg-copy" type="button" title="With karyon in front, for a terminal">Copy for a terminal</button>
      </div>
      <textarea id="pg-command" class="pg-code pg-command" rows="4" spellcheck="false" aria-label="Command"></textarea>

      <div class="pg-tabs" id="pg-tabs" role="tablist" aria-label="Files"></div>
      <textarea id="pg-file" class="pg-code pg-body" spellcheck="false" aria-label="File contents"></textarea>
    </section>

    <div class="pg-split" id="pg-split" role="separator" aria-orientation="vertical" aria-valuenow="38" aria-valuemin="20" aria-valuemax="75" tabindex="0" aria-label="Resize the panes"></div>

    <section class="pg-view" aria-label="Figure">
      <div class="pg-plot" id="pg-plot" aria-live="polite"></div>
      <div class="pg-said" id="pg-said" role="status" aria-live="polite" hidden></div>
      <div class="pg-controls" id="pg-controls"></div>
      <div class="pg-foot"><span class="pg-status" id="pg-status" role="status" aria-live="polite">loading the program…</span><output class="pg-region" id="pg-region"></output></div>
    </section>
  </div>
</div>

<dialog class="pg-picker" id="pg-picker" aria-labelledby="pg-picker-title">
  <aside class="pg-panel">
    <div class="pg-panel-head">
      <div>
        <h2 id="pg-picker-title">Examples</h2>
        <p>Thirty-four examples that between them use every track flag the command line has. Every preview is drawn live, in this page.</p>
      </div>
      <button class="pg-chip" id="pg-picker-close" type="button">Close</button>
    </div>
    <input class="pg-search" id="pg-search" type="search" placeholder="Search examples" autocomplete="off" aria-label="Search examples">
    <div class="pg-panel-body" id="pg-picker-body"></div>
  </aside>
</dialog>

<div class="pg-notes" markdown>

## Draw your own files { #your-own-files }

1. **Open them.** Press *Open your files*, or drop them anywhere on the tool:
   a BAM with its `.bai`, a VCF, a GFF3, a bigWig, a tree, a table, gzipped or
   not, several at once.
2. **Read the command.** It is written for you from what the files hold, one
   track a file, and the figure is drawn from it. Reads over a long sequence
   open on one gene; everything else opens whole.
3. **Go somewhere.** Type a gene, a sequence or a region into *Place* under the
   figure. The names your files hold come up as you type.
4. **Choose how each file is drawn.** The menu beside each file's name lists the
   tracks that read it, so a BAM can be its depth or its reads. A table whose
   header says nothing waits there for you to say what it is.
5. **Take it with you.** *Save* writes the figure as SVG, PDF or PNG, and *Copy
   for a terminal* copies the command, which draws the same figure from the
   same files where karyon is installed.

!!! note "Nothing leaves your browser"
    The program runs inside this page. The files you open are read here and
    sent nowhere, and closing the page forgets them.

The page holds files in memory, up to 300 MB of them. Cut a larger BAM down to
the stretch you want first, or draw it with karyon [on your own
computer](getting-started/installation.md), which reads a file of any size
through its index:

```bash
samtools view -b reads.bam chr1:1-2000000 -o cut.bam
samtools index cut.bam
```

## Learn from an example

*Examples* opens thirty-four figures that between them use every track flag the
command line has. Each brings its command, its files and a few controls.

- **Edit the command or the files**, and the figure redraws a moment after you
  stop typing. *Draw* or ++ctrl+enter++ draws it at once. The command box takes
  everything you would type after `karyon` in a terminal, and each tab under it
  is one file: `+` adds one, a double click or ++f2++ renames it, and ++delete++
  or its cross removes it.
- **Tick *Interactive*** to drag the figure along the sequence, or give it focus
  and scroll, press the arrow keys, or press ++plus++ and ++minus++. The region
  in the command follows you, and *Reset* puts the command back.
- **Use the controls under the figure.** Most rewrite the command, so it always
  says what you see; the others write the example's files again.

A few things differ from a terminal:

- **The page picks the width and the theme.** The figure is as wide as its pane
  and follows the site's light or dark setting, and it is saved that way. Put
  `--width` or `--theme light` in the command to choose them yourself.
- **A file name in the command names a tab**, not a file on your disk, and `-`
  has nothing to read.
- **There is no help text.** The [Command line](guide/cli.md) guide is the help
  text written out.

</div>

<script src="../assets/karyon-wasm.js" defer></script>
<script src="../assets/playground.js" defer></script>
