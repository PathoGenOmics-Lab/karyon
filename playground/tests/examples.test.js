// Every example of the playground, with every setting its controls offer, run
// through the program as the page runs them. Plain node over the wasm a page
// loads, which has to be built first:
//
//   cargo build --release --target wasm32-unknown-unknown \
//     --manifest-path playground/Cargo.toml --lib --examples
//   node playground/tests/examples.test.js
//
// A control that can be put somewhere the program refuses is a control that
// looks broken: a scan's threshold was offered as 5 on a column of p-values,
// and a window could be slid past the end of a genetic map, for as long as
// nothing pressed them.

const fs = require("fs");
const path = require("path");

const root = path.join(__dirname, "..", "..");
globalThis.self = globalThis;
require(path.join(root, "docs", "assets", "karyon-wasm.js"));
require(path.join(root, "docs", "assets", "playground.js"));
const K = self.karyon;
const { examples, opensAs } = self.karyonExamples;

const built = process.argv[2] ||
  path.join(root, "playground/target/wasm32-unknown-unknown/release/karyon_playground.wasm");

const failed = [];
let drawn = 0;

function tries(what, command, files) {
  const answer = K.run(command, files, 700);
  drawn++;
  if (!answer.ok) failed.push(what + "\n    " + command.replace(/\s*\\\n\s*/g, " ") + "\n    " + answer.body);
}

// The windows a reader can slide and stretch to: from one end to the other at
// the narrowest, which is where the gaps in a file are, at a tenth, and whole.
function windows(edge) {
  const room = edge.to - edge.from + 1;
  const spans = [Math.max(K.MIN_SPAN, edge.min || 0), Math.round(room / 10), room]
    .map((span) => Math.min(room, Math.max(span, edge.min || 0, 1)));
  const out = [];
  for (const span of new Set(spans)) {
    const steps = span === room ? 0 : 40;
    for (let step = 0; step <= steps; step++) {
      const from = edge.from + Math.round((room - span) * (steps ? step / steps : 0));
      out.push([from, from + span - 1]);
    }
  }
  return out;
}

WebAssembly.instantiate(fs.readFileSync(built), {}).then(({ instance }) => {
  K.adopt(instance.exports);
  for (const example of examples) {
    const files = (params) => (example.make ? example.make(params) : example.files);
    const opens = opensAs(example);
    tries(example.name, example.command, files(opens));
    for (const spec of example.controls || []) {
      const says = (value) => example.name + ": " + (spec.flag || spec.param || spec.kind) + " " + value;
      if (spec.kind === "data") {
        for (const value of spec.options) {
          tries(says(value), example.command, files({ ...opens, [spec.param]: value }));
        }
      } else if (spec.kind === "choice") {
        for (const value of spec.needed ? spec.options : [null, ...spec.options]) {
          tries(says(value), K.setFlag(example.command, spec.flag, value, spec.after), files(opens));
        }
      } else if (spec.kind === "toggle") {
        for (const value of [null, true]) {
          tries(says(value), K.setFlag(example.command, spec.flag, value, spec.after), files(opens));
        }
      } else if (spec.kind === "region") {
        // Over the data as it opens and as each control of it makes it: fewer
        // variants or cells leave wider gaps for a window to fall in.
        const made = [["", files(opens)]];
        for (const { kind, param, options } of example.controls) {
          if (kind !== "data") continue;
          for (const value of options) {
            made.push([", " + param + " " + value, files({ ...opens, [param]: value })]);
          }
        }
        for (const [from, to] of windows(example.bounds)) {
          const text = K.within(K.retarget(example.command, from, to), example.bounds);
          for (const [how, data] of made) tries(says(from + "-" + to + how), text, data);
          // And at every answer of a control that always has one, as the
          // database whose domains are drawn.
          for (const { needed, flag, after, options } of example.controls) {
            for (const value of needed ? options : []) {
              const asked = K.setFlag(text, flag, value, after);
              tries(says(from + "-" + to + ", " + flag + " " + value), asked, files(opens));
            }
          }
        }
      }
    }
  }
  if (failed.length) {
    console.error(failed.length + " of " + drawn + " settings are refused:\n\n  " + failed.join("\n\n  "));
    process.exit(1);
  }
  console.log("playground examples: " + examples.length + " examples, " + drawn + " settings, all drawn");
});
