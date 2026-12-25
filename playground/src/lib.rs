//! The bridge the documentation site's playground runs the command line over.
//!
//! `karyon::cli::stack::build` takes a closure that answers with a source's
//! text rather than opening a path, which is what makes this possible at all: a
//! browser has no disk, and the same grammar a shell drives from one is driven
//! here from whatever the page is holding. Nothing in the library changes to
//! run here, and nothing here is in the library.
//!
//! # Why this is a crate of its own
//!
//! Two reasons, and they are the same reason twice. `karyon` has no
//! dependencies and forbids `unsafe`; passing a string between JavaScript and
//! wasm means raw pointers, and doing it with `wasm-bindgen` means a build
//! toolchain and a dependency tree. Both belong outside a library that has
//! neither, so the pointers are here, they are counted on one hand, and the
//! protocol they speak is written down below.
//!
//! # The protocol
//!
//! One buffer in, one buffer out, both length prefixed, every number a
//! little-endian `u32`, every string UTF-8. The caller allocates with
//! [`alloc`], writes into the memory wasm exports, calls [`render`], reads the
//! answer, and frees both with [`dealloc`].
//!
//! ```text
//! in   [u32 argc]  argc x ([u32 len][bytes])        the command line, one word each
//!      [u32 filec] filec x ([u32 len][name] [u32 len][body])   any bytes
//!
//! out  [u8 ok]     1 for a figure, 0 for a message
//!      [u32 len][bytes]                              the SVG, or what went wrong
//! ```
//!
//! A framing rather than a text format because there is no parser here to
//! disagree with: a file may hold any byte, a path may hold a space, and a
//! command line word may hold both.
//!
//! # The committed figures
//!
//! The figures the site shows are files the examples write, and the functions
//! that build them are in `examples/figures/`, one file per example. Those
//! files are compiled in here as they stand, which is what lets a page draw a
//! committed figure itself instead of showing the file: in the page's own light
//! or dark, laid out at the width of the column it sits in, over whatever
//! window the reader has moved to. It is the code that wrote the file, so a
//! page that asks for nothing but the figure gets the file back byte for byte,
//! and a test below holds it to that.
//!
//! [`figure`] draws one. The buffer in names it by its file under `assets/`
//! without the `.svg`, and says what the page wants different; the buffer out
//! is the one [`render`] answers with.
//!
//! ```text
//! in   [u32 len][name]         the figure, as in example-genomewide
//!      [u32 len][theme]        light or dark
//!      [u32 len][background]   a colour for the page under it, or empty for the theme's
//!      [u32 width]             in pixels, or 0 for the figure's own
//!      [u32 len][region]       a locus as samtools writes one, or empty for its own
//!      [u32 len][prefix]       what every id in it starts with, or empty
//!
//! out  [u8 ok][u32 len][bytes] the SVG, or what went wrong
//! ```
//!
//! Two figures inlined into one page share one id space, so each is given a
//! prefix of its own, and a figure given one knows it is going inside another
//! document and leaves out the `<title>` and `<desc>` that would name it there.
//!
//! Only a stack of tracks has a width to change, and only one whose tracks lay
//! their marks along a region has a window to move. A sheet, a circle, a map
//! or a tree keeps its own and says nothing, so a page can ask every figure the
//! same question. The one figure that exists to show one theme, the dark
//! example, keeps it the same way, and its page colour with it, whatever the
//! page is running in; the site shows the light example in its place, drawn
//! in the page's own theme like everything else. Which figure
//! moves is what [`figures`] is for: it takes nothing, or an empty buffer, and
//! answers with every figure there is and the window each one is drawn over,
//! so a page knows which it can pan and zoom along the genome, and how far.
//!
//! ```text
//! out  [u8 ok][u32 len]        1, and the length of what follows
//!      [u32 count]
//!      count x ([u32 len][name] [u8 moves] [u32 len][region])
//! ```
//!
//! `moves` is 1 for a figure drawn over a region and 0 for one that is not,
//! whose region is then empty. Handed back to [`figure`] as it is, a region
//! draws the figure the file holds.
//!
//! Answering that for every figure is building every figure, about a fifth of
//! a second, and a page that shows three of them has no use for the other
//! forty. [`figure_region`] answers it for one: the buffer in is the name as
//! [`figure`] takes it, and the answer is that figure's entry of the list.
//!
//! ```text
//! in   [u32 len][name]
//! out  [u8 ok][u32 len]        1, and the length of what follows
//!      [u8 moves] [u32 len][region]
//! ```
//!
//! # A command line drawn as a page's figure
//!
//! A page whose figure is a command it prints, over files it links to, draws
//! that figure with [`command`] the way [`figure`] draws a committed one: in
//! the page's light or dark, on its colour, at the width of its column, over
//! the window its reader has moved to, and with ids of its own. The files are
//! whatever the page fetched, a BAM and its index as much as a FASTA, read the
//! way a shell reads them from disk.
//!
//! ```text
//! in   [u32 argc]  argc x ([u32 len][word])      the command line
//!      [u32 filec] filec x ([u32 len][name] [u32 len][bytes])
//!      [u32 len][theme] [u32 len][background] [u32 width] [u32 len][region] [u32 len][prefix]
//!
//! out  [u8 ok][u32 len][bytes]                   the SVG, or what went wrong
//! ```
//!
//! The last five are [`figure`]'s, and read the same way; a width or a
//! background the command writes is kept. [`command_region`] takes the command line and the files,
//! and answers as [`figure_region`] does: whether the figure runs along a
//! genome, and over what, so a page knows whether to move it along one.
//!
//! Which files to fetch is the command line's to say, and [`command_files`]
//! asks it: the buffer in is the command line alone, and the answer names
//! each file it reads, once.
//!
//! ```text
//! in   [u32 argc]  argc x ([u32 len][word])
//! out  [u8 ok][u32 len]        1, and the length of what follows
//!      [u32 count] count x ([u32 len][name])
//! ```
//!
//! # A reader's own files
//!
//! A page a reader opens files in has the files and no command. [`opened`]
//! looks them over and answers with what each is, the sequences and the genes
//! they name, and a command line that draws them together. A file is `named`
//! where its name says its track, and a `track` where it needs its flag. The input is a
//! command line, which is not read and may be empty, and the files, as
//! [`render`] takes them. The answer is text, a line for each thing found, its
//! words separated by tabs:
//!
//! ```text
//! file      name  named|track|sheet|index|unknown  its flag  every other flag that reads it
//! sequence  name  length
//! gene      name
//! word      one word of the command, in order
//! ```
//!
//! What a shell prints beside a figure, on standard error, is [`notes`]'s: the
//! lines the last [`render`] or [`command`] had to say, one a line, and nothing
//! where it had none. The PDF of a figure is made by a module of its own,
//! `examples/karyon_pdf.rs`, which a page fetches when it is asked for one.

use std::cell::RefCell;

use karyon::cli::{args, opened, stack};
use karyon::{Region, Theme, Tree};

// The examples' own files, which the library's examples compile as well, and
// there they are held to the oldest compiler the library supports. This crate
// declares no such version, so without saying it here Clippy asks for
// functions newer than that, and a change the examples cannot make would fail
// the lint here and nowhere else. The number is `rust-version` in the root
// Cargo.toml.
#[clippy::msrv = "1.74"]
mod committed;
mod frame;

use frame::{answer, framed};

/// Runs one command line over the files the caller supplied.
///
/// Returns a buffer in the shape the module documentation gives, whose first
/// byte says whether the rest is a figure or the reason there is not one. The
/// caller reads the length back out of the buffer and frees it with
/// [`dealloc`].
///
/// # Safety
///
/// `ptr` and `len` must describe a buffer written in the input shape above.
#[no_mangle]
pub unsafe extern "C" fn render(ptr: *const u8, len: usize) -> *mut u8 {
    let input = std::slice::from_raw_parts(ptr, len);
    match run(input) {
        Ok(svg) => answer(true, &svg),
        Err(message) => answer(false, &message),
    }
}

/// The whole of what the playground does, with the pointers already gone.
fn run(mut input: &[u8]) -> Result<String, String> {
    let argv = strings(&mut input).ok_or("the command line is not in the shape this expects")?;
    let mut files = page_files(&mut input)?;
    let invocation = filled(&argv, &mut files)?;
    let drawn = stack::build_files(&invocation, &mut files, remembered);
    say(&files);
    drawn.map_err(|error| error.to_string())
}

thread_local! {
    /// What the last command drawn had to say beside its figure.
    static SAID: RefCell<Vec<String>> = const { RefCell::new(Vec::new()) };
}

/// Keeps what a command said beside its figure, for [`notes`] to hand over.
fn say(files: &Page) {
    SAID.with(|said| said.replace(files.0.notes.clone()));
}

/// Hands over what a shell would have printed beside the figure the last
/// [`render`] or [`command`] drew: a note a line, in the order they were said.
///
/// Nothing is read from the input, which may be empty.
#[no_mangle]
pub extern "C" fn notes(_ptr: *const u8, _len: usize) -> *mut u8 {
    SAID.with(|said| answer(true, &said.borrow().join("\n")))
}

/// Looks over the files a reader opened, and writes a command that draws them.
///
/// # Safety
///
/// `ptr` and `len` must describe a buffer holding a command line, which may be
/// empty, and the files, as [`render`] reads them.
#[no_mangle]
pub unsafe extern "C" fn opened(ptr: *const u8, len: usize) -> *mut u8 {
    let input = std::slice::from_raw_parts(ptr, len);
    match looked_over(input) {
        Ok(told) => answer(true, &told),
        Err(message) => answer(false, &message),
    }
}

/// The whole of what [`opened`] does, with the pointer already gone.
fn looked_over(mut input: &[u8]) -> Result<String, String> {
    strings(&mut input).ok_or("the command line is not in the shape this expects")?;
    // The files in the order they were opened, which is the order the command
    // stacks two of a kind in, and which the page's files do not keep.
    let mut names = Vec::new();
    let mut walk = input;
    let count = number(&mut walk).ok_or("the file list is not in the shape this expects")?;
    for _ in 0..count {
        names.push(text(&mut walk).ok_or("a file name is not in the shape this expects")?);
        let held = number(&mut walk).ok_or("a file body is not in the shape this expects")?;
        walk = walk
            .get(held..)
            .ok_or("a file body is not in the shape this expects")?;
    }
    let mut files = page_files(&mut input)?;
    Ok(opened::look_over(&mut files, &names, opened::WHOLE_IN_A_PAGE).told())
}

/// A command line as a figure to draw, with what it left out filled in from
/// the files the page holds, as a shell fills it in from the disk.
fn filled(argv: &[String], files: &mut Page) -> Result<Box<args::Invocation>, String> {
    drawable(opened::request(argv, files))
}

/// A command line, parsed as it stands, as a figure to draw.
#[cfg(test)]
fn invocation(argv: &[String]) -> Result<Box<args::Invocation>, String> {
    drawable(args::parse(argv))
}

/// The figure a request is, or what it is instead.
fn drawable(
    request: Result<args::Request, args::ArgError>,
) -> Result<Box<args::Invocation>, String> {
    match request.map_err(|error| error.to_string())? {
        args::Request::Draw(invocation) => Ok(invocation),
        // A page has nowhere to print to and no exit code, so the requests
        // that are not a figure are answered as text rather than performed.
        args::Request::Help | args::Request::HelpOn(_) => {
            Err("--help prints to a terminal".to_string())
        }
        args::Request::Completions(_) | args::Request::Manual => {
            Err("completion scripts and the manual page are for a shell".to_string())
        }
        // `karyon::VERSION` and not this crate's own, which is the shim's.
        args::Request::Version => Err(format!("karyon {}", karyon::VERSION)),
        // Request is #[non_exhaustive]: one added after this page was
        // written is not a figure, or it would have come as `Draw`.
        _ => Err("this page draws figures, and that is not one".to_string()),
    }
}

/// Reads the page's files off the front: how many, then each one's name and
/// its bytes, which may be any bytes at all.
fn page_files(input: &mut &[u8]) -> Result<Page, String> {
    let count = number(input).ok_or("the file list is not in the shape this expects")?;
    let mut files = stack::Held::new();
    for _ in 0..count {
        let name = text(input).ok_or("a file name is not in the shape this expects")?;
        let body = bytes(input).ok_or("a file body is not in the shape this expects")?;
        files.insert(name, body);
    }
    Ok(Page(files))
}

/// The files a page holds, read as a shell reads the same files from disk,
/// and saying what the page holds where a command names a file it does not.
struct Page(stack::Held);

impl stack::Files for Page {
    fn text(&mut self, source: &args::Source) -> std::io::Result<String> {
        match source {
            args::Source::Path(path) if !self.0.contains(&path.display().to_string()) => {
                let names: Vec<&str> = self.0.names().collect();
                let held = if names.is_empty() {
                    "no files".to_string()
                } else {
                    names.join(", ")
                };
                Err(std::io::Error::new(
                    std::io::ErrorKind::NotFound,
                    // The one error this front end phrases differently from
                    // a shell, because a page's files are a list a reader can
                    // see rather than a directory they have to go and look in.
                    format!("no such file here; this page holds {held}"),
                ))
            }
            // There is no pipe into a browser tab. Saying so is better than
            // answering with the empty string, which reads as an empty file.
            args::Source::Stdin => Err(std::io::Error::other("nothing is piped into a page")),
            // A file the page holds, and a kind of source added after this
            // was written, which Source is #[non_exhaustive] for, are the held
            // files' to answer.
            _ => self.0.text(source),
        }
    }

    fn seekable(
        &mut self,
        source: &args::Source,
    ) -> std::io::Result<Option<Box<dyn stack::Seekable>>> {
        self.0.seekable(source)
    }

    fn beside(
        &mut self,
        source: &args::Source,
        ending: &str,
    ) -> std::io::Result<Option<stack::Beside>> {
        self.0.beside(source, ending)
    }

    fn depth(&mut self, source: &args::Source, region: &Region) -> std::io::Result<Option<String>> {
        self.0.depth(source, region)
    }

    fn reads(&mut self, source: &args::Source, region: &Region) -> std::io::Result<Option<String>> {
        self.0.reads(source, region)
    }

    fn sequences(&mut self, source: &args::Source) -> std::io::Result<Option<Vec<(String, u64)>>> {
        self.0.sequences(source)
    }

    fn named_read(&mut self, source: &args::Source, name: &str) -> std::io::Result<Option<String>> {
        self.0.named_read(source, name)
    }

    fn note(&mut self, message: &str) {
        self.0.note(message);
    }
}

/// Draws one of the committed figures the way the page asks for it.
///
/// Returns a buffer in the shape [`render`] returns, holding the SVG or the
/// reason there is not one, and freed the same way. The input is the shape the
/// module documentation gives under the committed figures.
///
/// # Safety
///
/// `ptr` and `len` must describe a buffer written in that input shape.
#[no_mangle]
pub unsafe extern "C" fn figure(ptr: *const u8, len: usize) -> *mut u8 {
    let input = std::slice::from_raw_parts(ptr, len);
    match drawn(input) {
        Ok(svg) => answer(true, &svg),
        Err(message) => answer(false, &message),
    }
}

/// The widest figure drawn, in pixels.
///
/// The number the command line holds `--width` to, `MAX_WIDTH` in
/// src/cli/args.rs, and for its reason: a width becomes a column of pixels per
/// band, and one wider than any page asks for an allocation that fails, which
/// in a module built to abort is a trap rather than a message. A test holds the
/// two numbers together.
const MAX_WIDTH: usize = 100_000;

/// The whole of what [`figure`] does, with the pointer already gone.
fn drawn(mut input: &[u8]) -> Result<String, String> {
    let name = text(&mut input).ok_or("the figure's name is not in the shape this expects")?;
    let look = look(&mut input)?;
    let build =
        committed::builder(&name).ok_or_else(|| format!("no committed figure is called {name}"))?;
    Ok(build(&look.theme, look.width, look.region.as_ref()).to_svg_with_id_prefix(&look.prefix))
}

/// How a page asks for a figure: in its light or dark, on its colour, at the
/// width of its column, over its reader's window, and with ids of its own.
struct Look {
    theme: Theme,
    width: Option<f64>,
    region: Option<Region>,
    prefix: String,
}

/// Reads how a page asks for a figure off the front, and refuses what no page
/// could mean.
fn look(input: &mut &[u8]) -> Result<Look, String> {
    let scheme = text(input).ok_or("the theme is not in the shape this expects")?;
    let background = text(input).ok_or("the background is not in the shape this expects")?;
    let width = number(input).ok_or("the width is not in the shape this expects")?;
    let window = text(input).ok_or("the region is not in the shape this expects")?;
    let prefix = text(input).ok_or("the id prefix is not in the shape this expects")?;

    let mut theme = match scheme.as_str() {
        "light" => Theme::light(),
        "dark" => Theme::dark(),
        _ => return Err(format!("a figure is drawn light or dark, not {scheme}")),
    };
    if !background.is_empty() {
        // Written into a `fill` attribute as it stands, the way the command
        // line writes `--color`, so it is refused on the same characters: any
        // of these would end the attribute early and leave a page that does
        // not parse, and no spelling of a colour needs one.
        if background.contains(['"', '\'', '<', '>', '&']) {
            return Err(format!("{background:?} is not a colour, as in '#1e2129'"));
        }
        theme.background = background;
    }
    let width = match width {
        0 => None,
        px if px > MAX_WIDTH => {
            return Err(format!(
                "a figure {px} pixels wide is wider than any page; the most is {MAX_WIDTH}"
            ))
        }
        px => Some(px as f64),
    };
    let region = if window.is_empty() {
        None
    } else {
        Some(Region::parse(&window).map_err(|error| error.to_string())?)
    };
    // An id is written as it stands and pointed at from `url(#...)`, so the
    // prefix keeps to the characters that can go in both without quoting.
    if !prefix
        .chars()
        .all(|c| c.is_ascii_alphanumeric() || c == '-' || c == '_')
    {
        return Err(format!(
            "an id prefix is letters, digits, '-' and '_', and {prefix:?} is not"
        ));
    }
    Ok(Look {
        theme,
        width,
        region,
        prefix,
    })
}

/// Draws a command line over the page's files, the way the page asks.
///
/// Returns a buffer in the shape [`render`] returns, freed the same way. The
/// input is the shape the module documentation gives for a command line
/// drawn as a page's figure.
///
/// # Safety
///
/// `ptr` and `len` must describe a buffer written in that input shape.
#[no_mangle]
pub unsafe extern "C" fn command(ptr: *const u8, len: usize) -> *mut u8 {
    let input = std::slice::from_raw_parts(ptr, len);
    match commanded(input) {
        Ok(svg) => answer(true, &svg),
        Err(message) => answer(false, &message),
    }
}

/// The whole of what [`command`] does, with the pointer already gone.
fn commanded(mut input: &[u8]) -> Result<String, String> {
    let argv = strings(&mut input).ok_or("the command line is not in the shape this expects")?;
    let mut files = page_files(&mut input)?;
    let look = look(&mut input)?;
    let drawn = commanded_over(&argv, &mut files, look);
    say(&files);
    drawn
}

/// Draws a command line over `files`, the way `look` asks.
fn commanded_over(argv: &[String], files: &mut Page, look: Look) -> Result<String, String> {
    let mut invocation = filled(argv, files)?;
    // The page's width and ground where the command did not write its own.
    if invocation.width.is_none() {
        invocation.width = look.width;
    }
    let mut theme = look.theme;
    if let Some(ground) = &invocation.background {
        theme.background = ground.clone();
    }
    // A circle is a whole sequence, drawn round and whole, through the one
    // builder a shell draws it with, so the page's circle is the shell's.
    if invocation.circular {
        let circle =
            stack::build_circle(&invocation, files, theme).map_err(|error| error.to_string())?;
        return Ok(circle.to_svg_with_id_prefix(&look.prefix));
    }
    // Several places are a sheet of panels, drawn whole: none of them is a
    // window a page could move.
    if !invocation.more.is_empty() {
        let sheet = stack::build_sheet(&invocation, files, remembered, theme)
            .map_err(|error| error.to_string())?;
        return Ok(sheet.to_svg_with_id_prefix(&look.prefix));
    }
    let built = stack::build_figure(&invocation, files, remembered, theme, look.region.as_ref())
        .map_err(|error| error.to_string())?;
    Ok(built.figure.to_svg_with_id_prefix(&look.prefix))
}

/// Names the files a command line reads, so a page can fetch them first.
///
/// # Safety
///
/// `ptr` and `len` must describe a buffer holding the command line, as
/// [`render`] reads it.
#[no_mangle]
pub unsafe extern "C" fn command_files(ptr: *const u8, len: usize) -> *mut u8 {
    let mut input = std::slice::from_raw_parts(ptr, len);
    let Some(argv) = strings(&mut input) else {
        return answer(false, "the command line is not in the shape this expects");
    };
    match read_by(&argv) {
        Ok(files) => framed(true, &names(&files)),
        Err(message) => answer(false, &message),
    }
}

/// The files a command line reads, each once. One that leaves its place, or
/// what a table is, to its files reads the same ones, and says so once it has
/// them.
fn read_by(argv: &[String]) -> Result<Vec<String>, String> {
    let read = |invocation: &args::Invocation| {
        let files = invocation.files();
        files
            .iter()
            .map(|file| file.display().to_string())
            .collect()
    };
    match args::parse(argv) {
        Err(error) if error.is_for_the_files() => {
            let placed: Vec<String> = std::iter::once("chr1:1-2".to_string())
                .chain(argv.iter().cloned())
                .collect();
            match args::parse(&placed) {
                Ok(args::Request::Draw(invocation)) => Ok(read(&invocation)),
                _ => Some(opened::named_on(argv))
                    .filter(|files| !files.is_empty())
                    .ok_or_else(|| error.to_string()),
            }
        }
        request => drawable(request).map(|invocation| read(&invocation)),
    }
}

/// A count, then each name.
fn names(files: &[String]) -> Vec<u8> {
    let mut out = Vec::new();
    out.extend_from_slice(&(files.len() as u32).to_le_bytes());
    for file in files {
        put_text(&mut out, file);
    }
    out
}

/// Says whether a command line's figure runs along a genome, and over what.
///
/// The input is the command line and the files as [`command`] reads them,
/// with nothing after; the answer is framed as [`figure_region`]'s.
///
/// # Safety
///
/// `ptr` and `len` must describe a buffer written in that input shape.
#[no_mangle]
pub unsafe extern "C" fn command_region(ptr: *const u8, len: usize) -> *mut u8 {
    let input = std::slice::from_raw_parts(ptr, len);
    match placed(input) {
        Ok(entry) => framed(true, &entry),
        Err(message) => answer(false, &message),
    }
}

/// The whole of what [`command_region`] does, with the pointer already gone.
fn placed(mut input: &[u8]) -> Result<Vec<u8>, String> {
    let argv = strings(&mut input).ok_or("the command line is not in the shape this expects")?;
    let mut files = page_files(&mut input)?;
    let invocation = filled(&argv, &mut files)?;
    // A sheet of several places and a circle are drawn whole, and neither
    // runs along a window a page could move.
    if !invocation.more.is_empty() || invocation.circular {
        return Ok(entry(None));
    }
    let built = stack::build_figure(&invocation, &mut files, remembered, Theme::light(), None)
        .map_err(|error| error.to_string())?;
    Ok(entry(built.along.as_ref()))
}

/// Lists the committed figures, and the window each one moves over.
///
/// Returns a buffer in the shape the module documentation gives under the
/// committed figures, freed like the one [`render`] returns. Nothing is read
/// from the input, which may be empty.
#[no_mangle]
pub extern "C" fn figures(_ptr: *const u8, _len: usize) -> *mut u8 {
    CATALOGUE.with(|kept| framed(true, kept.get_or_init(catalogue)))
}

/// Says whether one committed figure moves along the genome, and over what.
///
/// The answer is that figure's entry of what [`figures`] answers with, framed
/// the same way; a page asks this once for each figure it holds rather than
/// having every figure built to find out about a few.
///
/// # Safety
///
/// `ptr` and `len` must describe a buffer holding one length-prefixed name.
#[no_mangle]
pub unsafe extern "C" fn figure_region(ptr: *const u8, len: usize) -> *mut u8 {
    let mut input = std::slice::from_raw_parts(ptr, len);
    let Some(name) = text(&mut input) else {
        return answer(false, "the figure's name is not in the shape this expects");
    };
    let Some(build) = committed::builder(&name) else {
        return answer(false, &format!("no committed figure is called {name}"));
    };
    framed(true, &region_entry(build))
}

/// One figure's entry of the list: whether it moves, and over what.
fn region_entry(build: committed::Builder) -> Vec<u8> {
    entry(build(&Theme::light(), None, None).region())
}

/// Whether a figure moves along a genome, and over what: 1 and the region,
/// or 0 and nothing.
fn entry(region: Option<&Region>) -> Vec<u8> {
    let mut out = Vec::new();
    match region {
        Some(region) => {
            out.push(1);
            put_text(&mut out, &region.to_string());
        }
        None => {
            out.push(0);
            put_text(&mut out, "");
        }
    }
    out
}

thread_local! {
    /// What [`figures`] answers with, worked out the first time it is asked.
    ///
    /// The answer cannot change while the module is loaded, and working it out
    /// is building every figure there is: about a fifth of a second in a
    /// browser, most of it the circular chromosome and the gallery that holds a
    /// second one, and a page that asks again should not pay for it again.
    static CATALOGUE: std::cell::OnceCell<Vec<u8>> = const { std::cell::OnceCell::new() };
}

/// The body of what [`figures`] answers with.
///
/// Each figure is built to be asked, rather than the answers being written
/// down beside the list, because a written answer is a second copy of the
/// region every builder already holds, and it would be the copy that went
/// stale. Asked, the figure answers with the region it was drawn over, and
/// that is the one thing a page cannot get wrong by handing it back.
fn catalogue() -> Vec<u8> {
    let mut out: Vec<u8> = Vec::new();
    out.extend_from_slice(&(committed::FIGURES.len() as u32).to_le_bytes());
    for (name, build) in committed::FIGURES {
        put_text(&mut out, name);
        out.extend_from_slice(&region_entry(*build));
    }
    out
}

/// Hands back the coordinates a phylogeny is drawn at, rather than a drawing.
///
/// # Why a second way out
///
/// The figures this crate draws are SVG, and an SVG of a million tips is not a
/// thing a browser will move under a hand: the elements alone run to millions.
/// A viewer that wants to fly over such a tree needs the positions and a camera
/// of its own, which is what every viewer of that size has.
///
/// What it does not need is a second layout. The numbers below are the ones
/// `Tree::layout` works out and the ones an SVG of the same tree is drawn from,
/// so a canvas and a figure from a shell are the same picture at different
/// resolutions, and there is still one place where a tree's shape is decided.
///
/// # The shape of the answer
///
/// One buffer, little-endian, every array `count` long:
///
/// ```text
/// [u8 1]                     ok, or 0 and a message as `render` gives
/// [u32 count]
/// [f32 x]      x count       across: depth from the root, or a position
/// [f32 y]      x count       down: the row, or a position
/// [u32 parent] x count       what this hangs from, 0xFFFFFFFF where nothing
/// [u32 start]  x count       where this node's name begins in the blob
/// [u32 len]    x count       how long it is, zero where it has none
/// [u32 bytes][u8 bytes]      the names, run together
/// [u32 tips][u32 tip x tips] the order to read the terminals in, or none
/// ```
///
/// The third number in is which projection to lay out for: 0 for the one with
/// a root and 1 for the one without. They are the same arrays read two ways.
/// Rooted, `x` is a depth, `y` is a row, and `parent` is the tree's own; the
/// tip list is empty, because the rows already say what order to read them in.
/// Unrooted, `x` and `y` are a position in the plane, `parent` is the
/// neighbour on the way back to the middle, and the tip list is the order the
/// terminals come round it, which is what stands in for rows there.
///
/// # Safety
///
/// As [`render`].
#[no_mangle]
pub unsafe extern "C" fn layout(ptr: *const u8, len: usize) -> *mut u8 {
    let input = std::slice::from_raw_parts(ptr, len);
    match positions(input) {
        Ok(buffer) => {
            let mut out = buffer;
            let at = out.as_mut_ptr();
            std::mem::forget(out);
            at
        }
        Err(message) => answer(false, &message),
    }
}

/// One column of traits, resolved to what a figure would draw: the key, the
/// label, the levels as (value, light colour, dark colour, shape), and one
/// level index per node with `u32::MAX` where a node carries nothing. The
/// shape is empty for a column drawn as cells, and names the shape a level is
/// drawn as where the column has more levels than colours.
struct Strip {
    key: String,
    label: String,
    levels: Vec<(String, String, String, String)>,
    of: Vec<u32>,
}

fn put_text(out: &mut Vec<u8>, text: &str) {
    out.extend_from_slice(&(text.len() as u32).to_le_bytes());
    out.extend_from_slice(text.as_bytes());
}

/// What a shape is called on the wire.
fn shape_name(symbol: Option<karyon::Symbol>) -> &'static str {
    match symbol {
        None => "",
        Some(karyon::Symbol::Circle) => "circle",
        Some(karyon::Symbol::Square) => "square",
        Some(karyon::Symbol::Diamond) => "diamond",
        Some(karyon::Symbol::Triangle) => "triangle",
        // Symbol is #[non_exhaustive]. A shape added after this was written
        // goes on the wire as the one a Symbol defaults to, until the page's
        // canvas learns to draw it.
        Some(_) => "circle",
    }
}

/// The sheet resolved against the tree the way the command line resolves it:
/// joined onto the tips by [`karyon::TreeTrack::traits`], its levels dealt in
/// the order the file gives them, and the crate asked what it would draw.
/// Working the levels out here instead would be a second opinion about which
/// blue is which, and the whole point of this page is that it is not one.
fn resolve_strips(tree: &Tree, body: &str) -> Vec<Strip> {
    let Ok(held) = karyon::Sheet::parse(body) else {
        return Vec::new();
    };
    let spread = karyon::Traits::from_sheet(&held).strips(held.columns.clone());
    let track = karyon::track::tree::TreeTrack::new(tree.clone()).traits(spread);
    let light = track.strips(&karyon::Theme::light());
    let dark = track.strips(&karyon::Theme::dark());
    light
        .into_iter()
        .zip(dark)
        .map(|(pale, deep)| Strip {
            key: pale.key,
            label: pale.label,
            levels: pale
                .levels
                .iter()
                .zip(deep.levels.iter())
                .map(|(one, other)| {
                    (
                        one.value.clone(),
                        one.color.clone(),
                        other.color.clone(),
                        shape_name(one.symbol).to_string(),
                    )
                })
                .collect(),
            of: pale
                .of
                .iter()
                .map(|at| at.map_or(u32::MAX, |index| index as u32))
                .collect(),
        })
        .collect()
}

/// The whole of what [`layout`] does, with the pointers already gone.
fn positions(mut input: &[u8]) -> Result<Vec<u8>, String> {
    let name = text(&mut input).ok_or("the file name is not in the shape this expects")?;
    let body = text(&mut input).ok_or("the file body is not in the shape this expects")?;
    let cladogram = number(&mut input).unwrap_or(0) == 1;
    let rootless = number(&mut input).unwrap_or(0) == 1;
    // The sheet, if one was dropped. Empty means there is none, which is not
    // the same as one that turned out to hold nothing.
    let _sheet_name = text(&mut input).unwrap_or_default();
    let sheet_body = text(&mut input).unwrap_or_default();

    let tree = match remembered(&name, body.trim()) {
        Some(tree) => tree,
        None => Tree::parse(body.trim()).map_err(|cause| format!("--tree {name}: {cause}"))?,
    };
    let nodes = tree.nodes();
    let count = nodes.len();

    // Both walks come back in the order they were made and the page wants them
    // by node, so they go back where they belong.
    let mut x = vec![0f32; count];
    let mut y = vec![0f32; count];
    let mut hangs: Vec<u32> = nodes
        .iter()
        .map(|clade| clade.parent.map_or(u32::MAX, |at| at as u32))
        .collect();
    let mut order: Vec<u32> = Vec::new();
    if rootless {
        let laid = tree.unrooted(cladogram);
        // A node with no position is one the walk could not reach, which means
        // the file is in more than one piece. It keeps the parent it had.
        for spot in &laid.spots {
            if spot.node < count {
                x[spot.node] = spot.x as f32;
                y[spot.node] = spot.y as f32;
                hangs[spot.node] = spot.toward.map_or(u32::MAX, |at| at as u32);
            }
        }
        order = laid.terminals.iter().map(|tip| *tip as u32).collect();
    } else {
        for placement in &tree.layout(cladogram) {
            if placement.node < count {
                x[placement.node] = placement.depth as f32;
                y[placement.node] = placement.row as f32;
            }
        }
    }

    // The trait columns, resolved by the crate rather than by the page: which
    // level every node is at and which colour that level gets, in both schemes,
    // so the strips beside the names are the strips the figure would draw.
    let strips = if sheet_body.trim().is_empty() {
        Vec::new()
    } else {
        resolve_strips(&tree, &sheet_body)
    };

    let mut names: Vec<u8> = Vec::new();
    let mut start = Vec::with_capacity(count);
    let mut length = Vec::with_capacity(count);
    for clade in nodes {
        start.push(names.len() as u32);
        match &clade.name {
            Some(text) => {
                length.push(text.len() as u32);
                names.extend_from_slice(text.as_bytes());
            }
            None => length.push(0u32),
        }
    }

    // Exactly the room the answer takes, because the caller frees it by that
    // size: a Vec that had to grow would hand back a capacity the free does not
    // match, and freeing a block by the wrong size traps the whole module.
    let mut out = Vec::with_capacity(1 + 4 + count * 20 + 4 + names.len() + 4 + order.len() * 4);
    out.push(1u8);
    out.extend_from_slice(&(count as u32).to_le_bytes());
    for value in &x {
        out.extend_from_slice(&value.to_le_bytes());
    }
    for value in &y {
        out.extend_from_slice(&value.to_le_bytes());
    }
    for value in &hangs {
        out.extend_from_slice(&value.to_le_bytes());
    }
    for value in &start {
        out.extend_from_slice(&value.to_le_bytes());
    }
    for value in &length {
        out.extend_from_slice(&value.to_le_bytes());
    }
    out.extend_from_slice(&(names.len() as u32).to_le_bytes());
    out.extend_from_slice(&names);
    out.extend_from_slice(&(order.len() as u32).to_le_bytes());
    for value in &order {
        out.extend_from_slice(&value.to_le_bytes());
    }
    out.extend_from_slice(&(strips.len() as u32).to_le_bytes());
    for strip in &strips {
        put_text(&mut out, &strip.key);
        put_text(&mut out, &strip.label);
        out.extend_from_slice(&(strip.levels.len() as u32).to_le_bytes());
        for level in &strip.levels {
            put_text(&mut out, &level.0);
            put_text(&mut out, &level.1);
            put_text(&mut out, &level.2);
            put_text(&mut out, &level.3);
        }
        for at in &strip.of {
            out.extend_from_slice(&at.to_le_bytes());
        }
    }
    // The caller frees this by its length, so the block it frees has to be
    // exactly that long: a Vec with room to spare hands back a capacity the
    // free does not match, and freeing by the wrong size traps the module.
    out.shrink_to_fit();
    debug_assert_eq!(
        out.len(),
        out.capacity(),
        "the answer is freed by its length"
    );
    Ok(out)
}

/// The phylogenies read lately, kept for the next call.
///
/// A shell runs the program once and reads each file once. A page runs it again
/// on every move, and reading the file is most of the work: a million tip tree
/// takes 361 ms to read of a 578 ms figure in a browser, against 189 for
/// folding it and drawing sixty rows of it.
///
/// Two of them, because the figures that take a phylogeny at all take either
/// one or two, and a single slot would have a tanglegram evicting its own left
/// tree with its right one on every frame and never hitting.
///
/// The text is kept beside the tree and compared in full rather than hashed. A
/// hash of twenty four megabytes costs about what it saves, and the failure it
/// would leave behind is the worst kind: the tree you had before, drawn under
/// the name of the one you asked for. Comparing is a length check and a
/// memcmp, and it is exact.
const KEPT: usize = 2;

/// Below this a tree is read again rather than kept.
///
/// Keeping one costs a copy of the text and a copy of the tree, which is worth
/// paying when reading it is a third of a second and not when it is a tenth of
/// a millisecond. The playground's own examples are all far under this, so
/// nothing there pays for a viewer's benefit.
const WORTH_KEEPING: usize = 1 << 20;

thread_local! {
    static TREES: RefCell<Vec<(String, String, Tree)>> = const { RefCell::new(Vec::new()) };
}

/// Answers with a tree already read, when it is the same one.
fn remembered(name: &str, text: &str) -> Option<Tree> {
    if text.len() < WORTH_KEEPING {
        return None;
    }
    TREES.with(|kept| {
        let mut kept = kept.borrow_mut();
        if let Some(at) = kept
            .iter()
            .position(|(had, body, _)| had == name && body == text)
        {
            // Most recently used first, so two trees in turn both stay.
            let entry = kept.remove(at);
            let tree = entry.2.clone();
            kept.insert(0, entry);
            return Some(tree);
        }
        // As the command line reads a tree: NEXUS or Newick, annotations kept.
        // The Newick reader this used dropped them, so a tree drawn here lost
        // the dates and the states the same command drew in a terminal.
        let tree = Tree::parse(text).ok()?;
        let answer = tree.clone();
        kept.insert(0, (name.to_string(), text.to_string(), tree));
        kept.truncate(KEPT);
        Some(answer)
    })
}

/// Reads a little-endian `u32` off the front.
fn number(input: &mut &[u8]) -> Option<usize> {
    let (head, rest) = input.split_at_checked(4)?;
    *input = rest;
    Some(u32::from_le_bytes(head.try_into().ok()?) as usize)
}

/// Reads a length-prefixed UTF-8 string off the front.
fn text(input: &mut &[u8]) -> Option<String> {
    String::from_utf8(bytes(input)?).ok()
}

/// Reads length-prefixed bytes off the front, whatever they are.
fn bytes(input: &mut &[u8]) -> Option<Vec<u8>> {
    let len = number(input)?;
    let (head, rest) = input.split_at_checked(len)?;
    *input = rest;
    Some(head.to_vec())
}

/// Reads a length-prefixed list of length-prefixed strings off the front.
fn strings(input: &mut &[u8]) -> Option<Vec<String>> {
    let count = number(input)?;
    (0..count).map(|_| text(input)).collect()
}

#[cfg(test)]
mod tests {
    use std::collections::{BTreeMap, BTreeSet};

    use super::*;
    use crate::frame::{alloc, dealloc};

    /// Builds the input buffer the way the page does, so the protocol is
    /// exercised rather than described.
    fn packed(argv: &[&str], files: &[(&str, &str)]) -> Vec<u8> {
        packed_bytes(argv, files)
    }

    /// The same, for files that may hold any bytes.
    fn packed_bytes<B: AsRef<[u8]>>(argv: &[&str], files: &[(&str, B)]) -> Vec<u8> {
        let mut out: Vec<u8> = Vec::new();
        fn push(out: &mut Vec<u8>, bytes: &[u8]) {
            out.extend_from_slice(&(bytes.len() as u32).to_le_bytes());
            out.extend_from_slice(bytes);
        }
        out.extend_from_slice(&(argv.len() as u32).to_le_bytes());
        for word in argv {
            push(&mut out, word.as_bytes());
        }
        out.extend_from_slice(&(files.len() as u32).to_le_bytes());
        for (name, body) in files {
            push(&mut out, name.as_bytes());
            push(&mut out, body.as_ref());
        }
        out
    }

    /// A command line and its files, packed as [`command`] reads them, with
    /// how the page asks for the figure after them.
    fn commanded_on<B: AsRef<[u8]>>(
        argv: &[&str],
        files: &[(&str, B)],
        scheme: &str,
        ground: &str,
        width: u32,
        region: &str,
        prefix: &str,
    ) -> Result<String, String> {
        let mut input = packed_bytes(argv, files);
        for text in [scheme, ground] {
            input.extend_from_slice(&(text.len() as u32).to_le_bytes());
            input.extend_from_slice(text.as_bytes());
        }
        input.extend_from_slice(&width.to_le_bytes());
        for text in [region, prefix] {
            input.extend_from_slice(&(text.len() as u32).to_le_bytes());
            input.extend_from_slice(text.as_bytes());
        }
        commanded(&input)
    }

    /// The words of a command as the page's script reads them out of its
    /// code block: quotes kept together, a backslash at the end of a line
    /// joining it to the next, and `karyon` and `-o FILE` left out.
    fn command_words(block: &str) -> Vec<String> {
        let mut words = Vec::new();
        let mut word = String::new();
        let mut quote: Option<char> = None;
        let mut started = false;
        let mut chars = block.chars().peekable();
        while let Some(c) = chars.next() {
            match quote {
                Some(open) if c == open => quote = None,
                Some(_) => word.push(c),
                None if c == '"' || c == '\'' => {
                    quote = Some(c);
                    started = true;
                }
                None if c == '\\' && chars.peek() == Some(&'\n') => {
                    chars.next();
                }
                None if c.is_whitespace() => {
                    if started {
                        words.push(std::mem::take(&mut word));
                        started = false;
                    }
                }
                None => {
                    word.push(c);
                    started = true;
                }
            }
        }
        if started {
            words.push(word);
        }
        let mut out = Vec::new();
        let mut rest = words.into_iter();
        while let Some(word) = rest.next() {
            match word.as_str() {
                "karyon" if out.is_empty() => {}
                "-o" | "--output" => {
                    rest.next();
                }
                _ => out.push(word),
            }
        }
        out
    }

    /// The cards that link to the short path are what its script draws, so a
    /// change to a track redraws them or fails here.
    #[test]
    fn every_card_of_the_short_path_is_its_command_drawn_here() {
        let docs = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../docs");
        let script = std::fs::read_to_string(docs.join("data/draw.sh")).unwrap();
        // A line the script breaks is one command.
        let script = script.replace("\\\n", " ");
        let mut cards = 0;
        for line in script.lines() {
            let Some(line) = line.strip_prefix("card ") else {
                continue;
            };
            let (name, command) = line.split_once(' ').unwrap();
            let mut words = command_words(command);
            words.push("--no-region-label".to_string());
            let files: Vec<(String, Vec<u8>)> = invocation(&words)
                .unwrap()
                .files()
                .iter()
                .map(|path| {
                    let name = path.display().to_string();
                    let bytes = std::fs::read(docs.join("data").join(&name)).unwrap();
                    (name, bytes)
                })
                .collect();
            let files: Vec<(&str, Vec<u8>)> = files
                .iter()
                .map(|(name, bytes)| (name.as_str(), bytes.clone()))
                .collect();
            let argv: Vec<&str> = words.iter().map(String::as_str).collect();
            for (scheme, ground, ending) in [("light", "#fbfaff", ""), ("dark", "#0d0822", "-dark")]
            {
                let live = commanded_on(&argv, &files, scheme, ground, 400, "", "").unwrap();
                let file = docs.join(format!("assets/start/card-{name}{ending}.svg"));
                assert!(
                    live == std::fs::read_to_string(&file).unwrap(),
                    "{file:?} is not `{command}` drawn in {scheme}"
                );
            }
            cards += 1;
        }
        assert_eq!(cards, 28);
    }

    /// Every other way the short path draws its files works, and draws
    /// something other than the figure it stands under. Each is a whole
    /// command, under a name short enough to be a button.
    #[test]
    fn every_change_the_short_path_offers_is_drawn_and_changes_the_figure() {
        let docs = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../docs");
        let draw = |page: &std::path::Path, line: &str| {
            let words = command_words(line);
            let named =
                invocation(&words).unwrap_or_else(|error| panic!("{page:?}: {line}: {error}"));
            let names: Vec<String> = named
                .files()
                .iter()
                .map(|path| path.display().to_string())
                .collect();
            let files: Vec<(&str, Vec<u8>)> = names
                .iter()
                .map(|name| {
                    let bytes = std::fs::read(docs.join("data").join(name))
                        .unwrap_or_else(|_| panic!("{page:?}: {name} is not an example file"));
                    (name.as_str(), bytes)
                })
                .collect();
            let argv: Vec<&str> = words.iter().map(String::as_str).collect();
            commanded_on(&argv, &files, "light", "#fbfaff", 720, "", "")
                .unwrap_or_else(|error| panic!("{page:?}: {line}: {error}"))
        };
        let mut tried = 0;
        for entry in std::fs::read_dir(docs.join("your-data")).unwrap() {
            let page = entry.unwrap().path();
            let text = std::fs::read_to_string(&page).unwrap();
            let lines: Vec<&str> = text.lines().collect();
            let mut base = String::new();
            let mut block = String::new();
            for (at, line) in lines.iter().enumerate() {
                if line.starts_with("<figure class=\"k-start\"") {
                    let close = (0..at).rev().find(|above| lines[*above] == "```").unwrap();
                    let open = (0..close)
                        .rev()
                        .find(|above| lines[*above] == "```bash")
                        .unwrap();
                    block = lines[open + 1..close].join("\n");
                    base = draw(&page, &block);
                }
                let Some((name, rest)) = line
                    .strip_prefix("- **")
                    .and_then(|rest| rest.split_once("** `karyon "))
                else {
                    continue;
                };
                let command = format!("karyon {}", rest.strip_suffix('`').unwrap());
                assert!(name.len() <= 22, "{page:?}: {name} is long for a button");
                assert!(
                    !base.is_empty(),
                    "{page:?}: {command} comes before any figure"
                );
                assert!(
                    draw(&page, &command) != base,
                    "{page:?}: `{command}` draws what `{block}` does"
                );
                tried += 1;
            }
        }
        assert!(tried >= 70, "only {tried} rows were tried");
    }

    /// Every figure of the short path is the command printed above it, drawn
    /// here over the example files it names, and is the picture drawn in
    /// advance for the light page and for the dark one: what a reader sees
    /// before the program arrives and after are one figure.
    #[test]
    fn every_figure_of_the_short_path_is_its_command_drawn_here() {
        let docs = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../docs");
        let mut pages = vec![docs.join("start.md")];
        let mut data_pages: Vec<_> = std::fs::read_dir(docs.join("your-data"))
            .unwrap()
            .map(|entry| entry.unwrap().path())
            .filter(|path| path.extension().is_some_and(|ext| ext == "md"))
            .collect();
        data_pages.sort();
        pages.extend(data_pages);
        let mut drawn = 0;
        for page in &pages {
            let text = std::fs::read_to_string(page).unwrap();
            let lines: Vec<&str> = text.lines().collect();
            for (at, line) in lines.iter().enumerate() {
                if !line.starts_with("<figure class=\"k-start\"") {
                    continue;
                }
                let shown = |line: &str| {
                    line.split("assets/start/")
                        .nth(1)
                        .and_then(|rest| rest.split(".svg").next())
                        .map(str::to_string)
                };
                let light = shown(lines[at + 1]).unwrap_or_else(|| panic!("{page:?}:{at}"));
                let dark = shown(lines[at + 2]).unwrap_or_else(|| panic!("{page:?}:{at}"));
                assert_eq!(dark, format!("{light}-dark"), "{page:?}: {light}");
                // The command is the code block right above the figure.
                let close = (0..at)
                    .rev()
                    .find(|above| !lines[*above].trim().is_empty())
                    .unwrap();
                assert_eq!(
                    lines[close], "```",
                    "{page:?}: {light} has no command above it"
                );
                let open = (0..close)
                    .rev()
                    .find(|above| lines[*above].starts_with("```"))
                    .unwrap();
                assert_eq!(lines[open], "```bash", "{page:?}: {light}");
                let block = lines[open + 1..close].join("\n");
                assert!(block.starts_with("karyon "), "{page:?}: {block}");
                let argv = command_words(&block);
                let argv: Vec<&str> = argv.iter().map(String::as_str).collect();

                let owned: Vec<String> = argv.iter().map(|word| word.to_string()).collect();
                let names: Vec<String> = invocation(&owned)
                    .unwrap()
                    .files()
                    .iter()
                    .map(|path| path.display().to_string())
                    .collect();
                assert!(!names.is_empty(), "{page:?}: {block}");
                let files: Vec<(&str, Vec<u8>)> = names
                    .iter()
                    .map(|name| {
                        let bytes = std::fs::read(docs.join("data").join(name))
                            .unwrap_or_else(|_| panic!("{page:?}: {name} is not an example file"));
                        (name.as_str(), bytes)
                    })
                    .collect();
                for (scheme, ground, file) in
                    [("light", "#fbfaff", &light), ("dark", "#0d0822", &dark)]
                {
                    let live = commanded_on(&argv, &files, scheme, ground, 720, "", "")
                        .unwrap_or_else(|error| panic!("{page:?}: {block}: {error}"));
                    let before = std::fs::read_to_string(
                        docs.join("assets/start").join(format!("{file}.svg")),
                    )
                    .unwrap();
                    assert!(
                        live == before,
                        "{page:?}: {file}.svg is not `{block}` drawn in {scheme} on {ground}"
                    );
                }
                drawn += 1;
            }
        }
        assert!(drawn >= 14, "only {drawn} figures were found");
    }

    /// Several places are a sheet of panels, drawn whole with ids of the
    /// page's own, and a sheet is no window a page could move along.
    #[test]
    fn several_places_are_drawn_here_as_a_sheet() {
        let docs = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../docs/data");
        let names = ["reads.bam", "genes.gff3"];
        let files: Vec<(&str, Vec<u8>)> = names
            .iter()
            .map(|name| (*name, std::fs::read(docs.join(name)).unwrap()))
            .collect();
        let argv = ["rpoB", "rpoC", "reads.bam", "genes.gff3"];
        let svg = commanded_on(&argv, &files, "light", "", 720, "", "k7-").unwrap();
        assert!(
            svg.matches("<svg").count() >= 3,
            "a sheet of two panels: {svg}"
        );
        assert!(svg.contains(">rpoB</text>") && svg.contains(">rpoC</text>"));
        assert!(svg.contains("id=\"k7-"), "no ids of its own");
        assert!(!svg.contains("id=\"karyon-"), "an id without the prefix");
        assert_eq!(placed(&packed_bytes(&argv, &files)).unwrap()[0], 0);
    }

    /// Calls an export as a page does, and takes its answer apart.
    fn asked(
        export: unsafe extern "C" fn(*const u8, usize) -> *mut u8,
        input: &[u8],
    ) -> (bool, Vec<u8>) {
        unsafe {
            let at = export(input.as_ptr(), input.len());
            let len =
                u32::from_le_bytes(std::slice::from_raw_parts(at.add(1), 4).try_into().unwrap());
            let out = std::slice::from_raw_parts(at, 5 + len as usize).to_vec();
            dealloc(at, 5 + len as usize);
            (out[0] == 1, out[5..].to_vec())
        }
    }

    /// A page says beside a figure what a shell prints beside it.
    #[test]
    fn a_page_is_told_the_notes() {
        extern "C" fn noted(ptr: *const u8, len: usize) -> *mut u8 {
            notes(ptr, len)
        }
        let docs = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../docs/data");
        let reads = std::fs::read(docs.join("reads.bam")).unwrap();
        let files = [("reads.bam", reads)];
        let argv = ["NC_000962.3:761,100-761,200", "reads.bam"];
        assert!(asked(render, &packed_bytes(&argv, &files)).0);
        let (_, said) = asked(noted, &[]);
        let said = String::from_utf8(said).unwrap();
        assert!(
            said.contains("--pileup reads.bam draws its reads"),
            "{said}"
        );
        // The next command has nothing to say, and the last one's note goes.
        let quiet = [("d.bg", "c1\t0\t1000\t30\n")];
        assert!(asked(render, &packed(&["c1:1-1,000", "d.bg"], &quiet)).0);
        assert!(asked(noted, &[]).1.is_empty());
    }

    /// The files a reader opens come back with a command that draws them, the
    /// two of a kind in the order they were opened.
    #[test]
    fn a_page_is_given_a_command_for_opened_files() {
        let files = [("z.bg", "c1\t0\t1000\t30\n"), ("a.bg", "c1\t0\t1000\t20\n")];
        let (ok, told) = asked(opened, &packed(&[], &files));
        let told = String::from_utf8(told).unwrap();
        assert!(ok, "{told}");
        assert!(told.ends_with("word\tz.bg\nword\ta.bg\n"), "{told}");
        assert!(!asked(opened, &[1]).0);
    }

    /// The files a command names are the ones a page fetches, each once.
    #[test]
    fn a_page_is_told_which_files_a_command_reads() {
        let argv = ["rpoB", "reads.bam", "genes.gff3", "--pileup", "reads.bam"];
        let mut input = Vec::new();
        input.extend_from_slice(&(argv.len() as u32).to_le_bytes());
        for word in argv {
            input.extend_from_slice(&(word.len() as u32).to_le_bytes());
            input.extend_from_slice(word.as_bytes());
        }
        let out = unsafe {
            let at = command_files(input.as_ptr(), input.len());
            let len =
                u32::from_le_bytes(std::slice::from_raw_parts(at.add(1), 4).try_into().unwrap());
            let bytes = std::slice::from_raw_parts(at, 5 + len as usize).to_vec();
            dealloc(at, 5 + len as usize);
            bytes
        };
        assert_eq!(out[0], 1);
        let mut rest = &out[5..];
        assert_eq!(strings(&mut rest).unwrap(), ["reads.bam", "genes.gff3"]);
    }

    /// A command that leaves its place, or what a table is, to its files names
    /// them to be fetched all the same, and is drawn once the page has them, as
    /// a shell draws it and saying what a shell says.
    #[test]
    fn a_command_is_filled_in_from_the_files_a_page_holds() {
        extern "C" fn noted(ptr: *const u8, len: usize) -> *mut u8 {
            notes(ptr, len)
        }
        let genes = "c1\t.\tgene\t100\t900\t.\t+\t.\tID=g1;Name=one\n";
        let files = [
            ("genes.gff3", genes),
            ("d.bg", "c1\t0\t1000\t30\n"),
            ("t.nwk", "((s1:1,s2:1):1,s3:2);"),
            ("s.tsv", "sample\tsite\ns1\tnorth\ns2\tsouth\ns3\tnorth\n"),
        ];
        for (short, whole) in [
            (
                &["d.bg", "genes.gff3"][..],
                &["c1", "d.bg", "genes.gff3"][..],
            ),
            (
                &["genes.gff3", "--color", "red"],
                &["c1", "genes.gff3", "--color", "red"],
            ),
            (&["t.nwk", "s.tsv"], &["t.nwk", "--traits", "s.tsv"]),
        ] {
            let (ok, named) = asked(command_files, &packed(short, &[]));
            assert!(ok, "{short:?}");
            let named = strings(&mut &named[..]).unwrap();
            let read: Vec<&str> = short
                .iter()
                .copied()
                .filter(|word| files.iter().any(|(name, _)| name == word))
                .collect();
            assert_eq!(named, read, "{short:?}");
            let drawn = run(&packed(short, &files)).unwrap();
            let said = String::from_utf8(asked(noted, &[]).1).unwrap();
            assert!(said.contains(&whole.join(" ")), "{short:?}: {said}");
            assert_eq!(drawn, run(&packed(whole, &files)).unwrap(), "{short:?}");
        }
        let (ok, said) = asked(command_files, &packed(&["--nonsense"], &[]));
        assert!(!ok, "{said:?}");
    }

    /// A circle is drawn here as a shell draws it, in the page's colours, at
    /// the page's width and with the page's ids, and a window the page asks
    /// for changes nothing: a circle is a whole sequence, and has no window
    /// to move, which the page is told.
    #[test]
    fn a_circle_is_drawn_here_as_at_a_shell_and_has_no_window_to_move() {
        let docs = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../docs/data");
        let names = ["genes.gff3", "calls.vcf.gz", "sampleA.bedgraph"];
        let files: Vec<(&str, Vec<u8>)> = names
            .iter()
            .map(|name| (*name, std::fs::read(docs.join(name)).unwrap()))
            .collect();
        let argv = [
            "NC_000962.3",
            "--circular",
            "genes.gff3",
            "calls.vcf.gz",
            "sampleA.bedgraph",
        ];
        let here = commanded_on(&argv, &files, "dark", "#0d0822", 640, "", "").unwrap();
        let mut held = stack::Held::new();
        for (name, bytes) in &files {
            held.insert(*name, bytes.clone());
        }
        let mut shell: Vec<String> = argv.iter().map(|word| word.to_string()).collect();
        shell.extend(
            [
                "--width",
                "640",
                "--theme",
                "dark",
                "--background",
                "#0d0822",
            ]
            .map(String::from),
        );
        let drawn =
            stack::build_files(&invocation(&shell).unwrap(), &mut held, |_, _| None).unwrap();
        assert!(
            here == drawn,
            "a circle drawn here is not the one a shell draws"
        );
        assert!(here.contains("width=\"640\""));
        assert!(here.contains("<g><title>sampleA</title>"));
        let moved = commanded_on(
            &argv,
            &files,
            "dark",
            "#0d0822",
            640,
            "NC_000962.3:761,000-762,000",
            "",
        )
        .unwrap();
        assert!(moved == here, "a window moved a circle");
        let prefixed = commanded_on(&argv, &files, "dark", "#0d0822", 640, "", "k1-").unwrap();
        assert!(
            !prefixed.contains("id=\"karyon-"),
            "an id without the prefix"
        );
        let entry = placed(&packed_bytes(&argv, &files)).unwrap();
        assert_eq!(entry[0], 0, "a circle is not a window along the genome");
    }

    /// A page moves a figure placed by a gene along the genome: it is told
    /// where the figure is, and asks for it over another window, titled with
    /// the gene still, and with ids of its own.
    #[test]
    fn a_command_moves_along_the_genome_under_a_page() {
        let docs = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../docs/data");
        let names = ["reads.bam", "genes.gff3", "calls.vcf.gz"];
        let files: Vec<(&str, Vec<u8>)> = names
            .iter()
            .map(|name| (*name, std::fs::read(docs.join(name)).unwrap()))
            .collect();
        let argv = ["rpoB", "reads.bam", "genes.gff3", "calls.vcf.gz"];
        let mut where_ = &placed(&packed_bytes(&argv, &files)).unwrap()[..];
        assert_eq!(where_[0], 1, "a figure over a gene moves");
        where_ = &where_[1..];
        let home = text(&mut where_).unwrap();
        assert!(home.starts_with("NC_000962.3:"), "{home}");
        let moved = commanded_on(
            &argv,
            &files,
            "light",
            "",
            600,
            "NC_000962.3:761,000-762,000",
            "k1-",
        )
        .unwrap();
        assert!(
            moved.contains("NC_000962.3:761000-762000") || moved.contains("761,000"),
            "not moved"
        );
        assert!(moved.contains("rpoB"), "the gene's title went");
        assert!(moved.contains("id=\"k1-"), "no ids of its own");
        assert!(!moved.contains("id=\"karyon-"), "an id without the prefix");
        assert!(moved.contains("width=\"600\""), "not the page's width");
        // A tree is no place along a genome.
        let tree = [("tree.nwk", std::fs::read(docs.join("tree.nwk")).unwrap())];
        let entry = placed(&packed_bytes(&["tree.nwk"], &tree)).unwrap();
        assert_eq!(entry[0], 0);
    }

    /// A page moves a figure by running its command over another window, so
    /// a shade has to stay on its own bases as the window slides past it, and
    /// a window slid off it draws, rather than stopping the drag there.
    #[test]
    fn a_shade_stays_on_its_place_when_the_window_moves() {
        let files = [("d.bg", "c1\t0\t10000\t30\n")];
        let argv = ["c1:1-2,000", "d.bg", "--shade", "c1:1,001-1,200=mark"];
        let wash = |region: &str| -> (f64, f64) {
            let svg = commanded_on(&argv, &files, "light", "", 600, region, "k-").unwrap();
            let title = "<g><title>mark, 1,001 to 1,200</title><rect";
            let rect = &svg[svg.find(title).unwrap_or_else(|| panic!("{svg}")) + title.len()..];
            let number = |name: &str| -> f64 {
                let key = format!(" {name}=\"");
                let at = rect.find(&key).unwrap() + key.len();
                rect[at..].split('"').next().unwrap().parse().unwrap()
            };
            (number("x"), number("width"))
        };
        let (here, width) = wash("c1:1-2,000");
        let (moved, same) = wash("c1:501-2,500");
        assert!(
            (width - same).abs() < 1e-3,
            "the same stretch, the same width"
        );
        // Two hundred bases are `width` pixels, so five hundred are 2.5 of it.
        let shift = here - moved;
        assert!(
            (shift - width * 2.5).abs() < 0.01,
            "moved {shift}, a base is {}",
            width / 200.0
        );
        // Past it, the figure is drawn, and with no shade in it.
        let past = commanded_on(&argv, &files, "light", "", 600, "c1:3,001-5,000", "k-").unwrap();
        assert!(past.starts_with("<svg"));
        assert!(!past.contains("<title>mark"), "{past}");
    }

    #[test]
    fn a_whole_command_line_runs_with_no_disk_under_it() {
        let input = packed(
            &["chr1:1-60", "--coverage", "depth.bg", "--label", "depth"],
            &[("depth.bg", "chr1\t0\t60\t7\n")],
        );
        let svg = run(&input).expect("a figure");
        assert!(svg.starts_with("<svg"));
        assert!(svg.contains("depth"));
    }

    /// The command the tree viewer asks for, which names no region since a
    /// tree is not drawn in one. It used to invent `tree:1-1` and then ask for
    /// it not to be printed.
    #[test]
    fn the_tree_viewer_command_draws_a_tree_with_no_region() {
        let input = packed(
            &["--tree", "tree.nwk", "--max-rows", "60"],
            &[("tree.nwk", "((a:1,b:1):1,(c:1,d:1):1);")],
        );
        let svg = run(&input).expect("a figure");
        assert!(svg.starts_with("<svg"));
        assert!(!svg.contains("1-1"), "a window was printed: {svg}");
        for tip in ["a", "b", "c", "d"] {
            assert!(
                svg.contains(&format!(">{tip}</text>")),
                "{tip} is not drawn"
            );
        }
    }

    /// A page passes on the bytes of a file it holds and the file beside it,
    /// which every reader that does not read a file whole stands on. One that
    /// did not would read a BAM from its start and every file that is only
    /// read through an index not at all, with nothing said.
    #[test]
    fn a_page_passes_on_a_file_s_bytes_and_the_file_beside_it() {
        use std::io::Read as _;
        let docs = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../docs/data");
        let read = |name: &str| std::fs::read(docs.join(name)).unwrap();
        let mut held = stack::Held::new();
        for name in ["reads.bam", "reads.bam.bai"] {
            held.insert(name, read(name));
        }
        let mut page = Page(held);
        let source = args::Source::Path("reads.bam".into());
        let mut bytes = Vec::new();
        stack::Files::seekable(&mut page, &source)
            .unwrap()
            .expect("the file's bytes")
            .read_to_end(&mut bytes)
            .unwrap();
        assert_eq!(bytes, read("reads.bam"));
        let beside = stack::Files::beside(&mut page, &source, ".bai")
            .unwrap()
            .expect("its index");
        assert_eq!(
            (beside.name.as_str(), beside.bytes),
            ("reads.bam.bai", read("reads.bam.bai"))
        );
    }

    /// A bigWig, a bigBed and a 2bit a page holds are read as they are, as a
    /// shell reads them from disk, and draw what the text they were written
    /// from draws. A page that did not pass on the bytes of a file would
    /// refuse every one of them as a file that is not text.
    #[test]
    fn a_page_draws_a_held_bigwig_bigbed_and_2bit() {
        let fixtures =
            std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../src/read/fixtures");
        let mut held = stack::Held::new();
        for name in [
            "signal.bw",
            "genes.bb",
            "ref.2bit",
            "signal.bedgraph",
            "genes.bed",
            "ref.fa",
        ] {
            held.insert(name, std::fs::read(fixtures.join(name)).unwrap());
        }
        let mut page = Page(held);
        let mut draw = |line: &str| {
            let argv: Vec<String> = line.split_whitespace().map(String::from).collect();
            stack::build_files(&invocation(&argv).unwrap(), &mut page, |_, _| None).unwrap()
        };
        assert_eq!(
            draw("chr1:1-1000 signal.bw genes.bb ref.2bit"),
            draw("chr1:1-1000 signal.bedgraph genes.bed ref.fa")
        );
        assert_eq!(
            draw("geneA genes.bb"),
            draw("chr1:101-1,000 genes.bed --title geneA")
        );
    }

    /// A bgzipped file a page holds with its index beside it is read a
    /// window at a time through the index, as a shell reads it from disk: a
    /// VCF whose row on chr2 has seven columns, which the reader of calls
    /// refuses, draws a window on chr1 only where the page passes the index
    /// on, and draws what the files held without the page between draw.
    #[test]
    fn a_page_reads_through_an_index_it_holds() {
        let fixtures =
            std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../src/read/fixtures/indexed");
        let line = ["chr1:1-1,000", "seven.vcf.gz"].map(String::from);
        let draw = |names: &[&str]| {
            let mut held = stack::Held::new();
            for name in names {
                held.insert(*name, std::fs::read(fixtures.join(name)).unwrap());
            }
            let alone = stack::build_files(&invocation(&line).unwrap(), &mut held, |_, _| None);
            let mut page = Page(held);
            let paged = stack::build_files(&invocation(&line).unwrap(), &mut page, |_, _| None);
            (alone.ok(), paged.ok())
        };
        let (alone, paged) = draw(&["seven.vcf.gz", "seven.vcf.gz.tbi"]);
        assert!(paged.is_some(), "the page did not read through the index");
        assert_eq!(paged, alone);
        assert_eq!(draw(&["seven.vcf.gz"]), (None, None));
    }

    /// A BCF a page holds, with its CSI beside it, is read as it is, as a
    /// shell reads it from disk, and draws what the text `bcftools view`
    /// prints for it draws: its calls, and its samples' genotypes. A page
    /// that did not pass on the bytes of a file would refuse it as a file
    /// that is not text.
    #[test]
    fn a_page_draws_a_held_bcf() {
        let fixtures =
            std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../src/read/fixtures/bcf");
        let mut held = stack::Held::new();
        for (name, file) in [
            ("cohort.bcf", "cohort.bcf"),
            ("cohort.bcf.csi", "cohort.bcf.csi"),
            ("cohort.vcf", "cohort.bcf.vcf"),
        ] {
            held.insert(name, std::fs::read(fixtures.join(file)).unwrap());
        }
        let mut page = Page(held);
        let mut draw = |line: &str| {
            let argv: Vec<String> = line.split_whitespace().map(String::from).collect();
            stack::build_files(&invocation(&argv).unwrap(), &mut page, |_, _| None).unwrap()
        };
        for tracks in ["cohort.bcf", "--genotypes cohort.bcf"] {
            assert_eq!(
                draw(&format!("chr1:1-300,000 {tracks}")),
                draw(&format!(
                    "chr1:1-300,000 {}",
                    tracks.replace(".bcf", ".vcf")
                ))
            );
        }
    }

    /// A `.hic` a page holds is read as it is, as a shell reads it from
    /// disk, and draws what the BEDPE hictk dumps for the same window draws.
    /// A page that did not pass on the bytes of a file would refuse it as a
    /// file that is not text.
    #[test]
    fn a_page_draws_a_held_hic() {
        let fixtures =
            std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../src/read/fixtures/hic");
        let dump = std::fs::read_to_string(fixtures.join("contacts.dump")).unwrap();
        let window: String = dump
            .split("# ")
            .find_map(|part| part.strip_prefix("1000 chr1 300000 420000\n"))
            .unwrap()
            .to_string();
        let mut held = stack::Held::new();
        held.insert(
            "contacts.hic",
            std::fs::read(fixtures.join("contacts.hic")).unwrap(),
        );
        held.insert("contacts.bedpe", window);
        let mut page = Page(held);
        let mut draw = |line: &str| {
            let argv: Vec<String> = line.split_whitespace().map(String::from).collect();
            stack::build_files(&invocation(&argv).unwrap(), &mut page, |_, _| None).unwrap()
        };
        assert_eq!(
            draw("chr1:300,001-420,000 contacts.hic"),
            draw("chr1:300,001-420,000 --pairs contacts.bedpe --style triangle")
        );
    }

    #[test]
    fn a_file_the_page_is_not_holding_says_what_it_is_holding() {
        // A shell can be told to go and look. A page cannot, so the error names
        // the list instead of the directory.
        let input = packed(
            &["chr1:1-60", "--coverage", "missing.bg"],
            &[("depth.bg", "chr1\t0\t60\t7\n")],
        );
        let error = run(&input).unwrap_err();
        assert!(error.contains("this page holds depth.bg"), "{error}");
    }

    /// A page runs the walk a shell runs, so a genome handed to `--sequence`
    /// is read by the region here too: the record the region names is drawn,
    /// and a region naming none of them is refused in the shell's words.
    #[test]
    fn a_genome_is_read_by_the_region_here_as_it_is_at_a_shell() {
        let genome = format!(">chrA\n{}\n>chrB\n{}\n", "A".repeat(60), "G".repeat(60));
        let files = [("genome.fa", genome.as_str())];

        let svg =
            run(&packed(&["chrB:1-60", "--sequence", "genome.fa"], &files)).expect("a figure");
        assert!(svg.contains(">G</text>"), "chrB was not the record drawn");
        assert!(
            !svg.contains(">A</text>"),
            "chrA's bases reached a chrB figure"
        );

        let error = run(&packed(&["chrC:1-60", "--sequence", "genome.fa"], &files)).unwrap_err();
        assert_eq!(
            error,
            "--sequence genome.fa has no record called chrC; it has chrA, chrB"
        );
    }

    #[test]
    fn a_command_line_that_makes_no_sense_comes_back_as_a_message() {
        let error = run(&packed(&["--nonsense"], &[])).unwrap_err();
        assert!(error.contains("unknown flag"), "{error}");

        let error = run(&packed(&["chr1:1-60", "--coverage", "-"], &[])).unwrap_err();
        assert!(error.contains("piped into a page"), "{error}");
    }

    #[test]
    fn a_buffer_that_is_not_the_shape_this_expects_is_a_message_and_not_a_panic() {
        for cut in [0usize, 1, 3, 4, 7] {
            let whole = packed(&["chr1:1-60"], &[("a", "b")]);
            let error = run(&whole[..cut.min(whole.len())]).unwrap_err();
            assert!(error.contains("shape this expects"), "cut {cut}: {error}");
        }
    }

    #[test]
    fn the_answer_says_whether_it_is_a_figure_before_it_says_anything_else() {
        let packed = answer(true, "<svg/>");
        // Safety: the pointer came from `answer` two lines above and is freed
        // on the line after it is read, which is what the page does too.
        let (ok, body) = unsafe {
            let ok = *packed;
            let len = u32::from_le_bytes(
                std::slice::from_raw_parts(packed.add(1), 4)
                    .try_into()
                    .unwrap(),
            ) as usize;
            let body =
                String::from_utf8(std::slice::from_raw_parts(packed.add(5), len).to_vec()).unwrap();
            dealloc(packed, 5 + len);
            (ok, body)
        };
        assert_eq!(ok, 1);
        assert_eq!(body, "<svg/>");
    }

    /// The one way a cache of files can be wrong is by answering with the
    /// wrong file, and the way it happens is a name reused for new contents.
    /// So the text is compared and not only the name, and this checks it in
    /// both directions: the same text is answered from memory, and a different
    /// text under the same name is not.
    #[test]
    fn a_tree_is_only_reused_when_the_text_is_the_same() {
        let long = |tips: usize, prefix: &str| {
            let mut parts: Vec<String> = (0..tips).map(|i| format!("{prefix}{i}:0.1")).collect();
            while parts.len() > 1 {
                let mut up = Vec::new();
                let mut at = 0;
                while at + 1 < parts.len() {
                    up.push(format!("({},{}):0.1", parts[at], parts[at + 1]));
                    at += 2;
                }
                if parts.len() % 2 == 1 {
                    up.push(parts[parts.len() - 1].clone());
                }
                parts = up;
            }
            format!("{};", parts[0])
        };
        // Over the size worth keeping, or nothing is kept at all.
        let first = long(90_000, "a");
        let second = long(90_000, "b");
        assert!(
            first.len() > WORTH_KEEPING,
            "the fixture has to be big enough"
        );

        let names = |tree: &Tree| tree.leaf_names().join(",");
        let one = remembered("t.nwk", &first).expect("a tree comes back");
        let again = remembered("t.nwk", &first).expect("and comes back again");
        assert_eq!(names(&one), names(&again), "the same text is the same tree");

        let other = remembered("t.nwk", &second).expect("a different text is read afresh");
        assert!(
            names(&other).starts_with('b'),
            "the same name with new contents must not answer with the old tree"
        );

        // Two of them stay, which is what a tanglegram needs: it hands over a
        // left tree and a right tree on every frame, and one slot would have
        // each evicting the other and never hitting. Asked from outside, a
        // miss and a hit both answer with the right tree, so the store itself
        // is what says which happened.
        let held = TREES.with(|kept| kept.borrow().len());
        assert_eq!(held, 2, "both trees are kept, not just the last");
        let back = remembered("t.nwk", &first).expect("the first is still held");
        assert!(
            names(&back).starts_with('a'),
            "and it is still the right one"
        );

        // And a small one is not kept, so nothing pays for a copy it will not
        // use.
        assert!(remembered("small.nwk", "((a:0.1,b:0.1):0.1,c:0.1);").is_none());
    }
    /// A sheet dropped on the page has to reach the canvas with the colours the
    /// figure would give it, or the page draws one picture and exports another.
    #[test]
    fn a_sheet_comes_back_as_the_colours_the_figure_would_draw() {
        const TREE: &str = "((a:1,b:1):1,c:1);";
        const SHEET: &str = "name\tplace\na\tValencia\nb\tValencia\nc\tLisbon\n";
        let mut input: Vec<u8> = Vec::new();
        fn push(out: &mut Vec<u8>, text: &str) {
            out.extend_from_slice(&(text.len() as u32).to_le_bytes());
            out.extend_from_slice(text.as_bytes());
        }
        push(&mut input, "t.nwk");
        push(&mut input, TREE);
        input.extend_from_slice(&0u32.to_le_bytes());
        input.extend_from_slice(&0u32.to_le_bytes());
        push(&mut input, "s.tsv");
        push(&mut input, SHEET);

        let out = positions(&input).expect("a tree and a sheet");
        let mut at = 1usize;
        let take = |at: &mut usize, out: &[u8]| {
            let value = u32::from_le_bytes(out[*at..*at + 4].try_into().unwrap());
            *at += 4;
            value
        };
        let word = |at: &mut usize, out: &[u8]| {
            let len = u32::from_le_bytes(out[*at..*at + 4].try_into().unwrap()) as usize;
            *at += 4;
            let text = String::from_utf8(out[*at..*at + len].to_vec()).unwrap();
            *at += len;
            text
        };
        let count = take(&mut at, &out) as usize;
        at += count * 20;
        let blob = take(&mut at, &out) as usize;
        at += blob;
        let tips = take(&mut at, &out) as usize;
        at += tips * 4;

        let columns = take(&mut at, &out) as usize;
        assert_eq!(columns, 1, "one column in the sheet, one column back");
        assert_eq!(word(&mut at, &out), "place");
        assert_eq!(word(&mut at, &out), "place");
        let levels = take(&mut at, &out) as usize;
        assert_eq!(levels, 2, "two places");
        let mut named = Vec::new();
        for _ in 0..levels {
            let value = word(&mut at, &out);
            let light = word(&mut at, &out);
            let dark = word(&mut at, &out);
            assert!(
                light.starts_with('#'),
                "a light colour that is not one: {light}"
            );
            assert!(
                dark.starts_with('#'),
                "a dark colour that is not one: {dark}"
            );
            let shape = word(&mut at, &out);
            assert_eq!(shape, "", "two places are drawn as cells, not shapes");
            named.push((value, light, dark));
        }
        let mut of = Vec::with_capacity(count);
        for _ in 0..count {
            of.push(take(&mut at, &out));
        }
        assert_eq!(at, out.len(), "the buffer is exactly as long as it says");

        // And the colours are the crate's own palette, in the order it hands
        // them out, rather than any this file chose.
        let light = karyon::Theme::light();
        let dark = karyon::Theme::dark();
        for (at, (_, pale, deep)) in named.iter().enumerate() {
            assert_eq!(
                pale,
                light.color(at),
                "level {at} is not the light palette's"
            );
            assert_eq!(deep, dark.color(at), "level {at} is not the dark palette's");
        }

        let tree = Tree::parse_newick(TREE).unwrap();
        let a = tree.node_named("a").unwrap();
        let b = tree.node_named("b").unwrap();
        let c = tree.node_named("c").unwrap();
        assert_ne!(of[a], u32::MAX, "a tip the sheet names carries nothing");
        assert_eq!(
            of[a], of[b],
            "two tips in one place are at different levels"
        );
        assert_ne!(of[a], of[c], "two places share a level");
        assert_eq!(named[of[a] as usize].0, "Valencia");
        assert_eq!(named[of[c] as usize].0, "Lisbon");
    }

    /// The coordinates a page flies over have to be the coordinates the crate
    /// The same buffer read the other way, which is the one the page has no
    /// other source for: an unrooted tree has no rows to sort by, so if the
    /// order of the terminals does not come over the wire it does not exist.
    #[test]
    fn the_rootless_layout_carries_what_rows_would_have() {
        const TREE: &str = "[&U] (((a:1,b:1):1,c:1):1,(d:1,e:1):1,f:1);";
        let mut input: Vec<u8> = Vec::new();
        fn push(out: &mut Vec<u8>, text: &str) {
            out.extend_from_slice(&(text.len() as u32).to_le_bytes());
            out.extend_from_slice(text.as_bytes());
        }
        push(&mut input, "u.nwk");
        push(&mut input, TREE);
        input.extend_from_slice(&0u32.to_le_bytes());
        input.extend_from_slice(&1u32.to_le_bytes());

        let out = positions(&input).expect("a tree this small lays out");
        assert_eq!(out[0], 1);
        let mut at = 1usize;
        let take = |at: &mut usize, out: &[u8]| {
            let value = u32::from_le_bytes(out[*at..*at + 4].try_into().unwrap());
            *at += 4;
            value
        };
        let count = take(&mut at, &out) as usize;
        let tree = Tree::parse_annotated_newick(TREE).unwrap();
        assert_eq!(count, tree.nodes().len());

        let mut x = Vec::with_capacity(count);
        for _ in 0..count {
            x.push(f32::from_le_bytes(out[at..at + 4].try_into().unwrap()));
            at += 4;
        }
        let mut y = Vec::with_capacity(count);
        for _ in 0..count {
            y.push(f32::from_le_bytes(out[at..at + 4].try_into().unwrap()));
            at += 4;
        }
        let mut toward = Vec::with_capacity(count);
        for _ in 0..count {
            toward.push(take(&mut at, &out));
        }
        for _ in 0..count * 2 {
            take(&mut at, &out);
        }
        let blob = take(&mut at, &out) as usize;
        at += blob;
        let tips = take(&mut at, &out) as usize;
        let mut order = Vec::with_capacity(tips);
        for _ in 0..tips {
            order.push(take(&mut at, &out) as usize);
        }
        assert_eq!(
            take(&mut at, &out),
            0,
            "no sheet was sent, so no strips come back"
        );
        assert_eq!(at, out.len(), "the buffer is exactly as long as it says");

        let laid = tree.unrooted(false);
        assert_eq!(order, laid.terminals, "the tip order is not the crate's");
        assert_eq!(tips, laid.terminals.len());
        for spot in &laid.spots {
            assert!((x[spot.node] as f64 - spot.x).abs() < 1e-5, "x moved");
            assert!((y[spot.node] as f64 - spot.y).abs() < 1e-5, "y moved");
            assert_eq!(
                toward[spot.node],
                spot.toward.map_or(u32::MAX, |at| at as u32),
                "what the branch hangs from moved"
            );
        }
        // Exactly one node has nothing to go toward, and it is the middle.
        let loose: Vec<usize> = (0..count)
            .filter(|node| toward[*node] == u32::MAX)
            .collect();
        assert_eq!(
            loose,
            vec![laid.centre],
            "the middle is not the only loose end"
        );
        // And what comes over the wire is not the rooted layout wearing a hat.
        let rooted = tree.layout(false);
        let same = rooted
            .iter()
            .all(|placement| (y[placement.node] as f64 - placement.row).abs() < 1e-5);
        assert!(!same, "the rootless layout came back as rows");
    }

    /// draws at, or the canvas and the figure are two different pictures. This
    /// takes the buffer apart again and checks it against what `Tree::layout`
    /// says, which is the one place the shape is decided.
    #[test]
    fn the_layout_buffer_says_what_the_crate_says() {
        const TREE: &str = "((a:0.5,b:0.25):0.25,c:1.0);";
        let mut input: Vec<u8> = Vec::new();
        fn push(out: &mut Vec<u8>, text: &str) {
            out.extend_from_slice(&(text.len() as u32).to_le_bytes());
            out.extend_from_slice(text.as_bytes());
        }
        push(&mut input, "t.nwk");
        push(&mut input, TREE);
        input.extend_from_slice(&0u32.to_le_bytes());

        let out = positions(&input).expect("a tree this small lays out");
        assert_eq!(out[0], 1, "the first byte says it worked");
        let mut at = 1usize;
        let take = |at: &mut usize, out: &[u8]| {
            let value = u32::from_le_bytes(out[*at..*at + 4].try_into().unwrap());
            *at += 4;
            value
        };
        let count = take(&mut at, &out) as usize;

        let tree = Tree::parse_newick(TREE).unwrap();
        assert_eq!(count, tree.nodes().len());

        let mut x = Vec::with_capacity(count);
        for _ in 0..count {
            x.push(f32::from_le_bytes(out[at..at + 4].try_into().unwrap()));
            at += 4;
        }
        let mut y = Vec::with_capacity(count);
        for _ in 0..count {
            y.push(f32::from_le_bytes(out[at..at + 4].try_into().unwrap()));
            at += 4;
        }
        let mut parent = Vec::with_capacity(count);
        for _ in 0..count {
            parent.push(take(&mut at, &out));
        }
        let mut start = Vec::with_capacity(count);
        for _ in 0..count {
            start.push(take(&mut at, &out) as usize);
        }
        let mut length = Vec::with_capacity(count);
        for _ in 0..count {
            length.push(take(&mut at, &out) as usize);
        }
        let blob = take(&mut at, &out) as usize;
        let names = out[at..at + blob].to_vec();
        at += blob;
        let names = &names[..];
        let tips = take(&mut at, &out) as usize;
        assert_eq!(
            tips, 0,
            "a rooted layout sends no tip order: the rows are one"
        );
        let strips = take(&mut at, &out) as usize;
        assert_eq!(strips, 0, "no sheet was sent, so no strips come back");
        assert_eq!(at, out.len(), "the buffer is exactly as long as it says");

        // Every coordinate is the one the crate worked out.
        for placement in tree.layout(false) {
            assert!(
                (x[placement.node] as f64 - placement.depth).abs() < 1e-5,
                "node {} depth",
                placement.node
            );
            assert!(
                (y[placement.node] as f64 - placement.row).abs() < 1e-5,
                "node {} row",
                placement.node
            );
        }
        // And so is every parent and every name.
        for (node, clade) in tree.nodes().iter().enumerate() {
            assert_eq!(parent[node], clade.parent.map_or(u32::MAX, |at| at as u32));
            let held =
                std::str::from_utf8(&names[start[node]..start[node] + length[node]]).unwrap();
            assert_eq!(
                held,
                clade.name.as_deref().unwrap_or(""),
                "node {node} name"
            );
        }

        // A cladogram is a different question and gives a different answer.
        let mut asked: Vec<u8> = Vec::new();
        push(&mut asked, "t.nwk");
        push(&mut asked, TREE);
        asked.extend_from_slice(&1u32.to_le_bytes());
        let flat = positions(&asked).expect("a cladogram lays out too");
        assert_ne!(flat, out, "asking for a cladogram changes the depths");
    }

    /// A request for [`figure`], packed the way a page packs one.
    fn ask(
        name: &str,
        theme: &str,
        background: &str,
        width: u32,
        region: &str,
        prefix: &str,
    ) -> Vec<u8> {
        let mut out: Vec<u8> = Vec::new();
        put_text(&mut out, name);
        put_text(&mut out, theme);
        put_text(&mut out, background);
        out.extend_from_slice(&width.to_le_bytes());
        put_text(&mut out, region);
        put_text(&mut out, prefix);
        out
    }

    /// A figure drawn with nothing asked of it but a theme.
    fn plain(name: &str, theme: &str) -> String {
        drawn(&ask(name, theme, "", 0, "", "")).unwrap_or_else(|error| panic!("{name}: {error}"))
    }

    /// What `assets/` holds for a figure, the file the examples wrote.
    fn committed_file(name: &str) -> String {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../assets")
            .join(format!("{name}.svg"));
        std::fs::read_to_string(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()))
    }

    /// The text between one `key` and the `end` after it, for every `key`.
    fn after<'a>(svg: &'a str, key: &str, end: char) -> Vec<&'a str> {
        svg.match_indices(key)
            .map(|(at, found)| {
                let rest = &svg[at + found.len()..];
                &rest[..rest.find(end).unwrap_or(rest.len())]
            })
            .collect()
    }

    /// The words a figure writes, tick labels included, in the order written.
    fn words(svg: &str) -> Vec<&str> {
        svg.split("<text")
            .skip(1)
            .filter_map(|piece| {
                let open = piece.find('>')?;
                let close = piece.find("</text>")?;
                piece.get(open + 1..close)
            })
            .collect()
    }

    #[test]
    fn every_committed_figure_is_listed_and_nothing_else_is() {
        let folder = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../assets");
        let on_disk: BTreeSet<String> = std::fs::read_dir(&folder)
            .expect("assets/ is where the figures are committed")
            .filter_map(|entry| {
                let name = entry.ok()?.file_name().into_string().ok()?;
                name.strip_suffix(".svg").map(str::to_string)
            })
            .collect();
        let listed: BTreeSet<String> = committed::FIGURES
            .iter()
            .map(|(name, _)| name.to_string())
            .collect();
        let unlisted: Vec<&String> = on_disk.difference(&listed).collect();
        let uncommitted: Vec<&String> = listed.difference(&on_disk).collect();
        assert!(
            unlisted.is_empty() && uncommitted.is_empty(),
            "committed and not listed: {unlisted:?}; listed and not committed: {uncommitted:?}"
        );
        assert_eq!(
            listed.len(),
            committed::FIGURES.len(),
            "a name listed twice"
        );
        assert!(
            committed::FIGURES
                .windows(2)
                .all(|pair| pair[0].0 < pair[1].0),
            "the list is not sorted by name"
        );
    }

    /// The claim the whole arrangement rests on: the page and the file are one
    /// figure. A figure asked for in light with nothing else changed is the
    /// file CI holds the examples to, byte for byte.
    #[test]
    fn asked_for_nothing_a_figure_is_the_file_it_stands_in_for() {
        for (name, _) in committed::FIGURES {
            let svg = plain(name, "light");
            let file = committed_file(name);
            if svg != file {
                let parted = svg
                    .bytes()
                    .zip(file.bytes())
                    .position(|(one, other)| one != other)
                    .unwrap_or(svg.len().min(file.len()));
                panic!(
                    "{name} is not assets/{name}.svg: they part at byte {parted} of {}",
                    file.len()
                );
            }
        }
    }

    #[test]
    fn every_figure_draws_in_both_themes_and_takes_the_one_it_is_given() {
        let light_palette = Theme::light().palette;
        for (name, _) in committed::FIGURES {
            let light = plain(name, "light");
            let dark = plain(name, "dark");
            for svg in [&light, &dark] {
                assert!(
                    svg.starts_with("<svg ") && svg.ends_with("</svg>"),
                    "{name}"
                );
            }
            // The one that exists to show one theme keeps it, and every other
            // one is drawn in the page's.
            let keeps = *name == "example-dark";
            assert_eq!(light == dark, keeps, "{name}: the theme asked for");
            if keeps {
                continue;
            }
            // Every page in it is dark, the sheet's own and each panel's: a
            // panel that kept the light theme paints a white rectangle in the
            // middle of a dark sheet.
            let pages = after(&dark, r#"<rect x="0" y="0" width=""#, '/');
            assert!(!pages.is_empty(), "{name} paints no page");
            for page in pages {
                assert!(
                    page.ends_with(&format!(r#"fill="{}""#, Theme::dark().background)),
                    "{name} in dark has a page that is not: {page}"
                );
            }
            // Not one of the light palette's colours is left in a dark figure,
            // which is what says that no colour in it was written down as a
            // literal the theme could not reach.
            for colour in &light_palette {
                assert!(
                    !dark.contains(colour.as_str()),
                    "{name} in dark still draws {colour}"
                );
            }
        }
    }

    #[test]
    fn a_region_half_as_wide_moves_the_figure_and_nothing_else_moves() {
        for (name, build) in committed::FIGURES {
            let whole = plain(name, "light");
            match build(&Theme::light(), None, None).region().cloned() {
                Some(own) => {
                    let half =
                        Region::new(own.seq(), own.start(), own.start() + (own.len() / 2).max(1))
                            .unwrap();
                    let moved = drawn(&ask(name, "light", "", 0, &half.to_string(), ""))
                        .unwrap_or_else(|error| panic!("{name} over {half}: {error}"));
                    assert!(
                        after(&moved, "viewBox=\"", '"')[0] != after(&whole, "viewBox=\"", '"')[0]
                            || words(&moved) != words(&whole),
                        "{name} over {half} is drawn as it is over {own}"
                    );
                }
                None => {
                    // A drawing with no window along a genome has none to
                    // move, so a region asked of it changes nothing at all.
                    let asked = drawn(&ask(name, "light", "", 0, "chr1:1-100", ""))
                        .unwrap_or_else(|error| panic!("{name}: {error}"));
                    assert_eq!(asked, whole, "{name} has no window and moved one anyway");
                }
            }
        }
    }

    /// Moving the window moves what is looked at, not what is there. The
    /// close-up is the overview's own data over sixty of its bases, so the
    /// overview moved onto those sixty has to spell out the same sequence: data
    /// laid from the left edge of whatever window is asked for would spell the
    /// first sixty bases instead, and look just as plausible.
    #[test]
    fn a_window_moved_over_the_overview_reads_the_bases_the_close_up_reads() {
        let bases = |svg: &str| -> String {
            words(svg)
                .into_iter()
                .filter(|word| matches!(*word, "A" | "C" | "G" | "T"))
                .collect()
        };
        let close = plain("example-zoom", "light");
        let window = committed::builder("example-zoom").unwrap()(&Theme::light(), None, None)
            .region()
            .unwrap()
            .to_string();
        let moved = drawn(&ask("example", "light", "", 0, &window, "")).unwrap();
        assert_eq!(
            bases(&close).len(),
            60,
            "the close-up spells its sixty bases"
        );
        assert_eq!(bases(&moved), bases(&close), "over {window}");
    }

    #[test]
    fn a_width_is_taken_by_a_stack_of_tracks_and_by_nothing_else() {
        for (name, build) in committed::FIGURES {
            let whole = plain(name, "light");
            let narrow = drawn(&ask(name, "light", "", 700, "", ""))
                .unwrap_or_else(|error| panic!("{name}: {error}"));
            // A figure is the one drawing that has a plotting area to line up,
            // and the one that has a width of its own.
            if build(&Theme::light(), None, None)
                .content_anchor()
                .is_some()
            {
                assert_eq!(after(&narrow, " width=\"", '"')[0], "700", "{name}");
            } else {
                assert_eq!(narrow, whole, "{name} has no width and changed anyway");
            }
        }
    }

    #[test]
    fn a_background_is_the_page_under_the_figure_and_under_every_panel() {
        let dark = Theme::dark().background;
        for name in [
            "example-genomewide",
            "example-circular",
            "gallery",
            "example-maps",
        ] {
            let svg = drawn(&ask(name, "dark", "#1e2129", 0, "", ""))
                .unwrap_or_else(|error| panic!("{name}: {error}"));
            assert!(svg.contains(r##"fill="#1e2129""##), "{name}");
            assert!(
                !svg.contains(&dark),
                "{name} still paints the theme's own page"
            );
        }
    }

    #[test]
    fn a_prefix_reaches_every_id_in_every_figure() {
        for (name, _) in committed::FIGURES {
            let svg = drawn(&ask(name, "light", "", 0, "", "f7-"))
                .unwrap_or_else(|error| panic!("{name}: {error}"));
            let written = after(&svg, " id=\"", '"');
            for id in &written {
                assert!(id.starts_with("f7-"), "{name} wrote the id {id}");
            }
            for id in after(&svg, "url(#", ')') {
                assert!(id.starts_with("f7-"), "{name} points at {id}");
                assert!(
                    written.contains(&id),
                    "{name} points at {id}, which is not there"
                );
            }
            // Going inside a page, the figure itself does not name itself.
            let root = &svg[..svg.find('>').unwrap()];
            assert!(!root.contains("aria-labelledby"), "{name}: {root}");
        }
    }

    #[test]
    fn the_list_says_which_figures_move_and_over_what() {
        let body = catalogue();
        let mut at = &body[..];
        assert_eq!(number(&mut at), Some(committed::FIGURES.len()));
        for (name, build) in committed::FIGURES {
            assert_eq!(text(&mut at).as_deref(), Some(*name));
            let (moves, rest) = at.split_first().expect("a byte for whether it moves");
            at = rest;
            let region = text(&mut at).expect("a region, empty or not");
            let own = build(&Theme::light(), None, None)
                .region()
                .map(|region| region.to_string());
            assert_eq!(*moves == 1, own.is_some(), "{name}");
            assert_eq!(region, own.unwrap_or_default(), "{name}");
            // Handed back as it is, the region draws the file.
            if *moves == 1 {
                let svg = drawn(&ask(name, "light", "", 0, &region, "")).unwrap();
                assert!(
                    svg == committed_file(name),
                    "{name} over {region} is not the file"
                );
            }
        }
        assert!(at.is_empty(), "the list is exactly as long as it says");

        // And the export hands back that body, framed the way render's is.
        let packed = figures(std::ptr::null(), 0);
        // Safety: the pointer came from `figures` on the line above and is
        // freed by its length once read, which is what the page does too.
        let (ok, read) = unsafe {
            let ok = *packed;
            let len = u32::from_le_bytes(
                std::slice::from_raw_parts(packed.add(1), 4)
                    .try_into()
                    .unwrap(),
            ) as usize;
            let read = std::slice::from_raw_parts(packed.add(5), len).to_vec();
            dealloc(packed, 5 + len);
            (ok, read)
        };
        assert_eq!(ok, 1);
        assert_eq!(read, body);
    }

    #[test]
    fn one_figure_answers_with_its_own_entry_of_the_list() {
        // The same bytes as its entry in `figures`, for a figure that moves and
        // for one that does not, and a name nobody committed is a message.
        let body = catalogue();
        let mut at = &body[..];
        number(&mut at).unwrap();
        let mut entries = BTreeMap::new();
        for _ in committed::FIGURES {
            let name = text(&mut at).unwrap();
            let start = at;
            let (_, rest) = at.split_first().unwrap();
            at = rest;
            text(&mut at).unwrap();
            entries.insert(name, start[..start.len() - at.len()].to_vec());
        }
        let ask_region = |name: &str| {
            let mut input = Vec::new();
            put_text(&mut input, name);
            // Safety: the pointers are this module's own, used and freed the
            // way the page uses and frees them.
            unsafe {
                let into = alloc(input.len());
                std::ptr::copy_nonoverlapping(input.as_ptr(), into, input.len());
                let out = figure_region(into, input.len());
                dealloc(into, input.len());
                let ok = *out;
                let len = u32::from_le_bytes(
                    std::slice::from_raw_parts(out.add(1), 4)
                        .try_into()
                        .unwrap(),
                ) as usize;
                let read = std::slice::from_raw_parts(out.add(5), len).to_vec();
                dealloc(out, 5 + len);
                (ok, read)
            }
        };
        for name in ["example-genomewide", "example-circular"] {
            let (ok, read) = ask_region(name);
            assert_eq!(ok, 1, "{name}");
            assert_eq!(&read, &entries[name], "{name}");
        }
        let (ok, read) = ask_region("example-nothing");
        assert_eq!(ok, 0);
        assert!(String::from_utf8(read).unwrap().contains("example-nothing"));
    }

    #[test]
    fn a_figure_comes_back_through_the_pointers_a_page_uses() {
        let input = ask("example-zoom", "dark", "", 640, "", "zoom-");
        // Safety: every pointer here is one this module handed out, written
        // within its length and freed by it, in the order the page does it.
        let (ok, svg) = unsafe {
            let into = alloc(input.len());
            std::ptr::copy_nonoverlapping(input.as_ptr(), into, input.len());
            let out = figure(into, input.len());
            dealloc(into, input.len());
            let ok = *out;
            let len = u32::from_le_bytes(
                std::slice::from_raw_parts(out.add(1), 4)
                    .try_into()
                    .unwrap(),
            ) as usize;
            let svg =
                String::from_utf8(std::slice::from_raw_parts(out.add(5), len).to_vec()).unwrap();
            dealloc(out, 5 + len);
            (ok, svg)
        };
        assert_eq!(ok, 1, "{svg}");
        assert!(svg.starts_with(r#"<svg xmlns="http://www.w3.org/2000/svg" width="640" "#));
        assert!(svg.contains(&Theme::dark().background));
        assert!(svg.contains(r#"id="zoom-karyon-clip-0""#));
    }

    #[test]
    fn a_request_that_makes_no_sense_comes_back_as_a_message() {
        let refused = |input: Vec<u8>| drawn(&input).unwrap_err();
        assert!(
            refused(ask("example-nothing", "light", "", 0, "", "")).contains("no committed figure")
        );
        assert!(refused(ask("example", "sepia", "", 0, "", "")).contains("light or dark"));
        assert!(
            refused(ask("example", "light", "red\" onload=\"x", 0, "", ""))
                .contains("not a colour")
        );
        assert!(refused(ask("example", "light", "", 0, "chr1", "")).contains("chr1"));
        assert!(refused(ask("example", "light", "", 0, "", "a b")).contains("id prefix"));
        assert!(
            refused(ask("example", "light", "", 100_001, "", "")).contains("wider than any page")
        );
        // Cut anywhere, a request is a message and never a panic.
        let whole = ask("example", "light", "", 0, "", "p-");
        for cut in 0..whole.len() {
            let error = drawn(&whole[..cut]).unwrap_err();
            assert!(error.contains("shape this expects"), "cut {cut}: {error}");
        }
    }

    /// The version the examples are linted against here is a copy of the one
    /// the library promises, so the two are compared rather than trusted: a
    /// root Cargo.toml that moved on without this would have Clippy here asking
    /// the examples for functions the library cannot use yet, or not asking for
    /// ones it can.
    #[test]
    fn the_examples_are_linted_here_against_the_version_the_library_promises() {
        let quoted = |text: &str, key: &str| -> Option<String> {
            let at = text.find(key)? + key.len();
            let rest = &text[at..];
            let open = rest.find('"')? + 1;
            let close = rest[open..].find('"')? + open;
            Some(rest[open..close].to_string())
        };
        let manifest = std::fs::read_to_string(
            std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../Cargo.toml"),
        )
        .unwrap();
        let promised = quoted(&manifest, "\nrust-version").expect("the library states a version");
        let linted = quoted(include_str!("lib.rs"), "#[clippy::msrv").expect("the attribute");
        assert_eq!(linted, promised);
    }

    /// The width limit is a second copy of the command line's, so the two are
    /// checked against each other rather than trusted to agree.
    #[test]
    fn the_widest_figure_is_the_widest_the_command_line_draws() {
        let argv = |width: usize| -> Vec<String> {
            ["chr1:1-200", "--coverage", "d.bg", "--width"]
                .iter()
                .map(|word| word.to_string())
                .chain([width.to_string()])
                .collect()
        };
        assert!(args::parse(&argv(MAX_WIDTH)).is_ok());
        assert!(args::parse(&argv(MAX_WIDTH + 1)).is_err());
    }
}
