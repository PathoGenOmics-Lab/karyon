//! The PDF writer, as a module of its own.
//!
//! A PDF carries the letters it is set in, so the writer carries the faces
//! they are cut from, and they are two fifths of the size of everything else
//! the site runs. Few readers save a PDF and every one of them draws a
//! figure, so this is fetched when a PDF is asked for and not before.
//!
//! An example rather than a crate because it is built beside the playground,
//! from the same lock file, with one word more on the command:
//!
//! ```text
//! cargo build --release --target wasm32-unknown-unknown --lib --examples
//! ```

#[path = "../src/frame.rs"]
mod frame;

/// Turns a figure a page holds into a PDF, as `-o figure.pdf` writes one.
///
/// Returns a buffer in the shape every export of the playground returns: the
/// file's bytes, or why there is not one.
///
/// # Safety
///
/// `ptr` and `len` must describe a buffer holding an SVG the playground drew,
/// as its text, and nothing else.
#[no_mangle]
pub unsafe extern "C" fn pdf(ptr: *const u8, len: usize) -> *mut u8 {
    let input = std::slice::from_raw_parts(ptr, len);
    match made(input) {
        Some(bytes) => frame::framed(true, &bytes),
        None => frame::answer(false, "that is not a figure this page drew"),
    }
}

/// The whole of what [`pdf`] does, with the pointer already gone.
fn made(input: &[u8]) -> Option<Vec<u8>> {
    let svg = std::str::from_utf8(input).ok()?;
    karyon::Pdf::from_svg(svg).map(|made| made.bytes)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_figure_is_made_a_pdf_and_nothing_else_is() {
        let svg = karyon::plot("c1:1-1000")
            .unwrap()
            .add_coverage(vec![30.0; 1000])
            .to_svg();
        assert!(made(svg.as_bytes()).unwrap().starts_with(b"%PDF-1.4"));
        assert!(made(b"not a figure").is_none());
        assert!(made(&[0xff, 0xfe]).is_none());
    }
}
