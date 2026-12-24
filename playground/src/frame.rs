//! The buffers a page and a module hand each other, one way for every module.
//!
//! Compiled into each of them: the playground's own, and the PDF writer in
//! `examples/karyon_pdf.rs`, which is a second module a page fetches.

/// Hands the caller a buffer of `len` bytes to write into.
///
/// # Safety
///
/// The pointer is only valid until it is passed to [`dealloc`] with the same
/// length. Writing past `len` is the caller's own undefined behaviour.
#[no_mangle]
pub extern "C" fn alloc(len: usize) -> *mut u8 {
    let mut buffer = Vec::with_capacity(len);
    let ptr = buffer.as_mut_ptr();
    std::mem::forget(buffer);
    ptr
}

/// Gives back a buffer [`alloc`] handed out, or an answer from any of the others.
///
/// # Safety
///
/// `ptr` must be one this module returned and `len` the length it was made
/// with, and neither may be used again afterwards.
#[no_mangle]
pub unsafe extern "C" fn dealloc(ptr: *mut u8, len: usize) {
    if !ptr.is_null() && len > 0 {
        drop(Vec::from_raw_parts(ptr, 0, len));
    }
}

/// Packs an answer into the buffer shape the caller reads.
pub fn answer(ok: bool, body: &str) -> *mut u8 {
    framed(ok, body.as_bytes())
}

/// Packs any bytes into that shape: the flag, the length, and the bytes.
pub fn framed(ok: bool, bytes: &[u8]) -> *mut u8 {
    let mut out = Vec::with_capacity(5 + bytes.len());
    out.push(u8::from(ok));
    out.extend_from_slice(&(bytes.len() as u32).to_le_bytes());
    out.extend_from_slice(bytes);
    let ptr = out.as_mut_ptr();
    std::mem::forget(out);
    ptr
}
