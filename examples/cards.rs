//! The small figures the gallery's cards show, one for each plot.
//!
//! ```text
//! cargo run --example cards -- docs/assets/cards
//! ```
//!
//! Each is drawn at the width of a card, light and dark, on the colour of the
//! page it sits on. A card used to show a corner of a figure made for a page:
//! half a title, the left end of a track, and the same corner on three cards
//! whose plots shared a figure.
//!
//! These are the plots the command line has no example file for. The others
//! are drawn from the site's own files by `docs/data/draw.sh`, into
//! `docs/assets/start`.
//!
//! **When a plot is added to the gallery, give its card a figure here** or a
//! line there.

use std::env;
use std::fs;
use std::path::PathBuf;

use karyon::Theme;

#[path = "figures/cards.rs"]
mod figures;

fn main() -> std::io::Result<()> {
    let out = env::args()
        .nth(1)
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("."));
    fs::create_dir_all(&out)?;

    // The page's two backgrounds, as `docs/data/draw.sh` has them.
    let mut light = Theme::light();
    light.background = "#fbfaff".into();
    let mut dark = Theme::dark();
    dark.background = "#0d0822".into();
    for (theme, ending) in [(&light, ""), (&dark, "-dark")] {
        for (name, card) in figures::cards(theme) {
            let file = out.join(format!("{name}{ending}.svg"));
            fs::write(file, card.to_svg_with_id_prefix(""))?;
        }
    }
    Ok(())
}
