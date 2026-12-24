use super::*;
use crate::figure::Figure;
use crate::region::Region;

fn tree() -> Tree {
    Tree::parse_newick("((A:0.1,B:0.2)0.9:0.3,(C:0.15,D:0.05):0.2);").unwrap()
}

/// A colour of the light theme's palette, which is what a figure drawn with
/// no theme set hands out.
fn colour(index: usize) -> String {
    Theme::light().color(index).to_string()
}

fn region() -> Region {
    Region::new("tree", 0, 1).unwrap()
}

/// A setting by name, for the tests that write it before something and after
/// it and compare the two figures.
type Setting = (&'static str, fn(TreeTrack) -> TreeTrack);

/// One track on a figure of its own, for the tests that draw a track two ways
/// and compare what comes out.
fn drawn(track: TreeTrack) -> String {
    Figure::new(region())
        .width(640.0)
        .show_region_label(false)
        .push(track)
        .to_svg()
}

#[test]
fn a_row_cap_collapses_until_the_tree_fits_and_keeps_every_tip() {
    // The point of collapsing rather than cutting the list: a pileup that
    // meets its cap counts the reads it left out, and a tree cannot, because
    // a tip is not interchangeable with the tip below it.
    let tree = balanced(64);
    let rows = |cap: Option<usize>| {
        let svg = Figure::new(Region::new("phylo", 0, 1).unwrap())
            .push(TreeTrack::new(tree.clone()).max_rows(cap))
            .to_svg();
        let mut drawn = 0usize;
        let mut held = 0usize;
        for piece in svg.split("<text").skip(1) {
            let body = piece
                .split('>')
                .nth(1)
                .unwrap_or("")
                .split('<')
                .next()
                .unwrap_or("");
            // A collapsed clade says how many tips it stands for, either as
            // "NAME (12 tips)" when the clade is named or "t0 +11 more" when
            // it is not and the first tip has to speak for it.
            let folded = body
                .rfind(" (")
                .map(|open| (open + 2, 0usize))
                .or_else(|| body.rfind(" +").map(|open| (open + 2, 1usize)));
            if let Some((start, extra)) = folded {
                if let Some(count) = body[start..]
                    .split(' ')
                    .next()
                    .and_then(|word| word.replace(',', "").parse::<usize>().ok())
                {
                    drawn += 1;
                    held += count + extra;
                    continue;
                }
            }
            if body.starts_with('t') && body[1..].chars().all(|c| c.is_ascii_digit()) {
                drawn += 1;
                held += 1;
            }
        }
        (drawn, held)
    };

    assert_eq!(
        rows(None),
        (64, 64),
        "no cap draws every tip on its own row"
    );
    for cap in [8usize, 16, 32] {
        let (drawn, held) = rows(Some(cap));
        assert_eq!(drawn, cap, "a cap of {cap} should draw {cap} rows");
        assert_eq!(held, 64, "a cap of {cap} lost tips: {held} of 64");
    }
}

#[test]
fn a_row_cap_bounds_a_height_nothing_else_could_bound() {
    let tree = balanced(512);
    let height = |cap: Option<usize>| {
        TreeTrack::new(tree.clone())
            .max_rows(cap)
            .height(&Scale::new(
                &Region::new("phylo", 0, 1).unwrap(),
                0.0,
                900.0,
            ))
    };
    // row_height floors at 2.0, so without a cap this is the least tall the
    // tree can be drawn, and it is still several screens.
    assert!(
        height(None) > 1000.0,
        "512 tips is a tall figure: {}",
        height(None)
    );
    assert!(height(Some(40)) < height(None) / 4.0);
    assert!(height(Some(40)) < height(Some(200)));
}

#[test]
fn a_row_cap_is_worked_out_against_the_tree_it_draws_whatever_the_order() {
    // The cap folded clades when it was called, against the tree and the hand
    // folds as they stood then. A reroot written after it kept the folds of
    // the shape it replaced, and those are the wrong clades once the tree
    // hangs from somewhere else; a `collapse` written after it folded one
    // clade more on top of a tree already fitted to the cap; and
    // `max_rows(None)` written after it lifted the cap and kept every fold.
    let tree = balanced(16);
    let clade = |first: &str, last: &str| {
        let ends = [
            tree.node_named(first).unwrap(),
            tree.node_named(last).unwrap(),
        ];
        tree.mrca(&ends).unwrap()
    };
    let (first_four, middle_four) = (clade("t0", "t3"), clade("t8", "t11"));
    let track = || TreeTrack::new(tree.clone());
    for (setting, before, after) in [
        (
            "reroot",
            drawn(track().reroot(first_four).max_rows(Some(6))),
            drawn(track().max_rows(Some(6)).reroot(first_four)),
        ),
        (
            "collapse",
            drawn(track().collapse(middle_four).max_rows(Some(6))),
            drawn(track().max_rows(Some(6)).collapse(middle_four)),
        ),
        (
            "max_rows(None)",
            drawn(track().max_rows(None)),
            drawn(track().max_rows(Some(6)).max_rows(None)),
        ),
    ] {
        assert_eq!(
            before, after,
            "{setting} written before the cap, then after it"
        );
    }
}

/// A balanced tree of `tips` leaves named t0 upwards, for the cap tests.
fn balanced(tips: usize) -> Tree {
    let mut level: Vec<String> = (0..tips).map(|i| format!("t{i}:0.1")).collect();
    while level.len() > 1 {
        level = level
            .chunks(2)
            .map(|pair| {
                if pair.len() == 2 {
                    format!("({},{}):0.1", pair[0], pair[1])
                } else {
                    pair[0].clone()
                }
            })
            .collect();
    }
    let root = level[0].rsplit_once(':').map(|(head, _)| head).unwrap();
    Tree::parse_newick(&format!("{root};")).unwrap()
}

#[test]
fn a_clade_of_one_is_one_tip() {
    // Four places in this module counted tips and all four wrote "1 tips".
    // Every assertion in this file used a clade of two, so none of them
    // ever saw it.
    let tree = Tree::parse_newick("((ONLY:0.1):0.2,(A:0.1,B:0.1,C:0.1):0.2,OUT:0.4);").unwrap();
    let of_size = |want: usize| {
        (0..tree.nodes().len())
            .find(|node| !tree.nodes()[*node].is_leaf() && tree.clade_size(*node) == want)
            .unwrap_or_else(|| panic!("no clade of {want}"))
    };
    let svg = |node: usize| {
        Figure::new(Region::new("phylo", 0, 1).unwrap())
            .push(TreeTrack::new(tree.clone()).collapse(node))
            .to_svg()
    };
    assert!(
        svg(of_size(1)).contains("(1 tip)"),
        "a clade of one is one tip"
    );
    assert!(!svg(of_size(1)).contains("1 tips"));
    assert!(svg(of_size(3)).contains("(3 tips)"));
}

#[test]
fn a_tip_name_shrinks_with_the_row_it_sits_on() {
    // The help for --row-height promises this in as many words, and both
    // the gutter measurement and the drawing have to agree on the size or
    // the gutter is held open for text that is no longer that big.
    let tree = Tree::parse_newick("((one:0.1,two:0.1):0.2,(three:0.1,four:0.1):0.2);").unwrap();
    let drawn = |row_height: f64| {
        Figure::new(Region::new("phylo", 0, 1).unwrap())
            .push(TreeTrack::new(tree.clone()).row_height(row_height))
            .to_svg()
    };
    assert!(
        drawn(2.0).contains(r#"font-size="2""#),
        "a two pixel row wants a two pixel name"
    );
    assert!(drawn(6.0).contains(r#"font-size="6""#));
    // And it stops shrinking upwards: a tall row keeps the theme's size.
    assert!(!drawn(40.0).contains(r#"font-size="40""#));
}

#[test]
fn height_follows_the_leaf_count() {
    let scale = Scale::new(&region(), 0.0, 100.0);
    // Without the scale bar, whose room is not a row.
    assert_eq!(
        TreeTrack::new(tree()).show_scale_bar(false).height(&scale),
        4.0 * 15.0
    );
    assert_eq!(
        TreeTrack::new(tree())
            .row_height(20.0)
            .show_scale_bar(false)
            .height(&scale),
        4.0 * 20.0
    );
}

#[test]
fn every_branch_and_every_riser_is_drawn() {
    let svg = Figure::new(region())
        .show_region_label(false)
        .push(
            TreeTrack::new(tree())
                .show_tips(false)
                .show_scale_bar(false),
        )
        .to_svg();
    // Six branches, since the root has none, and three risers: one for
    // each pair of tips and one joining those two pairs at the root.
    assert_eq!(svg.matches("<line").count(), 9);
}

#[test]
fn tip_names_are_drawn_when_asked_for() {
    let svg = Figure::new(region())
        .show_region_label(false)
        .push(TreeTrack::new(tree()).show_scale_bar(false))
        .to_svg();
    for tip in ["A", "B", "C", "D"] {
        assert!(svg.contains(&format!(">{tip}</text>")), "missing {tip}");
    }
}

#[test]
fn a_leaf_is_named_on_its_own_branch_when_its_label_is_not_drawn() {
    let svg = Figure::new(region())
        .show_region_label(false)
        .push(
            TreeTrack::new(tree())
                .show_tips(false)
                .show_scale_bar(false),
        )
        .to_svg();
    for tip in ["A", "B", "C", "D"] {
        assert!(svg.contains(&format!("<title>{tip}</title>")), "{svg}");
    }
    // One of the two clades carries a support value and the other does
    // not, so only one of them opens a group.
    assert!(svg.contains("<title>clade support 0.9</title>"), "{svg}");
    assert_eq!(svg.matches("clade support").count(), 1);
    assert_eq!(svg.matches("<title>").count(), 5);
    assert_eq!(svg.matches("<g>").count(), 5);
}

#[test]
fn a_tip_whose_label_is_drawn_is_not_named_a_second_time() {
    // The label sits four pixels from the branch, at a width the track
    // reserved for it, so it is never clipped. A tooltip carrying that
    // same string is the pointer answering with what is already on screen.
    let svg = Figure::new(region())
        .show_region_label(false)
        .push(TreeTrack::new(tree()).show_scale_bar(false))
        .to_svg();
    for tip in ["A", "B", "C", "D"] {
        assert!(svg.contains(&format!(">{tip}</text>")), "the label, {svg}");
        assert!(
            !svg.contains(&format!("<title>{tip}</title>")),
            "the same string twice, {svg}"
        );
    }
    // The clade support is the one thing no label carries, so it stays.
    assert!(svg.contains("<title>clade support 0.9</title>"), "{svg}");
    assert_eq!(svg.matches("<title>").count(), 1);
}

#[test]
fn support_can_be_encoded_visibly_and_filtered_without_losing_tooltips() {
    for track in [
        TreeTrack::new(tree()),
        TreeTrack::new(tree()).circular(),
        TreeTrack::new(tree()).unrooted(),
    ] {
        let visible = Figure::new(region())
            .width(540.0)
            .show_region_label(false)
            .push(
                track
                    .clone()
                    .support_style(SupportStyle::SymbolsAndLabels)
                    .support_threshold(80.0),
            )
            .to_svg();
        assert!(visible.contains(">0.9</text>"), "{visible}");
        assert!(visible.contains("clade support 0.9"), "{visible}");

        let filtered = Figure::new(region())
            .width(540.0)
            .show_region_label(false)
            .push(
                track
                    .support_style(SupportStyle::SymbolsAndLabels)
                    .support_threshold(0.95),
            )
            .to_svg();
        assert!(!filtered.contains(">0.9</text>"), "{filtered}");
        assert!(filtered.contains("clade support 0.9"), "{filtered}");
    }
}

#[test]
fn support_is_read_out_of_a_hundred_for_the_whole_tree_or_not_at_all() {
    // A bootstrap out of a hundred, with the (C,D) split found in one
    // replicate. Read value by value, that 1 was full support: drawn at the
    // largest size and printed past a threshold of 70.
    let percent =
        Tree::parse_newick("((A:0.1,B:0.1)100:0.2,((C:0.1,D:0.1)1:0.1,E:0.2)45:0.2);").unwrap();
    // The same shape with support written as fractions, where 1 is full.
    let fraction =
        Tree::parse_newick("((A:0.1,B:0.1)1:0.2,((C:0.1,D:0.1)0.5:0.1,E:0.2)0.45:0.2);").unwrap();
    let largest = |svg: &str| {
        let radii: Vec<f64> = svg
            .split("<circle")
            .skip(1)
            .filter_map(|circle| circle.split("r=\"").nth(1)?.split('"').next()?.parse().ok())
            .collect();
        let most = radii.iter().copied().fold(f64::MIN, f64::max);
        radii.iter().filter(|radius| **radius == most).count()
    };
    for (tree, threshold, full, weak) in [(percent, 70.0, "100", "1"), (fraction, 0.7, "1", "0.5")]
    {
        for track in [
            TreeTrack::new(tree.clone()),
            TreeTrack::new(tree.clone()).circular(),
            TreeTrack::new(tree.clone()).unrooted(),
        ] {
            let draw = |track: TreeTrack| {
                Figure::new(region())
                    .width(540.0)
                    .show_region_label(false)
                    .push(track)
                    .to_svg()
            };
            let labelled = draw(
                track
                    .clone()
                    .support_style(SupportStyle::SymbolsAndLabels)
                    .support_threshold(threshold),
            );
            assert!(labelled.contains(&format!(">{full}</text>")), "{labelled}");
            assert!(!labelled.contains(&format!(">{weak}</text>")), "{labelled}");
            // Every support drawn, only the one fully supported clade is
            // drawn at the largest size.
            let sized = draw(track.support_style(SupportStyle::Symbols));
            assert_eq!(largest(&sized), 1, "{sized}");
        }
    }
}

#[test]
fn branch_event_labels_are_direct_exact_and_projection_independent() {
    let event_tree = Tree::parse_annotated_newick(
        "((A[&event=S_D614G]:0.8,B:0.8)0.95:0.8,C[&event=N_R203K]:1.6);",
    )
    .unwrap();
    for track in [
        TreeTrack::new(event_tree.clone()),
        TreeTrack::new(event_tree.clone()).circular(),
        TreeTrack::new(event_tree.clone()).unrooted(),
    ] {
        let svg = Figure::new(region())
            .width(640.0)
            .show_region_label(false)
            .push(track.branch_labels("event").branch_label_size(6.0))
            .to_svg();
        for event in ["S_D614G", "N_R203K"] {
            assert!(svg.contains(&format!(">{event}</text>")), "{svg}");
            assert!(svg.contains(&format!("event {event}")), "{svg}");
        }
        assert_eq!(svg.matches(">S_D614G</text>").count(), 1, "{svg}");
    }
}

#[test]
fn a_branch_label_size_counts_the_same_written_before_the_labels_or_after_them() {
    // `branch_labels` started its labels afresh at eight pixels, so a size
    // written before it was dropped without a word.
    let source = "((A[&event=S_D614G]:0.8,B:0.8)0.95:0.8,C[&event=N_R203K]:1.6);";
    for projection in [
        TreeProjection::Rectangular,
        TreeProjection::Circular,
        TreeProjection::Unrooted,
    ] {
        let track =
            || TreeTrack::new(Tree::parse_annotated_newick(source).unwrap()).projection(projection);
        let before = drawn(track().branch_label_size(11.0).branch_labels("event"));
        let after = drawn(track().branch_labels("event").branch_label_size(11.0));
        assert_ne!(
            after,
            drawn(track().branch_labels("event")),
            "the size changes nothing to compare in {projection:?}"
        );
        assert_eq!(
            before, after,
            "the size written before the labels, then after them, in {projection:?}"
        );
    }
}

#[test]
fn dnds_is_direct_diverging_and_projection_independent() {
    let source = concat!(
        "((A[&omega=0.2,p=0.01]:0.8,B:0.8)",
        "AB[&omega=5,p=0.03]:0.6,",
        "C[&omega=1,p=0.4]:1.4);"
    );
    for track in [
        TreeTrack::new(Tree::parse_annotated_newick(source).unwrap()),
        TreeTrack::new(Tree::parse_annotated_newick(source).unwrap()).circular(),
        TreeTrack::new(Tree::parse_annotated_newick(source).unwrap()).unrooted(),
    ] {
        let svg = Figure::new(region())
            .width(720.0)
            .show_region_label(false)
            .push(
                track
                    .show_tips(false)
                    .dnds("omega")
                    .dnds_significance("p", 0.05),
            )
            .to_svg();
        assert!(
            svg.contains("dN/dS ω 0.2 (purifying); p 0.01 (≤ 0.05)"),
            "{svg}"
        );
        assert!(
            svg.contains("dN/dS ω 5 (diversifying); p 0.03 (≤ 0.05)"),
            "{svg}"
        );
        assert!(
            svg.contains("dN/dS ω 1 (approximately neutral); p 0.4 (&gt; 0.05)"),
            "{svg}"
        );
        assert!(
            svg.contains("<title>B; dN/dS missing</title>"),
            "an ancestor's omega must not be copied onto B: {svg}"
        );
        assert!(svg.contains(&format!("stroke=\"{}\"", colour(0))), "{svg}");
        assert!(svg.contains(&format!("stroke=\"{}\"", colour(1))), "{svg}");
        assert!(svg.contains("stroke-width=\"2.22\""), "{svg}");
        assert!(svg.contains("stroke-dasharray=\"1.5 3\""), "{svg}");
        for label in ["purifying", "near neutral", "diversifying", "missing"] {
            assert!(svg.contains(&format!(">{label}</text>")), "{svg}");
        }
        assert!(!svg.contains("NaN"), "{svg}");
    }
}

/// The key names a branch with no ratio where there is one, and spends the
/// room on the others where there is none: it said "missing" beside a tree
/// with every ratio, and cut its own title to say it.
#[test]
fn a_dnds_key_names_a_missing_ratio_only_where_one_is() {
    let key = |newick: &str| {
        let tree = Tree::parse_annotated_newick(newick).unwrap();
        Figure::new(region())
            .width(400.0)
            .show_region_label(false)
            .push(
                TreeTrack::new(tree)
                    .dnds("omega")
                    .dnds_significance("p", 0.05),
            )
            .to_svg()
    };
    let whole = key("(A[&omega=0.2,p=0.01]:1,B[&omega=3,p=0.2]:1);");
    assert!(!whole.contains(">missing</text>"), "{whole}");
    assert!(whole.contains(">dN/dS (ω)</text>"), "{whole}");
    let gap = key("(A[&omega=0.2,p=0.01]:1,B:1);");
    assert!(gap.contains(">missing</text>"), "{gap}");
}

#[test]
fn a_dnds_colouring_takes_the_branches_whichever_came_first() {
    // The last of the two won, so the same settings in another order drew
    // another figure. Both colour the branches, one at a time, and the band
    // says which was left out.
    let tree =
        Tree::parse_annotated_newick("(A[&omega=0.2,country=Peru]:1,B[&omega=3,country=Chile]:1);")
            .unwrap();
    let first = TreeTrack::new(tree.clone())
        .color_by("country")
        .dnds("omega");
    let last = TreeTrack::new(tree).dnds("omega").color_by("country");
    assert_eq!(first.branch_key(), None);
    assert_eq!(drawn(first.clone()), drawn(last.clone()));
    assert_eq!(
        last.warnings(),
        ["branches coloured by dN/dS (omega), not by country: one colouring at a time"]
    );
}

#[test]
fn dnds_settings_count_the_same_written_before_dnds_or_after_it() {
    // `dnds` started its layer afresh, so every other `dnds_` setting written
    // before it was dropped without a word, and only `dnds_label` said so.
    let source = concat!(
        "((A[&omega=0.2,p=0.01]:0.8,B:0.8)",
        "AB[&omega=5,p=0.03]:0.6,",
        "C[&omega=1.08,p=0.4]:1.4);"
    );
    let settings: [Setting; 4] = [
        ("dnds_label", |track| track.dnds_label("Branch ω")),
        ("dnds_neutral_band", |track| {
            track.dnds_neutral_band(0.9, 1.1)
        }),
        ("dnds_saturation", |track| track.dnds_saturation(8.0)),
        ("dnds_significance", |track| {
            track.dnds_significance("p", 0.05)
        }),
    ];
    for projection in [
        TreeProjection::Rectangular,
        TreeProjection::Circular,
        TreeProjection::Unrooted,
    ] {
        let track =
            || TreeTrack::new(Tree::parse_annotated_newick(source).unwrap()).projection(projection);
        let plain = drawn(track().dnds("omega"));
        for (setting, apply) in settings {
            let before = drawn(apply(track()).dnds("omega"));
            let after = drawn(apply(track().dnds("omega")));
            assert_ne!(
                after, plain,
                "{setting} changes nothing to compare in {projection:?}"
            );
            assert_eq!(
                before, after,
                "{setting} written before dnds, then after it, in {projection:?}"
            );
        }
    }
}

#[test]
fn weighted_rate_classes_remain_visible_in_every_projection() {
    let source = concat!(
        "((A[&omega1=0.15,w1=0.72,omega2=4.8,w2=0.28]:0.8,B:0.8):0.6,",
        "C[&omega1=0.7,w1=2,omega2=1.4,w2=1]:1.4);"
    );
    let mixture =
        BranchRateMixture::new(["omega1", "omega2"], ["w1", "w2"]).label("aBSREL classes");
    for track in [
        TreeTrack::new(Tree::parse_annotated_newick(source).unwrap()),
        TreeTrack::new(Tree::parse_annotated_newick(source).unwrap()).circular(),
        TreeTrack::new(Tree::parse_annotated_newick(source).unwrap()).unrooted(),
    ] {
        let svg = Figure::new(region())
            .width(700.0)
            .show_region_label(false)
            .push(track.branch_rate_mixture(mixture.clone()))
            .to_svg();
        assert!(
            svg.contains(
                "aBSREL classes | class 1 omega 0.15 weight 0.72; class 2 omega 4.8 weight 0.28"
            ),
            "{svg}"
        );
        assert!(
            svg.contains("class 1 omega 0.7 weight 2; class 2 omega 1.4 weight 1"),
            "source weights must remain exact even when geometry is normalised: {svg}"
        );
        assert!(svg.contains(&format!("stroke=\"{}\"", colour(0))), "{svg}");
        assert!(svg.contains(&format!("stroke=\"{}\"", colour(1))), "{svg}");
        assert!(!svg.contains("NaN"), "{svg}");
    }
}

#[test]
fn recurrent_events_connect_branches_without_inheriting_singletons() {
    let source = concat!(
        "((A[&event=S45N]:0.8,B[&event=private]:0.8):0.6,",
        "C[&event=S45N]:1.4);"
    );
    for track in [
        TreeTrack::new(Tree::parse_annotated_newick(source).unwrap()),
        TreeTrack::new(Tree::parse_annotated_newick(source).unwrap()).circular(),
        TreeTrack::new(Tree::parse_annotated_newick(source).unwrap()).unrooted(),
    ] {
        let svg = Figure::new(region())
            .width(700.0)
            .show_region_label(false)
            .push(track.homoplasy_layer(HomoplasyLayer::new("event").label("homoplasy candidates")))
            .to_svg();
        assert!(
            svg.contains("recurrent event event = S45N; 2 branches"),
            "{svg}"
        );
        assert!(!svg.contains("recurrent event event = private"), "{svg}");
        assert!(svg.contains("stroke-dasharray=\"6 4\""), "{svg}");
        assert!(
            svg.contains("homoplasy candidates; dashed curves connect"),
            "{svg}"
        );
        assert!(!svg.contains("NaN"), "{svg}");
    }
}

#[test]
fn recurrent_events_are_read_out_of_a_list_one_event_at_a_time() {
    // A list is several events, and the branch event layer draws it as
    // several. This layer read it whole, as the text it prints as, so
    // `{S45N,E88K}` and `{S45N}` were two different events and a change on
    // both branches was never joined, while two lists of one were joined
    // under a tooltip reading `{S45N}`. A change listed twice on one branch
    // is still one branch, and is not joined to itself.
    let source = concat!(
        "((A[&events={S45N,E88K}]:0.8,B[&events={private}]:0.8):0.6,",
        "(C[&events={S45N}]:0.7,D[&events={E88K,E88K}]:0.7):0.7);"
    );
    for projection in [
        TreeProjection::Rectangular,
        TreeProjection::Circular,
        TreeProjection::Unrooted,
    ] {
        let svg = drawn(
            TreeTrack::new(Tree::parse_annotated_newick(source).unwrap())
                .projection(projection)
                .homoplasy("events"),
        );
        for event in ["S45N", "E88K"] {
            assert_eq!(
                svg.matches(&format!(
                    "<title>recurrent event events = {event}; 2 branches</title>"
                ))
                .count(),
                1,
                "one link between the two branches carrying {event} in {projection:?}: {svg}"
            );
        }
        assert!(!svg.contains("events = private"), "{svg}");
        assert!(!svg.contains("events = {"), "{svg}");
    }
}

#[test]
fn branch_geometry_changes_connections_without_changing_the_owned_tree() {
    let source = "((A:1,B:1)AB:1,C:2)root;";
    let orthogonal = Figure::new(region())
        .show_region_label(false)
        .push(
            TreeTrack::new(Tree::parse_newick(source).unwrap())
                .branch_geometry(BranchGeometry::Orthogonal),
        )
        .to_svg();
    let diagonal = Figure::new(region())
        .show_region_label(false)
        .push(
            TreeTrack::new(Tree::parse_newick(source).unwrap())
                .branch_geometry(BranchGeometry::Diagonal),
        )
        .to_svg();
    let curved = Figure::new(region())
        .show_region_label(false)
        .push(
            TreeTrack::new(Tree::parse_newick(source).unwrap())
                .branch_geometry(BranchGeometry::Curved),
        )
        .to_svg();
    assert!(orthogonal.matches("<line").count() > diagonal.matches("<line").count());
    assert!(curved.contains(" C "), "{curved}");
    for svg in [orthogonal, diagonal, curved] {
        for tip in ["A", "B", "C"] {
            assert!(svg.contains(&format!(">{tip}</text>")), "{svg}");
        }
        assert!(!svg.contains("NaN"), "{svg}");
    }
}

#[test]
fn ancestral_events_and_intervals_project_together_without_inheritance() {
    let source = concat!(
        "((A[&p_A=0.1,p_B=0.9,events={S45N,E88K},cf=0.82,cf_lo=0.71,cf_hi=0.91]:1,",
        "B[&p_A=0.85,p_B=0.15,events={private},cf=0.44,cf_lo=0.31,cf_hi=0.58]:1)",
        "AB[&p_A=0.9,p_B=0.1,cf=0.91,cf_lo=0.84,cf_hi=0.96]:1,",
        "C[&p_A=0.08,p_B=0.92,events={S45N},cf=0.77,cf_lo=0.62,cf_hi=0.86]:2)",
        "root[&p_A=0.95,p_B=0.05];"
    );
    let states = AncestralStateLayer::new(["p_A", "p_B"])
        .label("ancestral host")
        .confidence(0.70);
    let events = BranchEventLayer::new("events").label("ancestral mutations");
    let concordance = BranchIntervalLayer::new("cf", "cf_lo", "cf_hi")
        .label("gene concordance")
        .threshold(0.70);
    for track in [
        TreeTrack::new(Tree::parse_annotated_newick(source).unwrap()),
        TreeTrack::new(Tree::parse_annotated_newick(source).unwrap()).circular(),
        TreeTrack::new(Tree::parse_annotated_newick(source).unwrap()).unrooted(),
    ] {
        let svg = Figure::new(region())
            .width(740.0)
            .show_region_label(false)
            .push(
                track
                    .ancestral_states(states.clone())
                    .branch_event_layer(events.clone())
                    .branch_interval(concordance.clone()),
            )
            .to_svg();
        assert!(svg.contains("ancestral mutations | events = S45N"), "{svg}");
        assert!(svg.contains("ancestral mutations | events = E88K"), "{svg}");
        assert!(
            svg.contains("gene concordance | estimate 0.82 | interval 0.71 to 0.91"),
            "{svg}"
        );
        assert!(
            svg.contains("ancestral host transition p_A (0.9) to p_B (0.9)"),
            "{svg}"
        );
        assert!(svg.contains("AB; p_A 0.9; p_B 0.1"), "{svg}");
        assert!(!svg.contains("NaN"), "{svg}");
    }
}

#[test]
fn negative_ancestral_probabilities_do_not_create_transition_claims() {
    let source = "(A[&p_A=-0.2,p_B=1.2]:1)root[&p_A=0.9,p_B=0.1];";
    let svg = Figure::new(region())
        .show_region_label(false)
        .push(
            TreeTrack::new(Tree::parse_annotated_newick(source).unwrap())
                .ancestral_states(AncestralStateLayer::new(["p_A", "p_B"])),
        )
        .to_svg();
    assert!(!svg.contains("transition p_A (0.9) to p_B"), "{svg}");
    assert!(!svg.contains("A; p_A -0.2; p_B 1.2"), "{svg}");
    assert!(!svg.contains("NaN"), "{svg}");
}

#[test]
fn branch_length_scale_bars_are_exact_across_phylogram_projections() {
    for track in [
        TreeTrack::new(tree()),
        TreeTrack::new(tree()).circular(),
        TreeTrack::new(tree()).unrooted(),
    ] {
        let svg = Figure::new(region())
            .width(640.0)
            .show_region_label(false)
            .push(
                track
                    .scale_bar()
                    .scale_bar_length(0.1)
                    .scale_bar_unit("substitutions/site"),
            )
            .to_svg();
        assert!(
            svg.contains("<title>branch length scale 0.1 substitutions/site</title>"),
            "{svg}"
        );
        assert!(svg.contains(">0.1 substitutions/site</text>"), "{svg}");
    }

    let cladogram = Figure::new(region())
        .show_region_label(false)
        .push(
            TreeTrack::new(tree())
                .shape(TreeShape::Cladogram)
                .scale_bar(),
        )
        .to_svg();
    assert!(!cladogram.contains("branch length scale"), "{cladogram}");
}

/// The bar is written as exactly as its own length asks, on the shortest
/// trees too: a tree of close isolates, whose branches are a few changes in
/// millions of sites, had a bar that read 0.
#[test]
fn the_bar_of_a_tree_of_short_branches_says_how_long_it_is() {
    for (scale, says) in [
        (1.0, "0.2"),
        (0.01, "0.002"),
        (0.0005, "0.0001"),
        (0.000001, "2e-7"),
    ] {
        let branch = |length: f64| format!("{:.12}", length * scale);
        let newick = format!("((A:{0},B:{0}):{0},(C:{0},D:{0}):{0});", branch(0.5));
        let svg = Figure::new(region())
            .show_region_label(false)
            .push(TreeTrack::new(Tree::parse_newick(&newick).unwrap()).scale_bar())
            .to_svg();
        assert!(
            svg.contains(&format!("<title>branch length scale {says}</title>"))
                && svg.contains(&format!(">{says}</text>")),
            "{newick} {svg}"
        );
    }
}

#[test]
fn track_builders_reroot_by_node_name_outgroup_and_midpoint() {
    let named_tree = Tree::parse_newick("((A:1,B:1)AB:2,(C:1,D:1)CD:2);").unwrap();
    let ab = named_tree.node_named("AB").unwrap();
    let by_node = TreeTrack::new(named_tree.clone()).reroot(ab);
    assert_eq!(by_node.tree().root(), ab);
    assert!(by_node.shows_root());

    let by_name = TreeTrack::new(named_tree).reroot_named("CD");
    assert_eq!(
        by_name.tree().nodes()[by_name.tree().root()]
            .name
            .as_deref(),
        Some("CD")
    );

    let outgroup_tree = Tree::parse_newick("(((A:1,B:1)AB:2,C:3)ING:4,(O1:2,O2:2)OUT:5);").unwrap();
    let by_outgroup = TreeTrack::new(outgroup_tree).reroot_outgroup(["O1", "O2"]);
    assert!(by_outgroup.shows_root());
    assert_eq!(by_outgroup.tree().leaf_count(), 5);

    let midpoint_tree = Tree::parse_newick("((A:1,B:1)AB:1,C:4);").unwrap();
    let old_nodes = midpoint_tree.nodes().len();
    let by_midpoint = TreeTrack::new(midpoint_tree).reroot_midpoint();
    assert_eq!(by_midpoint.tree().root(), old_nodes);
    assert!(by_midpoint.shows_root());
}

#[test]
fn selected_root_markers_are_explicit_and_only_belong_to_rooted_projections() {
    let tree = Tree::parse_newick("((A:1,B:1)AB:2,(C:1,D:1)CD:2);").unwrap();
    let rooted = TreeTrack::new(tree.clone()).reroot_named("AB");
    for track in [rooted.clone(), rooted.clone().circular()] {
        let svg = Figure::new(region())
            .width(560.0)
            .show_region_label(false)
            .push(track)
            .to_svg();
        assert!(svg.contains("<title>selected root</title>"), "{svg}");
    }

    let unrooted = Figure::new(region())
        .width(560.0)
        .show_region_label(false)
        .push(rooted.unrooted())
        .to_svg();
    assert!(!unrooted.contains("selected root"), "{unrooted}");

    let unchanged = TreeTrack::new(tree).reroot_named("missing");
    assert!(!unchanged.shows_root());
}

#[test]
fn a_hidden_root_stays_hidden_whether_it_was_hidden_before_the_reroot_or_after() {
    // A reroot marks the root it chose by turning on the switch `show_root`
    // turns off, so `show_root(false)` written before a reroot was undone by
    // it and the diamond came back.
    let tree = Tree::parse_newick("((A:1,B:1)AB:2,(C:1,D:1)CD:2);").unwrap();
    let ab = tree.node_named("AB").unwrap();
    // The node is the one `reroot` takes; the other three find their own.
    type Reroot = (&'static str, fn(TreeTrack, usize) -> TreeTrack);
    let reroots: [Reroot; 4] = [
        ("reroot", |track, node| track.reroot(node)),
        ("reroot_named", |track, _| track.reroot_named("AB")),
        ("reroot_outgroup", |track, _| {
            track.reroot_outgroup(["C", "D"])
        }),
        ("reroot_midpoint", |track, _| track.reroot_midpoint()),
    ];
    for (reroot, apply) in reroots {
        let track = || TreeTrack::new(tree.clone());
        let before = drawn(apply(track().show_root(false), ab));
        let after = drawn(apply(track(), ab).show_root(false));
        assert!(
            drawn(apply(track(), ab)).contains("<title>selected root</title>"),
            "{reroot} marks the root it chose unless asked not to"
        );
        assert!(!after.contains("selected root"), "{reroot}: {after}");
        assert_eq!(
            before, after,
            "show_root(false) written before {reroot}, then after it"
        );
    }
}

#[test]
fn an_unnamed_leaf_opens_no_group() {
    let svg = Figure::new(region())
        .show_region_label(false)
        .push(TreeTrack::new(Tree::parse_newick("((,),(,));").unwrap()).show_tips(false))
        .to_svg();
    assert!(!svg.contains("<title>"), "{svg}");
}

#[test]
fn a_tree_drawn_beside_rows_is_left_unnamed() {
    // The panel tracks name their rows down the side already, so the plain
    // drawing has to stay plain: a title on every branch there would be
    // the same string twice.
    let mut svg = crate::svg::SvgWriter::new();
    draw_tree(
        &mut svg,
        &tree(),
        Rect {
            x: 0.0,
            y: 0.0,
            w: 100.0,
            h: 60.0,
        },
        15.0,
        7.5,
        TreeStyle {
            shape: TreeShape::Phylogram,
            color: "#111111",
            width: 1.0,
            mirror: false,
        },
    );
    let out = svg.finish(100.0, 60.0, "none", "sans-serif");
    assert!(!out.contains("<title"), "{out}");
}

#[test]
fn a_cladogram_lines_every_tip_up_and_a_phylogram_does_not() {
    let x_of_tips = |shape: TreeShape| {
        let svg = Figure::new(region())
            .show_region_label(false)
            .push(TreeTrack::new(tree()).shape(shape).show_tips(false))
            .to_svg();
        let mut ends: Vec<String> = svg
            .match_indices(r#"x2=""#)
            .map(|(index, prefix)| {
                let rest = &svg[index + prefix.len()..];
                rest[..rest.find('"').unwrap()].to_string()
            })
            .collect();
        ends.sort();
        ends.dedup();
        ends
    };
    // A cladogram has fewer distinct branch ends, because the tips share one.
    assert!(x_of_tips(TreeShape::Cladogram).len() < x_of_tips(TreeShape::Phylogram).len());
}

#[test]
fn a_time_tree_draws_calendar_values_on_its_axis() {
    let tree =
        Tree::parse_annotated_newick("((A[&date=2024]:1,B[&date=2025]:2)AB:1,C[&date=2023]:3);")
            .unwrap();
    let svg = Figure::new(region())
        .show_region_label(false)
        .push(TreeTrack::new(tree).time("date").time_unit("year"))
        .to_svg();
    // Whole years, the two at the ends of the axis pinned to them rather than
    // hanging past, and the unit as the axis's title, on a line of its own:
    // written on the latest year, it read `2025 year`.
    for label in ["2021", "2022", "2023", "2024", "2025", "year"] {
        assert!(svg.contains(&format!(">{label}</text>")), "{label}: {svg}");
    }
    assert!(!svg.contains(" year</text>"), "the unit on a number: {svg}");
    assert!(svg.contains("text-anchor=\"start\">2021</text>"), "{svg}");
    assert!(svg.contains("text-anchor=\"end\">2025</text>"), "{svg}");
    assert!(svg.contains("text-anchor=\"middle\">year</text>"), "{svg}");
    // And the band makes room for that line, or the clip would take it.
    let track = |unit: bool| {
        let tree = Tree::parse_annotated_newick(
            "((A[&date=2024]:1,B[&date=2025]:2)AB:1,C[&date=2023]:3);",
        )
        .unwrap();
        let track = TreeTrack::new(tree).time("date");
        if unit {
            track.time_unit("year")
        } else {
            track
        }
    };
    let scale = Scale::new(&region(), 0.0, 800.0);
    assert!(track(true).height(&scale) > track(false).height(&scale));
}

#[test]
fn time_settings_count_the_same_written_before_time_or_after_it() {
    // `time` started its axis afresh, so a direction, a unit or a hidden axis
    // written before it was dropped without a word: the unit came out only
    // when `time_unit` was written after `time`. An unrooted tree is left out
    // because it draws no time at all.
    let source = "((A[&date=2024]:1,B[&date=2025]:2)AB:1,C[&date=2023]:3);";
    let settings: [Setting; 3] = [
        ("time_direction", |track| {
            track.time_direction(TimeDirection::Decreasing)
        }),
        ("time_unit", |track| track.time_unit("years")),
        ("show_time_axis", |track| track.show_time_axis(false)),
    ];
    for projection in [TreeProjection::Rectangular, TreeProjection::Circular] {
        let track =
            || TreeTrack::new(Tree::parse_annotated_newick(source).unwrap()).projection(projection);
        let plain = drawn(track().time("date"));
        for (setting, apply) in settings {
            let before = drawn(apply(track()).time("date"));
            let after = drawn(apply(track().time("date")));
            assert_ne!(
                after, plain,
                "{setting} changes nothing to compare in {projection:?}"
            );
            assert_eq!(
                before, after,
                "{setting} written before time, then after it, in {projection:?}"
            );
        }
        let before = drawn(track().time_unit("years").time("date"));
        assert!(before.contains(">years</text>"), "{before}");
    }
}

#[test]
fn branch_annotations_drive_colour_and_accessible_text() {
    let tree = Tree::parse_annotated_newick(
        "((A[&country=Peru]:1,B[&country=Chile]:1)[&country=Peru]:1,C[&country=Chile]:2);",
    )
    .unwrap();
    let svg = Figure::new(region())
        .show_region_label(false)
        .push(TreeTrack::new(tree).color_by("country"))
        .to_svg();
    assert!(svg.contains("country Peru"), "{svg}");
    assert!(svg.contains("country Chile"), "{svg}");
    assert!(svg.contains(&colour(0)), "first categorical colour: {svg}");
    assert!(svg.contains(&colour(1)), "second categorical colour: {svg}");
}

#[test]
fn visual_collapse_keeps_the_source_tree_and_names_the_triangle() {
    let tree = Tree::parse_newick("((A:1,B:1)outbreak:1,C:2);").unwrap();
    let outbreak = tree.node_named("outbreak").unwrap();
    let track = TreeTrack::new(tree)
        .collapse(outbreak)
        .show_scale_bar(false);
    assert_eq!(track.tree().leaf_names(), ["A", "B", "C"]);
    assert_eq!(track.height(&Scale::new(&region(), 0.0, 100.0)), 30.0);
    let svg = Figure::new(region())
        .show_region_label(false)
        .push(track)
        .to_svg();
    assert!(svg.contains("outbreak (2 tips)"), "{svg}");
    // Filled in the colour of its branches where a reader can see it, and
    // edged in it, which at 0.28 and with no edge read as a sliver of nothing.
    assert!(svg.contains("fill-opacity=\"0.5\""), "{svg}");
    assert!(
        svg.contains("Z\" fill=\"none\" stroke=\"#1a1233\""),
        "{svg}"
    );
}

#[test]
fn internal_node_points_are_optional() {
    let plain = Figure::new(region())
        .show_region_label(false)
        .push(TreeTrack::new(tree()).show_scale_bar(false))
        .to_svg();
    let marked = Figure::new(region())
        .show_region_label(false)
        .push(TreeTrack::new(tree()).show_nodes(true))
        .to_svg();
    assert!(marked.matches("<circle").count() > plain.matches("<circle").count());
}

#[test]
fn trait_columns_align_exact_metadata_with_terminal_taxa() {
    let tree = Tree::parse_annotated_newick(
        "((A[&country=Peru,coverage=18]:1,B[&country=Chile]:1):1,C[&country=Peru,coverage=42]:2);",
    )
    .unwrap();
    let track = TreeTrack::new(tree)
        .show_scale_bar(false)
        .trait_column(TraitColumn::categorical("country").label("Country"))
        .trait_column(TraitColumn::continuous("coverage").label("Depth"));
    assert_eq!(
        track.height(&Scale::new(&region(), 0.0, 100.0)),
        3.0 * 15.0 + 22.0
    );
    let svg = Figure::new(region())
        .show_region_label(false)
        .push(track)
        .to_svg();
    for text in [
        ">Country</text>",
        ">Depth</text>",
        ">Peru</text>",
        ">Chile</text>",
    ] {
        assert!(svg.contains(text), "{text}: {svg}");
    }
    for title in [
        "A; country Peru",
        "A; coverage 18",
        "B; country Chile",
        "B; coverage missing",
        "C; coverage 42",
    ] {
        assert!(svg.contains(&format!("<title>{title}</title>")), "{svg}");
    }
    assert!(
        svg.contains(&Theme::light().muted),
        "continuous minimum: {svg}"
    );
    assert!(svg.contains(&colour(0)), "continuous maximum: {svg}");
    assert!(svg.contains(">n/a</text>"), "missing value: {svg}");
}

#[test]
fn trait_column_builders_expose_their_mapping() {
    let categorical = TraitColumn::categorical("lineage");
    let continuous = TraitColumn::continuous("clock_rate");
    let bar = TraitColumn::bar("coverage");
    let binary = TraitColumn::binary("resistant");
    let symbol = TraitColumn::symbol("host");
    assert_eq!(categorical.key(), "lineage");
    assert_eq!(categorical.scale(), TraitScale::Categorical);
    assert_eq!(categorical.trait_style(), TraitStyle::Strip);
    assert_eq!(continuous.key(), "clock_rate");
    assert_eq!(continuous.scale(), TraitScale::Continuous);
    assert_eq!(bar.trait_style(), TraitStyle::Bar);
    assert_eq!(binary.trait_style(), TraitStyle::Binary);
    assert_eq!(symbol.trait_style(), TraitStyle::Symbol);
}

#[test]
fn trait_categories_keep_branch_colours_after_ladderizing_and_collapsing() {
    let mut tree = Tree::parse_annotated_newick(
        "((A[&kind=alpha]:1,B[&kind=alpha]:1)alpha_clade[&kind=alpha]:1,C[&kind=beta]:2);",
    )
    .unwrap();
    let alpha = tree.node_named("alpha_clade").unwrap();
    tree.ladderize(false);
    let svg = Figure::new(region())
        .show_region_label(false)
        .push(
            TreeTrack::new(tree)
                .color_by("kind")
                .collapse(alpha)
                .trait_categorical("kind"),
        )
        .to_svg();
    let beta = svg.find("<title>C; kind beta</title>").unwrap();
    assert!(
        svg[beta..(beta + 180).min(svg.len())].contains(&format!("fill=\"{}\"", colour(1))),
        "{svg}"
    );
    let alpha = svg
        .find("<title>alpha_clade (2 tips); kind alpha</title>")
        .unwrap();
    assert!(
        svg[alpha..(alpha + 220).min(svg.len())].contains(&format!("fill=\"{}\"", colour(0))),
        "{svg}"
    );
}

#[test]
fn a_circular_tree_preserves_every_branch_and_draws_internal_arcs() {
    let svg = Figure::new(region())
        .show_region_label(false)
        .push(
            TreeTrack::new(tree())
                .circular()
                .show_tips(false)
                .show_scale_bar(false),
        )
        .to_svg();
    assert_eq!(svg.matches("<line").count(), 6, "one radial line per edge");
    assert_eq!(svg.matches("<path").count(), 3, "one arc per internal node");
    assert!(!svg.contains("NaN"), "{svg}");
}

#[test]
fn circular_tip_labels_stay_upright_on_both_halves() {
    let svg = Figure::new(region())
        .width(520.0)
        .show_region_label(false)
        .push(TreeTrack::new(tree()).circular().radial_size(360.0))
        .to_svg();
    for tip in ["A", "B", "C", "D"] {
        assert!(svg.contains(&format!(">{tip}</text>")), "{svg}");
    }
    assert!(svg.contains("rotate(0)"), "right-facing label: {svg}");
    assert!(svg.contains("rotate(360)"), "left-facing label: {svg}");
}

#[test]
fn a_fan_and_an_inward_tree_are_distinct_finite_projections() {
    let outward = Figure::new(region())
        .show_region_label(false)
        .push(TreeTrack::new(tree()).fan(220.0).show_tips(false))
        .to_svg();
    let inward = Figure::new(region())
        .show_region_label(false)
        .push(
            TreeTrack::new(tree())
                .fan(220.0)
                .radial_direction(RadialDirection::Inward)
                .inner_radius(0.35)
                .show_tips(false),
        )
        .to_svg();
    assert_ne!(outward, inward);
    assert!(!outward.contains("NaN"));
    assert!(!inward.contains("NaN"));
}

#[test]
fn circular_time_guides_fall_on_whole_years() {
    let tree =
        Tree::parse_annotated_newick("((A[&date=2024]:1,B[&date=2025]:2)AB:1,C[&date=2023]:3);")
            .unwrap();
    let svg = Figure::new(region())
        .show_region_label(false)
        .push(
            TreeTrack::new(tree)
                .circular()
                .time("date")
                .time_unit("year")
                .show_tips(false),
        )
        .to_svg();
    for label in ["2021", "2023", "2025", "year"] {
        assert!(svg.contains(&format!(">{label}</text>")), "{svg}");
    }
}

#[test]
fn trait_columns_become_annotated_rings_in_circular_trees() {
    let tree = Tree::parse_annotated_newick(
        "(A[&country=Peru,coverage=18]:1,B[&country=Chile]:1,C[&country=Peru,coverage=42]:1);",
    )
    .unwrap();
    let svg = Figure::new(region())
        .width(560.0)
        .show_region_label(false)
        .push(
            TreeTrack::new(tree)
                .circular()
                .trait_column(
                    TraitColumn::categorical("country")
                        .label("Country")
                        .ring_width(12.0),
                )
                .trait_column(
                    TraitColumn::continuous("coverage")
                        .label("Depth")
                        .ring_width(12.0),
                ),
        )
        .to_svg();
    for title in [
        "A; country Peru",
        "B; country Chile",
        "B; coverage missing",
        "C; coverage 42",
    ] {
        assert!(svg.contains(&format!("<title>{title}</title>")), "{svg}");
    }
    for heading in [">Country</text>", ">Depth</text>"] {
        assert!(svg.contains(heading), "{svg}");
    }
}

#[test]
fn itol_style_bars_binary_marks_and_symbols_keep_exact_values() {
    let tree = Tree::parse_annotated_newick(
            "(A[&coverage=18,resistant=true,host=human]:1,B[&coverage=30,resistant=false,host=animal]:1,C[&coverage=42,resistant=true,host=water]:1);",
        )
        .unwrap();
    let svg = Figure::new(region())
        .width(620.0)
        .show_region_label(false)
        .push(
            TreeTrack::new(tree)
                .circular()
                .trait_column(TraitColumn::bar("coverage").label("Depth"))
                .trait_column(TraitColumn::binary("resistant").label("AMR"))
                .trait_column(TraitColumn::symbol("host").label("Host")),
        )
        .to_svg();
    for title in ["A; coverage 18", "B; resistant false", "C; host water"] {
        assert!(svg.contains(&format!("<title>{title}</title>")), "{svg}");
    }
    for heading in [">Depth</text>", ">AMR</text>", ">Host</text>"] {
        assert!(svg.contains(heading), "{svg}");
    }
    assert!(
        svg.contains("fill-opacity=\"0.92\""),
        "numeric radial bars: {svg}"
    );
    assert!(
        svg.contains("<polygon"),
        "shape must reinforce colour: {svg}"
    );
    assert!(!svg.contains("NaN"));
}

#[test]
fn circular_collapse_is_a_non_destructive_wedge() {
    let tree = Tree::parse_newick("((A:1,B:1)outbreak:1,C:2);").unwrap();
    let outbreak = tree.node_named("outbreak").unwrap();
    let track = TreeTrack::new(tree)
        .circular()
        .collapse(outbreak)
        .show_tips(false);
    assert_eq!(track.tree().leaf_names(), ["A", "B", "C"]);
    let svg = Figure::new(region())
        .show_region_label(false)
        .push(track)
        .to_svg();
    // The triangle names the clade it stands for, ends included, so a reader
    // sees which part of the tree it is and not only how big.
    assert!(
        svg.contains("<title>outbreak (2 tips), A to B</title>"),
        "{svg}"
    );
    assert!(svg.contains("fill-opacity=\"0.5\""), "{svg}");
    assert!(
        svg.contains("Z\" fill=\"none\" stroke=\"#1a1233\""),
        "{svg}"
    );
}

#[test]
fn radial_height_is_explicit_and_independent_of_leaf_count() {
    let scale = Scale::new(&region(), 0.0, 100.0);
    assert_eq!(
        TreeTrack::new(tree())
            .projection(TreeProjection::Circular)
            .radial_size(320.0)
            .height(&scale),
        320.0
    );
}

#[test]
fn unrooted_height_is_explicit_and_the_source_root_is_not_the_centre() {
    let scale = Scale::new(&region(), 0.0, 100.0);
    let tree =
        Tree::parse_annotated_newick("[&U] (((((A:1,B:1):1,C:1):1,D:1):1,E:1):1,F:1);").unwrap();
    let scene = UnrootedScene::new(&tree, TreeShape::Phylogram, &BTreeSet::new(), -90.0);
    let centre = scene
        .visible
        .iter()
        .copied()
        .find(|node| scene.parents[*node].is_none())
        .unwrap();
    assert_ne!(
        centre,
        tree.root(),
        "the Newick root must not anchor the view"
    );
    assert_eq!(
        TreeTrack::new(tree)
            .unrooted()
            .unrooted_size(360.0)
            .height(&scale),
        360.0
    );
}

#[test]
fn an_unrooted_tree_keeps_branches_labels_support_and_annotation_rings() {
    let tree = Tree::parse_annotated_newick(
            "[&U] ((A[&country=Peru]:0.1,B[&country=Chile]:0.2)0.9:0.3,(C[&country=Peru]:0.15,D[&country=Chile]:0.05):0.2);",
        )
        .unwrap();
    let branches = tree.nodes().len() - 1;
    let svg = Figure::new(region())
        .width(560.0)
        .show_region_label(false)
        .push(
            TreeTrack::new(tree)
                .unrooted()
                .show_nodes(true)
                .color_by("country")
                .trait_categorical("country"),
        )
        .to_svg();
    assert!(!svg.contains("NaN"), "{svg}");
    assert!(svg.matches("<line").count() >= branches + 4, "{svg}");
    for label in [">A</text>", ">B</text>", ">C</text>", ">D</text>"] {
        assert!(svg.contains(label), "{svg}");
    }
    assert!(svg.contains("clade support 0.9"), "{svg}");
    assert!(svg.contains("<title>A; country Peru</title>"), "{svg}");
    // One ring, named by the key rather than by a heading of its own.
    assert!(!svg.contains(">country</text>"), "{svg}");
    let branch = svg.find("<title>country Peru</title>").unwrap();
    assert!(
        svg[branch..(branch + 180).min(svg.len())].contains(&format!("stroke=\"{}\"", colour(0))),
        "{svg}"
    );
    let ring = svg.find("<title>A; country Peru</title>").unwrap();
    assert!(
        svg[ring..(ring + 260).min(svg.len())].contains(&format!("fill=\"{}\"", colour(0))),
        "branch and ring must share one category mapping: {svg}"
    );
}

#[test]
fn the_rings_of_an_unrooted_tree_lie_between_its_branches_and_its_names() {
    // Two long branches at right angles on one side, so that the middle of
    // the drawing is far from the node it is walked from and two tips lie
    // towards corners of its box: the strips went round that node, the names
    // round the middle of the page, and the branches crossed both.
    let tips: String = (0..12)
        .map(|at| {
            let length = if at == 1 || at == 4 { 3.0 } else { 0.4 };
            format!(
                "(t{at}[&host=h{}]:{length},u{at}[&host=h1]:0.2):0.3",
                at % 3
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    let tree = Tree::parse_annotated_newick(&format!("({tips});")).unwrap();
    for strips in [1, 2] {
        let mut track = TreeTrack::new(tree.clone())
            .unrooted()
            .show_scale_bar(false);
        for _ in 0..strips {
            track = track.trait_categorical("host");
        }
        let svg = drawn(track);

        let numbers = |list: &str| -> Vec<f64> {
            list.split(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-'))
                .filter_map(|piece| piece.parse().ok())
                .collect()
        };
        // Each sector as its two outer corners and its outer and inner radii.
        let sectors: Vec<Vec<f64>> = svg
            .split("<path d=\"M ")
            .skip(1)
            .map(|rest| numbers(rest.split('"').next().unwrap()))
            .filter(|sector| sector.len() == 18)
            .collect();
        assert_eq!(
            sectors.len(),
            24 * strips,
            "a sector for each tip and strip"
        );
        let corners: Vec<(f64, f64, f64)> = sectors
            .iter()
            .flat_map(|s| [(s[0], s[1], s[2]), (s[7], s[8], s[2])])
            .collect();
        // The middle of the first ring, where the perpendiculars halfway
        // along two of its chords meet.
        let (a, b, c) = (corners[0], corners[16], corners[32]);
        let (d, e) = ((b.0 - a.0, b.1 - a.1), (c.0 - a.0, c.1 - a.1));
        let (dd, ee) = (d.0 * d.0 + d.1 * d.1, e.0 * e.0 + e.1 * e.1);
        let cross = 2.0 * (d.0 * e.1 - d.1 * e.0);
        let middle = (
            a.0 + (e.1 * dd - d.1 * ee) / cross,
            a.1 + (d.0 * ee - e.0 * dd) / cross,
        );
        let from_middle = |x: f64, y: f64| (x - middle.0).hypot(y - middle.1);
        for (x, y, outer) in &corners {
            assert!((from_middle(*x, *y) - outer).abs() < 0.05, "{strips}");
        }

        let ends: Vec<(bool, f64, f64)> = svg
            .split("<line ")
            .skip(1)
            .flat_map(|rest| {
                let tag = rest.split('>').next().unwrap();
                let leader = tag.contains(&format!("stroke=\"{}\"", Theme::light().rule));
                let at: Vec<f64> = tag
                    .split("stroke=")
                    .next()
                    .unwrap()
                    .split('"')
                    .skip(1)
                    .step_by(2)
                    .filter_map(|value| value.parse().ok())
                    .collect();
                [(leader, at[0], at[1]), (leader, at[2], at[3])]
            })
            .collect();
        let inner = sectors.iter().map(|s| s[11]).fold(f64::MAX, f64::min);
        let reach = ends
            .iter()
            .filter(|(leader, ..)| !leader)
            .map(|(_, x, y)| from_middle(*x, *y))
            .fold(0.0, f64::max);
        assert!(
            reach < inner && reach > inner * 0.9,
            "the longest branch ends {reach} from the middle of a ring {inner} inside"
        );

        let names: Vec<f64> = svg
            .split("transform=\"translate(")
            .skip(1)
            // A sector writes its own value across itself: only tips are names.
            .filter(|rest| {
                let word = rest.split('>').nth(1).unwrap_or("");
                word.starts_with('t') || word.starts_with('u')
            })
            .map(|rest| numbers(rest.split(')').next().unwrap()))
            .map(|at| from_middle(at[0], at[1]))
            .collect();
        let outer = sectors.iter().map(|s| s[2]).fold(0.0, f64::max);
        assert_eq!(names.len(), 24);
        for name in &names {
            assert!(
                *name > outer && (name - names[0]).abs() < 0.05,
                "a name starts {name} from the middle, another {}, round a ring {outer} wide",
                names[0]
            );
        }
    }
}

#[test]
fn a_single_unrooted_tip_is_finite() {
    let svg = Figure::new(region())
        .show_region_label(false)
        .push(TreeTrack::new(Tree::parse_newick("A;").unwrap()).unrooted())
        .to_svg();
    assert!(!svg.contains("NaN"));
    assert!(svg.contains(">A</text>"));
}

/// The value of `name` in the SVG tag `tag`, as a number.
fn number_in(tag: &str, name: &str) -> f64 {
    let from = tag.split(&format!(" {name}=\"")).nth(1).unwrap();
    from.split('"').next().unwrap().parse().unwrap()
}

#[test]
fn no_branch_or_tip_mark_of_an_unrooted_tree_reaches_its_strips() {
    use crate::style::RenderProfile;

    // Tips coloured by two kinds are round. Seven groups are more than a
    // palette of six, so those tips are shapes as well, and a square's corner
    // is the farthest any mark reaches. Two long branches a quarter turn apart
    // take each direction in turn, which puts tips towards the corners of the
    // drawing's box and its middle far from the node the layout is walked from.
    const BRANCH: &str = "#010203";
    let profiles = [
        RenderProfile::Compact,
        RenderProfile::Manuscript,
        RenderProfile::Presentation,
    ];
    let mut squares = 0;
    for (long, profile) in (0..12).flat_map(|long| profiles.map(|profile| (long, profile))) {
        for colouring in [None, Some("kind"), Some("group")] {
            let tips: Vec<String> = (0..12)
                .map(|at| {
                    let reach = if at == long || at == (long + 3) % 12 {
                        3.0
                    } else {
                        0.4
                    };
                    let held = format!("kind=k{},group=g{}", at % 2, at % 7);
                    format!("(t{at}[&host=a,{held}]:{reach},u{at}[&host=b,{held}]:0.2):0.3")
                })
                .collect();
            let tree = Tree::parse_annotated_newick(&format!("({});", tips.join(","))).unwrap();
            let mut track = TreeTrack::new(tree)
                .unrooted()
                .color(BRANCH)
                .show_scale_bar(false)
                .trait_categorical("host");
            if let Some(key) = colouring {
                track = track.tip_color_by(key);
            }
            let svg = Figure::new(region())
                .width(640.0)
                .profile(profile)
                .push(track)
                .to_svg();

            // Each sector of the strip as the numbers of its path: the first
            // outer corner is 0 and 1, the outer radius 2, the second outer
            // corner 7 and 8, and the inner radius 11.
            let sectors: Vec<Vec<f64>> = svg
                .split("<path d=\"M ")
                .skip(1)
                .map(|rest| {
                    rest.split('"')
                        .next()
                        .unwrap()
                        .split(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-'))
                        .filter_map(|piece| piece.parse().ok())
                        .collect()
                })
                .filter(|sector: &Vec<f64>| sector.len() == 18)
                .collect();
            assert_eq!(sectors.len(), 24, "a sector for each tip");
            let ring = sectors[0][11];
            // The strip's own middle, read off three of its corners, so that
            // a strip drawn round anywhere else is caught too.
            let corner = |at: usize| (sectors[at][0], sectors[at][1]);
            let (a, b, c) = (corner(0), corner(8), corner(16));
            let (d, e) = ((b.0 - a.0, b.1 - a.1), (c.0 - a.0, c.1 - a.1));
            let (dd, ee) = (d.0 * d.0 + d.1 * d.1, e.0 * e.0 + e.1 * e.1);
            let cross = 2.0 * (d.0 * e.1 - d.1 * e.0);
            let middle = (
                a.0 + (e.1 * dd - d.1 * ee) / cross,
                a.1 + (d.0 * ee - e.0 * dd) / cross,
            );
            let out = |x: f64, y: f64| (x - middle.0).hypot(y - middle.1);

            let ends: Vec<f64> = svg
                .split("<line")
                .skip(1)
                .map(|rest| rest.split('>').next().unwrap())
                .filter(|tag| tag.contains(BRANCH))
                .flat_map(|tag| {
                    let at = |name| number_in(tag, name);
                    [out(at("x1"), at("y1")), out(at("x2"), at("y2"))]
                })
                .collect();
            assert_eq!(ends.len(), 72, "two ends for each of the branches");
            let farthest = ends.iter().copied().fold(0.0, f64::max);
            assert!(
                farthest < ring && farthest > ring * 0.9,
                "{profile:?}, {long}: a branch ends {farthest} out, and the strip starts at {ring}"
            );

            // The marks on the tips, whose tooltips name the key they are
            // coloured by where a sector's names its host. One may end where
            // the strip starts, to the thousandth a position is written to.
            let mut marks = 0;
            let named = colouring.map(|key| format!("; {key} {}", &key[..1]));
            for mark in svg
                .split("<g>")
                .filter(|group| named.as_deref().is_some_and(|named| group.contains(named)))
            {
                let mark = mark.split("</g>").next().unwrap();
                let mut reach = 0.0f64;
                for tag in mark.split('<') {
                    let at = |name| number_in(tag, name);
                    if tag.starts_with("circle") {
                        reach = reach.max(out(at("cx"), at("cy")) + at("r"));
                    } else if tag.starts_with("rect") {
                        squares += 1;
                        for x in [at("x"), at("x") + at("width")] {
                            for y in [at("y"), at("y") + at("height")] {
                                reach = reach.max(out(x, y));
                            }
                        }
                    } else if let Some(points) = tag.strip_prefix("polygon points=\"") {
                        for point in points.split('"').next().unwrap().split(' ') {
                            let (x, y) = point.split_once(',').unwrap();
                            reach = reach.max(out(x.parse().unwrap(), y.parse().unwrap()));
                        }
                    }
                }
                assert!(
                    reach > 0.0 && reach < ring + 0.005,
                    "{profile:?}, {long}: a tip mark reaches {reach}, and the strip starts at {ring}"
                );
                marks += 1;
            }
            assert_eq!(marks, if colouring.is_some() { 24 } else { 0 });
        }
    }
    assert!(
        squares > 0,
        "no tip was a square, the farthest reaching mark"
    );
}

#[test]
fn a_tree_with_no_lengths_still_draws_as_a_phylogram() {
    let flat = Tree::parse_newick("((A,B),(C,D));").unwrap();
    let svg = Figure::new(region())
        .show_region_label(false)
        .push(TreeTrack::new(flat).show_tips(false))
        .to_svg();
    assert!(!svg.contains("NaN"));
}

#[test]
fn a_single_leaf_draws_without_dividing_by_zero() {
    let one = Tree::parse_newick("A;").unwrap();
    let svg = Figure::new(region())
        .show_region_label(false)
        .push(TreeTrack::new(one))
        .to_svg();
    assert!(!svg.contains("NaN"));
    assert!(svg.contains(">A</text>"));
}

#[test]
fn node_glyphs_keep_exact_values_and_clade_fields_keep_tip_counts() {
    let tree = Tree::parse_annotated_newick(concat!(
        "((A[&load=4,human=3,animal=1]:1,B[&load=9,human=2,animal=2]:1)",
        "outbreak[&load=16,human=6,animal=2]:1,",
        "C[&load=1,human=1,animal=0]:2)root[&load=25,human=7,animal=3];"
    ))
    .unwrap();
    let outbreak = tree.node_named("outbreak").unwrap();
    let svg = Figure::new(region())
        .width(620.0)
        .show_region_label(false)
        .push(
            TreeTrack::new(tree)
                .row_height(28.0)
                .node_glyph(
                    NodeGlyph::bubble("load")
                        .label("Isolates")
                        .target(NodeGlyphTarget::Internal),
                )
                .node_glyph(
                    NodeGlyph::donut(["human", "animal"])
                        .label("Host composition")
                        .target(NodeGlyphTarget::Leaves),
                )
                .clade_highlight(
                    CladeHighlight::new(outbreak)
                        .label("Transmission cluster")
                        .opacity(0.16),
                ),
        )
        .to_svg();
    assert!(svg.contains("outbreak; load 16"), "{svg}");
    assert!(svg.contains("A; human 3; animal 1"), "{svg}");
    assert!(svg.contains("Transmission cluster; 2 tips"), "{svg}");
    assert!(svg.contains("fill-opacity=\"0.16\""), "{svg}");
    assert!(svg.contains(">Isolates</text>"), "{svg}");
    assert!(svg.contains(">human</text>"), "{svg}");
    assert!(!svg.contains("NaN"));
}

#[test]
fn every_node_glyph_and_highlight_projects_without_losing_data() {
    let source = concat!(
        "((A[&load=4,x=3,y=1]:1,B[&load=9,x=2,y=2]:1)",
        "group[&load=16,x=6,y=2]:1,C[&load=1,x=1,y=0]:2)",
        "root[&load=25,x=7,y=3];"
    );
    for projection in [
        TreeProjection::Rectangular,
        TreeProjection::Circular,
        TreeProjection::Unrooted,
    ] {
        let tree = Tree::parse_annotated_newick(source).unwrap();
        let group = tree.node_named("group").unwrap();
        let mut track = TreeTrack::new(tree)
            .projection(projection)
            .radial_size(420.0)
            .node_glyph(NodeGlyph::bubble("load").target(NodeGlyphTarget::Internal))
            .node_glyph(NodeGlyph::pie(["x", "y"]).target(NodeGlyphTarget::Leaves))
            .node_glyph(NodeGlyph::stacked_bar(["x", "y"]).target(NodeGlyphTarget::Internal))
            .clade_highlight(CladeHighlight::new(group).label("group"));
        if projection == TreeProjection::Unrooted {
            track = track.unrooted();
        }
        let svg = Figure::new(region())
            .width(600.0)
            .show_region_label(false)
            .push(track)
            .to_svg();
        assert!(svg.contains("group; load 16"), "{projection:?}: {svg}");
        assert!(svg.contains("A; x 3; y 1"), "{projection:?}: {svg}");
        assert!(svg.contains("group; 2 tips"), "{projection:?}: {svg}");
        assert!(!svg.contains("NaN"), "{projection:?}: {svg}");
    }
}

#[test]
fn the_tips_beyond_an_edge_are_counted_the_same_whether_walked_or_looked_up() {
    // The unrooted layout used to answer "how many tips lie that way" by
    // walking that way and counting, once per edge, which made a large tree
    // quadratic: 121 ms at 500 rows but 2836 at 8000, while the other two
    // projections stayed flat. ComponentTerminals answers the same question
    // from one pass. This is the check that the two answers agree, on every
    // directed edge, for shapes that break lazy reasoning: a star has one
    // node adjacent to everything, a caterpillar is as deep as it is wide,
    // and a hidden clade can leave the visible edges in disconnected pieces,
    // where a count taken across pieces would be wrong.
    let walked = |start: usize,
                  blocked: usize,
                  adjacency: &[Vec<(usize, f64)>],
                  terminals: &BTreeSet<usize>| {
        let mut count = 0usize;
        let mut stack = vec![(start, blocked)];
        while let Some((node, parent)) = stack.pop() {
            count += usize::from(terminals.contains(&node));
            for (next, _) in &adjacency[node] {
                if *next != parent {
                    stack.push((*next, node));
                }
            }
        }
        count
    };

    let shapes = [
        (
            "star",
            Tree::parse_newick("(a:0.1,b:0.2,c:0.3,d:0.4,e:0.5,f:0.6);").unwrap(),
        ),
        (
            "caterpillar",
            Tree::parse_newick(&format!("{}t8:0.1{};", "(t0:0.1,".repeat(8), ")".repeat(8)))
                .unwrap(),
        ),
        ("one tip", Tree::parse_newick("(only:0.5);").unwrap()),
        ("balanced", balanced(64)),
    ];

    let mut edges = 0usize;
    for (name, tree) in shapes {
        // Nothing collapsed, then every other internal node, then all of
        // them: collapsing is what hides nodes, and hidden nodes are what can
        // leave the visible edges in disconnected pieces.
        let internal: Vec<usize> = (0..tree.nodes().len())
            .filter(|node| !tree.nodes()[*node].is_leaf())
            .collect();
        let folds: [BTreeSet<usize>; 3] = [
            BTreeSet::new(),
            internal.iter().copied().step_by(2).collect(),
            internal.iter().copied().collect(),
        ];
        for (fold, collapsed) in folds.into_iter().enumerate() {
            let cap = fold;
            let visibility = visible_nodes(&tree, &collapsed);
            let terminals: BTreeSet<usize> =
                visible_terminals(&tree, &collapsed).into_iter().collect();
            let mut adjacency: Vec<Vec<(usize, f64)>> = vec![Vec::new(); tree.nodes().len()];
            for (node, clade) in tree.nodes().iter().enumerate() {
                let Some(parent) = clade.parent else { continue };
                if !visibility[node] || !visibility[parent] {
                    continue;
                }
                adjacency[parent].push((node, 1.0));
                adjacency[node].push((parent, 1.0));
            }

            let counts = ComponentTerminals::new(&adjacency, &terminals);
            for node in 0..adjacency.len() {
                for (next, _) in &adjacency[node] {
                    let want = walked(*next, node, &adjacency, &terminals);
                    assert_eq!(
                        counts.beyond(*next, node),
                        want,
                        "{name} at cap {cap:?}: beyond({next}, {node})"
                    );
                    edges += 1;
                }
            }
        }
    }
    assert!(
        edges > 200,
        "only {edges} edges checked, too few to mean much"
    );
}

#[test]
fn an_unrooted_tree_is_centred_on_its_own_drawing_and_stays_inside_the_band() {
    // The layout's origin is whichever node the walk started from, and a tree
    // hangs off that node however its branches happen to fall. Fitting the
    // drawing by its distance from that origin left it off centre and small:
    // measured against the binary built before the fix, a two hundred tip tree
    // sat 47.8 px off the middle of its band and its branches spanned 454 px
    // of an 866 px band, and a tree with one long branch sat 82.3 px off and
    // spanned 74 px of 566. The same two are now 0.0 px off and 692 px, and
    // 5.8 px off and 174 px. Neither ran outside the clip; an earlier note
    // here said they did, which came from measuring the scale bar, a rule
    // drawn the full width of the figure, as though it were a branch.
    // One long branch, so the drawing is lopsided while the walk still starts
    // from the middle of the chain: the starting node is picked by how many
    // tips lie each way, which a long branch does not change, so the origin
    // and the middle of the picture are in different places.
    // Each tip named apart, since two tips of one name are said under the
    // tree, and a line of text there would move the drawing it measures.
    let caterpillar = Tree::parse_newick(&format!(
        "{}t24:40.0{};",
        (0..24).map(|at| format!("(t{at}:0.4,")).collect::<String>(),
        ")".repeat(24)
    ))
    .unwrap();
    let svg = Figure::new(region())
        .width(600.0)
        .show_region_label(false)
        .push(TreeTrack::new(caterpillar).unrooted().show_scale_bar(false))
        .to_svg();

    let numbers = |tag: &str| {
        svg.split(tag)
            .skip(1)
            .filter_map(|piece| piece.split('"').next()?.parse::<f64>().ok())
            .collect::<Vec<_>>()
    };
    let xs: Vec<f64> = numbers("x1=\"")
        .into_iter()
        .chain(numbers("x2=\""))
        .collect();
    let ys: Vec<f64> = numbers("y1=\"")
        .into_iter()
        .chain(numbers("y2=\""))
        .collect();
    assert!(
        xs.len() > 40,
        "too few branches to mean anything: {}",
        xs.len()
    );

    let rect = svg
        .split("<clipPath")
        .nth(1)
        .and_then(|piece| piece.split("<rect ").nth(1))
        .expect("the track is clipped");
    let of = |name: &str| {
        rect.split(&format!("{name}=\""))
            .nth(1)
            .and_then(|piece| piece.split('"').next())
            .and_then(|value| value.parse::<f64>().ok())
            .expect("the clip carries this")
    };
    let (left, top) = (of("x"), of("y"));
    let (right, bottom) = (left + of("width"), top + of("height"));

    let (x0, x1) = (
        xs.iter().copied().fold(f64::MAX, f64::min),
        xs.iter().copied().fold(f64::MIN, f64::max),
    );
    let (y0, y1) = (
        ys.iter().copied().fold(f64::MAX, f64::min),
        ys.iter().copied().fold(f64::MIN, f64::max),
    );
    assert!(
        x0 >= left - 0.5 && x1 <= right + 0.5 && y0 >= top - 0.5 && y1 <= bottom + 0.5,
        "the drawing runs outside its band: x {x0}..{x1} and y {y0}..{y1} in {left}..{right} by {top}..{bottom}"
    );
    // Centred within a pixel, not merely inside.
    let slack = 1.0;
    assert!(
        ((x0 + x1) / 2.0 - (left + right) / 2.0).abs() < slack
            && ((y0 + y1) / 2.0 - (top + bottom) / 2.0).abs() < slack,
        "the drawing is off centre: middle ({}, {}) against band middle ({}, {})",
        (x0 + x1) / 2.0,
        (y0 + y1) / 2.0,
        (left + right) / 2.0,
        (top + bottom) / 2.0
    );
}

#[test]
fn an_unrooted_tree_moves_its_names_to_a_ring_only_once_they_would_collide() {
    // Measured on forty five trees of eight to forty tips: with the names at
    // the tips, every figure that really had two names touching had its
    // closest pair under eight tenths of a body, so that is where the drawing
    // gives up on tip names and gathers them onto a circle with a leader each.
    let leaders = |tips: usize| {
        let svg = Figure::new(region())
            .width(700.0)
            .show_region_label(false)
            .push(TreeTrack::new(balanced(tips)).unrooted())
            .to_svg();
        svg.matches("stroke-width=\"0.8\"").count()
    };
    assert_eq!(leaders(6), 0, "six names fit at their own tips");
    assert!(
        leaders(128) >= 128,
        "a hundred and twenty eight names cannot fit at their tips and must be gathered"
    );
}

#[test]
fn folding_ranks_clades_by_the_same_size_the_tree_would_report() {
    // Folding takes the smallest clade first, and it used to ask the tree for
    // each clade's size from inside the sort. That call collects the whole
    // subtree into a vector to count the leaves in it, so ranking n clades is
    // n traversals and a sort asks for a key more than once each: a hundred
    // thousand tip tree took 785 ms to reach sixty rows, against 69 ms to draw
    // all hundred thousand with no cap at all. The sizes now come off the walk
    // that is already being made, and these are the folds that ranking picks.
    // On a balanced sixty four they are exact: four rows is the four sixteens,
    // and nothing else adds up to it smallest first.
    let folds = |cap: usize| {
        let svg = Figure::new(region())
            .push(TreeTrack::new(balanced(64)).max_rows(Some(cap)))
            .to_svg();
        let mut folded: Vec<usize> = svg
            .split("<text")
            .skip(1)
            .filter_map(|piece| {
                let body = piece.split('>').nth(1)?.split('<').next()?;
                let at = body.rfind(" +")?;
                body[at + 2..]
                    .split(' ')
                    .next()?
                    .parse::<usize>()
                    .ok()
                    .map(|more| more + 1)
            })
            .collect();
        folded.sort_unstable();
        folded
    };
    assert_eq!(folds(4), vec![16, 16, 16, 16]);
    assert_eq!(folds(9), vec![4, 4, 8, 8, 8, 8, 8, 8, 8]);
    assert_eq!(folds(31), [vec![2; 30], vec![4]].concat());
    // Whatever it folds, no tip is lost and the cap is met exactly.
    for cap in [4usize, 9, 31] {
        let folded = folds(cap);
        let saved: usize = folded.iter().map(|size| size - 1).sum();
        assert_eq!(64 - saved, cap, "a cap of {cap} did not land on {cap} rows");
    }
}

#[test]
fn a_folded_triangle_names_the_clade_it_stands_for() {
    // A tooltip that said "clade (128 tips)" told a reader how big the
    // triangle is and nothing about which part of the tree it is. The two tips
    // at its ends name it instead: the tips under a node are a run, so the
    // first and the last of them pick out one clade and no other, which is
    // also an address anything driving the program can hand back to open it.
    let tree = balanced(64);
    let svg = Figure::new(region())
        .push(TreeTrack::new(tree.clone()).max_rows(Some(4)))
        .to_svg();
    let titles: Vec<&str> = svg
        .split("<title>")
        .skip(1)
        .filter_map(|piece| piece.split("</title>").next())
        .filter(|title| title.contains(" to "))
        .collect();
    assert_eq!(titles.len(), 4, "four folds, four addresses: {svg}");
    assert_eq!(
        titles[0], "clade (16 tips), t0 to t15",
        "the first triangle holds the first sixteen tips"
    );
    assert_eq!(titles[3], "clade (16 tips), t48 to t63");

    // And a one tip fold has nothing to span, so it says its size alone.
    let pair = Tree::parse_newick("((a:0.1,b:0.1):0.1,c:0.1);").unwrap();
    let one = Figure::new(region())
        .push(TreeTrack::new(pair).max_rows(Some(2)))
        .to_svg();
    assert!(
        one.contains("<title>clade (2 tips), a to b</title>"),
        "{one}"
    );
}

#[test]
fn a_triangle_prints_an_address_the_focus_flag_takes() {
    // The viewer used to read this off the page and hand it back, and does not
    // any more: it flies over coordinates the crate works out, so there are no
    // triangles in it to click. The address is still what a reader gets from a
    // figure and types at a shell, so the two halves are still checked against
    // each other here.
    let svg = Figure::new(region())
        .push(TreeTrack::new(balanced(32)).max_rows(Some(4)))
        .to_svg();
    let title = svg
        .split("<title>")
        .skip(1)
        .filter_map(|piece| piece.split("</title>").next())
        .find(|title| title.contains(" to "))
        .expect("a folded tree has a triangle");

    let (label, rest) = title.split_once(" (").expect("a bracket");
    let (held, span) = rest.split_once("), ").expect("a close and a comma");
    let (first, last) = span.split_once(" to ").expect("two names");
    assert_eq!(label, "clade");
    assert_eq!(held, "8 tips");
    assert_eq!((first, last), ("t0", "t7"));

    let line = format!("tree:1-1 --tree t.nwk --focus {first},{last}");
    let words: Vec<String> = line.split_whitespace().map(String::from).collect();
    match crate::cli::args::parse(&words).expect("the address parses as a flag") {
        crate::cli::args::Request::Draw(invocation) => assert_eq!(
            invocation.tracks[0].focus,
            Some(vec![first.to_string(), last.to_string()])
        ),
        other => panic!("expected a figure, got {other:?}"),
    }
}

#[test]
fn a_round_tree_is_as_tall_as_the_band_it_is_given_is_wide() {
    // The disc is drawn into the shorter of the band's two sides, so the height
    // reserved for it has to come from the same number the drawing gets. It
    // used to come from the figure's inner right edge instead, which never
    // moves: the height stayed put while the band narrowed under it, and the
    // disc shrank inside a reservation it no longer filled. Two hundred tips at
    // 900 px kept a height of 905.515 px while the disc went from radius 339.40
    // to 283.40 with nothing changed but the length of this track's own gutter
    // label, closing the gap between names from 10.66 px to 8.90 against an
    // 11 px body.
    let band = |label: &str| {
        let svg = Figure::new(region())
            .width(900.0)
            .show_region_label(false)
            .push(TreeTrack::new(balanced(400)).circular().label(label))
            .to_svg();
        let rect = svg
            .split("<clipPath")
            .nth(1)
            .and_then(|piece| piece.split("<rect ").nth(1))
            .expect("the track is clipped");
        let of = |name: &str| {
            rect.split(&format!("{name}=\""))
                .nth(1)
                .and_then(|piece| piece.split('"').next())
                .and_then(|value| value.parse::<f64>().ok())
                .expect("the clip carries this")
        };
        (of("width"), of("height"))
    };

    // Square, because the disc wants more room than the band has and takes all
    // of it in both directions.
    for label in ["t", "a rather longer name for this track"] {
        let (wide, tall) = band(label);
        assert!(
            (wide - tall).abs() < 0.01,
            "{label:?}: the band is {wide} by {tall}, so the disc does not fill what was reserved"
        );
    }

    // And the band really does move with the label, or the check above would
    // be measuring one case twice.
    let (short, _) = band("t");
    let (long, _) = band("a rather longer name for this track");
    assert!(
        long < short - 50.0,
        "a longer gutter label should leave a narrower band: {short} then {long}"
    );
}

#[test]
fn a_folded_clade_is_drawn_in_the_colour_its_value_earns() {
    // A cell with a value and no colour to draw it in is an empty outline, and
    // an empty outline is how this figure says it knows nothing. The colours
    // come from a domain built by walking the drawn nodes, and a folded row's
    // value belongs to none of them: it is what its tips agree on. So the
    // domain is fed the row values too, or forty rows of lineage come out as
    // forty empty outlines with forty tooltips that each name a lineage.
    let tree = Tree::parse_annotated_newick(concat!(
        "((a[&group=one]:0.1,b[&group=one]:0.1):0.1,",
        "(c[&group=two]:0.1,d[&group=two]:0.1):0.1);"
    ))
    .unwrap();
    let svg = Figure::new(region())
        .show_region_label(false)
        .push(
            TreeTrack::new(tree)
                .max_rows(Some(2))
                .trait_categorical("group"),
        )
        .to_svg();

    // Both rows are folded, both clades agree, and the two values are
    // different, so two cells are filled and they are not the same colour.
    let filled: Vec<&str> = svg
        .split("<rect")
        .skip(1)
        .filter_map(|piece| piece.split("fill=\"").nth(1)?.split('"').next())
        .filter(|fill| fill.starts_with('#') && *fill != "#ffffff")
        .collect();
    assert_eq!(filled.len(), 2, "one filled cell per folded row: {svg}");
    assert_ne!(
        filled[0], filled[1],
        "two clades that agree on different values are two colours: {svg}"
    );
    assert!(svg.contains("a +1 more; group one"), "{svg}");
    assert!(svg.contains("c +1 more; group two"), "{svg}");
}

#[test]
fn a_clade_whose_tips_agree_is_coloured_as_that_clade() {
    // Colouring by an annotation keyed on sample names reaches the tips and
    // stops there, because a branch above them carries no sample's value: a
    // two hundred tip tree coloured by lineage had its two hundred terminal
    // branches in six colours and all three hundred and ninety seven internal
    // ones left plain, which says the clades are of unknown lineage when every
    // tip in them says otherwise. A branch now takes the value its descendants
    // agree on, and a branch above two lineages stays plain, which is true.
    let tree = Tree::parse_annotated_newick(concat!(
        "((a[&group=one]:0.1,b[&group=one]:0.1):0.1,",
        "(c[&group=two]:0.1,d[&group=two]:0.1):0.1);"
    ))
    .unwrap();
    let svg = Figure::new(region())
        .show_region_label(false)
        .push(TreeTrack::new(tree).color_by("group"))
        .to_svg();

    let strokes: Vec<&str> = svg
        .split("<line")
        .skip(1)
        .filter_map(|piece| piece.split("stroke=\"").nth(1)?.split('"').next())
        .filter(|stroke| stroke.starts_with('#'))
        .collect();
    let coloured: Vec<&&str> = strokes
        .iter()
        .filter(|stroke| **stroke != Theme::light().foreground && **stroke != Theme::light().rule)
        .collect();
    assert!(
        coloured.len() >= 6,
        "each pair and the branch holding it takes a colour: {strokes:?}"
    );
    let hues: std::collections::BTreeSet<&&str> = coloured.into_iter().collect();
    assert_eq!(hues.len(), 2, "two groups, two colours: {svg}");
    // And the root, which holds both groups, is not either of them.
    assert!(
        strokes.contains(&Theme::light().foreground.as_str()),
        "the branch above two groups stays plain: {svg}"
    );
}

/// The canvas draws the strips itself, so it has to be told what the figure
/// would draw rather than working it out again from the sheet. Two pictures of
/// one tree disagreeing about which blue is which is worse than one picture.
#[test]
fn resolved_strips_say_what_the_figure_would_draw() {
    let tree = Tree::parse_annotated_newick(
        "((a[&place=\"Valencia\"]:1,b[&place=\"Valencia\"]:1):1,c[&place=\"Lisbon\"]:1);",
    )
    .unwrap();
    let theme = Theme::light();
    let track = TreeTrack::new(tree).trait_column(TraitColumn::categorical("place"));
    let strips = track.strips(&theme);

    assert_eq!(strips.len(), 1, "one column in, one column out");
    let strip = &strips[0];
    assert_eq!(strip.key, "place");
    assert_eq!(strip.levels.len(), 2, "two places, two levels");

    // The colours are the theme's own, in the order the palette went round.
    for (at, level) in strip.levels.iter().enumerate() {
        assert_eq!(
            level.color,
            theme.color(at),
            "level {at} is not the palette's"
        );
    }

    let named = |name: &str| {
        let node = track.tree().node_named(name).unwrap();
        strip.of[node].map(|at| strip.levels[at].value.clone())
    };
    assert_eq!(named("a").as_deref(), Some("Valencia"));
    assert_eq!(named("b").as_deref(), Some("Valencia"));
    assert_eq!(named("c").as_deref(), Some("Lisbon"));
    assert_ne!(
        strip.of[track.tree().node_named("a").unwrap()],
        strip.of[track.tree().node_named("c").unwrap()],
        "two places share a level"
    );

    // The parent of a and b agrees with both, which is how a sheet keyed by
    // sample name reaches a branch at all.
    let parent = track.tree().nodes()[track.tree().node_named("a").unwrap()]
        .parent
        .unwrap();
    assert_eq!(
        strip.of[parent],
        strip.of[track.tree().node_named("a").unwrap()],
        "the branch above two Valencias is not Valencia"
    );
}

/// A continuous column has no levels of its own, so it is given bands. That is
/// a choice the canvas makes and the SVG does not, and it has to be a choice
/// that still puts the low values at one end and the high at the other.
#[test]
fn a_continuous_column_comes_back_in_bands() {
    let tree =
        Tree::parse_annotated_newick("((a[&depth=0.0]:1,b[&depth=50.0]:1):1,c[&depth=100.0]:1);")
            .unwrap();
    let track = TreeTrack::new(tree).trait_column(TraitColumn::continuous("depth"));
    let strips = track.strips(&Theme::light());
    let strip = &strips[0];
    assert_eq!(strip.levels.len(), 16, "sixteen bands");

    let band = |name: &str| strip.of[track.tree().node_named(name).unwrap()].unwrap();
    assert_eq!(band("a"), 0, "the smallest value is not in the first band");
    assert_eq!(band("c"), 15, "the largest value is not in the last band");
    assert!(
        band("a") < band("b") && band("b") < band("c"),
        "the bands do not follow the values"
    );
    assert_ne!(strip.levels[0].color, strip.levels[15].color);
}

/// The colour drawn under each tooltip that starts with `title`, in order.
///
/// A strip cell and a branch each carry their own `<title>` and are drawn
/// right after it, so the first paint after the title is the one it names.
fn painted_under(svg: &str, title: &str) -> Vec<String> {
    svg.split("<title>")
        .skip(1)
        .filter(|piece| piece.starts_with(title))
        .filter_map(|piece| {
            let after = piece.split("</title>").nth(1)?;
            ["fill=\"#", "stroke=\"#"]
                .iter()
                .filter_map(|attribute| {
                    after
                        .find(attribute)
                        .map(|at| (at, &after[at + attribute.len() - 1..]))
                })
                .min_by_key(|(at, _)| *at)
                .map(|(_, rest)| rest[..7].to_string())
        })
        .collect()
}

/// Three orders of three countries that all disagree. The tree meets Spain
/// first (Zed and Yan), a sheet sorting its rows by name meets Portugal first
/// (Abe), and sorting the countries themselves puts Peru first.
fn countries() -> Tree {
    Tree::parse_annotated_newick(
        "((Zed[&country=Spain]:1,Yan[&country=Spain]:1):1,\
         (Abe[&country=Portugal]:1,Bo[&country=Peru]:1):1);",
    )
    .unwrap()
}

#[test]
fn the_key_a_tree_hands_out_names_each_level_in_the_colour_it_is_drawn_in() {
    // A key built from the sample sheet numbered the levels the way the sheet
    // sorts its rows, and the tree numbers them the way it meets them, so a
    // figure of two countries printed each one's colour beside the other's
    // name. The tree's own key is read off the count it paints from.
    let track = TreeTrack::new(countries())
        .color_by("country")
        .trait_categorical("country");
    let legend = track.legend(&Theme::light());
    let svg = drawn(track);

    let mut keyed = 0;
    for item in legend.items() {
        let crate::track::legend::LegendItem::Key { label, color, .. } = item else {
            panic!("a categorical key has no ramp: {item:?}");
        };
        let level = label.strip_prefix("country: ").expect("keyed by country");
        let tip = match level {
            "Spain" => "Zed",
            "Portugal" => "Abe",
            "Peru" => "Bo",
            other => panic!("a level the tree does not hold: {other}"),
        };
        let cells = painted_under(&svg, &format!("{tip}; country {level}"));
        assert_eq!(
            cells,
            std::slice::from_ref(color),
            "the {level} cell against its key"
        );
        let branches = painted_under(&svg, &format!("country {level}"));
        assert!(!branches.is_empty(), "no branch says {level}");
        assert!(
            branches.iter().all(|painted| painted == color),
            "a {level} branch in {branches:?} against the key's {color}"
        );
        keyed += 1;
    }
    assert_eq!(keyed, 3, "every level once, and the column not twice");
    assert_eq!(painted_under(&svg, "Zed; country Spain"), [colour(0)]);
}

#[test]
fn folding_a_clade_does_not_repaint_the_rest_of_the_tree() {
    // The first clade disagrees, so folded it shows nothing, and the levels
    // only it held are then nowhere on screen. Counted from the nodes on
    // screen, Spain was met first and took the first colour, on its branch
    // and in its cell alike; counted over the tree, it keeps the one it had.
    let tree = Tree::parse_annotated_newick(
        "((A[&country=Peru]:1,B[&country=Chile]:1)mixed:1,\
         (C[&country=Spain]:1,D[&country=Peru]:1):1);",
    )
    .unwrap();
    let mixed = tree.node_named("mixed").unwrap();
    for projection in [
        TreeProjection::Rectangular,
        TreeProjection::Circular,
        TreeProjection::Unrooted,
    ] {
        let track = || {
            TreeTrack::new(tree.clone())
                .projection(projection)
                .color_by("country")
                .trait_categorical("country")
        };
        let whole = drawn(track());
        let shut = drawn(track().collapse(mixed));
        for title in ["C; country Spain", "country Spain"] {
            let open = painted_under(&whole, title);
            assert!(!open.is_empty(), "{title} is not drawn in {projection:?}");
            assert_eq!(
                painted_under(&shut, title)[0],
                open[0],
                "{title} changed colour when a clade folded, in {projection:?}"
            );
        }
        assert_eq!(painted_under(&shut, "C; country Spain"), [colour(2)]);
    }
}

#[test]
fn every_projection_paints_a_level_in_the_same_colour() {
    // One count serves all three, so a level is one colour however the tree
    // is laid out, on its branches and in its cells.
    let colours = |projection: TreeProjection| {
        let svg = drawn(
            TreeTrack::new(countries())
                .projection(projection)
                .color_by("country")
                .trait_categorical("country"),
        );
        [
            "Zed; country Spain",
            "Abe; country Portugal",
            "Bo; country Peru",
            "country Spain",
            "country Peru",
        ]
        .map(|title| painted_under(&svg, title)[0].clone())
    };
    let rectangular = colours(TreeProjection::Rectangular);
    assert_eq!(
        rectangular[..3],
        [colour(0), colour(1), colour(2)],
        "the tree's own order"
    );
    assert_eq!(colours(TreeProjection::Circular), rectangular);
    assert_eq!(colours(TreeProjection::Unrooted), rectangular);
}

#[test]
fn a_numeric_key_is_keyed_as_a_ramp_over_the_whole_tree() {
    let tree =
        Tree::parse_annotated_newick("((A[&year=2001]:1,B[&year=2019]:1):1,C[&year=2010]:2);")
            .unwrap();
    let legend = TreeTrack::new(tree)
        .color_by("year")
        .legend(&Theme::light());
    let [crate::track::legend::LegendItem::Ramp {
        label, low, high, ..
    }] = legend.items()
    else {
        panic!("one ramp: {:?}", legend.items());
    };
    assert_eq!(
        (label.as_str(), low.as_str(), high.as_str()),
        ("year", "2001", "2019")
    );
}

#[test]
fn a_ramp_with_no_number_under_it_is_left_out_of_the_key() {
    // A column asked for as continuous over an annotation nobody carries has
    // no range, and its ends would be the placeholders an empty count starts
    // at: a range three hundred digits long.
    let legend = TreeTrack::new(tree())
        .trait_continuous("nothing")
        .legend(&Theme::light());
    assert!(legend.items().is_empty(), "{:?}", legend.items());
}

#[test]
fn a_column_from_a_sheet_colours_the_tree_the_way_the_sheet_does() {
    // The sheet lists Portugal first, then Peru, then Spain; the tree meets
    // Spain first. Handed the sheet's column, the tree deals the palette in
    // the sheet's order, so its strip, its branches and its key agree with the
    // strip the same sheet draws beside any other track.
    let column = TraitColumn::categorical("country").levels(["Portugal", "Peru", "Spain", "Chile"]);
    let track = TreeTrack::new(countries())
        .color_by("country")
        .trait_column(column);
    let legend = track.legend(&Theme::light());
    let svg = drawn(track);
    assert_eq!(painted_under(&svg, "Abe; country Portugal"), [colour(0)]);
    assert_eq!(painted_under(&svg, "Bo; country Peru"), [colour(1)]);
    assert_eq!(painted_under(&svg, "Zed; country Spain"), [colour(2)]);
    assert!(painted_under(&svg, "country Spain")
        .iter()
        .all(|painted| *painted == colour(2)));
    // Chile is in the sheet and on no tip here: it keeps its colour for the
    // other strips and stays out of this key, which names the rest as a
    // reader sorts them, each in the colour the sheet dealt it.
    let keyed: Vec<&str> = legend
        .items()
        .iter()
        .filter_map(|item| match item {
            crate::track::legend::LegendItem::Key { label, .. } => Some(label.as_str()),
            _ => None,
        })
        .collect();
    assert_eq!(
        keyed,
        ["country: Peru", "country: Portugal", "country: Spain"]
    );
}

/// Branches coloured by a column deal the palette as that column's strip
/// does, from the colour the column starts at, so a level is one colour on a
/// branch and in the cell beside its tip.
#[test]
fn branches_coloured_by_a_column_start_where_the_column_does() {
    let track = TreeTrack::new(tree())
        .trait_column(TraitColumn::categorical("country").first_color(3))
        .color_by("country");
    assert_eq!(track.color_levels().first, 3);
    let plain = TreeTrack::new(tree()).color_by("country");
    assert_eq!(
        plain.color_levels().first,
        0,
        "no column, the palette's start"
    );
}

/// A phylogram's widths are branch lengths, and with no rule to read them
/// against they measured nothing a reader could name. So the rule is drawn
/// unless it is asked not to be, and only where there are lengths to measure.
#[test]
fn a_phylogram_draws_its_scale_bar_unless_asked_not_to() {
    let drawn = |track: TreeTrack| Figure::new(region()).push(track).to_svg();
    let bar = "branch length scale";
    assert!(drawn(TreeTrack::new(tree())).contains(bar));
    assert!(!drawn(TreeTrack::new(tree()).show_scale_bar(false)).contains(bar));
    assert!(!drawn(TreeTrack::new(tree()).shape(TreeShape::Cladogram)).contains(bar));
    // A topology with no lengths has nothing to measure, and no room is held
    // under it for a bar that is not drawn.
    let bare = Tree::parse_newick("((A,B),(C,D));").unwrap();
    let scale = Scale::new(&region(), 0.0, 100.0);
    assert_eq!(
        TreeTrack::new(bare.clone()).height(&scale),
        TreeTrack::new(bare.clone())
            .show_scale_bar(false)
            .height(&scale)
    );
    assert!(!drawn(TreeTrack::new(bare)).contains(bar));
}

/// The centre of every row, from where its name is set, and the height of
/// every tip branch, in a panel with an ultrametric tree beside it, whose
/// tips all end at one x.
fn rows_and_tips(svg: &str, names: &[&str]) -> (Vec<f64>, Vec<f64>) {
    let attr = |tag: &str, key: &str| -> Option<f64> {
        tag.split(&format!(" {key}=\""))
            .nth(1)?
            .split('"')
            .next()?
            .parse()
            .ok()
    };
    // A name's baseline is its row's centre and 0.35 of its size, the rule
    // every row of the crate sets its name by.
    let rows: Vec<f64> = names
        .iter()
        .map(|name| {
            let at = svg
                .find(&format!(">{name}</text>"))
                .unwrap_or_else(|| panic!("no row {name}"));
            let tag = &svg[svg[..at].rfind("<text").unwrap()..at];
            attr(tag, "y").unwrap() - 0.35 * attr(tag, "font-size").unwrap()
        })
        .collect();
    let horizontal: Vec<(f64, f64)> = svg
        .split("<line")
        .skip(1)
        .filter_map(|piece| {
            let tag = piece.split('>').next()?;
            let (x1, y1, x2, y2) = (
                attr(tag, "x1")?,
                attr(tag, "y1")?,
                attr(tag, "x2")?,
                attr(tag, "y2")?,
            );
            (y1 == y2 && x2 > x1 && x2 < 140.0).then_some((x2, y1))
        })
        .collect();
    let right = horizontal
        .iter()
        .map(|line| line.0)
        .fold(f64::MIN, f64::max);
    let mut tips: Vec<f64> = horizontal
        .iter()
        .filter(|line| (line.0 - right).abs() < 0.01)
        .map(|line| line.1)
        .collect();
    tips.sort_by(f64::total_cmp);
    (rows, tips)
}

/// Every row sits beside its own tip when the tree has a tip the panel lacks.
/// Drawn whole, the tree put each row after the missing one beside the branch
/// of the tip before it, and nothing said so.
#[test]
fn a_panel_beside_a_tree_with_a_tip_it_lacks_keeps_every_row_on_its_tip() {
    use crate::read::sheet::sheet;
    use crate::track::traits::Traits;
    use crate::{DomainArchitecture, DomainTrack, MatrixRow, MatrixTrack, MsaSequence, MsaTrack};
    use crate::{SnpSite, SnpTrack};
    let tree = || Tree::parse_newick("((tipA:0.1,tipB:0.1):0.3,(tipC:0.1,tipD:0.1):0.3);").unwrap();
    let names = ["tipA", "tipC", "tipD"];
    // Headings over the rows, which the matrix left out of its tree's start.
    let traits = || {
        let held = sheet("sample\tgroup\ntipA\tx\ntipC\ty\ntipD\tx\n").unwrap();
        Traits::from_sheet(&held).strips(held.columns.clone())
    };
    let check = |panel: &str, svg: String| {
        let (rows, tips) = rows_and_tips(&svg, &names);
        assert_eq!(
            tips.len(),
            rows.len(),
            "{panel}: {} tips for {} rows",
            tips.len(),
            rows.len()
        );
        for (row, tip) in rows.iter().zip(&tips) {
            assert!(
                (row - tip).abs() < 0.6,
                "{panel}: row centred at {row}, tip at {tip}"
            );
        }
        assert!(
            svg.contains("1 tip of the tree has no row"),
            "{panel}: {svg}"
        );
    };
    let sequences: Vec<MsaSequence> = names
        .iter()
        .map(|name| MsaSequence::new(*name, b"ACGTACGTAC".to_vec()))
        .collect();
    check(
        "alignment",
        Figure::new(Region::new("aln", 0, 10).unwrap())
            .push(
                MsaTrack::new(sequences.clone())
                    .tree(tree())
                    .traits(traits()),
            )
            .to_svg(),
    );
    let rows: Vec<MatrixRow> = names
        .iter()
        .map(|name| MatrixRow::new(*name, vec![1.0]))
        .collect();
    check(
        "matrix",
        Figure::new(Region::new("chr1", 0, 100).unwrap())
            .push(
                MatrixTrack::new(vec![10], rows)
                    .tree(tree())
                    .traits(traits()),
            )
            .to_svg(),
    );
    let sites = vec![SnpSite::new(5, b'A', b"AGG".to_vec())];
    let names_owned: Vec<String> = names.iter().map(|name| name.to_string()).collect();
    check(
        "variable sites",
        Figure::new(Region::new("sites", 0, 1).unwrap())
            .push(
                SnpTrack::new(names_owned, sites)
                    .tree(tree())
                    .traits(traits()),
            )
            .to_svg(),
    );
    let domains: Vec<DomainArchitecture> = names
        .iter()
        .map(|name| DomainArchitecture::new(*name, 100))
        .collect();
    check(
        "domains",
        Figure::new(Region::new("protein", 0, 100).unwrap())
            .push(DomainTrack::new(domains).tree(tree()).traits(traits()))
            .to_svg(),
    );
}

/// The tree beside rows is cut to the rows that are drawn, so no branch leads
/// off the band to a row a cap left out, and counts the tips with no row.
#[test]
fn the_tree_beside_rows_is_cut_to_the_rows_drawn() {
    let tree = Tree::parse_newick("((tipA,tipB),(tipC,tipD));").unwrap();
    let rows: Vec<String> = ["tipA", "tipC", "tipD", "tipZ"]
        .iter()
        .map(|n| n.to_string())
        .collect();
    let (cut, without_row) = tree_beside_rows(&tree, &rows, 2);
    assert_eq!(cut.unwrap().leaf_names(), ["tipA", "tipC"]);
    assert_eq!(without_row, 1, "tipB has no row; tipD's is only hidden");
    // Every tip on a drawn row: the tree itself, not a copy.
    let (whole, none) = tree_beside_rows(
        &tree,
        &["tipA", "tipB", "tipC", "tipD"].map(String::from),
        4,
    );
    assert!(matches!(whole, Some(std::borrow::Cow::Borrowed(_))));
    assert_eq!(none, 0);
}

/// The marks drawn under a title, each as the shape it is and its fill, in
/// the order drawn: a ring under a symbol comes first, the symbol after it.
fn marks_under(svg: &str, title: &str) -> Vec<(crate::style::Symbol, String)> {
    use crate::style::Symbol;
    let Some(piece) = svg
        .split("<title>")
        .skip(1)
        .find(|piece| piece.starts_with(&format!("{title}</title>")))
    else {
        return Vec::new();
    };
    let group = piece.split("</g>").next().unwrap_or_default();
    group
        .split('<')
        .skip(1)
        .filter_map(|element| {
            let fill = element
                .split("fill=\"")
                .nth(1)?
                .split('"')
                .next()?
                .to_string();
            let shape = if element.starts_with("circle") {
                Symbol::Circle
            } else if element.starts_with("rect") {
                Symbol::Square
            } else if element.starts_with("polygon") {
                let points = element.split("points=\"").nth(1)?.split('"').next()?;
                match points.split_whitespace().count() {
                    4 => Symbol::Diamond,
                    3 => Symbol::Triangle,
                    _ => return None,
                }
            } else {
                return None;
            };
            Some((shape, fill))
        })
        .collect()
}

#[test]
fn a_key_draws_each_level_the_way_its_column_draws_it() {
    use crate::track::legend::{LegendItem, Marker};
    // Seven hosts on seven tips: the seventh comes round to the first colour,
    // and only its shape tells it from the first. Keyed as boxes, the two
    // were one entry twice. The flag is keyed with the two dots it is drawn
    // with; it was keyed as two palette colours neither dot was drawn in.
    let tree = Tree::parse_annotated_newick(
        "(((A[&host=h1,flag=true]:1,B[&host=h2,flag=false]:1):1,\
         (C[&host=h3,flag=true]:1,D[&host=h4,flag=true]:1):1):1,\
         ((E[&host=h5,flag=false]:1,F[&host=h6,flag=true]:1):1,G[&host=h7,flag=true]:1):1);",
    )
    .unwrap();
    let theme = Theme::light();
    for track in [
        TreeTrack::new(tree.clone()),
        TreeTrack::new(tree.clone()).circular(),
        TreeTrack::new(tree.clone()).unrooted(),
    ] {
        let track = track.trait_symbol("host").trait_binary("flag");
        let legend = track.legend(&theme);
        let svg = drawn(track);
        let mut hosts = Vec::new();
        for item in legend.items() {
            let LegendItem::Key {
                label,
                color,
                marker,
            } = item
            else {
                panic!("no ramp here: {item:?}");
            };
            if let Some(level) = label.strip_prefix("host: ") {
                let Marker::Symbol(symbol) = marker else {
                    panic!("{label} keyed as {marker:?}");
                };
                let tip =
                    ["A", "B", "C", "D", "E", "F", "G"][level[1..].parse::<usize>().unwrap() - 1];
                let drawn = marks_under(&svg, &format!("{tip}; host {level}"));
                assert_eq!(
                    drawn.last(),
                    Some(&(*symbol, color.clone())),
                    "{label} against the mark on {tip}: {drawn:?}"
                );
                hosts.push((color.clone(), *symbol));
            }
        }
        hosts.sort_by_key(|(color, symbol)| (color.clone(), format!("{symbol:?}")));
        hosts.dedup();
        assert_eq!(hosts.len(), 7, "seven hosts, seven marks: {hosts:?}");

        let dots: Vec<(&str, &str, Marker)> = legend
            .items()
            .iter()
            .filter_map(|item| match item {
                LegendItem::Key {
                    label,
                    color,
                    marker,
                } if label.starts_with("flag") => Some((label.as_str(), color.as_str(), *marker)),
                _ => None,
            })
            .collect();
        assert_eq!(
            dots,
            [
                ("flag: present", theme.accent.as_str(), Marker::Dot),
                ("flag: absent", theme.rule.as_str(), Marker::Dot),
            ]
        );
        assert_eq!(
            marks_under(&svg, "A; flag true")
                .last()
                .map(|(_, fill)| fill.as_str()),
            Some(theme.accent.as_str())
        );
        assert_eq!(
            marks_under(&svg, "B; flag false")
                .last()
                .map(|(_, fill)| fill.as_str()),
            Some(theme.rule.as_str())
        );
    }
}

#[test]
fn a_dark_figure_keys_its_tree_in_the_colours_it_drew() {
    // The key was built from a theme the caller passed, and the one to hand
    // was the default: a dark figure's strip was drawn in the dark palette
    // and keyed in the light one.
    for profile in [crate::RenderProfile::Dark, crate::RenderProfile::Manuscript] {
        let figure = Figure::new(region())
            .width(640.0)
            .show_region_label(false)
            .profile(profile)
            .push(TreeTrack::new(countries()).trait_categorical("country"));
        let key = figure.key();
        let svg = figure.to_svg();
        assert_eq!(key.len(), 3, "{:?}", key.items());
        for item in key.items() {
            let crate::track::legend::LegendItem::Key { label, color, .. } = item else {
                panic!("no ramp here: {item:?}");
            };
            let level = label.strip_prefix("country: ").unwrap();
            let tip = match level {
                "Spain" => "Zed",
                "Portugal" => "Abe",
                _ => "Bo",
            };
            assert_eq!(
                painted_under(&svg, &format!("{tip}; country {level}")),
                std::slice::from_ref(color),
                "{profile:?}"
            );
        }
    }
    let plain = Figure::new(region()).push(TreeTrack::new(countries()));
    assert!(plain.key().is_empty(), "{:?}", plain.key().items());
}

#[test]
fn a_column_over_the_branch_key_keys_it_in_its_own_marks() {
    use crate::track::legend::{LegendItem, Marker};
    // The branch key was keyed as boxes and the column of symbols over the
    // same key was left out as a repeat, so the shapes had no key at all.
    let legend = TreeTrack::new(countries())
        .color_by("country")
        .trait_symbol("country")
        .legend(&Theme::light());
    assert_eq!(legend.len(), 3, "{:?}", legend.items());
    assert!(legend.items().iter().all(|item| matches!(
        item,
        LegendItem::Key {
            marker: Marker::Symbol(_),
            ..
        }
    )));
}

#[test]
fn a_ring_heading_is_not_drawn_in_a_colour_of_the_key() {
    // A ring's heading chip was a square of the palette's first colour, which
    // is the colour of the first level: it read as a key saying L1.
    let theme = Theme::light();
    for track in [
        TreeTrack::new(countries()).circular(),
        TreeTrack::new(countries()).unrooted(),
    ] {
        for column in [
            TraitColumn::categorical("country"),
            TraitColumn::symbol("country"),
            TraitColumn::binary("country"),
            TraitColumn::bar("country"),
        ] {
            // One ring is named by the key under the figure, and not by a
            // heading of its own, which read as a key to a colour drawn
            // nowhere.
            let alone = drawn(track.clone().trait_column(column.clone()));
            assert!(!alone.contains(">country</text>"), "{alone}");
            let svg = drawn(
                track
                    .clone()
                    .trait_column(column.clone())
                    .trait_column(TraitColumn::categorical("country").label("again")),
            );
            let heading = svg
                .split("<text")
                .position(|piece| piece.contains(">country</text>"))
                .expect("a heading");
            // The chip is the last mark drawn before the heading's text.
            let before: String = svg
                .split("<text")
                .take(heading)
                .collect::<Vec<_>>()
                .join("<text");
            let chip = before
                .rsplit('<')
                .find(|element| element.contains("fill=\""))
                .unwrap();
            let fill = chip
                .split("fill=\"")
                .nth(1)
                .unwrap()
                .split('"')
                .next()
                .unwrap();
            assert!(
                !theme.palette.iter().any(|color| color == fill) && fill != theme.accent,
                "{:?} heading chip in {fill}: {chip}",
                column.trait_style()
            );
        }
    }
}

/// Six tips, each with a lineage, a country and a host of its own.
fn sampled() -> Tree {
    Tree::parse_annotated_newick(
        "(((A[&lineage=L1,country=India,host=cow]:1,B[&lineage=L2,country=Peru,host=pig]:1):1,\
         (C[&lineage=L3,country=Chile,host=cat]:1,D[&lineage=L1,country=India,host=cow]:1):1):1,\
         (E[&lineage=L2,country=Peru,host=pig]:1,F[&lineage=L3,country=Chile,host=cat]:1):1);",
    )
    .unwrap()
}

#[test]
fn two_columns_of_words_on_a_tree_do_not_share_a_colour() {
    // Both columns started at the palette's first colour, so L1 was India,
    // L2 was Peru and L3 was Chile, in the strips and in the key.
    let tips = ["A", "B", "C", "D", "E", "F"];
    let cells = |svg: &str, key: &str| -> BTreeSet<String> {
        let tree = sampled();
        tips.iter()
            .map(|tip| {
                let node = tree.node_named(tip).unwrap();
                let value = tree.annotation(node, key).unwrap().to_string();
                painted_under(svg, &format!("{tip}; {key} {value}"))[0].clone()
            })
            .collect()
    };
    for track in [
        TreeTrack::new(sampled()),
        TreeTrack::new(sampled()).circular(),
        TreeTrack::new(sampled()).unrooted(),
    ] {
        let svg = drawn(
            track
                .clone()
                .trait_categorical("lineage")
                .trait_categorical("country"),
        );
        let (lineage, country) = (cells(&svg, "lineage"), cells(&svg, "country"));
        assert_eq!((lineage.len(), country.len()), (3, 3));
        assert!(lineage.is_disjoint(&country), "{lineage:?} {country:?}");
        assert!(lineage.contains(&colour(0)) && country.contains(&colour(3)));

        // Branches coloured by a key no column shows take a stretch too.
        let svg = drawn(track.color_by("host").trait_categorical("lineage"));
        let branches: BTreeSet<String> = ["host cow", "host pig", "host cat"]
            .iter()
            .flat_map(|title| painted_under(&svg, title))
            .collect();
        let lineage = cells(&svg, "lineage");
        assert!(branches.is_disjoint(&lineage), "{branches:?} {lineage:?}");
    }
    // A column that chose where it starts keeps it, as a sheet's does.
    let svg = drawn(
        TreeTrack::new(sampled())
            .trait_categorical("lineage")
            .trait_column(TraitColumn::categorical("country").first_color(0)),
    );
    assert!(cells(&svg, "country").contains(&colour(0)));
}

#[test]
fn a_strip_with_more_levels_than_colours_is_drawn_as_symbols() {
    use crate::track::legend::{LegendItem, Marker};
    // Eight countries and six colours: the seventh and eighth were painted as
    // the first and second, in the strip and in its key.
    let tree = Tree::parse_annotated_newick(
        "((((T1[&c=a]:1,T2[&c=b]:1):1,(T3[&c=c]:1,T4[&c=d]:1):1):1,\
         ((T5[&c=e]:1,T6[&c=f]:1):1,(T7[&c=g]:1,T8[&c=h]:1):1):1):1);",
    )
    .unwrap();
    for track in [
        TreeTrack::new(tree.clone()),
        TreeTrack::new(tree.clone()).circular(),
        TreeTrack::new(tree.clone()).unrooted(),
    ] {
        let track = track.trait_categorical("c");
        let legend = track.legend(&Theme::light());
        let svg = drawn(track);
        let mut marks = BTreeSet::new();
        for (tip, level) in ["T1", "T2", "T3", "T4", "T5", "T6", "T7", "T8"]
            .iter()
            .zip(["a", "b", "c", "d", "e", "f", "g", "h"])
        {
            let (shape, fill) = marks_under(&svg, &format!("{tip}; c {level}"))
                .pop()
                .expect("a mark");
            marks.insert((format!("{shape:?}"), fill));
        }
        assert_eq!(marks.len(), 8, "{marks:?}");
        assert_eq!(legend.len(), 8);
        assert!(legend.items().iter().all(|item| matches!(
            item,
            LegendItem::Key {
                marker: Marker::Symbol(_),
                ..
            }
        )));
    }
    // Six fit the palette, and stay a strip.
    let six = Tree::parse_annotated_newick(
        "(((T1[&c=a]:1,T2[&c=b]:1):1,(T3[&c=c]:1,T4[&c=d]:1):1):1,(T5[&c=e]:1,T6[&c=f]:1):1);",
    )
    .unwrap();
    let svg = drawn(TreeTrack::new(six).trait_categorical("c"));
    assert_eq!(
        marks_under(&svg, "T6; c f").pop().map(|(shape, _)| shape),
        Some(crate::style::Symbol::Square),
        "a filled cell"
    );
}

/// A tree carrying the annotations six layers read.
fn layered() -> (Tree, TreeTrack) {
    let tree = Tree::parse_annotated_newick(
        "(((A[&host=h1,a=1,b=2,c=3,d=0.5]:1,B[&host=h2,a=2,b=1,c=0,d=0.2]:1)[&a=3,b=3,c=1,d=0.9]:1,\
         (C[&host=h3,a=1,b=1,c=1,d=0.1]:1,D[&host=h1,a=0,b=2,c=2,d=0.7]:1)[&a=1,b=2,c=3,d=0.4]:1)\
         [&a=2,b=2,c=2,d=0.3]:1);",
    )
    .unwrap();
    // Two columns, so a circle names its rings across the top as well.
    let track = TreeTrack::new(tree.clone())
        .trait_categorical("host")
        .trait_column(TraitColumn::continuous("d").label("dose"))
        .node_glyph(NodeGlyph::pie(["a", "b", "c"]).label("composition one"))
        .node_glyph(NodeGlyph::donut(["a", "b"]).label("composition two"))
        .node_glyph(NodeGlyph::bubble("d").label("bubble three"))
        .node_glyph(NodeGlyph::stacked_bar(["a", "c"]).label("bars four"))
        .node_glyph(NodeGlyph::pie(["b", "c"]).label("composition five"))
        .node_glyph(NodeGlyph::bubble("a").label("bubble six"));
    (tree, track)
}

/// The chips across the top of a tree's band, as `(x, y, width, height)`.
fn chips(svg: &str) -> Vec<(f64, f64, f64, f64)> {
    let theme = Theme::light();
    let fill = mix(theme.surface(), &theme.rule, 0.32);
    svg.split("<rect")
        .skip(1)
        // The element alone, so an attribute is read off the rectangle and
        // not off the text drawn after it.
        .filter_map(|rest| rest.split("/>").next())
        .filter(|rect| rect.contains(&format!("fill=\"{fill}\"")))
        .filter_map(|rect| {
            let number = |name: &str| -> Option<f64> {
                rect.split(&format!(" {name}=\""))
                    .nth(1)?
                    .split('"')
                    .next()?
                    .parse()
                    .ok()
            };
            Some((
                number("x")?,
                number("y")?,
                number("width")?,
                number("height")?,
            ))
        })
        .collect()
}

/// Where a text reading `content` sits: its left edge, baseline, width and
/// size.
fn text_box(svg: &str, content: &str) -> Option<(f64, f64, f64, f64)> {
    let piece = svg.split("<text ").skip(1).find(|piece| {
        piece
            .split('>')
            .nth(1)
            .is_some_and(|text| text.starts_with(&format!("{content}</text")))
    })?;
    let number = |name: &str| -> Option<f64> {
        piece
            .split(&format!("{name}=\""))
            .nth(1)?
            .split('"')
            .next()?
            .parse()
            .ok()
    };
    let (x, y, size) = (number("x")?, number("y")?, number("font-size")?);
    let width = crate::svg::text_width(content, size);
    let left = if piece.contains("text-anchor=\"middle\"") {
        x - width / 2.0
    } else if piece.contains("text-anchor=\"end\"") {
        x - width
    } else {
        x
    };
    Some((left, y, width, size))
}

#[test]
fn every_layer_is_keyed_however_narrow_the_figure() {
    // Chips ran along one row until it ended and the rest were dropped: at
    // 500 pixels two of six layers had no key, and a third was cut to "b...".
    let (_, track) = layered();
    for (projected, rectangular) in [
        (track.clone(), true),
        (track.clone().circular(), false),
        (track.unrooted(), false),
    ] {
        // Widths where the chips wrap, where one row of them would reach the
        // column's heading, and where they all fit short of it.
        for width in [500.0, 640.0, 700.0, 760.0, 900.0] {
            let svg = Figure::new(region())
                .width(width)
                .show_region_label(false)
                .push(projected.clone())
                .to_svg();
            for label in [
                "composition one",
                "composition two",
                "bubble three",
                "bars four",
                "composition five",
                "bubble six",
            ] {
                assert!(text_box(&svg, label).is_some(), "{label} at {width}: {svg}");
            }
            let placed = chips(&svg);
            assert_eq!(placed.len(), 6, "{placed:?}");
            for (index, a) in placed.iter().enumerate() {
                assert!(a.0 + a.2 <= width, "a chip runs off the figure: {a:?}");
                for b in &placed[index + 1..] {
                    let apart = a.0 + a.2 <= b.0
                        || b.0 + b.2 <= a.0
                        || a.1 + a.3 <= b.1
                        || b.1 + b.3 <= a.1;
                    assert!(apart, "{a:?} over {b:?}");
                }
            }
            // No chip reaches down to the tree: the first tip's name is under
            // every one of them. A ring's names are turned, so the band is
            // measured on the rows of a rectangular tree.
            if rectangular {
                let tip = text_box(&svg, "A").expect("a tip name");
                let lowest = placed
                    .iter()
                    .map(|chip| chip.1 + chip.3)
                    .fold(f64::MIN, f64::max);
                assert!(
                    lowest < tip.1 - tip.3,
                    "chips down to {lowest}, tip at {tip:?}"
                );
            }
            // And none covers the heading of the column or the ring.
            let heading = text_box(&svg, "host").expect("a heading");
            for chip in &placed {
                let apart = chip.0 + chip.2 <= heading.0
                    || heading.0 + heading.2 <= chip.0
                    || chip.1 + chip.3 <= heading.1 - heading.3
                    || heading.1 <= chip.1;
                assert!(apart, "{chip:?} over the heading at {heading:?}");
            }
        }
    }
}

#[test]
fn a_layer_of_branch_events_on_its_own_is_keyed() {
    // The room was held and the chip was never drawn, because the chips were
    // only drawn when some other layer was there too.
    let tree = Tree::parse_annotated_newick(
        "((A[&event=S_D614G]:0.8,B:0.8)0.95:0.8,C[&event=N_R203K]:1.6);",
    )
    .unwrap();
    for track in [
        TreeTrack::new(tree.clone())
            .branch_event_layer(BranchEventLayer::new("event").label("changes")),
        TreeTrack::new(tree.clone())
            .branch_interval(BranchIntervalLayer::new("rate", "low", "high").label("rates")),
    ] {
        let svg = drawn(track);
        assert_eq!(chips(&svg).len(), 1, "{svg}");
        assert!(
            text_box(&svg, "changes")
                .or_else(|| text_box(&svg, "rates"))
                .is_some(),
            "{svg}"
        );
    }
}

#[test]
fn every_request_the_tree_cannot_carry_out_is_said_under_it() {
    // Each of these drew a figure byte for byte like the plain tree, with
    // nothing to say the request had been dropped.
    let a = tree().node_named("A").unwrap();
    let tip = format!("node {a} is a tip");
    let cases: Vec<(TreeTrack, String)> = vec![
        (
            TreeTrack::new(tree()).reroot_named("L4"),
            "not rerooted: no node is named L4".to_string(),
        ),
        (
            TreeTrack::new(tree()).reroot(a),
            format!("not rerooted: {tip}"),
        ),
        (
            TreeTrack::new(tree()).reroot(99),
            "not rerooted: the tree has no node 99".to_string(),
        ),
        (
            TreeTrack::new(tree()).reroot_outgroup(["A", "Z"]),
            "not rerooted: no tip is named Z".to_string(),
        ),
        (
            TreeTrack::new(tree()).reroot_outgroup(["A", "C"]),
            "not rerooted: A, C are not one clade of the tree".to_string(),
        ),
        (
            TreeTrack::new(Tree::parse_newick("((A,B),(C,D));").unwrap()).reroot_midpoint(),
            "not rerooted at the midpoint: a branch has no length, or a negative one".to_string(),
        ),
        (
            TreeTrack::new(tree()).collapse(a),
            format!("not collapsed: {tip}"),
        ),
        (
            TreeTrack::new(tree()).collapse(99),
            "not collapsed: the tree has no node 99".to_string(),
        ),
        (
            TreeTrack::new(tree()).clade_highlight(CladeHighlight::new(99)),
            "not highlighted: the tree has no node 99".to_string(),
        ),
        (
            TreeTrack::new(tree()).highlight_named("L4"),
            "not highlighted: no node is named L4".to_string(),
        ),
        (
            TreeTrack::new(tree()).color_by("lineage"),
            "no branch is coloured: no node carries lineage".to_string(),
        ),
        (
            TreeTrack::new(tree()).dnds("omega"),
            "no branch is coloured by dN/dS: no node carries omega".to_string(),
        ),
        (
            TreeTrack::new(tree()).support_threshold(70.0),
            "no support is drawn: a threshold was set and no support style".to_string(),
        ),
        (
            TreeTrack::new(tree()).dnds_significance("q", -1.0),
            "no dN/dS significance drawn: -1 is no threshold a test can pass".to_string(),
        ),
    ];
    let plain = drawn(TreeTrack::new(tree()));
    assert!(TreeTrack::new(tree()).warnings().is_empty());
    for (track, said) in cases {
        let warnings = track.warnings();
        assert_eq!(warnings.len(), 1, "{warnings:?}");
        assert_eq!(warnings[0], said);
        let svg = drawn(track);
        assert_ne!(svg, plain, "{said}");
        assert!(svg.contains(&format!(">{}</text>", warnings[0])), "{svg}");
    }
}

#[test]
fn a_time_axis_says_why_it_was_not_drawn_or_runs_backwards() {
    let dated = |text: &str| Tree::parse_annotated_newick(text).unwrap();
    let whole = "((A[&date=2001]:2,B[&date=2003]:4):1,C[&date=2002]:4);";
    assert!(TreeTrack::new(dated(whole))
        .time("date")
        .warnings()
        .is_empty());
    // Dates the parser threw away, and one tip without a date.
    assert_eq!(
        TreeTrack::new(tree()).time("date").warnings(),
        ["drawn by branch length: 4 of 4 tips have no number or date under date"]
    );
    assert_eq!(
        TreeTrack::new(dated("((A[&date=2001]:2,B:4):1,C[&date=2002]:4);"))
            .time("date")
            .warnings(),
        ["drawn by branch length: 1 of 3 tips have no number or date under date"]
    );
    // Heights before the present, read as dates: every branch runs back.
    let heights =
        dated("((A[&height=0]:2,B[&height=0]:2)[&height=2]:1,C[&height=0]:3)[&height=3];");
    assert!(TreeTrack::new(heights.clone())
        .time("height")
        .time_direction(TimeDirection::Decreasing)
        .warnings()
        .is_empty());
    assert_eq!(
        TreeTrack::new(heights).time("height").warnings(),
        ["4 of 4 branches run backwards in height"]
    );
}

#[test]
fn a_fold_and_a_highlight_follow_their_clade_through_a_reroot() {
    // Rerooting turns edges round and keeps each node where it was in the
    // list, so an index chosen before it named another clade after it.
    let tree =
        Tree::parse_newick("(((A:1,B:1)ab:1,(C:1,D:1)cd:1):1,((E:1,F:1)ef:1,G:1):1);").unwrap();
    let ab = tree.node_named("ab").unwrap();
    let folded = |track: TreeTrack| -> Vec<String> {
        drawn(track)
            .split("<title>")
            .skip(1)
            .map(|title| title.split("</title>").next().unwrap().to_string())
            .filter(|title| title.contains("(2 tips)"))
            .collect()
    };
    let before = folded(TreeTrack::new(tree.clone()).collapse(ab));
    // A root outside the clade leaves it whole, and the same two tips fold.
    let track = TreeTrack::new(tree.clone())
        .collapse(ab)
        .clade_highlight(CladeHighlight::new(ab).label("ab field"))
        .reroot_outgroup(["G"]);
    assert!(track.warnings().is_empty(), "{:?}", track.warnings());
    assert_eq!(folded(track.clone()), before);
    assert!(drawn(track).contains("ab field"));
    // A root inside it splits it, and that is said rather than drawn.
    let split = TreeTrack::new(tree)
        .collapse(ab)
        .clade_highlight(CladeHighlight::new(ab))
        .reroot_outgroup(["A"]);
    assert_eq!(
        split.warnings(),
        [
            format!("not collapsed: the new root splits the clade of node {ab}"),
            format!("not highlighted: the new root splits the clade of node {ab}"),
        ]
    );
}

#[test]
fn a_colour_key_with_more_values_than_colours_and_support_past_a_hundred_are_said() {
    let seven = Tree::parse_annotated_newick(
        "(((A[&k=a]:1,B[&k=b]:1):1,(C[&k=c]:1,D[&k=d]:1):1):1,((E[&k=e]:1,F[&k=f]:1):1,G[&k=g]:1):1);",
    )
    .unwrap();
    assert_eq!(
        TreeTrack::new(seven.clone()).color_by("k").warnings(),
        ["k has 7 values and the palette 6 colours, so some branches of two values share one"]
    );
    let counts = Tree::parse_newick("((A:1,B:1)950:1,(C:1,D:1)40:1);").unwrap();
    assert_eq!(
        TreeTrack::new(counts.clone())
            .support_style(SupportStyle::Labels)
            .warnings(),
        ["support above 100 is drawn as full support"]
    );
    assert!(TreeTrack::new(counts).warnings().is_empty());
}

#[test]
fn the_band_keeps_room_for_what_it_says() {
    // The lines are under the tree and its ruler, not over them: what a
    // builder refused first, then what the tree says nothing about.
    let track = TreeTrack::new(tree())
        .color_by("lineage")
        .highlight_named("L4");
    let plain = Figure::new(region())
        .width(640.0)
        .push(TreeTrack::new(tree()));
    let said = Figure::new(region()).width(640.0).push(track);
    assert!(said.dimensions().1 > plain.dimensions().1);
    let svg = said.to_svg();
    let ruler = text_box(&svg, "0.1").expect("the scale bar");
    let first = text_box(&svg, "not highlighted: no node is named L4").expect("a line");
    let second = text_box(&svg, "no branch is coloured: no node carries lineage").expect("a line");
    assert!(ruler.1 < first.1 - first.3, "{ruler:?} {first:?}");
    assert!(first.1 < second.1 - second.3, "{first:?} {second:?}");
}

#[test]
fn settings_that_used_to_undo_each_other_draw_one_figure_in_either_order() {
    // Each pair drew two different figures written one way round and the
    // other, although the builder's own docs say the order does not matter.
    let tree = || {
        Tree::parse_annotated_newick(
            "((A[&omega=0.2,k=x]:1,B[&omega=3,k=y]:2):1,(C[&omega=1,k=x]:1,D[&k=y]:1):2);",
        )
        .unwrap()
    };
    type Pair = (
        &'static str,
        fn(TreeTrack) -> TreeTrack,
        fn(TreeTrack) -> TreeTrack,
    );
    let pairs: [Pair; 7] = [
        (
            "unrooted and a radial start",
            |t| t.unrooted(),
            |t| t.radial_start(0.0),
        ),
        (
            "unrooted and a radial sweep",
            |t| t.unrooted(),
            |t| t.radial_sweep(200.0),
        ),
        (
            "a rectangle and an inner radius",
            |t| t.projection(TreeProjection::Rectangular),
            |t| t.inner_radius(0.3),
        ),
        ("a fan and a circle", |t| t.fan(180.0), |t| t.circular()),
        (
            "a hidden bar and its unit",
            |t| t.show_scale_bar(false),
            |t| t.scale_bar_unit("subs/site"),
        ),
        (
            "a hidden bar and its length",
            |t| t.show_scale_bar(false),
            |t| t.scale_bar_length(0.5),
        ),
        (
            "dN/dS and a colour key",
            |t| t.dnds("omega"),
            |t| t.color_by("k"),
        ),
    ];
    for (what, one, other) in pairs {
        let forward = drawn(other(one(TreeTrack::new(tree()))));
        let backward = drawn(one(other(TreeTrack::new(tree()))));
        assert_eq!(forward, backward, "{what}");
    }
    // And what was chosen by name is what is drawn.
    let unrooted = TreeTrack::new(tree()).unrooted().radial_start(-90.0);
    assert_eq!(unrooted.projection, TreeProjection::Unrooted);
    let alone = TreeTrack::new(tree()).radial_start(-90.0);
    assert_eq!(alone.projection, TreeProjection::Circular);
    let fan = TreeTrack::new(tree()).fan(180.0).circular();
    assert_eq!(fan.radial.sweep_degrees, 180.0);
    let hidden = drawn(
        TreeTrack::new(tree())
            .scale_bar_unit("subs/site")
            .show_scale_bar(false),
    );
    assert!(!hidden.contains("subs/site"), "{hidden}");
}

#[test]
fn a_time_axis_that_cannot_be_drawn_leaves_the_scale_bar_its_tree_needs() {
    // Drawn by branch length because a tip has no date, the tree lost its
    // time axis and its scale bar with it, so nothing measured its branches.
    let undated =
        Tree::parse_annotated_newick("((A[&date=2001]:2,B:4):1,C[&date=2002]:4);").unwrap();
    let svg = drawn(TreeTrack::new(undated.clone()).time("date"));
    assert!(svg.contains("drawn by branch length"), "{svg}");
    assert!(svg.contains("<title>branch length scale "), "{svg}");
    // A tree its dates do place has its time axis, and no bar.
    let dated =
        Tree::parse_annotated_newick("((A[&date=2001]:2,B[&date=2003]:4):1,C[&date=2002]:4);")
            .unwrap();
    let timed = drawn(TreeTrack::new(dated).time("date"));
    assert!(!timed.contains("<title>branch length scale "), "{timed}");
}

/// A clade is folded, highlighted or made the root by the tips or the value it
/// holds as it is by its index, and one that holds tips it was not named for
/// is folded and said to.
#[test]
fn a_clade_is_picked_by_the_tips_or_the_value_it_holds() {
    let tree = || {
        Tree::parse_annotated_newick(
            "(((A[&lineage=L4]:1,B[&lineage=L4]:1):1,C[&lineage=L2]:1):1,D[&lineage=L1]:2);",
        )
        .unwrap()
    };
    let index = {
        let held = tree();
        let tips = [held.node_named("A").unwrap(), held.node_named("B").unwrap()];
        held.mrca(&tips).unwrap()
    };
    let by_index = TreeTrack::new(tree()).collapse(index);
    let by_value = TreeTrack::new(tree()).collapse(crate::NodeRef::holding("lineage", "L4"));
    assert!(by_value.warnings().is_empty(), "{:?}", by_value.warnings());
    assert_eq!(by_value.folded(), by_index.folded());
    // Folded as the clade of a value, it is named by the value, where it was
    // named for its first tip: `A +1 more` said a sample, not a lineage.
    let svg = drawn(by_value);
    assert!(
        svg.contains(">L4 (2 tips)</text>") && svg.contains("<title>L4 (2 tips), A to B</title>"),
        "{svg}"
    );
    assert!(drawn(by_index.clone()).contains(">A +1 more</text>"));
    // A reroot finds the fold again by its tips, and its name with it.
    let rerooted = TreeTrack::new(tree())
        .collapse(crate::NodeRef::holding("lineage", "L4"))
        .reroot(crate::NodeRef::mrca(["A", "B", "C"]));
    assert!(rerooted.warnings().is_empty(), "{:?}", rerooted.warnings());
    assert!(drawn(rerooted).contains(">L4 (2 tips)</text>"));
    let by_index = drawn(by_index);
    assert_eq!(
        drawn(TreeTrack::new(tree()).collapse(crate::NodeRef::mrca(["A", "B"]))),
        by_index
    );
    let wide = TreeTrack::new(tree()).collapse(crate::NodeRef::mrca(["A", "C"]));
    assert_eq!(
        wide.warnings(),
        vec!["the clade of A and C also holds 1 tip: B".to_string()]
    );
    let missing = TreeTrack::new(tree()).collapse(crate::NodeRef::holding("lineage", "L9"));
    assert_eq!(
        missing.warnings(),
        vec!["not collapsed: no tip has lineage L9".to_string()]
    );
    let tip = TreeTrack::new(tree()).reroot("C");
    assert_eq!(tip.warnings(), vec!["not rerooted: C is a tip".to_string()]);
    let highlighted = TreeTrack::new(tree())
        .clade_highlight(CladeHighlight::new(crate::NodeRef::mrca(["A", "B"])));
    assert!(highlighted.warnings().is_empty());
    assert_eq!(
        drawn(highlighted),
        drawn(TreeTrack::new(tree()).clade_highlight(CladeHighlight::new(index)))
    );
}

/// A sheet is joined onto the tips by name, its columns drawn with their
/// headings whole, and what it left out on either side is said: the tips on
/// the band, since their cells are drawn empty, and both in the join.
#[test]
fn a_sheet_is_joined_onto_the_tips_and_what_it_left_out_is_said() {
    let sheet =
        crate::Sheet::parse("sample\tlineage\tcountry\nA\tL1\tPeru\nB\tL2\tChile\nZ\tL3\tSpain\n")
            .unwrap();
    let tree = || Tree::parse_newick("((A:1,B:1):1,C:2);").unwrap();
    let traits = crate::Traits::from_sheet(&sheet).strips(["lineage", "country"]);
    let track = TreeTrack::new(tree()).traits(traits.clone());
    let join = track.join().unwrap();
    assert_eq!(join.matched, ["A", "B"]);
    assert_eq!(join.without_row, ["C"]);
    assert_eq!(join.without_name, ["Z"]);
    assert_eq!(
        track.warnings(),
        vec!["1 tip has no row in the sheet: C".to_string()]
    );
    let svg = drawn(track.clone());
    assert!(
        svg.contains(">lineage</text>") && svg.contains(">country</text>"),
        "a heading cut short: {svg}"
    );
    // The values are the tips' annotations now, which colouring reads.
    let coloured = track.color_by("lineage");
    assert!(
        !coloured
            .warnings()
            .iter()
            .any(|warning| warning.contains("no node carries")),
        "{:?}",
        coloured.warnings()
    );
    // A sheet naming none of the tips draws no strip, and says so.
    let other = crate::Sheet::parse("sample\tlineage\nX\tL1\n").unwrap();
    let none = TreeTrack::new(tree()).traits(crate::Traits::from_sheet(&other).strips(["lineage"]));
    assert_eq!(
        none.warnings(),
        vec!["no strips: the sheet names none of the tips".to_string()]
    );
    assert!(!drawn(none).contains(">lineage</text>"));
}

/// The entries of a key, as `(label, colour)`.
fn keyed(legend: &crate::track::legend::Legend) -> Vec<(String, String)> {
    legend
        .items()
        .iter()
        .filter_map(|item| match item {
            crate::track::legend::LegendItem::Key { label, color, .. } => {
                Some((label.clone(), color.clone()))
            }
            _ => None,
        })
        .collect()
}

/// A palette of twelve colours, for a theme that has more than six.
fn twelve() -> Theme {
    let mut theme = Theme::light();
    theme.palette = (0..12)
        .map(|i| format!("#{:02x}64{:02x}", i * 20, 200 - i * 10))
        .collect();
    theme
}

/// A strip with more values than the palette has colours is drawn as shapes,
/// and the figure says so under the tree rather than the reader finding out;
/// in a theme of more colours it stays a strip, as it does with colours
/// chosen for its values.
#[test]
fn a_strip_drawn_as_shapes_is_said_and_more_colours_keep_it_a_strip() {
    let names: Vec<String> = (0..8).map(|i| format!("T{i}")).collect();
    let newick = format!(
        "({});",
        names
            .iter()
            .map(|name| format!("{name}:1"))
            .collect::<Vec<_>>()
            .join(",")
    );
    let rows: String = names
        .iter()
        .enumerate()
        .map(|(i, name)| format!("{name}\tC{i}\n"))
        .collect();
    let sheet = crate::Sheet::parse(&format!("sample\tcountry\n{rows}")).unwrap();
    let track =
        |traits: crate::Traits| TreeTrack::new(Tree::parse_newick(&newick).unwrap()).traits(traits);
    let spread = || crate::Traits::from_sheet(&sheet).strips(["country"]);
    assert_eq!(
        track(spread()).warnings(),
        ["country: 8 values for 6 colours, so each is a shape as well"]
    );
    let wide = twelve();
    assert!(track(spread()).warnings_in(&wide).is_empty());
    let svg = Figure::new(region())
        .theme(wide.clone())
        .push(track(spread()))
        .to_svg();
    for colour in &wide.palette[..8] {
        assert!(
            svg.contains(&format!("fill=\"{colour}\"")),
            "{colour} is not a cell"
        );
    }
    let chosen = crate::TraitColumn::categorical("country")
        .colors((0..8).map(|i| (format!("C{i}"), format!("#{i}{i}{i}{i}{i}{i}"))));
    let chosen = track(crate::Traits::from_sheet(&sheet).column(chosen));
    assert!(chosen.warnings().is_empty(), "{:?}", chosen.warnings());
    let key = keyed(&chosen.legend(&Theme::light()));
    assert_eq!(key[3], ("country: C3".to_string(), "#333333".to_string()));
}

/// Two strips side by side that paint two values one colour are said to,
/// under the tree: four lineages run past their three colours into the
/// countries' stretch. Colours chosen for one column part them.
#[test]
fn two_strips_that_paint_two_values_one_colour_are_said_to() {
    let sheet = crate::Sheet::parse(
        "sample\tlineage\tcountry\nA\tL1\tPeru\nB\tL2\tChile\nC\tL3\tSpain\nD\tL4\tKenya\n",
    )
    .unwrap();
    let tree = || Tree::parse_newick("((A:1,B:1):1,(C:1,D:1):1);").unwrap();
    let both = TreeTrack::new(tree())
        .traits(crate::Traits::from_sheet(&sheet).strips(["lineage", "country"]));
    assert_eq!(
        both.warnings(),
        ["lineage L1 and country Kenya are one colour, and 1 other pair is too"]
    );
    // In twelve colours each column's stretch is six long, and they part.
    assert!(
        both.warnings_in(&twelve()).is_empty(),
        "{:?}",
        both.warnings_in(&twelve())
    );
    let country = crate::TraitColumn::categorical("country").colors([
        ("Peru", "#aa0000"),
        ("Chile", "#00aa00"),
        ("Spain", "#0000aa"),
        ("Kenya", "#aaaa00"),
    ]);
    let parted = TreeTrack::new(tree()).traits(
        crate::Traits::from_sheet(&sheet)
            .strips(["lineage"])
            .column(country),
    );
    assert!(parted.warnings().is_empty(), "{:?}", parted.warnings());
    assert!(keyed(&parted.legend(&Theme::light()))
        .contains(&("country: Kenya".to_string(), "#aaaa00".to_string())));
}

/// Branches coloured by a column of the sheet take the colours a strip of it
/// takes, with the strip or without it. They took the order the tree meets
/// the levels in, so a lineage was blue in one figure of a set and ochre in
/// the next.
#[test]
fn branches_coloured_by_the_sheet_take_its_strips_colours_with_or_without_it() {
    // The sheet meets L2 first, and the tree meets L3 first.
    let sheet = crate::Sheet::parse(
        "sample\tlineage\thost\nA\tL2\thuman\nB\tL1\tcattle\nC\tL3\thuman\nD\tL1\tgoat\n",
    )
    .unwrap();
    let tree = || Tree::parse_newick("((C:1,D:1):1,(A:1,B:1):1);").unwrap();
    let theme = Theme::light();
    let bare = TreeTrack::new(tree())
        .traits(crate::Traits::from_sheet(&sheet))
        .color_by("lineage");
    let striped = TreeTrack::new(tree())
        .traits(crate::Traits::from_sheet(&sheet).strips(["lineage"]))
        .color_by("lineage");
    let bare_key = keyed(&bare.legend(&theme));
    assert_eq!(bare_key, keyed(&striped.legend(&theme)));
    assert_eq!(
        bare_key[1],
        ("lineage: L2".to_string(), colour(0)),
        "{bare_key:?}"
    );
    // And the branches are painted those colours.
    let svg = drawn(bare);
    for (_, colour) in &bare_key {
        assert!(svg.contains(&format!("stroke=\"{colour}\"")), "{colour}");
    }
}

/// Branches coloured by a column of the sheet drawn as no strip take the
/// colours chosen for its values. They were dealt the palette, so a country
/// given a colour of its own was that colour beside a matrix and another
/// along the branches of the tree in the same figure.
#[test]
fn branches_coloured_by_an_undrawn_column_take_its_chosen_colours() {
    let sheet = crate::Sheet::parse(
        "sample\tlineage\tcountry\nA\tL2\tPeru\nB\tL1\tKenya\nC\tL3\tPeru\nD\tL1\tSpain\n",
    )
    .unwrap();
    let tree = || Tree::parse_newick("((C:1,D:1):1,(A:1,B:1):1);").unwrap();
    let chosen = [
        ("Peru", "#aa0000"),
        ("Kenya", "#00aa00"),
        ("Spain", "#0000aa"),
    ];
    // Before the strips and after them, which is one request.
    for traits in [
        crate::Traits::from_sheet(&sheet)
            .strips(["lineage"])
            .colors("country", chosen),
        crate::Traits::from_sheet(&sheet)
            .colors("country", chosen)
            .strips(["lineage"]),
    ] {
        let track = TreeTrack::new(tree()).traits(traits).color_by("country");
        let key = keyed(&track.legend(&Theme::light()));
        for (country, colour) in chosen {
            assert!(
                key.contains(&(format!("country: {country}"), colour.to_string())),
                "{country} is not keyed in {colour}: {key:?}"
            );
        }
        let svg = drawn(track);
        for (country, colour) in chosen {
            assert!(
                svg.contains(&format!("stroke=\"{colour}\"")),
                "no branch is drawn in {country}'s {colour}"
            );
        }
    }
}

/// A warning that the palette ran out says how to give the values colours of
/// their own, in the words the caller gave, where those colours would reach:
/// a column of the joined sheet. Branches coloured by what the Newick carries
/// take no chosen colour, and their warning stays as it was.
#[test]
fn a_warning_that_the_palette_ran_out_names_the_way_to_colours_of_your_own() {
    let said = "--colors gives them colours of their own";
    let names = ["A", "B", "C", "D", "E", "F", "G", "H"];
    let newick = format!(
        "({});",
        names
            .iter()
            .map(|name| format!("{name}:1"))
            .collect::<Vec<_>>()
            .join(",")
    );
    let rows: String = names
        .iter()
        .enumerate()
        .map(|(i, name)| format!("{name}\tC{i}\n"))
        .collect();
    let sheet = crate::Sheet::parse(&format!("sample\tcountry\n{rows}")).unwrap();
    let strip = TreeTrack::new(Tree::parse_newick(&newick).unwrap())
        .traits(crate::Traits::from_sheet(&sheet).strips(["country"]))
        .recolour(said);
    assert_eq!(
        strip.warnings(),
        [format!(
            "country: 8 values for 6 colours, so each is a shape as well; {said}"
        )]
    );
    let branches = TreeTrack::new(Tree::parse_newick(&newick).unwrap())
        .traits(crate::Traits::from_sheet(&sheet))
        .color_by("country")
        .recolour(said);
    assert_eq!(
        branches.warnings(),
        [format!(
            "country has 8 values and the palette 6 colours, so some branches of two values share one; {said}"
        )]
    );
    let pairs = crate::Sheet::parse(
        "sample\tlineage\tcountry\nA\tL1\tPeru\nB\tL2\tChile\nC\tL3\tSpain\nD\tL4\tKenya\n",
    )
    .unwrap();
    let two = TreeTrack::new(Tree::parse_newick("((A:1,B:1):1,(C:1,D:1):1);").unwrap())
        .traits(crate::Traits::from_sheet(&pairs).strips(["lineage", "country"]))
        .recolour(said);
    assert_eq!(
        two.warnings(),
        [format!(
            "lineage L1 and country Kenya are one colour, and 1 other pair is too; {said}"
        )]
    );
    // What the Newick carries is out of the colours' reach.
    let seven = Tree::parse_annotated_newick(
        "(((A[&k=a]:1,B[&k=b]:1):1,(C[&k=c]:1,D[&k=d]:1):1):1,((E[&k=e]:1,F[&k=f]:1):1,G[&k=g]:1):1);",
    )
    .unwrap();
    assert_eq!(
        TreeTrack::new(seven)
            .color_by("k")
            .recolour(said)
            .warnings(),
        ["k has 7 values and the palette 6 colours, so some branches of two values share one"]
    );
}

/// Two values painted one colour because a colour was chosen for one of them
/// by name are named, with the colour, and the way to colours of their own
/// is left out: it is what joined them. Four values in six colours said the
/// palette ran out and sent the reader back to the colours that did it.
#[test]
fn a_warning_about_colours_chosen_alike_names_them_and_not_the_way_out() {
    let said = "--colors gives them colours of their own";
    let newick = "((A:1,B:1):1,(C:1,D:1):1);";
    // L4 first, so the palette deals it its first colour.
    let sheet = crate::Sheet::parse(
        "sample\tlineage\tcountry\nA\tL4\tPeru\nB\tL2\tChile\nC\tL1\tSpain\nD\tL3\tChile\n",
    )
    .unwrap();
    let track = |columns: &[&str], key: &str, colors: &[(&str, &str)]| {
        TreeTrack::new(Tree::parse_newick(newick).unwrap())
            .traits(
                crate::Traits::from_sheet(&sheet)
                    .strips(columns.iter().copied())
                    .colors(key, colors.iter().copied()),
            )
            .recolour(said)
    };
    // Two chosen alike, and one chosen as the palette paints another.
    assert_eq!(
        track(
            &["lineage"],
            "lineage",
            &[("L1", "#aa0000"), ("L2", "#aa0000")]
        )
        .warnings(),
        ["lineage: L1 and L2 are both #aa0000, so each is a shape as well"]
    );
    let l4 = colour(0);
    assert_eq!(
        track(&["lineage"], "lineage", &[("L1", l4.as_str())]).warnings(),
        [format!(
            "lineage: L1 and L4 are both {l4}, so each is a shape as well"
        )]
    );
    // Branches have no shape to fall back on, and are drawn alike.
    let branches = TreeTrack::new(Tree::parse_newick(newick).unwrap())
        .traits(
            crate::Traits::from_sheet(&sheet)
                .colors("lineage", [("L1", "#aa0000"), ("L3", "#aa0000")]),
        )
        .color_by("lineage")
        .recolour(said);
    assert_eq!(
        branches.warnings(),
        ["lineage L1 and L3 are both #aa0000, so their branches are drawn alike"]
    );
    // Two strips: Chile chosen as the palette paints L4.
    let two = track(
        &["lineage", "country"],
        "country",
        &[("Chile", l4.as_str())],
    );
    let warnings = two.warnings();
    assert_eq!(warnings.len(), 1, "{warnings:?}");
    assert!(
        warnings[0].starts_with("lineage L4 and country Chile are one colour"),
        "{warnings:?}"
    );
    assert!(!warnings[0].contains(said), "{warnings:?}");
    // With no colour chosen, the palette is what ran out, and the way out
    // is still named.
    let names = ["A", "B", "C", "D", "E", "F", "G"];
    let rows: String = names
        .iter()
        .enumerate()
        .map(|(i, name)| format!("{name}\tC{i}\n"))
        .collect();
    let seven = crate::Sheet::parse(&format!("sample\tcountry\n{rows}")).unwrap();
    let newick = format!("({});", names.map(|name| format!("{name}:1")).join(","));
    let ran_out = TreeTrack::new(Tree::parse_newick(&newick).unwrap())
        .traits(crate::Traits::from_sheet(&seven).strips(["country"]))
        .recolour(said);
    assert_eq!(
        ran_out.warnings(),
        [format!(
            "country: 7 values for 6 colours, so each is a shape as well; {said}"
        )]
    );
}

/// A node glyph takes the colours no strip was dealt before the ones that
/// were, so a pie's first key is not drawn in the first lineage's colour.
#[test]
fn a_node_glyph_takes_the_colours_the_strips_left() {
    let tree = || {
        Tree::parse_annotated_newick(
            "((A[&lineage=L1]:1,B[&lineage=L2]:1)[&a=0.7,b=0.3]:1,C[&lineage=L1]:2)[&a=0.5,b=0.5];",
        )
        .unwrap()
    };
    let theme = Theme::light();
    let fills = |svg: &str| -> std::collections::BTreeSet<String> {
        svg.split("fill=\"")
            .skip(1)
            .filter_map(|rest| rest.split('"').next())
            .map(str::to_string)
            .collect()
    };
    let pies = TreeTrack::new(tree()).node_glyph(NodeGlyph::pie(["a", "b"]));
    let alone = fills(&drawn(pies));
    assert!(
        alone.contains(theme.color(0)),
        "a glyph alone starts the palette"
    );
    let both = TreeTrack::new(tree())
        .trait_categorical("lineage")
        .node_glyph(NodeGlyph::pie(["a", "b"]));
    let svg = drawn(both);
    // The strips are L1 and L2 in the first two colours, and the pie's keys
    // in the next two, where they were the same two.
    for colour in [
        theme.color(0),
        theme.color(1),
        theme.color(2),
        theme.color(3),
    ] {
        assert!(fills(&svg).contains(colour), "no {colour}: {svg}");
    }
    let pie_slices: Vec<&str> = svg
        .split("<path d=\"")
        .skip(1)
        .filter_map(|rest| rest.split("fill=\"").nth(1)?.split('"').next())
        .collect();
    assert!(
        !pie_slices.contains(&theme.color(0)) && !pie_slices.contains(&theme.color(1)),
        "a slice in a lineage's colour: {pie_slices:?}"
    );
}

/// A column with more levels than colours is drawn as shapes, and the strips
/// handed to a canvas say which shape each level is, where a column of cells
/// says none.
#[test]
fn the_strips_say_the_shape_of_each_level_of_a_column_of_shapes() {
    let tips: Vec<String> = (0..9)
        .map(|at| format!("T{at}[&place=P{at},kind=k]:1"))
        .collect();
    let tree = Tree::parse_annotated_newick(&format!("({});", tips.join(","))).unwrap();
    let track = TreeTrack::new(tree)
        .trait_categorical("place")
        .trait_categorical("kind");
    let strips = track.strips(&Theme::light());
    assert!(
        strips[0].levels.iter().all(|level| level.symbol.is_some()),
        "nine places and six colours: {:?}",
        strips[0].levels
    );
    assert!(strips[1].levels.iter().all(|level| level.symbol.is_none()));
}

/// A tree dated in calendar dates, as Nextstrain and TreeTime write one, is
/// drawn against the years, and a BEAST tree of heights is too, once it is
/// told the date of its most recent tip.
#[test]
fn a_tree_dated_in_calendar_dates_or_heights_is_drawn_against_the_years() {
    let iso =
        Tree::parse("((A[&date=2020-03-15]:1,B[&date=2021-07-01]:2):1,C[&date=2019-11-30]:1);")
            .unwrap();
    let track = TreeTrack::new(iso).time("date").time_unit("year");
    assert!(track.warnings().is_empty(), "{:?}", track.warnings());
    let svg = drawn(track);
    assert!(
        svg.contains(">2020</text>") && svg.contains(">2021</text>"),
        "{svg}"
    );
    let mut beast = Tree::parse(
        "((A[&height=0]:1,B[&height=1]:0)[&height=1]:2,C[&height=0.5]:2.5)[&height=3];",
    )
    .unwrap();
    assert_eq!(beast.date_from_height("height", 2021.5, "date"), 5);
    let track = TreeTrack::new(beast).time("date");
    assert!(track.warnings().is_empty(), "{:?}", track.warnings());
    assert!(drawn(track).contains(">2020</text>"));
}

/// A BEAST tree keeps its support in an annotation, which is read as support
/// when asked, and a key no clade carries is said.
#[test]
fn support_is_read_from_an_annotation_where_the_file_keeps_it_there() {
    let tree =
        || Tree::parse("((A:1,B:1)[&posterior=0.97]:1,(C:1,D:1)[&posterior=0.42]:1);").unwrap();
    let plain = TreeTrack::new(tree()).support_style(SupportStyle::Labels);
    assert!(!drawn(plain).contains(">0.97</text>"));
    let read = TreeTrack::new(tree())
        .support_from("posterior")
        .support_style(SupportStyle::Labels);
    assert!(read.warnings().is_empty(), "{:?}", read.warnings());
    let svg = drawn(read);
    assert!(svg.contains("0.97") && svg.contains("0.42"), "{svg}");
    let missing = TreeTrack::new(tree()).support_from("prob");
    assert_eq!(
        missing.warnings(),
        vec!["no support read: no clade carries prob".to_string()]
    );
}

/// Two tips of one name, and a branch of a negative length, are the file's,
/// and said under the tree.
#[test]
fn repeated_tip_names_and_negative_lengths_are_said() {
    let tree = Tree::parse("((A:1,A:-0.5):1,(B:1,B:1):-2,C:1);").unwrap();
    let warnings = TreeTrack::new(tree).warnings();
    assert!(
        warnings.contains(
            &"2 tips are called A, and 1 other name is repeated: a sheet or a clade picked by name reaches the first".to_string()
        ),
        "{warnings:?}"
    );
    assert!(
        warnings.contains(
            &"2 branches have a negative length, and they are drawn as nought".to_string()
        ),
        "{warnings:?}"
    );
}

/// The fill a tip's point is painted, the last in the group its tooltip
/// opens: a point is drawn on a ring of the page's colour.
fn tip_point(svg: &str, title: &str) -> Option<String> {
    let at = svg.find(&format!("<title>{title}</title>"))?;
    let group = &svg[at..at + svg[at..].find("</g>")?];
    let fill = group.rfind("fill=\"#")?;
    Some(group[fill + 6..fill + 13].to_string())
}

/// The ink a name is written in.
fn name_ink(svg: &str, name: &str) -> String {
    let at = svg
        .find(&format!(">{name}</text>"))
        .unwrap_or_else(|| panic!("no name {name}"));
    let text = &svg[svg[..at].rfind("<text").expect("the name's element")..at];
    let fill = text.find("fill=\"").expect("an ink");
    text[fill + 6..fill + 13].to_string()
}

/// Four lineages and two hosts, the hosts on the tips and the lineages on
/// the branches.
fn hosted() -> Tree {
    Tree::parse_annotated_newick(
        "((A[&lineage=L1,host=cow]:1,B[&lineage=L2,host=pig]:1):1,\
         (C[&lineage=L3,host=cow]:1,D[&lineage=L4,host=pig]:1):1);",
    )
    .unwrap()
}

/// A tip coloured by a key is a point at the end of its branch and a name,
/// both in its value's colour, in all three projections, and the key names
/// each value with a point. No tip could be coloured, and colouring them
/// took a strip beside them and a colour typed for each value.
#[test]
fn a_tip_coloured_by_a_key_is_a_point_and_a_name_in_its_colour() {
    let theme = Theme::light();
    for track in [
        TreeTrack::new(hosted()),
        TreeTrack::new(hosted()).circular(),
        TreeTrack::new(hosted()).unrooted(),
    ] {
        let svg = drawn(track.color_by("lineage").tip_color_by("host"));
        let mut hosts = BTreeSet::new();
        for (tip, host) in [("A", "cow"), ("B", "pig"), ("C", "cow"), ("D", "pig")] {
            let point = tip_point(&svg, &format!("{tip}; host {host}"))
                .unwrap_or_else(|| panic!("no point at {tip}"));
            assert_eq!(name_ink(&svg, tip), point, "{tip}'s name and its point");
            hosts.insert((host, point));
        }
        assert_eq!(hosts.len(), 2, "{hosts:?}");
        // The lineages run L1 to L4 from the palette's first colour, and the
        // hosts take the two left: their stretch started on L4's colour.
        let lineages: BTreeSet<String> = ["lineage L1", "lineage L2", "lineage L3", "lineage L4"]
            .iter()
            .flat_map(|title| painted_under(&svg, title))
            .collect();
        assert!(
            hosts.iter().all(|(_, colour)| !lineages.contains(colour)),
            "{hosts:?} {lineages:?}"
        );
        assert!(hosts.contains(&("cow", colour(4))) && hosts.contains(&("pig", colour(5))));
    }
    let track = TreeTrack::new(hosted())
        .color_by("lineage")
        .tip_color_by("host");
    let key = track.legend(&theme);
    let dots: Vec<&str> = key
        .items()
        .iter()
        .filter_map(|item| match item {
            crate::track::legend::LegendItem::Key {
                label,
                marker: crate::track::legend::Marker::Dot,
                ..
            } => Some(label.as_str()),
            _ => None,
        })
        .collect();
    assert_eq!(dots, ["host: cow", "host: pig"]);
    assert!(track.warnings().is_empty(), "{:?}", track.warnings());
}

/// A name starts past the point at the end of its branch, in each
/// projection: on the longest branch the two ran into each other.
#[test]
fn a_tip_s_name_starts_past_its_point() {
    let theme = Theme::light();
    let room = theme.tokens.marker_radius + theme.tokens.hairline;
    let at = |svg: &str, from: &str, attribute: &str| -> f64 {
        let piece = &svg[svg.find(from).unwrap_or_else(|| panic!("no {from}"))..];
        let value = piece.split(&format!(" {attribute}=\"")).nth(1).unwrap();
        value[..value.find('"').unwrap()].parse().unwrap()
    };
    let svg = drawn(TreeTrack::new(hosted()).tip_color_by("host"));
    let point = at(&svg, "<title>A; host cow</title>", "cx");
    let name = svg[..svg.find(">A</text>").unwrap()]
        .rfind("<text")
        .unwrap();
    let name = at(&svg[name..], "<text", "x");
    assert!(name - point >= room + 4.0 - 1e-9, "{point} {name}");
    // The branches give the point its room, and the names keep their place.
    let plain = drawn(TreeTrack::new(hosted()));
    let start = plain[..plain.find(">A</text>").unwrap()]
        .rfind("<text")
        .unwrap();
    assert!((at(&plain[start..], "<text", "x") - name).abs() < 1e-6);
}

/// Tips coloured by the key a strip or the branches colour by take the
/// colours those take, keyed once; a tip holding no value is an open ring
/// with its name in the ink of the others.
#[test]
fn a_tip_takes_the_colour_its_value_has_in_the_strip_beside_it() {
    let svg = drawn(
        TreeTrack::new(sampled())
            .trait_categorical("lineage")
            .trait_categorical("country")
            .tip_color_by("country"),
    );
    for (tip, country) in [("A", "India"), ("B", "Peru"), ("C", "Chile")] {
        let title = format!("{tip}; country {country}");
        // The point's ring, the point and the cell, which say the same.
        let point = tip_point(&svg, &title).unwrap();
        let painted = painted_under(&svg, &title);
        assert_eq!(painted.len(), 2, "{painted:?}");
        assert!(
            painted.contains(&point) && point != "#ffffff",
            "{painted:?}"
        );
    }
    let key = keyed(
        &TreeTrack::new(sampled())
            .trait_categorical("country")
            .tip_color_by("country")
            .legend(&Theme::light()),
    );
    assert_eq!(key.len(), 3, "{key:?}");

    let tree = Tree::parse_annotated_newick("((A[&host=cow]:1,B:1):1,C[&host=pig]:1);").unwrap();
    let svg = drawn(TreeTrack::new(tree).tip_color_by("host"));
    assert!(svg.contains("<title>B; host missing</title>"));
    assert_eq!(name_ink(&svg, "B"), Theme::light().muted);
    assert_ne!(name_ink(&svg, "A"), Theme::light().muted);
}

/// More values on the tips than the palette has colours are shapes as well,
/// and the figure says so under the tree, with the way to colours of their
/// own; numbers on the tips are a ramp, keyed as one.
#[test]
fn tips_of_more_values_than_colours_are_shapes_and_numbers_a_ramp() {
    let names: Vec<String> = (0..8).map(|i| format!("T{i}")).collect();
    let newick = format!(
        "({});",
        names
            .iter()
            .enumerate()
            .map(|(i, name)| format!("{name}[&place=P{i},year={}]:1", 2010 + i))
            .collect::<Vec<_>>()
            .join(",")
    );
    let tree = Tree::parse_annotated_newick(&newick).unwrap();
    // An annotation of the file takes no colours of its own, so the way to
    // them is not said.
    let warned = TreeTrack::new(tree.clone())
        .tip_color_by("place")
        .recolour("--colors gives them colours of their own")
        .warnings();
    assert_eq!(
        warned,
        ["place: 8 values for 6 colours, so each tip is a shape as well"]
    );
    // The second is a square, and the seventh comes round to the first
    // colour as a diamond.
    let svg = drawn(TreeTrack::new(tree.clone()).tip_color_by("place"));
    let shapes = |title: &str| {
        let at = svg.find(&format!("<title>{title}</title>")).unwrap();
        svg[at..at + svg[at..].find("</g>").unwrap()].to_string()
    };
    assert!(
        shapes("T1; place P1").contains("<rect"),
        "{}",
        shapes("T1; place P1")
    );
    assert!(shapes("T0; place P0").contains("<circle"));
    assert_eq!(
        tip_point(&svg, "T6; place P6"),
        tip_point(&svg, "T0; place P0")
    );
    assert!(shapes("T6; place P6").contains("<polygon"));
    let key = TreeTrack::new(tree.clone())
        .tip_color_by("place")
        .legend(&Theme::light());
    assert!(key.items().iter().any(|item| matches!(
        item,
        crate::track::legend::LegendItem::Key {
            marker: crate::track::legend::Marker::Symbol(crate::Symbol::Square),
            ..
        }
    )));
    let ramp = TreeTrack::new(tree)
        .tip_color_by("year")
        .legend(&Theme::light());
    assert!(matches!(
        ramp.items(),
        [crate::track::legend::LegendItem::Ramp { label, .. }] if label == "year"
    ));
}
