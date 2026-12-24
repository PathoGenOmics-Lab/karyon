//! The figures `cargo run --example cards` writes, one function to a card.
//!
//! A card is four hundred pixels wide, so each figure holds one idea: a few
//! rows, a few names, and nothing that needs a caption. The ones the gallery
//! sheet already draws that small are taken from it.

use karyon::tree::Tree;
use karyon::{
    plot, AncestralStateLayer, Band, BranchEventLayer, BranchGeometry, CellScale, CladeBlock,
    CladeHighlight, CoverageTrack, DomainArchitecture, DomainFeature, DomainTrack, Drawing,
    DynseqTrack, Feature, Figure, GeoFlow, GeoLocation, GeoProjection, Junction, JunctionTrack,
    Legend, LegendTrack, LogoColumn, LogoScore, LogoTrack, Map, MatrixRow, NodeGlyph,
    NodeGlyphTarget, PhyloMap, Plot, Region, Stain, Strand, SupportStyle, Theme, TreeTrack,
};

#[path = "gallery.rs"]
#[allow(dead_code)]
mod gallery;

/// Width of a card's figure.
const WIDTH: f64 = 400.0;

/// Every card, by the name its files are written under.
pub fn cards(theme: &Theme) -> Vec<(&'static str, Box<dyn Drawing>)> {
    let small = |figure: Figure| -> Box<dyn Drawing> { Box::new(figure.width(WIDTH)) };
    vec![
        // Signal and sequence.
        ("windows", small(gallery::selection(theme))),
        ("methylation", small(gallery::methylation(theme))),
        ("logo", small(gallery::logos(theme))),
        ("logo-scores", small(logo_scores(theme))),
        ("logo-stability", small(logo_stability(theme))),
        ("logo-protein", small(logo_protein(theme))),
        ("dynseq", small(dynseq(theme))),
        // Annotation and coordinates.
        ("transcripts", small(gallery::transcripts(theme))),
        ("legend", small(legend(theme))),
        // Variation and association.
        ("association", small(gallery::association(theme))),
        ("structural", small(gallery::structural(theme))),
        ("snps", small(gallery::variable_sites(theme))),
        ("matrix", small(matrix(theme))),
        ("presence", small(presence(theme))),
        // Reads and molecules.
        ("pileup", small(gallery::pileup(theme))),
        ("split-reads", small(gallery::split_reads(theme))),
        ("bisulfite", small(gallery::bisulfite(theme))),
        ("junctions", small(junctions(theme))),
        // Comparisons and alignments.
        ("comparison", small(gallery::comparison(theme))),
        ("msa-protein", small(gallery::alignment(theme))),
        ("domains", small(domains(theme))),
        ("loci", small(gallery::cluster(theme))),
        // Phylogeny and clades.
        ("support", small(support(theme))),
        ("rooting", small(rooting(theme))),
        ("glyphs", small(glyphs(theme))),
        ("tanglegram", small(tanglegram(theme))),
        ("clades", small(clades(theme))),
        ("tree-map", Box::new(tree_map(theme))),
        // Evolution and surveillance.
        ("ancestral", small(ancestral(theme))),
        ("dnds", small(dnds(theme))),
        // Whole genomes and maps.
        ("ideogram", small(ideogram(theme))),
        ("ideogram-bare", small(ideogram_bare(theme))),
        ("assembly", small(gallery::genome_wide(theme))),
        (
            "circular",
            Box::new(gallery::circular(theme).diameter(WIDTH - 28.0)),
        ),
        ("map", Box::new(map(theme))),
    ]
}

/// A figure whose rows are a tree's, with no axis under it.
fn over_a_tree(theme: &Theme, tree: TreeTrack) -> Figure {
    Figure::new(Region::new("tree", 0, 1).unwrap())
        .theme(theme.clone())
        .show_region_label(false)
        .push(tree)
}

/// Four columns scored three ways, where a missing letter is what they differ
/// on.
fn logo_scores(theme: &Theme) -> Figure {
    let columns = vec![
        LogoColumn::acgt(34.0, 33.0, 33.0, 0.0),
        LogoColumn::acgt(50.0, 25.0, 15.0, 10.0),
        LogoColumn::acgt(25.0, 25.0, 25.0, 25.0),
        LogoColumn::acgt(70.0, 12.0, 12.0, 6.0),
    ];
    let mut figure = plot("motif:1-4")
        .unwrap()
        .theme(theme.clone())
        .remove_region_label();
    for (score, label) in [
        (LogoScore::LogOdds, "log odds"),
        (LogoScore::KullbackLeibler, "divergence"),
        (LogoScore::Difference, "difference"),
    ] {
        figure = figure.add_track(
            LogoTrack::new(0, columns.clone())
                .alphabet_size(4)
                .score(score)
                .label(label)
                .height(66.0),
        );
    }
    figure
        .add_axis()
        .adjust(|axis| axis.center_on_bases(true))
        .into_figure()
}

/// The same proportions from five sequences and from five hundred, shrunk by
/// how little five can say.
fn logo_stability(theme: &Theme) -> Figure {
    let shape = [
        [5.0, 0.0, 0.0, 0.0],
        [3.0, 1.0, 1.0, 0.0],
        [2.0, 1.0, 1.0, 1.0],
        [4.0, 1.0, 0.0, 0.0],
        [2.0, 2.0, 1.0, 0.0],
        [3.0, 0.0, 2.0, 0.0],
    ];
    let mut figure = plot("motif:1-6")
        .unwrap()
        .theme(theme.clone())
        .remove_region_label();
    for (sequences, shrunk) in [(5.0, false), (5.0, true), (500.0, true)] {
        let columns: Vec<LogoColumn> = shape
            .iter()
            .map(|column| {
                let [a, c, g, t] = column.map(|count: f64| count * sequences / 5.0);
                LogoColumn::acgt(a, c, g, t)
            })
            .collect();
        let track = LogoTrack::new(0, columns)
            .alphabet_size(4)
            .score(LogoScore::InformationContent)
            .label(if shrunk {
                format!("n = {sequences:.0}, shrunk")
            } else {
                format!("n = {sequences:.0}")
            })
            .height(66.0);
        figure = figure.add_track(if shrunk { track.stabilize() } else { track });
    }
    figure
        .add_axis()
        .adjust(|axis| axis.center_on_bases(true))
        .into_figure()
}

/// Symbols three letters long, from an alphabet of twenty.
fn logo_protein(theme: &Theme) -> Figure {
    let residues = vec![
        LogoColumn::new([("Trp", 62.0), ("Tyr", 25.0), ("Phe", 13.0)]),
        LogoColumn::new([("Gly", 88.0), ("Ala", 12.0)]),
        LogoColumn::new([("Asp", 40.0), ("Glu", 38.0), ("Asn", 12.0), ("Gln", 10.0)]),
        LogoColumn::new([("Cys", 96.0), ("Ser", 4.0)]),
        LogoColumn::new([("Leu", 30.0), ("Ile", 28.0), ("Val", 26.0), ("Met", 16.0)]),
    ];
    plot("site:1-5")
        .unwrap()
        .theme(theme.clone())
        .remove_region_label()
        .add_logo_at(0, residues)
        .label("residues")
        .adjust(|track| {
            track
                .alphabet_size(20)
                .score(LogoScore::InformationContent)
                .height(150.0)
        })
        .add_axis()
        .adjust(|axis| axis.center_on_bases(true))
        .into_figure()
}

/// What a model read in a promoter: a motif it leaned on, and a few bases that
/// pulled the other way.
fn dynseq(theme: &Theme) -> Figure {
    let bases = b"GCATTGACGTCATCTTTCCAAGCAGTTC";
    let scores: Vec<f64> = (0..bases.len())
        .map(|at| match at {
            4..=12 => 0.35 + 0.55 * ((at as f64 - 3.0) / 3.2).sin().abs(),
            19..=22 => -0.28 - 0.06 * (at % 3) as f64,
            _ => 0.05 * ((at % 5) as f64 - 2.0),
        })
        .collect();
    plot("promoter:1-28")
        .unwrap()
        .theme(theme.clone())
        .remove_region_label()
        .add_track(
            DynseqTrack::new(0, bases.to_vec(), scores)
                .label("attribution")
                .height(150.0),
        )
        .into_figure()
}

/// Three kinds of element, a fraction drawn as shade, and the band that says
/// which is which.
fn legend(theme: &Theme) -> Figure {
    let kinds = [("exon", 0), ("repeat", 1), ("enhancer", 2)];
    let elements = [
        (120, 420, 0),
        (560, 700, 1),
        (820, 1_060, 0),
        (1_180, 1_260, 2),
        (1_340, 1_620, 0),
        (1_700, 1_900, 1),
    ];
    let features = elements
        .iter()
        .map(|&(start, end, kind)| {
            Feature::new(start, end)
                .strand(Strand::Unknown)
                .color(theme.color(kinds[kind].1))
        })
        .collect::<Vec<_>>();
    let legend = kinds.iter().fold(Legend::new(), |legend, (name, color)| {
        legend.area(*name, theme.color(*color))
    });
    plot("contig:1-2,000")
        .unwrap()
        .theme(theme.clone())
        .remove_region_label()
        .add_features(features)
        .label("elements")
        .add_track(LegendTrack::new(legend))
        .into_figure()
}

/// Which samples carry which variant, a call to a cell.
fn matrix(theme: &Theme) -> Figure {
    let sites: Vec<u64> = (0..16).map(|site| 300 + site * 240).collect();
    let rows: Vec<MatrixRow> = (0..10u64)
        .map(|sample| {
            let calls = (0..16u64).map(|site| match (sample * 7 + site * 5) % 17 {
                0 => f64::NAN,
                _ if (site / 4) % 2 == (sample / 5) % 2 && (sample + site) % 5 != 0 => 1.0,
                4 => 0.5,
                _ => 0.0,
            });
            MatrixRow::new(format!("S{:02}", sample + 1), calls.collect::<Vec<f64>>())
        })
        .collect();
    plot("contig:1-4,200")
        .unwrap()
        .theme(theme.clone())
        .remove_region_label()
        .add_matrix(sites, rows)
        .label("genotypes")
        .adjust(|track| track.row_height(16.0).min_cell_width(13.0))
        .into_figure()
}

/// Two gene islands, each carried by the samples of one side of the tree.
fn presence(theme: &Theme) -> Figure {
    let tree = Tree::parse_newick(
        "((((S1:4,S2:4):8,(S3:5,S4:3):7):15,((S5:6,S6:5):4,(S7:5,S8:4):5):14):1);",
    )
    .expect("the tree on this card is well formed");
    let genes: Vec<u64> = (0..18).map(|gene| 500 + gene * 1_000).collect();
    let rows: Vec<MatrixRow> = (1..=8u64)
        .map(|sample| {
            let genes = (0..18u64).map(|gene| {
                let lost = match gene {
                    4..=7 => sample > 4,
                    11..=14 => sample <= 4,
                    _ => (sample * 5 + gene * 3) % 29 == 0,
                };
                f64::from(u8::from(!lost))
            });
            MatrixRow::new(format!("S{sample}"), genes.collect::<Vec<f64>>())
        })
        .collect();
    plot("pangenome:1-18,000")
        .unwrap()
        .theme(theme.clone())
        .remove_region_label()
        .add_features(vec![
            Feature::new(4_000, 8_000)
                .name("island A")
                .strand(Strand::Unknown),
            Feature::new(11_000, 15_000)
                .name("island B")
                .strand(Strand::Unknown),
        ])
        .label("islands")
        .add_matrix(genes, rows)
        .label("presence")
        .adjust(|track| {
            track
                .tree(tree)
                .scale(CellScale::Sequential {
                    max: Some(1.0),
                    hue: None,
                })
                .row_height(17.0)
                .min_cell_width(9.0)
        })
        .into_figure()
}

/// Three exons, the middle one skipped by some transcripts.
fn junctions(theme: &Theme) -> Figure {
    let exons = [(150u64, 520u64), (1_360, 1_610), (2_760, 3_150)];
    let depth: Vec<f64> = (0..3_300u64)
        .map(|at| {
            let wave = 18.0 * (at as f64 / 60.0).sin();
            match exons.iter().position(|(a, b)| (*a..*b).contains(&at)) {
                Some(1) => 300.0 + wave,
                Some(_) => 400.0 + wave,
                None => 0.0,
            }
        })
        .collect();
    plot("gene:1-3,300")
        .unwrap()
        .theme(theme.clone())
        .remove_region_label()
        .add_track(
            JunctionTrack::new(vec![
                Junction::new(520, 1_360, 312).strand(Strand::Forward),
                Junction::new(1_610, 2_760, 296).strand(Strand::Forward),
                Junction::new(520, 2_760, 88)
                    .strand(Strand::Forward)
                    .annotated(false),
            ])
            .label("junctions")
            .height(110.0),
        )
        .add_track(CoverageTrack::new(0, depth).label("depth").height(62.0))
        .into_figure()
}

/// Four proteins and the domains they share, beside the tree they came down.
fn domains(theme: &Theme) -> Figure {
    let tree = Tree::parse_newick("((kinA:2,kinB:2):3,(kinC:3,kinD:3):2);")
        .expect("the tree on this card is well formed");
    let protein = |name: &str, repeat: bool, second: bool| {
        let mut protein = DomainArchitecture::new(name, 180)
            .feature(DomainFeature::new(10, 56).label("sensor"))
            .feature(DomainFeature::new(112, 168).label("kinase"));
        if repeat {
            protein = protein.feature(DomainFeature::new(64, 82).label("rpt"));
        }
        if second {
            protein = protein.feature(DomainFeature::new(86, 104).label("rpt"));
        }
        protein
    };
    Figure::new(Region::new("protein", 0, 180).unwrap())
        .theme(theme.clone())
        .show_region_label(false)
        .push(
            DomainTrack::new(vec![
                protein("kinA", true, true),
                protein("kinB", true, false),
                protein("kinC", false, false),
                protein("kinD", false, false),
            ])
            .tree(tree)
            .tree_width(56.0)
            .row_height(27.0)
            .row_gap(9.0),
        )
}

/// Six samples of three lineages, with the support of each clade and a change
/// on two of the branches.
fn supported() -> Tree {
    Tree::parse_annotated_newick(concat!(
        "[&R] (((S1[&lineage=L1]:0.18,S2[&lineage=L1]:0.14)",
        "0.98[&lineage=L1,event=S315T]:0.22,",
        "(S3[&lineage=L2]:0.21,S4[&lineage=L2]:0.16)",
        "0.84[&lineage=L2,event=D94G]:0.19)0.93:0.17,",
        "(S5[&lineage=L3]:0.23,S6[&lineage=L3]:0.27)0.76[&lineage=L3]:0.34);"
    ))
    .expect("the tree on this card is well formed")
}

fn support(theme: &Theme) -> Figure {
    over_a_tree(
        theme,
        TreeTrack::new(supported())
            .color_by("lineage")
            .support_style(SupportStyle::SymbolsAndLabels)
            .support_threshold(0.70)
            .branch_labels("event")
            .scale_bar()
            .scale_bar_length(0.1)
            .row_height(29.0),
    )
}

/// The same tree rooted half way along its longest path.
fn rooting(theme: &Theme) -> Figure {
    over_a_tree(
        theme,
        TreeTrack::new(supported())
            .color_by("lineage")
            .reroot_midpoint()
            .show_root(true)
            .scale_bar()
            .scale_bar_length(0.1)
            .row_height(29.0),
    )
}

/// Bubbles for how many isolates a clade holds, bars for the hosts they came
/// from, and a band behind one clade.
fn glyphs(theme: &Theme) -> Figure {
    let tree = Tree::parse_annotated_newick(concat!(
        "((A[&isolates=4,human=3,animal=1,water=0]:0.14,",
        "B[&isolates=9,human=5,animal=2,water=2]:0.17)",
        "outbreak[&isolates=18,human=13,animal=3,water=2]:0.31,",
        "(C[&isolates=3,human=0,animal=2,water=1]:0.22,",
        "D[&isolates=4,human=1,animal=0,water=3]:0.19)",
        "background[&isolates=7,human=2,animal=3,water=2]:0.26)",
        "origin[&isolates=25,human=15,animal=6,water=4];"
    ))
    .expect("the tree on this card is well formed");
    let focus = tree.node_named("outbreak").expect("the tree names it");
    over_a_tree(
        theme,
        TreeTrack::new(tree)
            .row_height(40.0)
            .node_glyph(
                NodeGlyph::bubble("isolates")
                    .label("isolates")
                    .target(NodeGlyphTarget::Internal)
                    .size(12.0),
            )
            .node_glyph(
                NodeGlyph::stacked_bar(["human", "animal", "water"])
                    .label("host")
                    .target(NodeGlyphTarget::Leaves)
                    .size(9.0),
            )
            .clade_highlight(CladeHighlight::new(focus).label("outbreak").opacity(0.13)),
    )
}

/// Two trees of the same eight samples, which two of them sit in differently.
fn tanglegram(theme: &Theme) -> Figure {
    let tree = |newick: &str| Tree::parse_newick(newick).expect("the trees here are well formed");
    let core = tree("(((S1:4,S2:4):10,(S3:3,S4:5):9):20,((S5:4,S6:3):11,(S7:5,S8:4):8):18);");
    let accessory = tree("(((S1:3,S6:3):4,(S3:3,S4:3):4):5,((S5:3,S2:3):4,(S7:3,S8:3):4):5);");
    plot("taxa:1-8")
        .unwrap()
        .theme(theme.clone())
        .remove_region_label()
        .remove_axis()
        .add_tanglegram(core, accessory)
        .adjust(|track| track.names("core", "accessory").row_height(24.0))
        .into_figure()
}

/// Three deletions, each over the samples that lost the stretch, one of them
/// cut where a sample of the clade still has it.
fn clades(theme: &Theme) -> Figure {
    let tree = Tree::parse_newick("(S1:9,((S2:4,S3:4):3,(S4:4,(S5:2,S6:2):2):3):2);")
        .expect("the tree on this card is well formed");
    plot("contig:1-30,000")
        .unwrap()
        .theme(theme.clone())
        .remove_region_label()
        .add_clades(
            tree,
            vec![
                CladeBlock::new(2_500, 11_000, ["S2", "S3"]).name("del A"),
                CladeBlock::new(13_500, 21_500, ["S2", "S3", "S5", "S6"]).name("del B"),
                CladeBlock::new(23_500, 29_000, ["S5", "S6"]).name("del C"),
            ],
        )
        .adjust(|track| track.row_height(22.0).tree_width(100.0))
        .into_figure()
}

/// Three outbreaks, dated, around the places they were sampled in.
fn tree_map(theme: &Theme) -> PhyloMap {
    let tree = Tree::parse_annotated_newick(concat!(
        "[&R] (((P1[&date=2023.1,country=Peru]:0.2,P2[&date=2023.3,country=Peru]:0.4)",
        "[&date=2022.9]:0.4,(P3[&date=2023.7,country=Peru]:0.4,P4[&date=2023.9,country=Peru]:0.6)",
        "[&date=2023.3]:0.8)[&date=2022.5]:0.6,",
        "((E1[&date=2023.0,country=Spain]:0.3,E2[&date=2023.4,country=Spain]:0.7,",
        "E3[&date=2023.7,country=Spain]:1.0)[&date=2022.7]:0.5,",
        "(K1[&date=2023.2,country=Kenya]:0.3,(K2[&date=2023.6,country=Kenya]:0.3,",
        "K3[&date=2024.1,country=Kenya]:0.8)[&date=2023.3]:0.4)[&date=2022.9]:0.7)",
        "[&date=2022.2]:0.3)[&date=2021.9];"
    ))
    .expect("the tree on this card is well formed");
    PhyloMap::new(tree)
        .theme(theme.clone())
        .location_by("country")
        .coordinates([
            GeoLocation::new("Peru", -9.19, -75.02),
            GeoLocation::new("Spain", 40.46, -3.75),
            GeoLocation::new("Kenya", -0.02, 37.91),
        ])
        .projection(GeoProjection::orthographic(10.0, -18.0))
        .diameter(250.0)
        .radial_start(-96.0)
        .radial_sweep(350.0)
}

/// The host each ancestor most likely had, and the changes along the way.
fn ancestral(theme: &Theme) -> Figure {
    let tree = Tree::parse_annotated_newick(concat!(
        "(((S1[&human=0.98,animal=0.01,water=0.01]:0.12,",
        "S2[&human=0.96,animal=0.02,water=0.02,mutations=\"V88I\"]:0.15)",
        "[&human=0.86,animal=0.09,water=0.05,mutations=\"G45D\"]:0.16,",
        "S3[&human=0.05,animal=0.92,water=0.03,mutations=\"A117T\"]:0.24)",
        "[&human=0.61,animal=0.29,water=0.10,mutations=\"P33S\"]:0.14,",
        "(S4[&human=0.02,animal=0.05,water=0.93]:0.18,",
        "S5[&human=0.03,animal=0.07,water=0.90,mutations=\"L19F\"]:0.14)",
        "[&human=0.10,animal=0.18,water=0.72,mutations=\"T201I\"]:0.22)",
        "[&human=0.44,animal=0.32,water=0.24];"
    ))
    .expect("the tree on this card is well formed");
    over_a_tree(
        theme,
        TreeTrack::new(tree)
            .branch_geometry(BranchGeometry::Curved)
            .row_height(34.0)
            .ancestral_states(
                AncestralStateLayer::new(["human", "animal", "water"])
                    .label("ancestral host")
                    .size(9.0),
            )
            .branch_event_layer(BranchEventLayer::new("mutations").label("mutations")),
    )
}

/// Which branches changed faster than neutral, and which slower.
fn dnds(theme: &Theme) -> Figure {
    let tree = Tree::parse_annotated_newick(concat!(
        "(((S1[&omega=0.18,q=0.42]:0.10,S2[&omega=0.31,q=0.21]:0.12)",
        "[&omega=2.85,q=0.008]:0.18,",
        "(S3[&omega=1.42,q=0.038]:0.16,S4[&omega=0.72,q=0.16]:0.15)",
        "[&omega=1.18,q=0.08]:0.20)[&omega=3.60,q=0.002]:0.24,",
        "((S5[&omega=0.14,q=0.62]:0.13,S6[&omega=0.22,q=0.91]:0.14)",
        "[&omega=0.24,q=0.44]:0.19,S7[&omega=4.80,q=0.004]:0.33)",
        "[&omega=0.36,q=0.18]:0.22);"
    ))
    .expect("the tree on this card is well formed");
    over_a_tree(
        theme,
        TreeTrack::new(tree)
            .dnds("omega")
            .dnds_label("dN/dS (ω)")
            .dnds_neutral_band(0.9, 1.1)
            .dnds_saturation(4.0)
            .dnds_significance("q", 0.05)
            .line_width(1.6)
            .row_height(25.0),
    )
}

/// The bands of a chromosome, with the genes of one place on it.
fn ideogram(theme: &Theme) -> Figure {
    let bands = vec![
        Band::new(0, 5_000_000, Stain::Gneg).name("p13"),
        Band::new(5_000_000, 10_000_000, Stain::Gpos50).name("p12"),
        Band::new(10_000_000, 14_500_000, Stain::Gneg).name("p11"),
        Band::new(14_500_000, 17_000_000, Stain::Acen),
        Band::new(17_000_000, 22_500_000, Stain::Gpos100).name("q12"),
        Band::new(22_500_000, 28_500_000, Stain::Gneg).name("q13"),
        Band::new(28_500_000, 34_000_000, Stain::Gpos75).name("q21"),
        Band::new(34_000_000, 40_500_000, Stain::Gneg).name("q22"),
        Band::new(40_500_000, 48_000_000, Stain::Gpos25).name("q23"),
    ];
    Plot::over(Region::new("chr7", 31_200_000, 31_260_000).unwrap())
        .theme(theme.clone())
        .remove_region_label()
        .add_ideogram(48_000_000, bands)
        .label("chr7")
        .adjust(|track| track.show_band_names(true).height(52.0))
        .add_features(vec![
            Feature::new(31_206_000, 31_228_000)
                .name("GENEA")
                .strand(Strand::Forward),
            Feature::new(31_236_000, 31_255_000)
                .name("GENEB")
                .strand(Strand::Reverse),
        ])
        .label("genes")
        .into_figure()
}

/// A chromosome with no bands, and one gene on it.
fn ideogram_bare(theme: &Theme) -> Figure {
    Plot::over(Region::new("chromosome", 759_000, 764_200).unwrap())
        .theme(theme.clone())
        .remove_region_label()
        .add_track(
            karyon::IdeogramTrack::bare(4_411_532)
                .label("chromosome")
                .height(24.0),
        )
        .add_features(vec![Feature::new(759_806, 763_325)
            .name("rpoB")
            .strand(Strand::Forward)])
        .label("gene")
        .into_figure()
}

/// Where the samples came from, and three introductions between the places.
fn map(theme: &Theme) -> Map {
    let place = |name: &str, latitude: f64, longitude: f64, category: &str, count: u64| {
        GeoLocation::new(name, latitude, longitude)
            .category(category)
            .count(count)
    };
    Map::new()
        .theme(theme.clone())
        .projection(GeoProjection::orthographic(12.0, -20.0))
        .width(WIDTH)
        .height(236.0)
        .extend([
            place("Lima", -12.05, -77.04, "Americas", 12),
            place("New York", 40.71, -74.01, "Americas", 9),
            place("Madrid", 40.42, -3.70, "Europe", 16),
            place("Nairobi", -1.29, 36.82, "Africa", 10),
            place("Cape Town", -33.92, 18.42, "Africa", 6),
        ])
        .push_flow(GeoFlow::new("Lima", "Madrid").weight(4.0))
        .push_flow(GeoFlow::new("Madrid", "Nairobi").weight(2.0))
        .push_flow(GeoFlow::new("New York", "Madrid").weight(1.0))
}
