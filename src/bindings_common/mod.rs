//! Shared validation and utility logic for Python and R bindings.

use rand::rngs::StdRng;
use rand::SeedableRng;

use crate::error::RustreeError;
use crate::metric_functions::DistanceType;
use crate::node::{Event, FlatNode, FlatTree, RecTree};
use crate::sampling::extract_induced_subtree;
#[cfg(feature = "python")]
use crate::sampling::{find_leaf_indices_by_names, mark_nodes_postorder, NodeMark};

pub use crate::dtl::{validate_dtl_rates, validate_replacement_transfer};

// ============================================================================
// Newick parsing (shared normalisation contract)
// ============================================================================

/// Parse a Newick string into a `FlatTree` with node depths assigned.
///
/// # Depth contract
///
/// This is the single normalisation path shared by the Python and the R
/// bindings, so that the same Newick input always yields the same tree.
///
/// The **root stem length is zeroed before depths are assigned**. A rooted
/// tree's root stem is a branch leading into the tree from nothing, so it is
/// not part of any leaf's distance from the root. Concretely, for
/// `"(A:1,B:1):5;"` the root has depth `0.0` and both leaves have depth `1.0`
/// — the `:5` root stem is discarded — and therefore `tree_height()` is `1.0`.
///
/// This matters beyond reporting: DTL simulation is driven by node depths, so
/// a binding that kept the root stem would simulate on a shifted timeline.
///
/// Both `rustree.parse_species_tree` (Python) and `parse_newick_r` (R) route
/// through here; do not re-implement the parse/normalise sequence elsewhere.
pub fn parse_newick_normalized(newick: &str) -> Result<FlatTree, RustreeError> {
    crate::newick::parse_newick_normalized(newick)
        .map_err(|e| RustreeError::Parse(format!("Failed to parse Newick: {}", e)))
}

/// Parse a distance type string into a DistanceType enum.
pub fn parse_distance_type(distance_type: &str) -> Result<DistanceType, RustreeError> {
    match distance_type.to_lowercase().as_str() {
        "topological" | "topo" => Ok(DistanceType::Topological),
        "metric" | "branch" | "patristic" => Ok(DistanceType::Metric),
        _ => Err(RustreeError::Validation(format!(
            "Invalid distance_type '{}'. Use 'topological' or 'metric'.",
            distance_type
        ))),
    }
}

/// Extract the gene tree with only extant (Event::Leaf) leaves, stripping loss nodes.
pub fn extract_extant_gene_tree(rec_tree: &RecTree) -> Result<FlatTree, RustreeError> {
    let extant_indices: std::collections::HashSet<usize> = rec_tree
        .gene_tree
        .nodes
        .iter()
        .enumerate()
        .filter(|(i, n)| {
            n.left_child.is_none()
                && n.right_child.is_none()
                && rec_tree.event_mapping[*i] == Event::Leaf
        })
        .map(|(i, _)| i)
        .collect();

    if extant_indices.is_empty() {
        return Err(RustreeError::Tree("No extant leaves".to_string()));
    }

    let (tree, _) = extract_induced_subtree(&rec_tree.gene_tree, &extant_indices)?
        .ok_or_else(|| RustreeError::Tree("Failed to extract extant subtree".to_string()))?;
    Ok(tree)
}

/// Check if a node is a leaf (no children).
pub fn is_leaf(node: &FlatNode) -> bool {
    node.left_child.is_none() && node.right_child.is_none()
}

/// Initialize an RNG from an optional seed.
pub fn init_rng(seed: Option<u64>) -> StdRng {
    match seed {
        Some(s) => StdRng::seed_from_u64(s),
        None => StdRng::from_entropy(),
    }
}

// ============================================================================
// Lineages-through-time (LTT)
// ============================================================================

/// Build a lineages-through-time series from birth-death tree events.
///
/// # Axis contract
///
/// Times are **measured backwards from the present**: the series starts at
/// `time = 0.0` (the present, the deepest event in the tree) and time grows as
/// the traversal moves towards the root. Times are therefore monotonically
/// non-decreasing, which is what `docs/LTT_PLOTS.md` documents and what a
/// plotted LTT curve expects.
///
/// # Lineage counts
///
/// The series starts at the number of **extant** lineages — the events typed
/// `Leaf`. Extinct tips (`Extinction`) are *not* extant, so counting all
/// structural leaves here would double-count them: each one is added again
/// when the traversal walks back past its extinction, and the series would end
/// at `1 + extinctions` rather than at the root's single lineage.
///
/// Walking present → past, each `Speciation` merges two lineages into one
/// (count decreases) and each `Extinction` restores a lineage that had died
/// (count increases). A complete tree therefore ends at exactly `1`.
///
/// `events` may be in any order; it is sorted internally.
pub fn ltt_series(events: &[crate::bd::TreeEvent]) -> Result<(Vec<f64>, Vec<usize>), RustreeError> {
    use crate::bd::BDEvent;

    let mut sorted: Vec<&crate::bd::TreeEvent> = events.iter().collect();
    sorted.sort_by(|a, b| a.time.total_cmp(&b.time));

    // The present is the deepest event in the tree; every emitted time is
    // measured backwards from it.
    let present = sorted.last().map(|e| e.time).unwrap_or(0.0);

    let mut current = sorted
        .iter()
        .filter(|e| e.event_type == BDEvent::Leaf)
        .count();

    let mut times = vec![0.0];
    let mut lineages = vec![current];

    // Present → past: iterate in descending time.
    for event in sorted.iter().rev() {
        match event.event_type {
            BDEvent::Extinction => current += 1,
            BDEvent::Speciation => {
                current = current.checked_sub(1).ok_or_else(|| {
                    RustreeError::Tree(
                        "LTT lineage count went negative: the event list has more speciations \
                         than the lineages present can support"
                            .to_string(),
                    )
                })?;
            }
            _ => continue,
        }
        times.push(present - event.time);
        lineages.push(current);
    }

    Ok((times, lineages))
}

// ============================================================================
// thirdkind SVG rendering (shared by every binding visualisation entry point)
// ============================================================================

/// Incrementally builds a thirdkind configuration and command-line argument
/// list without exposing stringly-typed vector manipulation to each binding.
#[derive(Default)]
#[cfg(any(feature = "python", feature = "r", test))]
pub(crate) struct ThirdkindOptions {
    config_lines: Vec<String>,
    extra_args: Vec<String>,
}

#[cfg(any(feature = "python", feature = "r", test))]
impl ThirdkindOptions {
    #[allow(dead_code)]
    pub fn config(&mut self, key: &str, value: impl std::fmt::Display) {
        self.config_lines.push(format!("{key}:{value}"));
    }

    pub fn flag(&mut self, enabled: bool, flag: &str) {
        if enabled {
            self.extra_args.push(flag.to_string());
        }
    }

    #[allow(dead_code)]
    pub fn argument(&mut self, flag: &str, value: impl std::fmt::Display) {
        self.extra_args.push(flag.to_string());
        self.extra_args.push(value.to_string());
    }

    pub fn into_parts(self) -> (String, Vec<String>) {
        (self.config_lines.join("\n"), self.extra_args)
    }
}

/// Colors associated with sampled-tree node states.
#[derive(Clone, Copy)]
#[cfg(feature = "python")]
pub(crate) struct NodeMarkPalette<'a> {
    pub keep: &'a str,
    pub has_descendant: &'a str,
    pub discard: &'a str,
}

#[cfg(feature = "python")]
impl<'a> NodeMarkPalette<'a> {
    pub fn color(self, mark: NodeMark) -> &'a str {
        match mark {
            NodeMark::Keep => self.keep,
            NodeMark::HasDescendant => self.has_descendant,
            NodeMark::Discard => self.discard,
        }
    }
}

/// Compute sampled-node marks once so configuration and SVG annotation share
/// exactly the same classification.
#[cfg(feature = "python")]
pub(crate) fn sampled_node_marks(tree: &FlatTree, sampled_names: &[String]) -> Vec<NodeMark> {
    let keep_indices = find_leaf_indices_by_names(tree, sampled_names);
    let mut marks = vec![NodeMark::Discard; tree.nodes.len()];
    mark_nodes_postorder(tree, tree.root, &keep_indices, &mut marks);
    marks
}

/// Which thirdkind-generated SVG text elements may be annotated.
#[cfg(any(feature = "python", test))]
pub(crate) enum SvgTextClass<'a> {
    Exact(&'a str),
    Prefixes(&'a [&'a str]),
}

#[cfg(any(feature = "python", test))]
impl SvgTextClass<'_> {
    fn matches(&self, class: &str) -> bool {
        match self {
            SvgTextClass::Exact(expected) => class == *expected,
            SvgTextClass::Prefixes(prefixes) => {
                prefixes.iter().any(|prefix| class.starts_with(prefix))
            }
        }
    }
}

/// Add a fill color to the SVG text element containing `label`.
///
/// thirdkind emits labels on their own line. All string-layout assumptions are
/// kept in this one helper so renderer changes can be handled and tested once.
#[cfg(any(feature = "python", test))]
pub(crate) fn color_svg_text(
    svg: &mut String,
    label: &str,
    selector: SvgTextClass<'_>,
    color: &str,
) -> bool {
    let label_pattern = format!("\n{label}\n</text>");
    let mut search_from = 0;
    while let Some(relative_label_position) = svg[search_from..].find(&label_pattern) {
        let label_position = search_from + relative_label_position;
        let Some(tag_start) = svg[..label_position].rfind("<text") else {
            return false;
        };
        let Some(relative_tag_end) = svg[tag_start..label_position].find('>') else {
            return false;
        };
        let tag_end = tag_start + relative_tag_end;
        let tag = &svg[tag_start..=tag_end];
        let Some(relative_class_start) = tag.find("class=\"") else {
            search_from = label_position + label_pattern.len();
            continue;
        };
        let class_start = tag_start + relative_class_start + "class=\"".len();
        let Some(relative_class_end) = svg[class_start..=tag_end].find('"') else {
            return false;
        };
        let class_end = class_start + relative_class_end;
        if selector.matches(&svg[class_start..class_end]) {
            svg.insert_str(class_end + 1, &format!(" style=\"fill: {color}\""));
            return true;
        }
        search_from = label_position + label_pattern.len();
    }

    false
}

/// One invocation of the external `thirdkind` renderer.
///
/// All files live inside a private [`tempfile::TempDir`] that is created per
/// call and deleted when the call returns, so concurrent renders (two notebook
/// cells, two processes, two R sessions) can never read or clobber each
/// other's intermediate files.
pub struct ThirdkindJob<'a> {
    /// File name (with extension) for the input file; thirdkind dispatches on
    /// the extension, so `.nwk` vs `.recphyloxml` is significant.
    pub input_filename: &'a str,
    /// Contents written to the input file.
    pub input_contents: &'a str,
    /// Contents of the thirdkind config file. `None` omits `-c` entirely.
    pub config_contents: Option<&'a str>,
    /// Extra CLI arguments appended after the input/output/config arguments.
    pub extra_args: Vec<String>,
}

impl<'a> ThirdkindJob<'a> {
    /// Create a job that feeds thirdkind a Newick file.
    pub fn newick(input_contents: &'a str) -> Self {
        Self {
            input_filename: "input.nwk",
            input_contents,
            config_contents: None,
            extra_args: Vec::new(),
        }
    }

    /// Create a job that feeds thirdkind a RecPhyloXML file.
    pub fn recphyloxml(input_contents: &'a str) -> Self {
        Self {
            input_filename: "input.recphyloxml",
            input_contents,
            config_contents: None,
            extra_args: Vec::new(),
        }
    }

    /// Attach a thirdkind config file (`-c`).
    pub fn with_config(mut self, config_contents: &'a str) -> Self {
        self.config_contents = Some(config_contents);
        self
    }

    /// Attach the extra CLI flags.
    pub fn with_args(mut self, extra_args: Vec<String>) -> Self {
        self.extra_args = extra_args;
        self
    }
}

/// Run `thirdkind` on the given job and return the generated SVG.
///
/// Every temporary file is scoped to a fresh `TempDir`, which is removed
/// before this function returns.
pub fn run_thirdkind(job: &ThirdkindJob<'_>) -> Result<String, RustreeError> {
    use std::process::Command;

    let temp_dir = tempfile::TempDir::new().map_err(RustreeError::Io)?;
    let input_path = temp_dir.path().join(job.input_filename);
    let svg_path = temp_dir.path().join("output.svg");

    std::fs::write(&input_path, job.input_contents).map_err(RustreeError::Io)?;

    let mut cmd = Command::new("thirdkind");
    cmd.arg("--input-file")
        .arg(&input_path)
        .arg("-o")
        .arg(&svg_path);

    if let Some(config) = job.config_contents {
        let conf_path = temp_dir.path().join("thirdkind.conf");
        std::fs::write(&conf_path, config).map_err(RustreeError::Io)?;
        cmd.arg("-c").arg(&conf_path);
    }

    for arg in &job.extra_args {
        cmd.arg(arg);
    }

    let output = cmd.output().map_err(|e| {
        RustreeError::ExternalTool(format!(
            "Failed to run thirdkind. Is it installed? (`cargo install thirdkind`)\nError: {}",
            e
        ))
    })?;

    if !output.status.success() {
        let stderr = String::from_utf8_lossy(&output.stderr);
        return Err(RustreeError::ExternalTool(format!(
            "thirdkind failed: {}",
            stderr
        )));
    }

    std::fs::read_to_string(&svg_path).map_err(RustreeError::Io)
}

#[cfg(test)]
mod tests {
    use super::*;

    // ------------------------------------------------------------------
    // run_thirdkind
    // ------------------------------------------------------------------

    fn thirdkind_available() -> bool {
        std::process::Command::new("thirdkind")
            .arg("--help")
            .output()
            .is_ok()
    }

    /// Two renders running at once must not see each other's files. Before the
    /// shared helper every binding wrote to fixed names under
    /// `std::env::temp_dir()` (`rustree_temp.svg`, …), so concurrent calls
    /// silently returned each other's SVG.
    #[test]
    fn run_thirdkind_is_safe_under_concurrency() {
        if !thirdkind_available() {
            eprintln!("skipping: thirdkind is not installed");
            return;
        }

        let handles: Vec<_> = ["((A:1,B:1):2,C:3);", "((X:1,Y:1):2,Z:3);"]
            .into_iter()
            .map(|nwk| {
                std::thread::spawn(move || {
                    let outs: Vec<String> = (0..5)
                        .map(|_| run_thirdkind(&ThirdkindJob::newick(nwk).with_config("")).unwrap())
                        .collect();
                    (nwk, outs)
                })
            })
            .collect();

        for handle in handles {
            let (nwk, outs) = handle.join().unwrap();
            let (mine, theirs) = if nwk.contains('X') {
                ("X", "A")
            } else {
                ("A", "X")
            };
            for svg in outs {
                assert!(svg.contains("<svg"), "expected an SVG document");
                assert!(svg.contains(mine), "SVG is missing its own leaf '{}'", mine);
                assert!(
                    !svg.contains(theirs),
                    "SVG contains the other render's leaf '{}' — the calls clobbered each other",
                    theirs
                );
            }
        }
    }

    #[test]
    fn thirdkind_options_preserve_config_and_argument_order() {
        let mut options = ThirdkindOptions::default();
        options.config("species_color", "blue");
        options.config("gene_police_size", 12);
        options.flag(true, "-i");
        options.flag(false, "-I");
        options.argument("-C", "red,green");

        let (config, args) = options.into_parts();
        assert_eq!(config, "species_color:blue\ngene_police_size:12");
        assert_eq!(args, ["-i", "-C", "red,green"]);
    }

    #[test]
    fn color_svg_text_only_updates_matching_classes() {
        let mut svg = concat!(
            "<svg><text class=\"species\">\nA\n</text>",
            "<text class=\"gene_0\">\nA\n</text></svg>"
        )
        .to_string();

        assert!(color_svg_text(
            &mut svg,
            "A",
            SvgTextClass::Exact("species"),
            "green"
        ));
        assert!(color_svg_text(
            &mut svg,
            "A",
            SvgTextClass::Prefixes(&["gene", "node_"]),
            "orange"
        ));
        assert!(svg.contains("class=\"species\" style=\"fill: green\""));
        assert!(svg.contains("class=\"gene_0\" style=\"fill: orange\""));
        assert!(!color_svg_text(
            &mut svg,
            "A",
            SvgTextClass::Exact("gene"),
            "red"
        ));
    }

    /// The parse/normalise contract: the root stem length is discarded, so a
    /// non-zero root length does not shift every depth in the tree.
    #[test]
    fn parse_newick_normalized_zeroes_root_stem() {
        let tree = parse_newick_normalized("(A:1,B:1):5;").unwrap();
        assert_eq!(tree.nodes[tree.root].depth, Some(0.0));
        for node in &tree.nodes {
            if node.left_child.is_none() && node.right_child.is_none() {
                assert_eq!(node.depth, Some(1.0), "leaf '{}' depth", node.name);
            }
        }
    }

    /// A tree whose root stem is already zero must be unaffected — the two
    /// spellings of the same tree normalise to identical depths.
    #[test]
    fn parse_newick_normalized_is_root_stem_invariant() {
        let with_stem = parse_newick_normalized("((A:1,B:1):2,C:3):5;").unwrap();
        let without_stem = parse_newick_normalized("((A:1,B:1):2,C:3);").unwrap();
        let depths_with: Vec<Option<f64>> = with_stem.nodes.iter().map(|n| n.depth).collect();
        let depths_without: Vec<Option<f64>> = without_stem.nodes.iter().map(|n| n.depth).collect();
        assert_eq!(depths_with, depths_without);
    }

    #[test]
    fn parse_newick_normalized_rejects_malformed() {
        assert!(parse_newick_normalized("(A:1,B:1").is_err());
        assert!(parse_newick_normalized("").is_err());
    }

    // ------------------------------------------------------------------
    // ltt_series
    // ------------------------------------------------------------------

    use crate::bd::{BDEvent, TreeEvent};

    fn ev(time: f64, event_type: BDEvent) -> TreeEvent {
        TreeEvent {
            time,
            node_id: 0,
            event_type,
            child1: None,
            child2: None,
        }
    }

    /// A tree with extinctions: 3 extant tips, 2 extinct tips, 4 speciations.
    ///
    /// Present → past the series must start at 3 (the extant tips only, *not*
    /// all 5 structural leaves) and end at exactly 1 (the root lineage).
    #[test]
    fn ltt_series_with_extinctions_starts_extant_ends_at_one() {
        let events = vec![
            ev(0.0, BDEvent::Speciation), // root
            ev(1.0, BDEvent::Speciation),
            ev(1.5, BDEvent::Extinction),
            ev(2.0, BDEvent::Speciation),
            ev(2.5, BDEvent::Extinction),
            ev(3.0, BDEvent::Speciation),
            ev(4.0, BDEvent::Leaf),
            ev(4.0, BDEvent::Leaf),
            ev(4.0, BDEvent::Leaf),
        ];

        let (times, lineages) = ltt_series(&events).unwrap();

        assert_eq!(lineages[0], 3, "series must start at the extant tip count");
        assert_eq!(times[0], 0.0, "the series must start at the present");
        assert_eq!(
            *lineages.last().unwrap(),
            1,
            "series must end at the single root lineage"
        );
    }

    /// Times are measured backwards from the present and must never decrease.
    #[test]
    fn ltt_series_time_increases_from_the_present() {
        let events = vec![
            ev(0.0, BDEvent::Speciation),
            ev(1.0, BDEvent::Speciation),
            ev(1.5, BDEvent::Extinction),
            ev(3.0, BDEvent::Leaf),
            ev(3.0, BDEvent::Leaf),
            ev(3.0, BDEvent::Leaf),
        ];

        let (times, _) = ltt_series(&events).unwrap();

        for pair in times.windows(2) {
            assert!(
                pair[1] >= pair[0],
                "times must run from the present (0) backwards: {:?}",
                times
            );
        }
        // The oldest event is the root at depth 0, i.e. 3.0 before the present.
        assert_eq!(*times.last().unwrap(), 3.0);
    }

    /// Without extinctions the start count is just the leaf count.
    #[test]
    fn ltt_series_pure_birth() {
        let events = vec![
            ev(0.0, BDEvent::Speciation),
            ev(1.0, BDEvent::Speciation),
            ev(2.0, BDEvent::Leaf),
            ev(2.0, BDEvent::Leaf),
            ev(2.0, BDEvent::Leaf),
        ];
        let (_, lineages) = ltt_series(&events).unwrap();
        assert_eq!(lineages[0], 3);
        assert_eq!(*lineages.last().unwrap(), 1);
    }

    /// End-to-end on a real birth-death tree with many extinctions: the
    /// regression this guards is the old code starting the series at *all*
    /// structural leaves (extant + extinct), which made it end at
    /// `1 + extinctions` instead of at 1.
    #[test]
    fn ltt_series_on_a_simulated_tree_with_extinctions() {
        use crate::bd::{generate_events_from_tree, simulate_bd_tree_bwd};

        let mut rng = StdRng::seed_from_u64(7);
        let (mut tree, _) = simulate_bd_tree_bwd(20, 1.0, 0.6, &mut rng).unwrap();
        tree.assign_depths();

        let extant = tree
            .nodes
            .iter()
            .filter(|n| n.bd_event == Some(BDEvent::Leaf))
            .count();
        let extinctions = tree
            .nodes
            .iter()
            .filter(|n| n.bd_event == Some(BDEvent::Extinction))
            .count();
        assert!(
            extinctions > 0,
            "this fixture needs a tree that actually has extinctions"
        );

        let events = generate_events_from_tree(&tree).unwrap();
        let (times, lineages) = ltt_series(&events).unwrap();

        assert_eq!(lineages[0], extant, "starts at the extant lineage count");
        assert_eq!(
            *lineages.last().unwrap(),
            1,
            "ends at the single root lineage, not at 1 + {} extinctions",
            extinctions
        );
        assert_eq!(times[0], 0.0, "starts at the present");
        for pair in times.windows(2) {
            assert!(pair[1] >= pair[0], "times must increase into the past");
        }
    }

    #[test]
    fn ltt_series_empty_events() {
        let (times, lineages) = ltt_series(&[]).unwrap();
        assert_eq!(times, vec![0.0]);
        assert_eq!(lineages, vec![0]);
    }
}
