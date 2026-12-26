//! Reading Newick-formatted strings into trees, and writing trees back out as
//! Newick. The grammar itself lives in `newick.pest`.
use crate::error::RustreeError;
use crate::node::view::TreeView;
use crate::node::{FlatTree, Node};
use std::io::Write;

const THREE_DIGIT_TABLE: [[u8; 3]; 1000] = build_three_digit_table();

const fn build_three_digit_table() -> [[u8; 3]; 1000] {
    let mut table = [[b'0'; 3]; 1000];
    let mut i = 0usize;
    while i < 1000 {
        table[i][0] = b'0' + ((i / 100) % 10) as u8;
        table[i][1] = b'0' + ((i / 10) % 10) as u8;
        table[i][2] = b'0' + (i % 10) as u8;
        i += 1;
    }
    table
}

#[derive(Parser)]
#[grammar = "newick/newick.pest"]
pub struct NewickParser; // The parser struct, needs to be public to be used outside
                         // The following two functions are used to convert a Newick string into an arborescent Tree structure.

/// Parse a Newick formatted string into a vector of Node trees.
///
/// # Arguments
/// * `newick_str` - A string slice containing the Newick formatted tree
///
/// # Returns
/// A Result containing a vector of Node trees on success, or an error message on failure.
pub fn parse_newick(newick_str: &str) -> Result<Vec<Node>, RustreeError> {
    use pest::Parser;
    let mut pairs = NewickParser::parse(Rule::newick, newick_str)
        .map_err(|e| RustreeError::Parse(e.to_string()))?;

    newick_to_tree(
        pairs
            .next()
            .ok_or_else(|| RustreeError::Parse("No tree found in input".to_string()))?,
    )
}

fn newick_to_tree(pair: pest::iterators::Pair<Rule>) -> Result<Vec<Node>, RustreeError> {
    let mut vec_trees: Vec<Node> = Vec::new();
    for inner in pair.into_inner() {
        let tree = handle_pair(inner)?;
        if let Some(node) = tree {
            vec_trees.push(node);
        }
    }
    Ok(vec_trees)
}

pub fn handle_pair(pair: pest::iterators::Pair<Rule>) -> Result<Option<Node>, RustreeError> {
    match pair.as_rule() {
        Rule::newick => {
            for inner in pair.into_inner() {
                if inner.as_rule() == Rule::subtree {
                    return handle_pair(inner);
                }
            }
            Ok(None)
        }
        Rule::subtree => {
            let inner = pair.into_inner().next().ok_or_else(|| {
                RustreeError::Parse(
                    "Malformed Newick: subtree rule has no inner elements".to_string(),
                )
            })?;
            handle_pair(inner)
        }
        Rule::leaf | Rule::internal => {
            let mut name = String::new();
            let mut length = 0.0;
            let mut left_child = None;
            let mut right_child = None;
            let mut count = 0;

            for inner in pair.into_inner() {
                match inner.as_rule() {
                    Rule::subtree => {
                        let subtree = handle_pair(inner)?.ok_or_else(|| {
                            RustreeError::Parse(
                                "Malformed Newick: subtree produced no node".to_string(),
                            )
                        })?;
                        // Move each subtree directly into its parent. Cloning
                        // here copies every descendant once per ancestor.
                        count += 1;
                        match count {
                            1 => left_child = Some(Box::new(subtree)),
                            2 => right_child = Some(Box::new(subtree)),
                            _ => {} // Count all children for the error below.
                        }
                    }
                    Rule::LABEL | Rule::NAME => name = extract_label(inner),
                    Rule::LENGTH => {
                        let val = inner.as_str();
                        length = val.parse::<f64>().map_err(|e| {
                            RustreeError::Parse(format!(
                                "Failed to parse branch length '{}': {}",
                                val, e
                            ))
                        })?;
                    }
                    _ => {}
                }
            }

            if count > 2 {
                let node_label = if name.is_empty() { "<unnamed>" } else { &name };
                return Err(RustreeError::Parse(format!(
                    "Non-binary node detected: node '{}' has {} children. Only binary trees are supported.",
                    node_label, count
                )));
            }

            Ok(Some(Node {
                name,
                left_child,
                right_child,
                depth: None,
                length,
            }))
        }
        Rule::NAME | Rule::LABEL | Rule::QUOTED_NAME | Rule::LENGTH | Rule::WHITESPACE => Ok(None),
    }
}

/// Extract the label text from a LABEL, QUOTED_NAME, or NAME pair.
/// For quoted names, strips the surrounding single quotes.
fn extract_label(pair: pest::iterators::Pair<Rule>) -> String {
    match pair.as_rule() {
        Rule::LABEL => {
            // LABEL wraps either QUOTED_NAME or NAME
            if let Some(inner) = pair.into_inner().next() {
                extract_label(inner)
            } else {
                String::new()
            }
        }
        Rule::QUOTED_NAME => {
            let s = pair.as_str();
            // Strip surrounding single quotes
            s[1..s.len() - 1].to_string()
        }
        Rule::NAME => pair.as_str().to_string(),
        _ => pair.as_str().to_string(),
    }
}
impl Node {
    pub fn to_newick(&self) -> Result<String, RustreeError> {
        let mut out = Vec::new();
        node_to_newick_recursive(self, 0, &mut out)?;
        String::from_utf8(out).map_err(|e| RustreeError::Tree(e.to_string()))
    }
}

impl FlatTree {
    /// Convert a `FlatTree` to Newick without first cloning it into recursive nodes.
    ///
    /// The output is intentionally byte-compatible with `Node::to_newick()`: branch
    /// lengths are rendered with six digits after the decimal point, and the
    /// terminating semicolon is left to callers that need a complete Newick record.
    pub fn to_newick(&self) -> Result<String, RustreeError> {
        let out = newick_bytes(self)?;
        String::from_utf8(out).map_err(|e| {
            RustreeError::Tree(format!("Newick output contained invalid UTF-8: {}", e))
        })
    }

    /// Write Newick to a byte sink.
    ///
    /// This writes the same Newick fragment as [`FlatTree::to_newick`], without a
    /// trailing semicolon. Callers that save complete `.nwk` files should append
    /// `;` after this method succeeds.
    pub fn write_newick<W: Write>(&self, writer: &mut W) -> Result<(), RustreeError> {
        let out = newick_bytes(self)?;
        writer.write_all(&out)?;
        Ok(())
    }
}

pub(crate) fn newick_bytes(tree: &impl TreeView) -> Result<Vec<u8>, RustreeError> {
    let mut out = Vec::with_capacity(tree.len().saturating_mul(20));
    write_flat_newick_vec_recursive(tree, tree.root(), 0, &mut out)?;
    Ok(out)
}

fn node_to_newick_recursive(
    node: &Node,
    index: usize,
    out: &mut Vec<u8>,
) -> Result<(), RustreeError> {
    match (&node.left_child, &node.right_child) {
        (Some(left), Some(right)) => {
            out.push(b'(');
            node_to_newick_recursive(left, index + 1, out)?;
            out.push(b',');
            node_to_newick_recursive(right, index + 2, out)?;
            out.push(b')');
        }
        (None, None) => {}
        _ => {
            return Err(RustreeError::Tree(format!(
                "Single-child node detected: node '{}' (index {}) has only one child. \
             Only binary trees (with 0 or 2 children per node) are supported.",
                node.name, index
            )))
        }
    }
    out.extend_from_slice(node.name.as_bytes());
    // Recursive nodes historically use the standard formatter's signed zero.
    if node.length.to_bits() == (-0.0_f64).to_bits() {
        out.extend_from_slice(b":-0.000000");
        return Ok(());
    }
    push_length_fixed6(out, node.length)
}

fn write_flat_newick_vec_recursive(
    tree: &impl TreeView,
    index: usize,
    display_index: usize,
    out: &mut Vec<u8>,
) -> Result<(), RustreeError> {
    if index >= tree.len() {
        return Err(RustreeError::Index(format!(
            "Node index {} is out of bounds for Newick serialization",
            index
        )));
    }

    match tree.children(index) {
        (Some(left_child), Some(right_child)) => {
            out.push(b'(');
            write_flat_newick_vec_recursive(tree, left_child, display_index + 1, out)?;
            out.push(b',');
            write_flat_newick_vec_recursive(tree, right_child, display_index + 2, out)?;
            out.push(b')');
        }
        (None, None) => {}
        _ => {
            return Err(RustreeError::Tree(format!(
                "Single-child node detected: node '{}' (index {}) has only one child. \
             Only binary trees (with 0 or 2 children per node) are supported.",
                tree.label(index).into_string(),
                display_index
            )))
        }
    }
    tree.label(index).append_bytes(out);
    push_length_fixed6(out, tree.length(index))
}

/// Append a colon and a length with exactly six fractional digits.
/// Use one fixed-size write for the common single-digit integer part.
#[inline]
fn push_length_fixed6(out: &mut Vec<u8>, length: f64) -> Result<(), RustreeError> {
    let scaled = length * 1_000_000.0;
    if (0.0..10_000_000.0).contains(&scaled) {
        let base = scaled as u32;
        let fraction = scaled - base as f64;
        let rounded = base + u32::from(fraction > 0.5);
        // Delegate ties and near ties to the standard formatter. Half an
        // ulp of the scaled value is below 1e-9 throughout this interval.
        if (fraction - 0.5).abs() > 1e-9 && rounded < 10_000_000 {
            let digit = (rounded / 1_000_000) as u8;
            let [a, b, c] = THREE_DIGIT_TABLE[(rounded / 1000 % 1000) as usize];
            let [d, e, f] = THREE_DIGIT_TABLE[(rounded % 1000) as usize];
            out.extend_from_slice(&[b':', b'0' + digit, b'.', a, b, c, d, e, f]);
            return Ok(());
        }
    } else if (10_000_000.0..9_007_199_254_740_992.0).contains(&scaled) {
        let base = scaled as u64;
        let fraction = scaled - base as f64;
        if (fraction - 0.5).abs() > 1e-9 {
            let rounded = base + u64::from(fraction > 0.5);
            out.push(b':');
            out.extend_from_slice(itoa::Buffer::new().format(rounded / 1_000_000).as_bytes());
            let [a, b, c] = THREE_DIGIT_TABLE[(rounded / 1000 % 1000) as usize];
            let [d, e, f] = THREE_DIGIT_TABLE[(rounded % 1000) as usize];
            out.extend_from_slice(&[b'.', a, b, c, d, e, f]);
            return Ok(());
        }
    }
    write!(out, ":{length:.6}")?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bd::simulate_bd_tree_bwd;
    use crate::node::FlatNode;
    use rand::rngs::StdRng;
    use rand::SeedableRng;

    fn legacy_flat_to_newick(tree: &FlatTree) -> Result<String, RustreeError> {
        tree.to_node().to_newick()
    }

    fn assert_flat_newick_matches_legacy(tree: &FlatTree) {
        let optimized = tree.to_newick().unwrap();
        let legacy = legacy_flat_to_newick(tree).unwrap();
        assert_eq!(optimized, legacy);

        let mut written = Vec::new();
        tree.write_newick(&mut written).unwrap();
        assert_eq!(written, optimized.as_bytes());
    }

    #[test]
    fn fixed_six_matches_standard_rounding_across_digit_boundaries() {
        let check = |x: f64| {
            let mut out = Vec::new();
            push_length_fixed6(&mut out, x).unwrap();
            assert_eq!(out, format!(":{x:.6}").as_bytes(), "length {x:?}");
        };
        for whole in [0., 1., 9., 10., 99., 1000., 123_456_789.] {
            for digits in [0., 1., 9., 999., 19_997., 123_456., 999_998., 999_999.] {
                let half: f64 = whole + (digits + 0.5) / 1e6;
                for x in [half.next_down(), half, half.next_up()] {
                    check(x);
                }
            }
        }
        for i in 0..10_000 {
            check(i as f64 / 997.0);
        }
        for length in [
            -1.25,
            0.,
            f64::MIN_POSITIVE,
            f64::MAX,
            f64::INFINITY,
            f64::NAN,
        ] {
            check(length);
        }
    }

    // --- Original tests ---

    #[test]
    fn test_parse_with_colons() {
        let result = parse_newick("(A:1.0,B:2.0):0.0;");
        assert!(result.is_ok());
        let nodes = result.unwrap();
        assert_eq!(nodes.len(), 1);
        assert_eq!(nodes[0].left_child.as_ref().unwrap().name, "A");
    }

    #[test]
    fn test_parse_without_colons() {
        let result = parse_newick("(A,B);");
        assert!(result.is_ok());
        let nodes = result.unwrap();
        assert_eq!(nodes.len(), 1);
        assert_eq!(nodes[0].left_child.as_ref().unwrap().name, "A");
        assert_eq!(nodes[0].right_child.as_ref().unwrap().name, "B");
    }

    #[test]
    fn test_parse_nested_without_colons() {
        let result = parse_newick("((A,B),C);");
        assert!(result.is_ok());
        let nodes = result.unwrap();
        assert_eq!(nodes.len(), 1);
    }

    #[test]
    fn test_parse_with_whitespace() {
        let result = parse_newick("( A:1.0 , B:2.0 ):0.0 ;");
        assert!(result.is_ok());
        let nodes = result.unwrap();
        assert_eq!(nodes.len(), 1);
        assert_eq!(nodes[0].left_child.as_ref().unwrap().name, "A");
    }

    #[test]
    fn test_parse_mixed_colons() {
        let result = parse_newick("(A:1.0,B);");
        assert!(result.is_ok());
        let nodes = result.unwrap();
        let left = nodes[0].left_child.as_ref().unwrap();
        let right = nodes[0].right_child.as_ref().unwrap();
        assert_eq!(left.name, "A");
        assert_eq!(left.length, 1.0);
        assert_eq!(right.name, "B");
        assert_eq!(right.length, 0.0);
    }

    #[test]
    fn test_parse_newlines_in_newick() {
        let result = parse_newick("(\n  A:1.0,\n  B:2.0\n):0.0;");
        assert!(result.is_ok());
    }

    #[test]
    fn test_parse_unnamed_leaves() {
        let result = parse_newick("(,);");
        assert!(result.is_ok());
        let nodes = result.unwrap();
        assert_eq!(nodes.len(), 1);
        assert!(nodes[0].left_child.is_some());
        assert!(nodes[0].right_child.is_some());
        assert_eq!(nodes[0].left_child.as_ref().unwrap().name, "");
        assert_eq!(nodes[0].right_child.as_ref().unwrap().name, "");
    }

    #[test]
    fn test_parse_unnamed_with_lengths() {
        let result = parse_newick("(:1.0,:2.0);");
        assert!(result.is_ok());
        let nodes = result.unwrap();
        let left = nodes[0].left_child.as_ref().unwrap();
        let right = nodes[0].right_child.as_ref().unwrap();
        assert_eq!(left.name, "");
        assert_eq!(left.length, 1.0);
        assert_eq!(right.name, "");
        assert_eq!(right.length, 2.0);
    }

    #[test]
    fn test_parse_quoted_labels() {
        let result = parse_newick("('Species 1':1.0,'Species 2':2.0):0.0;");
        assert!(
            result.is_ok(),
            "Failed to parse quoted labels: {:?}",
            result.err()
        );
        let nodes = result.unwrap();
        assert_eq!(nodes.len(), 1);
        assert_eq!(nodes[0].left_child.as_ref().unwrap().name, "Species 1");
        assert_eq!(nodes[0].right_child.as_ref().unwrap().name, "Species 2");
    }

    #[test]
    fn test_parse_mixed_quoted_unquoted() {
        let result = parse_newick("('Homo sapiens':1.0,Mouse:2.0);");
        assert!(result.is_ok());
        let nodes = result.unwrap();
        assert_eq!(nodes[0].left_child.as_ref().unwrap().name, "Homo sapiens");
        assert_eq!(nodes[0].right_child.as_ref().unwrap().name, "Mouse");
    }

    #[test]
    fn test_parse_quoted_internal_label() {
        let result = parse_newick("(A:1.0,B:2.0)'ancestor':0.5;");
        assert!(result.is_ok());
        let nodes = result.unwrap();
        assert_eq!(nodes[0].name, "ancestor");
    }

    #[test]
    fn test_roundtrip_preserves_topology() {
        let newick = "(A:1.000000,B:2.000000):0.000000;";
        let nodes = parse_newick(newick).unwrap();
        let output = nodes[0].to_newick().unwrap();
        assert_eq!(format!("{};", output), newick);
    }

    // --- Additional edge-case tests ---

    #[test]
    fn parse_newick_preserves_names() {
        let nodes = parse_newick("(Alpha:1.0,Beta:2.0);").unwrap();
        let root = &nodes[0];
        let left_name = root.left_child.as_ref().unwrap().name.as_str();
        let right_name = root.right_child.as_ref().unwrap().name.as_str();
        let names = [left_name, right_name];
        assert!(names.contains(&"Alpha"), "Should contain 'Alpha'");
        assert!(names.contains(&"Beta"), "Should contain 'Beta'");
    }

    #[test]
    fn parse_newick_preserves_branch_lengths() {
        let nodes = parse_newick("(A:1.5,B:2.5);").unwrap();
        let root = &nodes[0];
        let left_len = root.left_child.as_ref().unwrap().length;
        let right_len = root.right_child.as_ref().unwrap().length;
        let lengths = [left_len, right_len];
        assert!(lengths.contains(&1.5));
        assert!(lengths.contains(&2.5));
    }

    #[test]
    fn parse_newick_empty_string_fails() {
        let result = parse_newick("");
        assert!(result.is_err(), "Empty string should fail");
    }

    #[test]
    fn parse_newick_whitespace_only_fails() {
        let result = parse_newick("   ");
        assert!(result.is_err(), "Whitespace-only should fail");
    }

    #[test]
    fn parse_newick_unbalanced_parens_fails() {
        let result = parse_newick("((A:1,B:1);");
        assert!(result.is_err(), "Unbalanced parentheses should fail");
    }

    #[test]
    fn parse_newick_missing_semicolon_fails() {
        let result = parse_newick("(A:1,B:1)");
        assert!(result.is_err(), "Missing semicolon should fail");
    }

    #[test]
    fn parse_newick_garbage_input_fails() {
        let result = parse_newick("this is not newick");
        assert!(result.is_err(), "Garbage input should fail");
    }

    #[test]
    fn parse_newick_nested_tree() {
        let nodes = parse_newick("(((A:1,B:1):1,(C:1,D:1):1):1,E:3);").unwrap();
        assert_eq!(nodes.len(), 1);
        let tree = nodes[0].to_flat_tree();
        let leaf_count = tree
            .nodes
            .iter()
            .filter(|n| n.left_child.is_none() && n.right_child.is_none())
            .count();
        assert_eq!(leaf_count, 5);
    }

    #[test]
    fn parse_newick_zero_branch_length() {
        let nodes = parse_newick("(A:0,B:0);");
        assert!(nodes.is_ok(), "Zero branch lengths should be valid");
    }

    #[test]
    fn flat_to_newick_matches_legacy_recursive_output_for_parsed_trees() {
        let cases = [
            "(A:1.0,B:2.0):0.0;",
            "((A:1,B:1):1,(C:1,D:1):1):0;",
            "(((A:1,B:1):1,(C:1,D:1):1):1,E:3);",
            "('Species 1':1.0,'Species 2':2.0):0.0;",
            "(A:0.0000005,B:0.0000015):1.2345685;",
            "(A:123456789.1234565,B:987654321.1234564):0;",
        ];

        for case in cases {
            let mut nodes = parse_newick(case).unwrap();
            let tree = nodes.pop().unwrap().to_flat_tree();
            assert_flat_newick_matches_legacy(&tree);
        }
    }

    #[test]
    fn flat_to_newick_matches_legacy_recursive_output_for_simulated_trees() {
        for seed in 0..5 {
            let mut rng = StdRng::seed_from_u64(seed);
            let (tree, _) = simulate_bd_tree_bwd(1000, 1.0, 0.0, &mut rng).unwrap();
            assert_flat_newick_matches_legacy(&tree);
        }

        for seed in 5..8 {
            let mut rng = StdRng::seed_from_u64(seed);
            let (tree, _) = simulate_bd_tree_bwd(200, 1.0, 0.5, &mut rng).unwrap();
            assert_flat_newick_matches_legacy(&tree);
        }
    }

    #[test]
    fn flat_to_newick_falls_back_for_unusual_lengths_without_changing_output() {
        let nodes = vec![
            FlatNode {
                name: "negative".to_string(),
                left_child: None,
                right_child: None,
                parent: Some(2),
                depth: None,
                length: -1.25,
                bd_event: None,
            },
            FlatNode {
                name: "infinite".to_string(),
                left_child: None,
                right_child: None,
                parent: Some(2),
                depth: None,
                length: f64::INFINITY,
                bd_event: None,
            },
            FlatNode {
                name: "root".to_string(),
                left_child: Some(0),
                right_child: Some(1),
                parent: None,
                depth: None,
                length: 0.0000005,
                bd_event: None,
            },
        ];
        let tree = FlatTree { nodes, root: 2 };
        assert_flat_newick_matches_legacy(&tree);
    }

    #[test]
    fn flat_to_newick_rejects_single_child_nodes() {
        let nodes = vec![
            FlatNode {
                name: "A".to_string(),
                left_child: None,
                right_child: None,
                parent: Some(1),
                depth: None,
                length: 1.0,
                bd_event: None,
            },
            FlatNode {
                name: "root".to_string(),
                left_child: Some(0),
                right_child: None,
                parent: None,
                depth: None,
                length: 0.0,
                bd_event: None,
            },
        ];
        let tree = FlatTree { nodes, root: 1 };
        let err = tree.to_newick().unwrap_err().to_string();
        assert!(err.contains("Single-child node detected"));
    }
}
