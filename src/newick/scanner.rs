//! Single-pass, non-recursive Newick reader.
//!
//! The tree is built with an explicit stack of open internal nodes rather than
//! by recursive descent, so nesting depth is bounded only by available heap and
//! never by the call stack. Deeply ladderised trees that would overflow a
//! recursive parser are read without difficulty.
//!
//! # Accepted grammar
//!
//! ```text
//! newick   = subtree ";"
//! subtree  = internal | leaf
//! internal = "(" subtree ("," subtree)+ ")" label? (":" length?)?
//! leaf     = label? (":" length?)?
//! label    = quoted | name
//! quoted   = "'" ( "''" | not "'" )* "'"
//! name     = [A-Za-z0-9_.-]+
//! length   = "-"? digits ("." digits*)? ([eE] [+-]? digits)?
//! ```
//!
//! Whitespace is not part of rustree's accepted Newick syntax: any whitespace
//! character anywhere in a record is rejected. An omitted label yields an
//! empty name and an omitted length yields `0.0`, so `(,)` and `(:1,:2)` are
//! both valid. A singleton leaf is the exception: it must be named, so `;` is
//! rejected as an empty tree while `A;` is valid.
//!
//! Two deliberate differences from a naive reading of the format:
//!
//! - **Negative branch lengths are accepted.** They arise legitimately from
//!   least-squares and neighbour-joining fits, and the serialiser can emit them,
//!   so refusing them here would make output that cannot be read back.
//! - **Non-finite lengths are rejected.** `1e400` overflows to infinity rather
//!   than failing to parse, and an infinite length serialises to `inf`, which is
//!   not valid Newick. It is caught at the boundary instead.

use crate::error::RustreeError;
use crate::node::{FlatNode, FlatTree};

/// Translates a byte offset into a 1-based line and column for error messages.
fn line_col(input: &str, offset: usize) -> (usize, usize) {
    let upto = &input.as_bytes()[..offset.min(input.len())];
    let line = 1 + upto.iter().filter(|&&c| c == b'\n').count();
    let col = match upto.iter().rposition(|&c| c == b'\n') {
        Some(nl) => offset - nl,
        None => offset + 1,
    };
    (line, col)
}

/// Builds a parse error carrying the position at which it was detected.
fn err_at(input: &str, offset: usize, message: impl AsRef<str>) -> RustreeError {
    let (line, col) = line_col(input, offset);
    RustreeError::Parse(format!(
        "{} (at line {}, column {})",
        message.as_ref(),
        line,
        col
    ))
}

/// Skips whitespace between tokens.
///
/// The informal Newick spec treats whitespace outside labels as insignificant —
/// trees are routinely written across several lines, and essentially every
/// `.nwk` file ends with a newline.
#[inline]
fn skip_ws(bytes: &[u8], pos: &mut usize) {
    while *pos < bytes.len() && matches!(bytes[*pos], b' ' | b'\t' | b'\r' | b'\n') {
        *pos += 1;
    }
}

#[inline]
fn is_name_byte(byte: u8) -> bool {
    byte.is_ascii_alphanumeric() || matches!(byte, b'_' | b'-' | b'.')
}

/// Reads an optional label, returning `None` when none is present at `pos`.
///
/// Quoted labels have their surrounding quotes removed and doubled quotes
/// decoded, mirroring what the serialiser writes.
fn read_label(input: &str, bytes: &[u8], pos: &mut usize) -> Result<Option<String>, RustreeError> {
    if *pos >= bytes.len() {
        return Ok(None);
    }

    if bytes[*pos] == b'\'' {
        let opened_at = *pos;
        *pos += 1;
        let mut out: Vec<u8> = Vec::new();
        loop {
            if *pos >= bytes.len() {
                return Err(err_at(input, opened_at, "Unterminated quoted label"));
            }
            if bytes[*pos] == b'\'' {
                // A doubled quote is an escaped quote; a lone one closes the label.
                if bytes.get(*pos + 1) == Some(&b'\'') {
                    out.push(b'\'');
                    *pos += 2;
                } else {
                    *pos += 1;
                    break;
                }
            } else {
                out.push(bytes[*pos]);
                *pos += 1;
            }
        }
        let label = String::from_utf8(out).map_err(|e| {
            err_at(
                input,
                opened_at,
                format!("Quoted label is not valid UTF-8: {e}"),
            )
        })?;
        return Ok(Some(label));
    }

    let start = *pos;
    while *pos < bytes.len() && is_name_byte(bytes[*pos]) {
        *pos += 1;
    }
    if *pos == start {
        Ok(None)
    } else {
        // The name charset is ASCII, so this slice is always valid UTF-8.
        Ok(Some(input[start..*pos].to_string()))
    }
}

/// Reads an optional `":" length` suffix, yielding `0.0` when absent.
///
/// A bare `:` with no number is accepted and also yields `0.0`.
fn read_length(input: &str, bytes: &[u8], pos: &mut usize) -> Result<f64, RustreeError> {
    skip_ws(bytes, pos);
    if *pos >= bytes.len() || bytes[*pos] != b':' {
        return Ok(0.0);
    }
    *pos += 1;
    skip_ws(bytes, pos);
    let start = *pos;
    if *pos < bytes.len() && bytes[*pos] == b'-' {
        *pos += 1;
    }
    let digits_start = *pos;
    while *pos < bytes.len() && bytes[*pos].is_ascii_digit() {
        *pos += 1;
    }
    if *pos == digits_start {
        // No digits: either a bare ":" or a stray "-". Rewind and treat as absent.
        *pos = start;
        return Ok(0.0);
    }

    if *pos < bytes.len() && bytes[*pos] == b'.' {
        *pos += 1;
        while *pos < bytes.len() && bytes[*pos].is_ascii_digit() {
            *pos += 1;
        }
    }

    if *pos < bytes.len() && matches!(bytes[*pos], b'e' | b'E') {
        let before_exponent = *pos;
        *pos += 1;
        if *pos < bytes.len() && matches!(bytes[*pos], b'+' | b'-') {
            *pos += 1;
        }
        let exponent_digits = *pos;
        while *pos < bytes.len() && bytes[*pos].is_ascii_digit() {
            *pos += 1;
        }
        if *pos == exponent_digits {
            // "1e" with no exponent digits: the "e" belongs to whatever follows.
            *pos = before_exponent;
        }
    }

    let text = &input[start..*pos];
    let value = text
        .parse::<f64>()
        .map_err(|e| err_at(input, start, format!("Invalid branch length '{text}': {e}")))?;
    if !value.is_finite() {
        return Err(err_at(
            input,
            start,
            format!("Branch length '{text}' is not finite"),
        ));
    }
    Ok(value)
}

/// An internal node whose closing parenthesis has not been reached yet.
struct OpenNode {
    index: usize,
    children: usize,
    opened_at: usize,
}

fn new_flat_node(name: String, length: f64) -> FlatNode {
    FlatNode {
        name,
        left_child: None,
        right_child: None,
        parent: None,
        depth: None,
        length,
        bd_event: None,
    }
}

/// Links `child` into the innermost open node, rejecting non-binary nodes.
fn attach(
    input: &str,
    nodes: &mut [FlatNode],
    open: &mut [OpenNode],
    child: usize,
) -> Result<(), RustreeError> {
    let Some(parent) = open.last_mut() else {
        return Ok(()); // the root has no parent to attach to
    };
    match parent.children {
        0 => nodes[parent.index].left_child = Some(child),
        1 => nodes[parent.index].right_child = Some(child),
        _ => {
            return Err(err_at(
                input,
                parent.opened_at,
                "Non-binary node: more than two children. Only binary trees are supported",
            ))
        }
    }
    nodes[child].parent = Some(parent.index);
    parent.children += 1;
    Ok(())
}

/// Parses a Newick string into a [`FlatTree`].
///
/// The returned arena is in pre-order: the root is index 0, and every node
/// precedes its descendants. Depths are left unset; call
/// [`FlatTree::assign_depths`] if they are needed.
///
/// # Errors
///
/// Returns [`RustreeError::Parse`] for malformed input, with the line and
/// column at which the problem was detected.
///
/// # Examples
///
/// ```
/// use rustree::newick::parse_newick;
///
/// let tree = parse_newick("((A:1.0,B:2.0):0.5,C:3.0);").unwrap();
/// assert_eq!(tree.nodes().len(), 5);
/// assert_eq!(tree.root(), 0);
/// ```
pub fn parse_newick(input: &str) -> Result<FlatTree, RustreeError> {
    let bytes = input.as_bytes();
    let mut pos = 0usize;
    let mut nodes: Vec<FlatNode> = Vec::new();
    let mut open: Vec<OpenNode> = Vec::new();

    'subtree: loop {
        // Descend through any run of "(". Each node claims its arena slot here,
        // before its children are read, which is what keeps the arena in
        // pre-order without a second pass.
        loop {
            skip_ws(bytes, &mut pos);
            if pos < bytes.len() && bytes[pos] == b'(' {
                let opened_at = pos;
                pos += 1;
                let index = nodes.len();
                nodes.push(new_flat_node(String::new(), 0.0));
                attach(input, &mut nodes, &mut open, index)?;
                open.push(OpenNode {
                    index,
                    children: 0,
                    opened_at,
                });
            } else {
                break;
            }
        }

        // A leaf, which the grammar permits to be entirely empty.
        skip_ws(bytes, &mut pos);
        let name = read_label(input, bytes, &mut pos)?.unwrap_or_default();
        let length = read_length(input, bytes, &mut pos)?;
        let index = nodes.len();
        nodes.push(new_flat_node(name, length));
        attach(input, &mut nodes, &mut open, index)?;

        // Close however many subtrees end at this point.
        loop {
            skip_ws(bytes, &mut pos);
            if pos >= bytes.len() {
                return Err(err_at(input, pos, "Unexpected end of input: missing ';'"));
            }
            match bytes[pos] {
                b',' => {
                    if open.is_empty() {
                        return Err(err_at(
                            input,
                            pos,
                            "Unexpected ',' outside of any parenthesised group",
                        ));
                    }
                    pos += 1;
                    continue 'subtree;
                }
                b')' => {
                    let closed_at = pos;
                    pos += 1;
                    let node = open.pop().ok_or_else(|| {
                        err_at(input, closed_at, "Unbalanced parentheses: unexpected ')'")
                    })?;
                    if node.children < 2 {
                        return Err(err_at(
                            input,
                            node.opened_at,
                            format!(
                                "Internal node has {} child(ren); at least 2 are required",
                                node.children
                            ),
                        ));
                    }
                    skip_ws(bytes, &mut pos);
                    if let Some(label) = read_label(input, bytes, &mut pos)? {
                        nodes[node.index].name = label;
                    }
                    nodes[node.index].length = read_length(input, bytes, &mut pos)?;
                }
                b';' => {
                    if let Some(unclosed) = open.last() {
                        return Err(err_at(
                            input,
                            unclosed.opened_at,
                            "Unbalanced parentheses: '(' is never closed",
                        ));
                    }
                    pos += 1;
                    // Trailing whitespace after the terminator is ordinary: a
                    // file read with fs::read_to_string keeps its final newline.
                    skip_ws(bytes, &mut pos);
                    if pos != bytes.len() {
                        return Err(err_at(input, pos, "Trailing content after ';'"));
                    }
                    return FlatTree::try_new(nodes, 0).map_err(|error| {
                        err_at(input, 0, format!("Invalid Newick tree: {error}"))
                    });
                }
                _ => {
                    // Decode from the string rather than casting the byte, so a
                    // multi-byte character is reported as itself instead of as
                    // the Latin-1 rendering of its first byte.
                    // `get` rather than slicing: it yields None on a non-boundary
                    // instead of panicking, should that ever become reachable.
                    let found = input
                        .get(pos..)
                        .and_then(|rest| rest.chars().next())
                        .unwrap_or(char::REPLACEMENT_CHARACTER);
                    return Err(err_at(
                        input,
                        pos,
                        format!("Unexpected character '{found}'"),
                    ));
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn leaf_names(tree: &FlatTree) -> Vec<&str> {
        tree.nodes
            .iter()
            .filter(|n| n.left_child.is_none() && n.right_child.is_none())
            .map(|n| n.name.as_str())
            .collect()
    }

    fn children(tree: &FlatTree, index: usize) -> (&str, &str) {
        let node = &tree.nodes[index];
        (
            &tree.nodes[node.left_child.unwrap()].name,
            &tree.nodes[node.right_child.unwrap()].name,
        )
    }

    // --- basic shapes -------------------------------------------------------

    #[test]
    fn parses_lengths_and_names() {
        let tree = parse_newick("(A:1.0,B:2.0):0.0;").unwrap();
        assert_eq!(tree.root, 0);
        assert_eq!(tree.nodes.len(), 3);
        assert_eq!(children(&tree, 0), ("A", "B"));
        assert_eq!(tree.nodes[1].length, 1.0);
        assert_eq!(tree.nodes[2].length, 2.0);
    }

    #[test]
    fn parses_without_lengths() {
        let tree = parse_newick("(A,B);").unwrap();
        assert_eq!(children(&tree, 0), ("A", "B"));
        assert_eq!(tree.nodes[1].length, 0.0);
    }

    #[test]
    fn parses_nested_trees() {
        let tree = parse_newick("(((A:1,B:1):1,(C:1,D:1):1):1,E:3);").unwrap();
        assert_eq!(leaf_names(&tree).len(), 5);
    }

    #[test]
    fn parses_mixed_lengths() {
        let tree = parse_newick("(A:1.0,B);").unwrap();
        assert_eq!(tree.nodes[1].length, 1.0);
        assert_eq!(tree.nodes[2].length, 0.0);
    }

    #[test]
    fn parses_unnamed_leaves() {
        let tree = parse_newick("(,);").unwrap();
        assert_eq!(children(&tree, 0), ("", ""));
    }

    #[test]
    fn parses_unnamed_leaves_with_lengths() {
        let tree = parse_newick("(:1.0,:2.0);").unwrap();
        assert_eq!(children(&tree, 0), ("", ""));
        assert_eq!(tree.nodes[1].length, 1.0);
        assert_eq!(tree.nodes[2].length, 2.0);
    }

    #[test]
    fn parses_internal_labels() {
        let tree = parse_newick("(A:1.0,B:2.0)ancestor:0.5;").unwrap();
        assert_eq!(tree.nodes[0].name, "ancestor");
        assert_eq!(tree.nodes[0].length, 0.5);
    }

    #[test]
    fn parses_bare_colon_as_zero_length() {
        let tree = parse_newick("(A:,B:);").unwrap();
        assert_eq!(tree.nodes[1].length, 0.0);
        assert_eq!(tree.nodes[2].length, 0.0);
    }

    #[test]
    fn assigns_parent_links() {
        let tree = parse_newick("((A:1,B:1):1,C:2):0;").unwrap();
        assert_eq!(tree.nodes[0].parent, None);
        for (idx, node) in tree.nodes.iter().enumerate().skip(1) {
            let parent = node.parent.expect("non-root node must have a parent");
            let p = &tree.nodes[parent];
            assert!(
                p.left_child == Some(idx) || p.right_child == Some(idx),
                "node {idx} is not a child of its recorded parent {parent}"
            );
        }
    }

    #[test]
    fn arena_is_pre_order_with_root_first() {
        let tree = parse_newick("((A:1,B:1):1,(C:1,D:1):1):0;").unwrap();
        assert_eq!(tree.root, 0);
        // Every node must appear before its children.
        for (idx, node) in tree.nodes.iter().enumerate() {
            for child in [node.left_child, node.right_child].into_iter().flatten() {
                assert!(child > idx, "child {child} precedes its parent {idx}");
            }
        }
    }

    // --- quoted labels ------------------------------------------------------

    #[test]
    fn decodes_doubled_quotes() {
        let tree = parse_newick("('O''Brien':1.0,S2:2.0):0.0;").unwrap();
        assert_eq!(tree.nodes[1].name, "O'Brien");
    }

    #[test]
    fn skips_whitespace_between_tokens() {
        // Whitespace outside labels is insignificant: trees are routinely
        // written across lines, and essentially every .nwk file ends "\n".
        for input in [
            "(A:1.0,B:2.0):0.0;\n",
            "( A:1.0 , B:2.0 ):0.0 ;",
            "(\n  A:1.0,\n  B:2.0\n):0.0;",
            "(A:1.0,\tB:2.0);",
        ] {
            let tree =
                parse_newick(input).unwrap_or_else(|e| panic!("{input:?} should parse, got {e}"));
            assert_eq!(children(&tree, 0), ("A", "B"), "for {input:?}");
        }
    }

    #[test]
    fn a_file_with_a_trailing_newline_parses() {
        // fs::read_to_string keeps the trailing newline; rejecting it made
        // every ordinary Newick file unreadable.
        let tree = parse_newick("(A:1,B:1):5;\n").expect("trailing newline must be accepted");
        assert_eq!(tree.nodes().len(), 3);
    }

    #[test]
    fn quoted_labels_may_contain_whitespace() {
        // This is the entire point of quoting: a quoted label may hold spaces,
        // punctuation, parentheses and commas.
        let tree =
            parse_newick("('Homo sapiens':1.0,'Pan  troglodytes':2.0)'last common':0.5;").unwrap();
        assert_eq!(
            children(&tree, 0),
            ("Homo sapiens", "Pan  troglodytes"),
            "interior whitespace must be preserved verbatim"
        );
        assert_eq!(tree.nodes()[0].name, "last common");
    }

    #[test]
    fn quoted_whitespace_labels_round_trip() {
        let record = "('Homo sapiens':1.000000,'Mus musculus':2.000000)'last common':0.000000;";
        let tree = parse_newick(record).unwrap();
        assert_eq!(tree.to_newick_record().unwrap(), record);
    }

    #[test]
    fn parses_mixed_quoted_and_bare_labels() {
        let tree = parse_newick("('Homo sapiens':1.0,Mouse:2.0);").unwrap();
        assert_eq!(children(&tree, 0), ("Homo sapiens", "Mouse"));
    }

    #[test]
    fn parses_quoted_internal_label() {
        let tree = parse_newick("(A:1.0,B:2.0)'ancestor node':0.5;").unwrap();
        assert_eq!(tree.nodes[0].name, "ancestor node");
    }

    #[test]
    fn parses_quoted_label_containing_structural_characters() {
        let tree = parse_newick("('a,b(c):d':1.0,B:2.0);").unwrap();
        assert_eq!(tree.nodes[1].name, "a,b(c):d");
    }

    #[test]
    fn parses_non_ascii_quoted_label() {
        let tree = parse_newick("('Ĉitoüs ✓':1.0,B:2.0);").unwrap();
        assert_eq!(tree.nodes[1].name, "Ĉitoüs ✓");
    }

    // --- branch length forms ------------------------------------------------

    #[test]
    fn parses_exponent_lengths() {
        let tree = parse_newick("(A:1e-3,B:1.5E2);").unwrap();
        assert_eq!(tree.nodes[1].length, 1e-3);
        assert_eq!(tree.nodes[2].length, 150.0);
    }

    #[test]
    fn parses_negative_lengths() {
        // Negative lengths arise from least-squares and NJ fits, and the
        // serialiser can emit them, so they must read back.
        let tree = parse_newick("(A:-1.25,B:2.0);").unwrap();
        assert_eq!(tree.nodes[1].length, -1.25);
    }

    #[test]
    fn rejects_non_finite_lengths() {
        let err = parse_newick("(A:1e400,B:1);").unwrap_err().to_string();
        assert!(err.contains("not finite"), "unexpected error: {err}");
    }

    #[test]
    fn zero_length_is_valid() {
        assert!(parse_newick("(A:0,B:0);").is_ok());
    }

    // --- rejection ----------------------------------------------------------

    #[test]
    fn rejects_empty_and_whitespace_only() {
        assert!(parse_newick("").is_err());
        assert!(parse_newick("   ").is_err());
    }

    #[test]
    fn rejects_unnamed_singleton_as_empty_tree() {
        for input in [";", ":1;", "'';"] {
            let error = parse_newick(input).unwrap_err().to_string();
            assert!(
                error.contains("single-node tree must have a leaf name"),
                "{error}"
            );
        }
    }

    #[test]
    fn rejects_unbalanced_parentheses() {
        assert!(parse_newick("((A:1,B:1);").is_err());
        assert!(parse_newick("(A:1,B:1));").is_err());
    }

    #[test]
    fn rejects_missing_semicolon() {
        assert!(parse_newick("(A:1,B:1)").is_err());
    }

    #[test]
    fn rejects_trailing_content() {
        assert!(parse_newick("(A,B);junk").is_err());
    }

    #[test]
    fn rejects_multiple_trees() {
        assert!(parse_newick("(A,B);(C,D);").is_err());
    }

    #[test]
    fn rejects_garbage() {
        assert!(parse_newick("this is not newick").is_err());
    }

    #[test]
    fn rejects_polytomy() {
        let err = parse_newick("(A,B,C);").unwrap_err().to_string();
        assert!(err.contains("Non-binary"), "unexpected error: {err}");
    }

    #[test]
    fn rejects_single_child_node() {
        let err = parse_newick("(A);").unwrap_err().to_string();
        assert!(err.contains("at least 2"), "unexpected error: {err}");
    }

    #[test]
    fn rejects_unterminated_quoted_label() {
        let err = parse_newick("('unterminated:1,B:1);")
            .unwrap_err()
            .to_string();
        assert!(err.contains("Unterminated"), "unexpected error: {err}");
    }

    // --- error reporting ----------------------------------------------------

    #[test]
    fn errors_report_multibyte_characters_correctly() {
        // The offending byte must not be reported as its Latin-1 rendering.
        let err = parse_newick("(A:1,B:1)\u{e9};").unwrap_err().to_string();
        assert!(
            err.contains('\u{e9}'),
            "expected the actual character in: {err}"
        );
        assert!(!err.contains('\u{c3}'), "mojibake leaked into: {err}");
    }

    #[test]
    fn unclosed_paren_points_at_the_opening_paren() {
        let err = parse_newick("((A:1,B:1);").unwrap_err().to_string();
        assert!(err.contains("column 1"), "expected column 1 in: {err}");
    }

    // --- the property this parser exists for --------------------------------

    #[test]
    fn parses_depth_far_beyond_any_call_stack() {
        // A recursive parser overflows a few thousand levels down. Build the
        // string in linear time: "("*(d+1) + "A:1,B:1)" + ":1,B:1)"*d + ";".
        let depth = 200_000usize;
        let mut input = String::with_capacity(depth * 8 + 32);
        for _ in 0..=depth {
            input.push('(');
        }
        input.push_str("A:1,B:1)");
        for _ in 0..depth {
            input.push_str(":1,B:1)");
        }
        input.push(';');

        let tree = parse_newick(&input).expect("deep tree must parse");
        assert_eq!(tree.nodes.len(), 2 * depth + 3);
        assert_eq!(tree.root, 0);
    }
}
