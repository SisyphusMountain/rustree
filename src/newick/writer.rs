//! Newick serialisation for [`FlatTree`].
//!
//! Like the reader, the traversal here is iterative: it walks the arena with an
//! explicit stack, so serialising a deeply ladderised tree cannot overflow the
//! call stack. The walk also budgets the number of nodes it descends into, so a
//! cyclic arena terminates with an error instead of running until memory is
//! exhausted.
//!
//! That budget guarantees termination, but it is not a reachability set: an
//! arena that shares a subtree between two parents *and* has unreachable spare
//! slots to pay for it is serialised with the shared subtree written twice
//! rather than reported. Only a genuine cycle, which no finite budget can
//! satisfy, is always caught.
//!
//! Branch lengths are written with six digits after the decimal point. The
//! output is byte-for-byte what `format!("{:.6}", length)` produces; the fast
//! path below is an optimisation of that formatter, never a redefinition of it.

use crate::error::RustreeError;
use crate::node::FlatTree;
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

/// Digits after the decimal point used by [`FlatTree::to_newick`] and friends.
pub const DEFAULT_NEWICK_PRECISION: usize = 6;

/// Largest precision accepted by the `*_with_precision` methods.
///
/// An `f64` carries at most 17 significant decimal digits, so beyond this the
/// extra places are zero padding rather than information. Capping also keeps a
/// mistyped precision from producing a gigabyte of zeros.
pub const MAX_NEWICK_PRECISION: usize = 17;

fn check_precision(precision: usize) -> Result<(), RustreeError> {
    if precision > MAX_NEWICK_PRECISION {
        return Err(RustreeError::Tree(format!(
            "Newick precision {precision} exceeds the maximum of {MAX_NEWICK_PRECISION}; \
             an f64 carries at most 17 significant decimal digits"
        )));
    }
    Ok(())
}

impl FlatTree {
    /// Serialises the tree to a Newick fragment, **without** a trailing `;`.
    ///
    /// Branch lengths get [`DEFAULT_NEWICK_PRECISION`] digits after the decimal
    /// point; see [`FlatTree::to_newick_with_precision`] to choose.
    ///
    /// Prefer [`FlatTree::to_newick_record`] when writing a file or handing the
    /// string to another tool, since a complete Newick record requires the
    /// terminator and [`crate::newick::parse_newick`] rejects input without it.
    pub fn to_newick(&self) -> Result<String, RustreeError> {
        self.to_newick_with_precision(DEFAULT_NEWICK_PRECISION)
    }

    /// Serialises the tree to a Newick fragment with `precision` digits after
    /// the decimal point.
    ///
    /// The output is byte-for-byte what `format!("{:.prec$}", length)` produces
    /// for every branch length, which means ties round to **even**, not away
    /// from zero: at precision 0 a length of `2.5` is written `2`. `precision`
    /// may be `0`, which writes lengths as integers, and may not exceed
    /// [`MAX_NEWICK_PRECISION`].
    ///
    /// Note that reducing precision can make distinct lengths collide, so a
    /// tree written at low precision may not read back as the same tree.
    ///
    /// # Examples
    ///
    /// ```
    /// use rustree::newick::parse_newick;
    ///
    /// let tree = parse_newick("(A:1.25,B:2.5);").unwrap();
    /// assert_eq!(tree.to_newick_with_precision(2).unwrap(), "(A:1.25,B:2.50):0.00");
    /// // Ties round to even: 1.25 -> 1 and 2.5 -> 2.
    /// assert_eq!(tree.to_newick_with_precision(0).unwrap(), "(A:1,B:2):0");
    /// ```
    pub fn to_newick_with_precision(&self, precision: usize) -> Result<String, RustreeError> {
        let out = self.to_newick_bytes(precision)?;
        String::from_utf8(out)
            .map_err(|e| RustreeError::Tree(format!("Newick output contained invalid UTF-8: {e}")))
    }

    /// Serialises the tree to a complete Newick record, terminator included.
    ///
    /// # Examples
    ///
    /// ```
    /// use rustree::newick::parse_newick;
    ///
    /// let tree = parse_newick("(A:1.0,B:2.0);").unwrap();
    /// let record = tree.to_newick_record().unwrap();
    /// assert!(record.ends_with(';'));
    /// // A record round-trips; a bare fragment does not.
    /// assert!(parse_newick(&record).is_ok());
    /// ```
    pub fn to_newick_record(&self) -> Result<String, RustreeError> {
        self.to_newick_record_with_precision(DEFAULT_NEWICK_PRECISION)
    }

    /// Serialises the tree to a complete Newick record with `precision` digits
    /// after the decimal point.
    pub fn to_newick_record_with_precision(
        &self,
        precision: usize,
    ) -> Result<String, RustreeError> {
        let mut out = self.to_newick_with_precision(precision)?;
        out.push(';');
        Ok(out)
    }

    /// Writes a Newick fragment to a byte sink, **without** a trailing `;`.
    ///
    /// See [`FlatTree::write_newick_record`] for the complete-record form.
    pub fn write_newick<W: Write>(&self, writer: &mut W) -> Result<(), RustreeError> {
        self.write_newick_with_precision(writer, DEFAULT_NEWICK_PRECISION)
    }

    /// Writes a Newick fragment to a byte sink with `precision` digits after
    /// the decimal point.
    pub fn write_newick_with_precision<W: Write>(
        &self,
        writer: &mut W,
        precision: usize,
    ) -> Result<(), RustreeError> {
        let out = self.to_newick_bytes(precision)?;
        writer.write_all(&out)?;
        Ok(())
    }

    /// Writes a complete Newick record, terminator included, to a byte sink.
    pub fn write_newick_record<W: Write>(&self, writer: &mut W) -> Result<(), RustreeError> {
        self.write_newick_record_with_precision(writer, DEFAULT_NEWICK_PRECISION)
    }

    /// Writes a complete Newick record to a byte sink with `precision` digits
    /// after the decimal point.
    pub fn write_newick_record_with_precision<W: Write>(
        &self,
        writer: &mut W,
        precision: usize,
    ) -> Result<(), RustreeError> {
        let mut out = self.to_newick_bytes(precision)?;
        out.push(b';');
        writer.write_all(&out)?;
        Ok(())
    }

    fn to_newick_bytes(&self, precision: usize) -> Result<Vec<u8>, RustreeError> {
        check_precision(precision)?;
        let mut out = Vec::with_capacity(self.estimated_newick_capacity(precision));
        write_newick_iterative(self, &mut out, precision)?;
        Ok(out)
    }

    fn estimated_newick_capacity(&self, precision: usize) -> usize {
        // Punctuation, a short label, the integer part and the decimal point,
        // plus the fractional digits the caller asked for.
        self.nodes
            .len()
            .saturating_mul(14usize.saturating_add(precision))
    }
}

/// One pending action in the iterative traversal.
enum Step {
    /// Emit the subtree rooted at this index.
    Descend(usize),
    /// Emit a child separator.
    Comma,
    /// Close the group opened for this index and write its label and length.
    Close(usize),
}

fn write_newick_iterative(
    tree: &FlatTree,
    out: &mut Vec<u8>,
    precision: usize,
) -> Result<(), RustreeError> {
    let mut stack = vec![Step::Descend(tree.root)];
    // A well-formed tree descends into each node exactly once. Exceeding the node
    // count therefore proves a child index points back at an ancestor, which would
    // otherwise spin until memory ran out.
    let mut descents = 0usize;
    let limit = tree.nodes.len();

    while let Some(step) = stack.pop() {
        match step {
            Step::Descend(index) => {
                // Bounds before the cycle guard: an out-of-range index is a
                // distinct fault and deserves its own message rather than being
                // reported as a cycle because the guard happened to trip first.
                let node = tree.nodes.get(index).ok_or_else(|| {
                    RustreeError::Index(format!(
                        "Node index {index} is out of bounds for Newick serialization"
                    ))
                })?;
                descents += 1;
                if descents > limit {
                    return Err(RustreeError::Tree(format!(
                        "Cycle detected during Newick serialization: visited more than {limit} nodes"
                    )));
                }
                match (node.left_child, node.right_child) {
                    (Some(left), Some(right)) => {
                        out.push(b'(');
                        // Popped in reverse, so this yields "left , right )".
                        stack.push(Step::Close(index));
                        stack.push(Step::Descend(right));
                        stack.push(Step::Comma);
                        stack.push(Step::Descend(left));
                    }
                    (None, None) => {
                        push_newick_label(out, &node.name);
                        out.push(b':');
                        push_length(out, node.length, precision)?;
                    }
                    _ => {
                        return Err(RustreeError::Tree(format!(
                            "Single-child node detected: node '{}' (index {}) has only one child. \
                             Only binary trees (with 0 or 2 children per node) are supported.",
                            node.name, index
                        )))
                    }
                }
            }
            Step::Comma => out.push(b','),
            Step::Close(index) => {
                let node = &tree.nodes[index];
                out.push(b')');
                push_newick_label(out, &node.name);
                out.push(b':');
                push_length(out, node.length, precision)?;
            }
        }
    }
    Ok(())
}

/// Writes a label, quoting and escaping it when the bare form would not re-parse.
fn push_newick_label(out: &mut Vec<u8>, label: &str) {
    if label.is_empty() || is_unquoted_newick_label(label) {
        out.extend_from_slice(label.as_bytes());
        return;
    }

    out.push(b'\'');
    for byte in label.bytes() {
        if byte == b'\'' {
            out.extend_from_slice(b"''");
        } else {
            out.push(byte);
        }
    }
    out.push(b'\'');
}

fn is_unquoted_newick_label(label: &str) -> bool {
    !label.is_empty()
        && label
            .bytes()
            .all(|byte| byte.is_ascii_alphanumeric() || matches!(byte, b'_' | b'-' | b'.'))
}

/// Writes `length` with `precision` digits after the decimal point.
///
/// The fixed-point fast path below is specialised to six digits: its
/// correctness argument is stated in terms of scaling by `10^6`, and it was
/// validated against `{:.6}` over ~15.7M values. Rather than restate and
/// re-validate that argument for every precision, other precisions defer to the
/// standard formatter — which is what the fast path emulates, so the output is
/// identical either way and only the default is fast.
fn push_length(out: &mut Vec<u8>, length: f64, precision: usize) -> Result<(), RustreeError> {
    // `{:.6}` renders these as "inf"/"-inf"/"NaN", which the reader rejects as
    // not-a-length. Emitting them would produce a record this crate cannot read
    // back, so the writer refuses them for the same reason the reader does.
    if !length.is_finite() {
        return Err(RustreeError::Tree(format!(
            "Branch length {length} is not finite and cannot be written as Newick"
        )));
    }
    if precision == DEFAULT_NEWICK_PRECISION && push_length_fixed6_fast(out, length) {
        return Ok(());
    }
    write!(out, "{length:.precision$}")?;
    Ok(())
}

/// Fixed-point fast path for `{:.6}`, returning `false` when it declines to act.
///
/// Correctness rests on two facts. For a scaled value below `2^52`, every
/// `N + 0.5` is exactly representable, so round-to-nearest cannot carry a value
/// across the halfway point without landing exactly on it — which the guard
/// below detects and defers to the standard formatter. At or above `2^52` the
/// ulp is at least 1, so the fractional part is identically zero and the
/// multiplication already yields the correctly rounded integer. Together these
/// cover every magnitude, so the guard is load-bearing rather than defensive:
/// widening or removing it would break byte-compatibility.
///
/// Negative values, including `-0.0`, are deferred to the standard formatter,
/// which is why `is_sign_negative` is used here rather than `< 0.0`.
fn push_length_fixed6_fast(out: &mut Vec<u8>, length: f64) -> bool {
    if !length.is_finite() || length.is_sign_negative() {
        return false;
    }

    let scaled = length * 1_000_000.0;
    if !scaled.is_finite() || scaled >= 9_007_199_254_740_992.0 {
        return false;
    }

    let base = scaled.trunc();
    let frac = scaled - base;
    if (frac - 0.5).abs() <= 1e-9 {
        return false;
    }

    let rounded = if frac > 0.5 {
        base as u64 + 1
    } else {
        base as u64
    };

    if rounded < 1_000_000 {
        out.push(b'0');
        out.push(b'.');
        push_u64_padded6(out, rounded);
        return true;
    }

    push_u64(out, rounded / 1_000_000);
    out.push(b'.');
    push_u64_padded6(out, rounded % 1_000_000);
    true
}

fn push_u64(out: &mut Vec<u8>, mut value: u64) {
    if value == 0 {
        out.push(b'0');
        return;
    }

    let mut digits = [0u8; 20];
    let mut start = digits.len();
    while value > 0 {
        start -= 1;
        digits[start] = b'0' + (value % 10) as u8;
        value /= 10;
    }

    out.extend_from_slice(&digits[start..]);
}

/// Writes exactly six digits. The caller guarantees `value < 1_000_000`.
fn push_u64_padded6(out: &mut Vec<u8>, mut value: u64) {
    debug_assert!(value < 1_000_000);
    let high = (value / 1000) as usize;
    value %= 1000;
    out.extend_from_slice(&THREE_DIGIT_TABLE[high]);
    out.extend_from_slice(&THREE_DIGIT_TABLE[value as usize]);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bd::simulate_bd_tree_bwd;
    use crate::newick::parse_newick;
    use crate::node::FlatNode;
    use rand::rngs::StdRng;
    use rand::SeedableRng;

    fn node(name: &str, left: Option<usize>, right: Option<usize>, length: f64) -> FlatNode {
        FlatNode {
            name: name.to_string(),
            left_child: left,
            right_child: right,
            parent: None,
            depth: None,
            length,
            bd_event: None,
        }
    }

    #[test]
    fn writes_simple_tree() {
        let tree = parse_newick("(A:1.0,B:2.0):0.0;").unwrap();
        assert_eq!(
            tree.to_newick().unwrap(),
            "(A:1.000000,B:2.000000):0.000000"
        );
    }

    #[test]
    fn record_appends_terminator_and_round_trips() {
        let tree = parse_newick("((A:1,B:1):1,C:2):0;").unwrap();
        let record = tree.to_newick_record().unwrap();
        assert!(record.ends_with(';'));
        let again = parse_newick(&record).unwrap();
        assert_eq!(again.to_newick_record().unwrap(), record);
    }

    #[test]
    fn fragment_alone_does_not_round_trip() {
        // This is why to_newick_record exists.
        let tree = parse_newick("(A:1,B:1);").unwrap();
        assert!(parse_newick(&tree.to_newick().unwrap()).is_err());
    }

    #[test]
    fn preserves_unquoted_labels() {
        let tree = parse_newick("(A_name-1.B:1.0,C2:2.0)Root_1:0.0;").unwrap();
        assert_eq!(
            tree.to_newick().unwrap(),
            "(A_name-1.B:1.000000,C2:2.000000)Root_1:0.000000"
        );
    }

    #[test]
    fn labels_with_whitespace_are_quoted_not_rejected() {
        // Quoting exists precisely so a label may contain spaces; the reader
        // accepts the quoted form, so the round trip is closed.
        let nodes = vec![
            node("last common", Some(1), Some(2), 0.0),
            node("Homo sapiens", None, None, 1.0),
            node("Mus musculus", None, None, 2.0),
        ];
        let tree = FlatTree::try_new(nodes, 0).unwrap();
        let record = tree.to_newick_record().unwrap();
        assert_eq!(
            record,
            "('Homo sapiens':1.000000,'Mus musculus':2.000000)'last common':0.000000;"
        );
        let reparsed = parse_newick(&record).unwrap();
        assert_eq!(reparsed.nodes()[1].name, "Homo sapiens");
    }

    #[test]
    fn quotes_and_escapes_labels_needing_it() {
        let nodes = vec![
            node("Root,node", Some(1), Some(2), 0.0),
            node("Species:1", None, None, 1.25),
            node("O'Brien:sample,(x)", None, None, 2.5),
        ];
        let tree = FlatTree::try_new(nodes, 0).unwrap();
        assert_eq!(
            tree.to_newick().unwrap(),
            "('Species:1':1.250000,'O''Brien:sample,(x)':2.500000)'Root,node':0.000000"
        );
    }

    #[test]
    fn quoted_labels_round_trip_through_the_parser() {
        let nodes = vec![
            node("Root,node", Some(1), Some(2), 0.0),
            node("Species:1", None, None, 1.25),
            node("O'Brien:sample,(x)", None, None, 2.5),
        ];
        let tree = FlatTree::try_new(nodes, 0).unwrap();
        let parsed = parse_newick(&tree.to_newick_record().unwrap()).unwrap();
        assert_eq!(parsed.nodes[0].name, "Root,node");
        assert_eq!(parsed.nodes[1].name, "Species:1");
        assert_eq!(parsed.nodes[2].name, "O'Brien:sample,(x)");
    }

    #[test]
    fn negative_lengths_round_trip() {
        let nodes = vec![
            node("root", Some(1), Some(2), 0.0),
            node("neg", None, None, -1.25),
            node("pos", None, None, 2.0),
        ];
        let tree = FlatTree::try_new(nodes, 0).unwrap();
        let parsed = parse_newick(&tree.to_newick_record().unwrap()).unwrap();
        assert_eq!(parsed.nodes[1].length, -1.25);
    }

    #[test]
    fn write_newick_matches_to_newick() {
        let tree = parse_newick("((A:1,B:1):1,(C:1,D:1):1):0;").unwrap();
        let mut buf = Vec::new();
        tree.write_newick(&mut buf).unwrap();
        assert_eq!(buf, tree.to_newick().unwrap().as_bytes());

        let mut buf = Vec::new();
        tree.write_newick_record(&mut buf).unwrap();
        assert_eq!(buf, tree.to_newick_record().unwrap().as_bytes());
    }

    // --- precision as a parameter -------------------------------------------

    #[test]
    fn default_methods_match_precision_six_exactly() {
        // The parameterised path must not perturb the default, which is what
        // every existing caller and every stored .nwk file depends on.
        let tree = parse_newick("((A:1.25,B:2.5):0.125,C:3.0);").unwrap();
        assert_eq!(
            tree.to_newick().unwrap(),
            tree.to_newick_with_precision(DEFAULT_NEWICK_PRECISION)
                .unwrap()
        );
        assert_eq!(
            tree.to_newick_record().unwrap(),
            tree.to_newick_record_with_precision(DEFAULT_NEWICK_PRECISION)
                .unwrap()
        );

        let mut a = Vec::new();
        let mut b = Vec::new();
        tree.write_newick(&mut a).unwrap();
        tree.write_newick_with_precision(&mut b, DEFAULT_NEWICK_PRECISION)
            .unwrap();
        assert_eq!(a, b);

        let mut a = Vec::new();
        let mut b = Vec::new();
        tree.write_newick_record(&mut a).unwrap();
        tree.write_newick_record_with_precision(&mut b, DEFAULT_NEWICK_PRECISION)
            .unwrap();
        assert_eq!(a, b);
    }

    #[test]
    fn every_precision_matches_the_std_formatter() {
        // The invariant that justifies the fast path generalises to the
        // parameter: whatever precision is asked for, the output is what
        // `format!("{:.prec$}")` would produce for each length.
        let lengths = [
            0.0, 1.0, -1.25, 2.5, 0.125, 1e-7, 123456.789, 0.0000005, 1.2345685,
        ];
        for precision in 0..=MAX_NEWICK_PRECISION {
            for &length in &lengths {
                let nodes = vec![
                    node("r", Some(1), Some(2), 0.0),
                    node("a", None, None, length),
                    node("b", None, None, 1.0),
                ];
                let tree = FlatTree::try_new(nodes, 0).unwrap();
                let written = tree.to_newick_with_precision(precision).unwrap();
                let expected = format!("a:{length:.precision$}");
                assert!(
                    written.contains(&expected),
                    "precision {precision}, length {length:?}: expected {expected:?} in {written:?}"
                );
            }
        }
    }

    #[test]
    fn precision_zero_writes_integers() {
        let tree = parse_newick("(A:1.4,B:2.6);").unwrap();
        assert_eq!(tree.to_newick_with_precision(0).unwrap(), "(A:1,B:3):0");
    }

    #[test]
    fn precision_above_the_maximum_is_rejected() {
        let tree = parse_newick("(A:1.0,B:2.0);").unwrap();
        assert!(tree.to_newick_with_precision(MAX_NEWICK_PRECISION).is_ok());
        let err = tree
            .to_newick_with_precision(MAX_NEWICK_PRECISION + 1)
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("exceeds the maximum"),
            "unexpected error: {err}"
        );
    }

    #[test]
    fn non_finite_lengths_are_rejected_at_every_precision() {
        for precision in [0, 2, DEFAULT_NEWICK_PRECISION, MAX_NEWICK_PRECISION] {
            let nodes = vec![
                node("r", Some(1), Some(2), 0.0),
                node("a", None, None, f64::INFINITY),
                node("b", None, None, 1.0),
            ];
            let tree = FlatTree::try_new(nodes, 0).unwrap();
            assert!(
                tree.to_newick_with_precision(precision).is_err(),
                "precision {precision} let a non-finite length through"
            );
        }
    }

    // --- the {:.6} invariant ------------------------------------------------

    fn assert_matches_std_formatter(value: f64) {
        let nodes = vec![
            node("r", Some(1), Some(2), 0.0),
            node("a", None, None, value),
            node("b", None, None, 0.0),
        ];
        let tree = FlatTree::try_new(nodes, 0).unwrap();
        let written = tree.to_newick().unwrap();
        let expected = format!("a:{value:.6}");
        assert!(
            written.contains(&expected),
            "for {value:?}: expected to contain {expected:?}, got {written:?}"
        );
    }

    #[test]
    fn length_output_matches_std_formatter_including_negative_zero() {
        for value in [
            0.0,
            -0.0,
            1.0,
            -1.25,
            0.0000005,
            1.2345685,
            123456789.1234565,
            f64::MIN_POSITIVE,
            1e-7,
            999_999.9999995,
        ] {
            assert_matches_std_formatter(value);
        }
    }

    #[test]
    fn length_output_matches_std_formatter_across_magnitudes() {
        let mut value = 1.0f64;
        for _ in 0..60 {
            assert_matches_std_formatter(value);
            assert_matches_std_formatter(-value);
            value *= 1.7;
        }
    }

    #[test]
    fn non_finite_lengths_are_rejected_rather_than_written() {
        // `{:.6}` would render these as "inf"/"NaN", which the reader rejects
        // as not-a-length -- so writing them would emit a record this crate
        // cannot read back. The writer refuses them for the same reason.
        for bad in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
            let nodes = vec![
                node("r", Some(1), Some(2), 0.0),
                node("a", None, None, bad),
                node("b", None, None, 1.0),
            ];
            let tree = FlatTree::try_new(nodes, 0).unwrap();
            let err = tree.to_newick().unwrap_err().to_string();
            assert!(
                err.contains("not finite"),
                "for {bad:?}: unexpected error {err}"
            );
        }
    }

    #[test]
    fn every_written_record_reads_back() {
        // The property the previous test's `inf` fallback silently broke: what
        // the writer emits, the reader accepts.
        for length in [0.0, 1.0, -1.25, 1e-7, 123456.789, f64::MIN_POSITIVE] {
            let nodes = vec![
                node("r", Some(1), Some(2), 0.0),
                node("a", None, None, length),
                node("b", None, None, 1.0),
            ];
            let tree = FlatTree::try_new(nodes, 0).unwrap();
            let record = tree.to_newick_record().unwrap();
            assert!(
                parse_newick(&record).is_ok(),
                "writer emitted a record the reader rejects: {record}"
            );
        }
    }

    // --- malformed arenas ---------------------------------------------------

    #[test]
    fn rejects_single_child_nodes() {
        let nodes = vec![node("root", Some(1), None, 0.0), node("A", None, None, 1.0)];
        let tree = FlatTree::try_new(nodes, 0).unwrap();
        let err = tree.to_newick().unwrap_err().to_string();
        assert!(err.contains("Single-child node detected"), "got: {err}");
    }

    #[test]
    fn reports_out_of_bounds_child_index() {
        let nodes = vec![
            node("root", Some(1), Some(99), 0.0),
            node("A", None, None, 1.0),
        ];
        let tree = FlatTree::try_new(nodes, 0).unwrap();
        let err = tree.to_newick().unwrap_err().to_string();
        assert!(err.contains("out of bounds"), "got: {err}");
    }

    #[test]
    fn detects_cycles_instead_of_looping_forever() {
        // node 1's left child points back at the root.
        let nodes = vec![
            node("root", Some(1), Some(2), 0.0),
            node("mid", Some(0), Some(3), 1.0),
            node("A", None, None, 1.0),
            node("B", None, None, 1.0),
        ];
        let tree = FlatTree::try_new(nodes, 0).unwrap();
        let err = tree.to_newick().unwrap_err().to_string();
        assert!(err.contains("Cycle detected"), "got: {err}");
    }

    // --- depth --------------------------------------------------------------

    #[test]
    fn serialises_depth_far_beyond_any_call_stack() {
        let depth = 200_000usize;
        let mut nodes = Vec::with_capacity(2 * depth + 3);
        // Pre-order caterpillar: internal i has children (i+1, i+2)... build
        // explicitly so the arena is valid without relying on the parser.
        for i in 0..depth {
            nodes.push(node("I", Some(i + 1), None, 1.0));
            let _ = i;
        }
        // Fix up: internal i's right child is a leaf appended after the spine.
        nodes.push(node("A", None, None, 1.0)); // index `depth`
        for i in 0..depth {
            let leaf_index = nodes.len();
            nodes.push(node("B", None, None, 1.0));
            nodes[i].right_child = Some(leaf_index);
        }
        let tree = FlatTree::try_new(nodes, 0).unwrap();
        let out = tree.to_newick().expect("deep tree must serialise");
        assert!(out.starts_with('('));
        assert!(out.ends_with(":1.000000"));
    }

    #[test]
    fn round_trips_simulated_trees() {
        for seed in 0..8u64 {
            let mut rng = StdRng::seed_from_u64(seed);
            let (tree, _) = simulate_bd_tree_bwd(300, 1.0, 0.3, &mut rng).unwrap();
            let record = tree.to_newick_record().unwrap();
            let parsed = parse_newick(&record).unwrap();
            assert_eq!(parsed.to_newick_record().unwrap(), record, "seed {seed}");
        }
    }
}
