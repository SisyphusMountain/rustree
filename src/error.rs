//! Unified error type for the rustree library.

use std::fmt;

/// Unified error type for all rustree operations.
#[derive(Debug)]
pub enum RustreeError {
    /// Newick or RecPhyloXML parsing errors.
    Parse(String),
    /// Invalid parameters or input values.
    Validation(String),
    /// Node index out of bounds or missing mapping.
    Index(String),
    /// Tree structure errors (missing root, invalid topology).
    Tree(String),
    /// DTL simulation errors (no valid recipients, exceeded retries).
    Simulation(String),
    /// File I/O errors.
    Io(std::io::Error),
    /// XML parsing errors (from quick_xml).
    Xml(String),
    /// External tool errors (ALERax, etc.).
    ExternalTool(String),
    /// A tree operation requires assigned node depths, but one is missing.
    MissingDepth {
        operation: &'static str,
        node_index: usize,
        node_name: String,
    },
    /// A node depth exists but is not usable for the requested operation.
    InvalidDepth {
        operation: &'static str,
        node_index: usize,
        node_name: String,
        depth: f64,
    },
    /// A node branch length exists but is not usable for the requested operation.
    InvalidLength {
        operation: &'static str,
        node_index: usize,
        node_name: String,
        length: f64,
    },
}

impl fmt::Display for RustreeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            RustreeError::Parse(msg) => write!(f, "Parse error: {msg}"),
            RustreeError::Validation(msg) => write!(f, "Validation error: {msg}"),
            RustreeError::Index(msg) => write!(f, "Index error: {msg}"),
            RustreeError::Tree(msg) => write!(f, "Tree error: {msg}"),
            RustreeError::Simulation(msg) => write!(f, "Simulation error: {msg}"),
            RustreeError::Io(err) => write!(f, "IO error: {err}"),
            RustreeError::Xml(msg) => write!(f, "XML error: {msg}"),
            RustreeError::ExternalTool(msg) => write!(f, "External tool error: {msg}"),
            RustreeError::MissingDepth {
                operation,
                node_index,
                node_name,
            } => write!(
                f,
                "Missing depth in {operation}: node {node_index} ('{node_name}') has no assigned depth"
            ),
            RustreeError::InvalidDepth {
                operation,
                node_index,
                node_name,
                depth,
            } => write!(
                f,
                "Invalid depth in {operation}: node {node_index} ('{node_name}') has depth {depth}"
            ),
            RustreeError::InvalidLength {
                operation,
                node_index,
                node_name,
                length,
            } => write!(
                f,
                "Invalid branch length in {operation}: node {node_index} ('{node_name}') has length {length}"
            ),
        }
    }
}

impl std::error::Error for RustreeError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            RustreeError::Io(err) => Some(err),
            _ => None,
        }
    }
}

// --- From conversions for common error sources ---

impl From<std::io::Error> for RustreeError {
    fn from(err: std::io::Error) -> Self {
        RustreeError::Io(err)
    }
}

impl From<quick_xml::Error> for RustreeError {
    fn from(err: quick_xml::Error) -> Self {
        RustreeError::Xml(err.to_string())
    }
}

impl From<crate::io::recphyloxml::ParseError> for RustreeError {
    fn from(err: crate::io::recphyloxml::ParseError) -> Self {
        match err {
            crate::io::recphyloxml::ParseError::XmlError(e) => RustreeError::Xml(e.to_string()),
            crate::io::recphyloxml::ParseError::IoError(e) => RustreeError::Io(e),
            crate::io::recphyloxml::ParseError::MissingSection(s) => RustreeError::Parse(s),
            crate::io::recphyloxml::ParseError::InvalidFormat(s) => RustreeError::Parse(s),
            crate::io::recphyloxml::ParseError::MissingSpecies(s) => RustreeError::Parse(s),
            crate::io::recphyloxml::ParseError::InvalidEvent(s) => RustreeError::Parse(s),
        }
    }
}

/// Convenience conversion so existing `Result<_, String>` code can be migrated incrementally.
/// Functions returning `Result<_, RustreeError>` can call `.map_err(RustreeError::from_string_error)`
/// on inner calls that still return `Result<_, String>`.
impl RustreeError {
    pub fn from_string_error(s: String) -> Self {
        RustreeError::Tree(s)
    }

    pub fn missing_depth(
        operation: &'static str,
        node_index: usize,
        node_name: impl Into<String>,
    ) -> Self {
        RustreeError::MissingDepth {
            operation,
            node_index,
            node_name: node_name.into(),
        }
    }

    pub fn invalid_depth(
        operation: &'static str,
        node_index: usize,
        node_name: impl Into<String>,
        depth: f64,
    ) -> Self {
        RustreeError::InvalidDepth {
            operation,
            node_index,
            node_name: node_name.into(),
            depth,
        }
    }

    pub fn invalid_length(
        operation: &'static str,
        node_index: usize,
        node_name: impl Into<String>,
        length: f64,
    ) -> Self {
        RustreeError::InvalidLength {
            operation,
            node_index,
            node_name: node_name.into(),
            length,
        }
    }
}

// --- Binding-layer conversions (feature-gated) ---

#[cfg(feature = "python")]
impl From<RustreeError> for pyo3::PyErr {
    /// Map each error onto the Python exception a Python programmer would expect,
    /// so `except ValueError` catches a bad argument and `except IndexError`
    /// catches an out-of-range node. Everything used to arrive as `RuntimeError`,
    /// which meant callers could only catch errors by matching on message text.
    fn from(err: RustreeError) -> pyo3::PyErr {
        use pyo3::exceptions::{PyIndexError, PyOSError, PyRuntimeError, PyValueError};
        let message = err.to_string();
        match err {
            // Bad input supplied by the caller.
            RustreeError::Validation(_)
            | RustreeError::Parse(_)
            | RustreeError::Xml(_)
            | RustreeError::MissingDepth { .. }
            | RustreeError::InvalidDepth { .. }
            | RustreeError::InvalidLength { .. } => PyValueError::new_err(message),
            // Out-of-range node index or a missing mapping entry.
            RustreeError::Index(_) => PyIndexError::new_err(message),
            // Failure reading or writing a file.
            RustreeError::Io(_) => PyOSError::new_err(message),
            // Something went wrong while running, not something the caller passed in.
            RustreeError::Tree(_) | RustreeError::Simulation(_) | RustreeError::ExternalTool(_) => {
                PyRuntimeError::new_err(message)
            }
        }
    }
}

#[cfg(feature = "r")]
impl From<RustreeError> for extendr_api::Error {
    fn from(err: RustreeError) -> extendr_api::Error {
        extendr_api::Error::Other(err.to_string())
    }
}
