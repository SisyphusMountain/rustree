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
    fn from(err: RustreeError) -> pyo3::PyErr {
        pyo3::exceptions::PyRuntimeError::new_err(err.to_string())
    }
}

/// Convert a `RustreeError` into a Python `str` carrying its `Display` message.
///
/// This exists so that binding code can keep passing the error value straight to
/// `PyValueError::new_err(err)` (pyo3 provides a blanket `PyErrArguments` impl for
/// any `IntoPyObject` type). Without it, migrating a function from
/// `Result<_, String>` to `Result<_, RustreeError>` would break every
/// `.map_err(PyValueError::new_err)` call site.
#[cfg(feature = "python")]
impl<'py> pyo3::IntoPyObject<'py> for RustreeError {
    type Target = pyo3::types::PyString;
    type Output = pyo3::Bound<'py, pyo3::types::PyString>;
    type Error = std::convert::Infallible;

    fn into_pyobject(self, py: pyo3::Python<'py>) -> Result<Self::Output, Self::Error> {
        Ok(pyo3::types::PyString::new(py, &self.to_string()))
    }
}

#[cfg(feature = "r")]
impl From<RustreeError> for extendr_api::Error {
    fn from(err: RustreeError) -> extendr_api::Error {
        extendr_api::Error::Other(err.to_string())
    }
}
