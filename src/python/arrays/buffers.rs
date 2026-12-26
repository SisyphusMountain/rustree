//! NumPy takes ownership of the Rust vectors. Arrow borrows these same
//! buffers via the Python buffer protocol, including the validity bitmaps.

use super::Table;
use crate::node::view::Label;
use numpy::IntoPyArray;
use pyo3::exceptions::{PyImportError, PyModuleNotFoundError};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyString};

pub(in crate::python) enum Format {
    Numpy,
    Arrow,
}

pub(super) struct Output<'py> {
    py: Python<'py>,
    arrow: Option<Bound<'py, PyModule>>,
}

impl Format {
    pub(super) fn prepare(self, py: Python<'_>) -> PyResult<Output<'_>> {
        let extra = match self {
            Self::Numpy => "numpy",
            Self::Arrow => "arrow",
        };
        let require = |name| {
            py.import(name).map_err(|err| {
                if err.is_instance_of::<PyModuleNotFoundError>(py) {
                    PyImportError::new_err(format!(
                        "This export requires {name}. Install with pip install 'rustree-phylo[{extra}]'"
                    ))
                } else {
                    err
                }
            })
        };
        // Check before using rust-numpy, which assumes NumPy is installed.
        require("numpy")?;
        let arrow = match self {
            Self::Numpy => None,
            Self::Arrow => Some(require("pyarrow")?),
        };
        Ok(Output { py, arrow })
    }
}

/// One UTF-8 allocation for an entire label column. Use 64-bit offsets so
/// even a batch with more than 2 GiB of names can go directly into Arrow.
pub(super) struct Text {
    data: String,
    offsets: Vec<i64>,
}

impl Text {
    pub fn new(rows: usize) -> Self {
        let mut offsets = Vec::with_capacity(rows + 1);
        offsets.push(0);
        Self {
            data: String::new(),
            offsets,
        }
    }

    #[inline]
    pub fn push(&mut self, label: &Label<'_>) {
        label.append(&mut self.data);
        self.offsets.push(self.data.len() as i64);
    }

    fn numpy(self, py: Python<'_>) -> Vec<Py<PyAny>> {
        self.offsets
            .windows(2)
            .map(|pair| {
                let label = &self.data[pair[0] as usize..pair[1] as usize];
                PyString::new(py, label).into_any().unbind()
            })
            .collect()
    }

    pub(super) fn arrow<'py>(self, pa: &Bound<'py, PyModule>) -> PyResult<Bound<'py, PyAny>> {
        let py = pa.py();
        let n = self.offsets.len() - 1;
        let buffer = pa.getattr("py_buffer")?;
        let offsets = buffer.call1((self.offsets.into_pyarray(py),))?;
        let data = buffer.call1((self.data.into_bytes().into_pyarray(py),))?;
        pa.getattr("Array")?.call_method1(
            "from_buffers",
            (
                pa.call_method0("large_string")?,
                n,
                (py.None(), offsets, data),
            ),
        )
    }
}

pub(super) enum Column {
    Int(Vec<i64>),
    Nullable(Vec<i64>),
    Event(Vec<i8>),
    Length(Vec<f64>),
    Depth(Vec<f64>),
    Text(Text),
}

impl Column {
    fn numpy(self, py: Python<'_>) -> Bound<'_, PyAny> {
        match self {
            Self::Int(v) | Self::Nullable(v) => v.into_pyarray(py).into_any(),
            Self::Event(v) => v.into_pyarray(py).into_any(),
            Self::Length(v) | Self::Depth(v) => v.into_pyarray(py).into_any(),
            Self::Text(text) => text.numpy(py).into_pyarray(py).into_any(),
        }
    }

    fn validity(&self) -> Option<Vec<u8>> {
        match self {
            Self::Nullable(v) => bitmap(v, |&i| i >= 0),
            Self::Event(v) => bitmap(v, |&i| i >= 0),
            Self::Depth(v) => bitmap(v, |&d| !d.is_nan()),
            _ => None,
        }
    }
}

// Arrow stores one validity bit per row, low bit first.
fn bitmap<T>(values: &[T], valid: impl Fn(&T) -> bool) -> Option<Vec<u8>> {
    if values.iter().all(&valid) {
        return None;
    }
    Some(
        values
            .chunks(8)
            .map(|chunk| {
                chunk
                    .iter()
                    .enumerate()
                    .fold(0, |bits, (i, v)| bits | (u8::from(valid(v)) << i))
            })
            .collect(),
    )
}

impl Output<'_> {
    pub fn finish(self, table: Table) -> PyResult<Py<PyAny>> {
        let py = self.py;
        let result = PyDict::new(py);
        let Some(pa) = self.arrow else {
            for (name, column) in table {
                result.set_item(name, column.numpy(py))?;
            }
            return Ok(result.into_any().unbind());
        };
        let masks: Vec<_> = py.detach(|| table.iter().map(|(_, col)| col.validity()).collect());
        let from_buffers = pa.getattr("Array")?.getattr("from_buffers")?;
        let buffer = pa.getattr("py_buffer")?;
        for ((name, column), mask) in table.into_iter().zip(masks) {
            let dtype = pa.call_method0(match column {
                Column::Int(_) | Column::Nullable(_) => "int64",
                Column::Event(_) => "int8",
                Column::Length(_) | Column::Depth(_) => "float64",
                Column::Text(text) => {
                    result.set_item(name, text.arrow(&pa)?)?;
                    continue;
                }
            })?;
            let mask = mask
                .map(|bits| buffer.call1((bits.into_pyarray(py),)))
                .transpose()?;
            let data = column.numpy(py);
            let n = data.len()?;
            let values = buffer.call1((data,))?;
            let array = from_buffers.call1((dtype, n, (mask, values)))?;
            result.set_item(name, array)?;
        }
        Ok(pa
            .getattr("Table")?
            .call_method1("from_pydict", (result,))?
            .unbind())
    }
}
