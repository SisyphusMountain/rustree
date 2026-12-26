//! Labeled pandas tables. Arrow takes packed UTF-8 columns. Python-backed
//! strings share immutable labels across columns, including numeric link IDs.

use super::{nodes::event_code, SharedTree, Text, EVENT_NAMES};
use crate::io::rectree_csv::{rows, save_table, Cell, RecTreeColumns, TableView};
use crate::node::view::{Label, TreeView};
use crate::Event;
use numpy::IntoPyArray;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyString};
use std::io;

struct Frame<T> {
    ids: Vec<i64>,
    lengths: Vec<f64>,
    depths: Vec<f64>,
    has_depth: bool,
    text: [T; 11],
}

impl<T> Frame<T> {
    fn collect(
        tree: &impl TableView,
        filter: Option<&Event>,
        n: usize,
        make: impl Fn(usize) -> T,
        mut push: impl FnMut(&mut T, Cell<'_>),
    ) -> Self {
        let mut frame = Self {
            ids: Vec::with_capacity(n),
            lengths: Vec::with_capacity(n),
            depths: Vec::with_capacity(n),
            has_depth: false,
            text: std::array::from_fn(|_| make(n)),
        };
        rows(tree, filter).for_each(|row| {
            frame.ids.push(row.id as i64);
            frame.lengths.push(row.length);
            frame.depths.push(row.depth.unwrap_or(f64::NAN));
            frame.has_depth |= row.depth.is_some();
            for (column, &cell) in frame.text.iter_mut().zip(&row.text) {
                push(column, cell);
            }
        });
        frame
    }

    fn pandas<'py>(
        self,
        pd: &Bound<'py, PyModule>,
        dtype: Option<&Bound<'py, PyAny>>,
        values: impl Fn(T) -> PyResult<Bound<'py, PyAny>>,
    ) -> PyResult<Py<PyAny>> {
        let py = pd.py();
        let columns = PyDict::new(py);
        let array = pd.getattr("array")?;
        let options = PyDict::new(py);
        options.set_item("copy", false)?;
        if let Some(dtype) = dtype {
            options.set_item("dtype", dtype)?;
        }
        let n = self.ids.len();
        let ids = self.ids.into_pyarray(py);
        let lengths = self.lengths.into_pyarray(py);
        let depths = if self.has_depth {
            self.depths.into_pyarray(py).into_any()
        } else {
            // An all-None depth column has object dtype, even on pandas 3.
            (0..n)
                .map(|_| py.None())
                .collect::<Vec<_>>()
                .into_pyarray(py)
                .into_any()
        };
        let mut strings = self.text.into_iter();
        for name in RecTreeColumns::csv_header().split(',') {
            match name {
                "node_id" => columns.set_item(name, &ids)?,
                "length" => columns.set_item(name, &lengths)?,
                "depth" => columns.set_item(name, &depths)?,
                _ => {
                    let text = strings
                        .next()
                        .ok_or_else(|| PyValueError::new_err("missing CSV column"))?;
                    let data = values(text)?;
                    if dtype.is_some() {
                        columns.set_item(name, array.call((data,), Some(&options))?)?;
                    } else {
                        columns.set_item(name, data)?;
                    }
                }
            }
        }
        if dtype.is_some() {
            options.del_item("dtype")?;
        }
        Ok(pd
            .getattr("DataFrame")?
            .call((columns,), Some(&options))?
            .unbind())
    }
}

fn object_columns(
    py: Python<'_>,
    tree: &impl TableView,
    filter: Option<&Event>,
    n: usize,
) -> Frame<Vec<Py<PyAny>>> {
    let string = |s: &str| PyString::new(py, s).into_any().unbind();
    let empty = string("");
    let events = EVENT_NAMES.map(string);
    // Keep temporary lookup tables bounded by the size of the result, even
    // for sparse filters or a small family on a very large species tree.
    let cache = |size| {
        if size <= n * 4 {
            (0..size).map(|_| None).collect::<Vec<Option<Py<PyAny>>>>()
        } else {
            Vec::new()
        }
    };
    let mut genes = cache(tree.genes().len());
    let mut indices = cache(tree.genes().len());
    let mut species = cache(tree.species().nodes.len());
    let mut scratch = String::new();
    Frame::collect(tree, filter, n, Vec::with_capacity, |column, cell| {
        let slot = match cell {
            Cell::Gene(i) => genes.get_mut(i),
            Cell::Index(i) => indices.get_mut(i),
            Cell::Species(i) => species.get_mut(i),
            Cell::Event(kind) => {
                return column.push(events[event_code(kind) as usize].clone_ref(py))
            }
            Cell::Empty => return column.push(empty.clone_ref(py)),
        };
        let mut make = || {
            let mut buffer = itoa::Buffer::new();
            match cell.label(tree, &mut buffer) {
                Label::Stored(s) => string(s),
                label => {
                    scratch.clear();
                    label.append(&mut scratch);
                    string(&scratch)
                }
            }
        };
        column.push(match slot {
            Some(entry) => entry.get_or_insert_with(make).clone_ref(py),
            None => make(),
        });
    })
}

fn write_error(error: io::Error) -> PyErr {
    PyValueError::new_err(format!("Failed to write CSV: {error}"))
}

pub(in crate::python) fn save_csv(py: Python<'_>, tree: &SharedTree, path: &str) -> PyResult<()> {
    py.detach(|| match tree.with_history(|h| h.table_view()) {
        Some(view) => save_table(&view, path),
        None => tree.save_csv(path),
    })
    .map_err(write_error)
}

fn export(
    py: Python<'_>,
    view: &(impl TableView + Sync),
    n: usize,
    filter: Option<&Event>,
    path: Option<&str>,
) -> PyResult<Py<PyAny>> {
    if let Some(path) = path {
        py.detach(|| save_table(view, path)).map_err(write_error)?;
    }
    let pd = crate::python::import_pymodule(py, "pandas")?;
    // A one-element probe follows both pandas' version defaults and the
    // caller's string storage settings, without changing global options.
    let dtype = pd.call_method1("Series", (["x"],))?.getattr("dtype")?;
    let storage = if dtype.hasattr("storage")? {
        Some(dtype.getattr("storage")?.extract::<String>()?)
    } else {
        None
    };
    if storage.as_deref().is_some_and(|s| s.starts_with("pyarrow")) {
        let pa = py.import("pyarrow")?;
        let frame = py.detach(|| {
            Frame::collect(view, filter, n, Text::new, |text, cell| {
                text.push(&cell.label(view, &mut itoa::Buffer::new()));
            })
        });
        frame.pandas(&pd, Some(&dtype), |text| text.arrow(&pa))
    } else {
        let frame = object_columns(py, view, filter, n);
        frame.pandas(&pd, storage.map(|_| &dtype), |column| {
            Ok(column.into_pyarray(py).into_any())
        })
    }
}

pub(in crate::python) fn dataframe(
    py: Python<'_>,
    tree: &SharedTree,
    filter: Option<Event>,
    path: Option<&str>,
) -> PyResult<Py<PyAny>> {
    let n = match filter {
        None => tree.num_nodes(),
        Some(ref kind) => {
            let (s, d, t, l, leaves) = tree.count_events();
            match kind {
                Event::Speciation => s,
                Event::Duplication => d,
                Event::Transfer => t,
                Event::Loss => l,
                Event::Leaf => leaves,
            }
        }
    };
    if n == 0 {
        // Preserve pandas' original empty-list inference for every column.
        if let Some(path) = path {
            save_csv(py, tree, path)?;
        }
        let pd = crate::python::import_pymodule(py, "pandas")?;
        let columns = PyDict::new(py);
        for name in RecTreeColumns::csv_header().split(',') {
            columns.set_item(name, Vec::<i64>::new())?;
        }
        return Ok(pd.call_method1("DataFrame", (columns,))?.unbind());
    }
    match py.detach(|| tree.with_history(|h| h.table_view())) {
        Some(view) => export(py, &view, n, filter.as_ref(), path),
        None => export(py, &**tree, n, filter.as_ref(), path),
    }
}
