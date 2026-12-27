//! Shared pairwise output for gene and species trees.
use crate::metric_functions::DistanceType;
use crate::FlatTree;
use numpy::IntoPyArray;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;

pub(super) fn table(
    py: Python<'_>,
    tree: &FlatTree,
    kind: DistanceType,
    leaves: bool,
) -> PyResult<Py<PyAny>> {
    let pd = super::import_pymodule(py, "pandas")?;
    let (a, b, values) = py
        .detach(|| -> Result<_, String> {
            let rows = tree.distance_rows(kind, leaves)?;
            let mut a = Vec::with_capacity(rows.len());
            let mut b = Vec::with_capacity(rows.len());
            let mut values = Vec::with_capacity(rows.len());
            for (i, j, d) in rows {
                a.push(i as i64);
                b.push(j as i64);
                values.push(d);
            }
            Ok((a, b, values))
        })
        .map_err(PyValueError::new_err)?;
    let columns = PyDict::new(py);
    if values.is_empty() {
        for name in ["node1", "node2", "distance"] {
            columns.set_item(name, Vec::<f64>::new())?;
        }
    } else {
        // Convert each distinct node label once, then gather both columns
        // using the string storage already selected by pandas.
        let names: Vec<_> = tree.nodes.iter().map(|n| n.name.as_str()).collect();
        let labels = pd.call_method1("Series", (names,))?.getattr("array")?;
        columns.set_item("node1", labels.call_method1("take", (a.into_pyarray(py),))?)?;
        columns.set_item("node2", labels.call_method1("take", (b.into_pyarray(py),))?)?;
        columns.set_item("distance", values.into_pyarray(py))?;
    }
    let options = PyDict::new(py);
    options.set_item("copy", false)?;
    Ok(pd
        .getattr("DataFrame")?
        .call((columns,), Some(&options))?
        .unbind())
}

pub(super) fn save(
    py: Python<'_>,
    tree: &FlatTree,
    path: &str,
    kind: DistanceType,
    leaves: bool,
) -> PyResult<()> {
    py.detach(|| tree.save_pairwise_distances_csv(path, kind, leaves))
        .map_err(|e| PyValueError::new_err(format!("Failed to write CSV file: {e}")))
}
