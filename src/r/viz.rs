// SVG visualization R binding functions

/// Generate SVG visualization using thirdkind.
///
/// @param gene_tree_list A gene tree list from simulate_dtl_r
/// @param filepath Optional path to save the SVG (NULL to return string only)
/// @param open_browser Whether to open in browser (default FALSE)
/// @return SVG content as string
/// @export
#[extendr]
fn gene_tree_to_svg_r(gene_tree_list: List, filepath: Robj, open_browser: bool) -> Result<String> {
    use crate::bindings_common::{run_thirdkind, ThirdkindJob, ThirdkindOptions};

    let xml = gene_tree_to_xml_r(gene_tree_list)?;

    let mut options = ThirdkindOptions::default();
    options.flag(open_browser, "-b");
    let (_, args) = options.into_parts();

    let svg = run_thirdkind(&ThirdkindJob::recphyloxml(&xml).with_args(args))
        .map_err(|e| Error::Other(e.to_string()))?;

    if !filepath.is_null() {
        let path = filepath.as_str().ok_or("filepath must be a string")?;
        fs::write(path, &svg).map_err(|e| format!("Failed to write SVG file: {}", e))?;
    }

    Ok(svg)
}
