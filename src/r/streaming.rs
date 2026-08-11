// Streaming DTL R binding functions
//
// As with dtl.rs, the `_with_branch_rates` variants are gone: pass
// `origination_probability` to select full branch-specific rates.

/// Stream DTL gene trees (per-gene model) to RecPhyloXML files.
///
/// Simulates `n` gene trees one at a time using the per-gene-copy DTL model
/// and writes each tree as a RecPhyloXML file in `output_dir`. Files are
/// named `gene_0000.xml`, `gene_0001.xml`, etc.
///
/// This is memory-efficient for large batches because only one tree is held
/// in memory at a time.
///
/// @param newick Species tree in Newick format
/// @param n Number of gene trees to simulate
/// @param lambda_d Duplication rate: one number, or one value per species-tree
///   node when `origination_probability` is supplied
/// @param lambda_t Transfer rate, same shape as `lambda_d`
/// @param lambda_l Loss rate, same shape as `lambda_d`
/// @param origination_probability NULL for a single whole-tree rate, or one
///   value per species-tree node to use full branch-specific rates
/// @param transfer_alpha Optional distance decay for assortative transfers (NULL = uniform)
/// @param replacement_transfer Optional probability of replacement transfer (NULL = no replacement)
/// @param require_extant If TRUE, retry until a tree with extant genes is produced
/// @param seed Optional random seed for reproducibility
/// @param output_dir Directory to write XML files to (created if it doesn't exist)
/// @return The output directory path
/// @export
#[extendr]
fn simulate_dtl_stream_xml_r(
    newick: &str,
    n: i32,
    lambda_d: Vec<f64>,
    lambda_t: Vec<f64>,
    lambda_l: Vec<f64>,
    origination_probability: Robj,
    transfer_alpha: Robj,
    replacement_transfer: Robj,
    require_extant: bool,
    seed: Robj,
    output_dir: &str,
) -> Result<String> {
    stream_dtl(
        newick,
        n,
        lambda_d,
        lambda_t,
        lambda_l,
        origination_probability,
        transfer_alpha,
        replacement_transfer,
        require_extant,
        seed,
        output_dir,
        StreamFormat::Xml,
        false,
    )
}

/// Stream DTL gene trees (per-gene model) to Newick files.
///
/// Simulates `n` gene trees one at a time using the per-gene-copy DTL model
/// and writes each gene tree in Newick format to `output_dir`. Files are
/// named `gene_0000.nwk`, `gene_0001.nwk`, etc.
///
/// Note: Newick format does not preserve reconciliation information (species
/// mapping, events). Use `simulate_dtl_stream_xml_r` for full reconciled trees.
///
/// Arguments match `simulate_dtl_stream_xml_r`.
///
/// @export
#[extendr]
fn simulate_dtl_stream_newick_r(
    newick: &str,
    n: i32,
    lambda_d: Vec<f64>,
    lambda_t: Vec<f64>,
    lambda_l: Vec<f64>,
    origination_probability: Robj,
    transfer_alpha: Robj,
    replacement_transfer: Robj,
    require_extant: bool,
    seed: Robj,
    output_dir: &str,
) -> Result<String> {
    stream_dtl(
        newick,
        n,
        lambda_d,
        lambda_t,
        lambda_l,
        origination_probability,
        transfer_alpha,
        replacement_transfer,
        require_extant,
        seed,
        output_dir,
        StreamFormat::Newick,
        false,
    )
}

/// Stream DTL gene trees (per-species/Zombi model) to RecPhyloXML files.
///
/// In the per-species model, the event rate is proportional to the number of
/// SPECIES with gene copies, NOT the number of gene copies themselves.
///
/// Arguments match `simulate_dtl_stream_xml_r`, except that the rates are per
/// species per unit time.
///
/// @export
#[extendr]
fn simulate_dtl_per_species_stream_xml_r(
    newick: &str,
    n: i32,
    lambda_d: Vec<f64>,
    lambda_t: Vec<f64>,
    lambda_l: Vec<f64>,
    origination_probability: Robj,
    transfer_alpha: Robj,
    replacement_transfer: Robj,
    require_extant: bool,
    seed: Robj,
    output_dir: &str,
) -> Result<String> {
    stream_dtl(
        newick,
        n,
        lambda_d,
        lambda_t,
        lambda_l,
        origination_probability,
        transfer_alpha,
        replacement_transfer,
        require_extant,
        seed,
        output_dir,
        StreamFormat::Xml,
        true,
    )
}

/// Stream DTL gene trees (per-species/Zombi model) to Newick files.
///
/// Note: Newick format does not preserve reconciliation information (species
/// mapping, events). Use `simulate_dtl_per_species_stream_xml_r` for full
/// reconciled trees.
///
/// Arguments match `simulate_dtl_stream_xml_r`, except that the rates are per
/// species per unit time.
///
/// @export
#[extendr]
fn simulate_dtl_per_species_stream_newick_r(
    newick: &str,
    n: i32,
    lambda_d: Vec<f64>,
    lambda_t: Vec<f64>,
    lambda_l: Vec<f64>,
    origination_probability: Robj,
    transfer_alpha: Robj,
    replacement_transfer: Robj,
    require_extant: bool,
    seed: Robj,
    output_dir: &str,
) -> Result<String> {
    stream_dtl(
        newick,
        n,
        lambda_d,
        lambda_t,
        lambda_l,
        origination_probability,
        transfer_alpha,
        replacement_transfer,
        require_extant,
        seed,
        output_dir,
        StreamFormat::Newick,
        true,
    )
}

/// On-disk format written by the streaming entry points.
enum StreamFormat {
    Xml,
    Newick,
}

/// Shared body of every streaming entry point (not exported to R).
fn stream_dtl(
    newick: &str,
    n: i32,
    lambda_d: Vec<f64>,
    lambda_t: Vec<f64>,
    lambda_l: Vec<f64>,
    origination_probability: Robj,
    transfer_alpha: Robj,
    replacement_transfer: Robj,
    require_extant: bool,
    seed: Robj,
    output_dir: &str,
    format: StreamFormat,
    per_species: bool,
) -> Result<String> {
    if n <= 0 {
        return Err("Number of trees must be positive".into());
    }
    let request = RDtlRequest::new(
        lambda_d,
        lambda_t,
        lambda_l,
        &origination_probability,
        &transfer_alpha,
        &replacement_transfer,
        require_extant,
    )?;

    let species_tree = parse_newick_to_flattree(newick)?;
    let mut rng = make_rng(&seed)?;

    let iter = request.stream(&species_tree, per_species, n as usize, &mut rng)?;
    match format {
        StreamFormat::Xml => iter.save_xml(output_dir),
        StreamFormat::Newick => iter.save_newick(output_dir),
    }
    .map_err(|e| Error::Other(e.to_string()))?;

    Ok(output_dir.to_string())
}
