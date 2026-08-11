// DTL simulation R binding functions
//
// Every entry point here takes the same rate arguments and differs only in the
// output it produces. The `_with_branch_rates` variants that used to exist
// alongside each of these are gone: per-branch rates are now selected by
// passing `origination_probability` instead of leaving it NULL. See
// `RDtlRequest` in helpers.rs for the shared argument handling.

/// Simulate a single DTL gene tree.
///
/// @param species_tree_list Species tree from simulate_species_tree_r
/// @param lambda_d Duplication rate: one number, or one value per species-tree
///   node when `origination_probability` is supplied
/// @param lambda_t Transfer rate, same shape as `lambda_d`
/// @param lambda_l Loss rate, same shape as `lambda_d`
/// @param origination_probability NULL for a single whole-tree rate, or one
///   value per species-tree node to use full branch-specific rates. Node
///   indices identify branches; the root node index is the root stem branch.
/// @param transfer_alpha Optional distance decay for assortative transfers (NULL = uniform)
/// @param replacement_transfer Optional probability of replacement transfer (NULL = no replacement)
/// @param require_extant If TRUE, retry until a tree with extant genes is produced (default FALSE)
/// @param seed Optional random seed
/// @return A list containing the gene tree data with reconciliation info
/// @export
#[extendr]
fn simulate_dtl_r(
    species_tree_list: List,
    lambda_d: Vec<f64>,
    lambda_t: Vec<f64>,
    lambda_l: Vec<f64>,
    origination_probability: Robj,
    transfer_alpha: Robj,
    replacement_transfer: Robj,
    require_extant: bool,
    seed: Robj,
) -> Result<List> {
    let request = RDtlRequest::new(
        lambda_d,
        lambda_t,
        lambda_l,
        &origination_probability,
        &transfer_alpha,
        &replacement_transfer,
        require_extant,
    )?;

    let species_tree = rlist_to_flattree(&species_tree_list)?;
    let mut rng = make_rng(&seed)?;

    let (rec_tree, events) = request.simulate_one(&species_tree, false, &mut rng)?;
    gene_tree_to_rlist(&species_tree, &rec_tree, &events)
}

/// Simulate a batch of DTL gene trees efficiently.
///
/// @param species_tree_list Species tree from simulate_species_tree_r
/// @param n Number of gene trees to simulate
/// @param lambda_d Duplication rate (see simulate_dtl_r for the accepted shapes)
/// @param lambda_t Transfer rate
/// @param lambda_l Loss rate
/// @param origination_probability NULL, or one value per species-tree node to
///   use full branch-specific rates
/// @param transfer_alpha Optional distance decay for assortative transfers (NULL = uniform)
/// @param replacement_transfer Optional probability of replacement transfer (NULL = no replacement)
/// @param require_extant If TRUE, only include trees with extant genes (default FALSE)
/// @param seed Optional random seed
/// @return A list of gene tree lists
/// @export
#[extendr]
fn simulate_dtl_batch_r(
    species_tree_list: List,
    n: i32,
    lambda_d: Vec<f64>,
    lambda_t: Vec<f64>,
    lambda_l: Vec<f64>,
    origination_probability: Robj,
    transfer_alpha: Robj,
    replacement_transfer: Robj,
    require_extant: bool,
    seed: Robj,
) -> Result<List> {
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

    let species_tree = rlist_to_flattree(&species_tree_list)?;
    let mut rng = make_rng(&seed)?;

    let (rec_trees, all_events) =
        request.simulate_many(&species_tree, false, n as usize, &mut rng)?;
    gene_trees_to_rlist(&species_tree, &rec_trees, &all_events)
}

/// Simulate a single DTL gene tree using the Zombi-style per-species model.
///
/// In this model, the event rate is proportional to the number of SPECIES
/// with gene copies, NOT the number of gene copies themselves.
///
/// Arguments are identical to `simulate_dtl_r`, except that the rates are per
/// species per unit time.
///
/// @export
#[extendr]
fn simulate_dtl_per_species_r(
    species_tree_list: List,
    lambda_d: Vec<f64>,
    lambda_t: Vec<f64>,
    lambda_l: Vec<f64>,
    origination_probability: Robj,
    transfer_alpha: Robj,
    replacement_transfer: Robj,
    require_extant: bool,
    seed: Robj,
) -> Result<List> {
    let request = RDtlRequest::new(
        lambda_d,
        lambda_t,
        lambda_l,
        &origination_probability,
        &transfer_alpha,
        &replacement_transfer,
        require_extant,
    )?;

    let species_tree = rlist_to_flattree(&species_tree_list)?;
    let mut rng = make_rng(&seed)?;

    let (rec_tree, events) = request.simulate_one(&species_tree, true, &mut rng)?;
    gene_tree_to_rlist(&species_tree, &rec_tree, &events)
}

/// Simulate a batch of DTL gene trees using the Zombi-style per-species model.
///
/// Arguments are identical to `simulate_dtl_batch_r`, except that the rates are
/// per species per unit time.
///
/// @export
#[extendr]
fn simulate_dtl_per_species_batch_r(
    species_tree_list: List,
    n: i32,
    lambda_d: Vec<f64>,
    lambda_t: Vec<f64>,
    lambda_l: Vec<f64>,
    origination_probability: Robj,
    transfer_alpha: Robj,
    replacement_transfer: Robj,
    require_extant: bool,
    seed: Robj,
) -> Result<List> {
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

    let species_tree = rlist_to_flattree(&species_tree_list)?;
    let mut rng = make_rng(&seed)?;

    let (rec_trees, all_events) =
        request.simulate_many(&species_tree, true, n as usize, &mut rng)?;
    gene_trees_to_rlist(&species_tree, &rec_trees, &all_events)
}

/// Simulate a single DTL gene tree and return the gene tree directly as an ape phylo object.
///
/// This is the fastest path when only the ape tree topology/branch lengths are needed;
/// reconciliation metadata is not returned.
///
/// @param species_tree_list Species tree from simulate_species_tree_r
/// @param lambda_d Duplication rate (see simulate_dtl_r for the accepted shapes)
/// @param lambda_t Transfer rate
/// @param lambda_l Loss rate
/// @param origination_probability NULL, or one value per species-tree node to
///   use full branch-specific rates
/// @param transfer_alpha Optional distance decay for assortative transfers
/// @param replacement_transfer Optional probability of replacement transfer
/// @param require_extant If TRUE, retry until a tree with extant genes is produced
/// @param seed Optional random seed
/// @param order Edge row order: "cladewise" or "postorder"
/// @param use_node_labels Include non-empty internal node names as node.label
/// @param include_root_edge Store a finite rustree root branch length as root.edge
/// @return An ape-compatible phylo object
/// @export
#[extendr]
fn simulate_dtl_ape_r(
    species_tree_list: List,
    lambda_d: Vec<f64>,
    lambda_t: Vec<f64>,
    lambda_l: Vec<f64>,
    origination_probability: Robj,
    transfer_alpha: Robj,
    replacement_transfer: Robj,
    require_extant: bool,
    seed: Robj,
    order: &str,
    use_node_labels: bool,
    include_root_edge: bool,
) -> Result<Robj> {
    let request = RDtlRequest::new(
        lambda_d,
        lambda_t,
        lambda_l,
        &origination_probability,
        &transfer_alpha,
        &replacement_transfer,
        require_extant,
    )?;

    let species_tree = rlist_to_flattree(&species_tree_list)?;
    let mut rng = make_rng(&seed)?;

    let (rec_tree, _) = request.simulate_one(&species_tree, false, &mut rng)?;
    flattree_to_ape_phylo(
        &rec_tree.gene_tree,
        order,
        use_node_labels,
        include_root_edge,
    )
}

/// Simulate a batch of DTL gene trees and return them directly as an ape multiPhylo object.
///
/// This is the fastest path when only ape tree topology/branch lengths are needed;
/// reconciliation metadata is not returned.
///
/// @param species_tree_list Species tree from simulate_species_tree_r
/// @param n Number of gene trees to simulate
/// @param lambda_d Duplication rate (see simulate_dtl_r for the accepted shapes)
/// @param lambda_t Transfer rate
/// @param lambda_l Loss rate
/// @param origination_probability NULL, or one value per species-tree node to
///   use full branch-specific rates
/// @param transfer_alpha Optional distance decay for assortative transfers
/// @param replacement_transfer Optional probability of replacement transfer
/// @param require_extant If TRUE, only include trees with extant genes
/// @param seed Optional random seed
/// @param order Edge row order: "cladewise" or "postorder"
/// @param use_node_labels Include non-empty internal node names as node.label
/// @param include_root_edge Store finite rustree root branch lengths as root.edge
/// @return An ape-compatible multiPhylo object
/// @export
#[extendr]
fn simulate_dtl_batch_ape_r(
    species_tree_list: List,
    n: i32,
    lambda_d: Vec<f64>,
    lambda_t: Vec<f64>,
    lambda_l: Vec<f64>,
    origination_probability: Robj,
    transfer_alpha: Robj,
    replacement_transfer: Robj,
    require_extant: bool,
    seed: Robj,
    order: &str,
    use_node_labels: bool,
    include_root_edge: bool,
) -> Result<Robj> {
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

    let species_tree = rlist_to_flattree(&species_tree_list)?;
    let mut rng = make_rng(&seed)?;

    let (rec_trees, _) = request.simulate_many(&species_tree, false, n as usize, &mut rng)?;
    flattrees_to_ape_multiphylo(
        rec_trees.iter().map(|rt| &rt.gene_tree),
        order,
        use_node_labels,
        include_root_edge,
    )
}

/// Simulate a single DTL gene tree using the per-species model and return ape phylo.
///
/// Reconciliation metadata is not returned. Arguments match `simulate_dtl_ape_r`.
///
/// @export
#[extendr]
fn simulate_dtl_per_species_ape_r(
    species_tree_list: List,
    lambda_d: Vec<f64>,
    lambda_t: Vec<f64>,
    lambda_l: Vec<f64>,
    origination_probability: Robj,
    transfer_alpha: Robj,
    replacement_transfer: Robj,
    require_extant: bool,
    seed: Robj,
    order: &str,
    use_node_labels: bool,
    include_root_edge: bool,
) -> Result<Robj> {
    let request = RDtlRequest::new(
        lambda_d,
        lambda_t,
        lambda_l,
        &origination_probability,
        &transfer_alpha,
        &replacement_transfer,
        require_extant,
    )?;

    let species_tree = rlist_to_flattree(&species_tree_list)?;
    let mut rng = make_rng(&seed)?;

    let (rec_tree, _) = request.simulate_one(&species_tree, true, &mut rng)?;
    flattree_to_ape_phylo(
        &rec_tree.gene_tree,
        order,
        use_node_labels,
        include_root_edge,
    )
}

/// Simulate a batch of DTL gene trees using the per-species model and return ape multiPhylo.
///
/// Reconciliation metadata is not returned. Arguments match `simulate_dtl_batch_ape_r`.
///
/// @export
#[extendr]
fn simulate_dtl_per_species_batch_ape_r(
    species_tree_list: List,
    n: i32,
    lambda_d: Vec<f64>,
    lambda_t: Vec<f64>,
    lambda_l: Vec<f64>,
    origination_probability: Robj,
    transfer_alpha: Robj,
    replacement_transfer: Robj,
    require_extant: bool,
    seed: Robj,
    order: &str,
    use_node_labels: bool,
    include_root_edge: bool,
) -> Result<Robj> {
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

    let species_tree = rlist_to_flattree(&species_tree_list)?;
    let mut rng = make_rng(&seed)?;

    let (rec_trees, _) = request.simulate_many(&species_tree, true, n as usize, &mut rng)?;
    flattrees_to_ape_multiphylo(
        rec_trees.iter().map(|rt| &rt.gene_tree),
        order,
        use_node_labels,
        include_root_edge,
    )
}
