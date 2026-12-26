// DTL simulation R binding functions

// Convert one draw at a time so only the R result lives for the full batch.
// R lists share their species tree until a caller modifies it (copy-on-write).
fn dtl_batch_to_rlist(
    iter: crate::dtl::DtlSimIter<'_, StdRng>,
    species: &FlatTree,
) -> Result<List> {
    let shared = flattree_to_rlist(species);
    let mut families = Vec::with_capacity(iter.size_hint().0);
    for draw in iter {
        let (tree, events) = draw.map_err(|e| Error::Other(e.to_string()))?;
        let family = rectree_to_rlist_with_species(
            species,
            &tree.gene_tree,
            &tree.node_mapping,
            &tree.event_mapping,
            shared.clone(),
        )?;
        family.set_attrib("dtl_events", dtl_events_to_rlist(&events, species))?;
        families.push(family);
    }
    Ok(List::from_values(families))
}

fn dtl_one_to_ape(
    mut iter: crate::dtl::DtlSimIter<'_, StdRng>,
    order: &str,
    use_node_labels: bool,
    include_root_edge: bool,
) -> Result<Robj> {
    let history = iter.next_history().expect("single simulation requested")
        .map_err(|e| Error::Other(e.to_string()))?;
    history_to_ape_phylo(&history, order, use_node_labels, include_root_edge)
}

fn dtl_batch_to_ape(
    mut iter: crate::dtl::DtlSimIter<'_, StdRng>,
    order: &str,
    use_node_labels: bool,
    include_root_edge: bool,
) -> Result<Robj> {
    let mut families = Vec::with_capacity(iter.size_hint().0);
    while let Some(draw) = iter.next_history() {
        let history = draw.map_err(|e| Error::Other(e.to_string()))?;
        families.push(history_to_ape_phylo(
            &history, order, use_node_labels, include_root_edge,
        )?);
    }
    Robj::from(List::from_values(families)).set_class(["multiPhylo"])
}

/// Simulate a single DTL gene tree.
///
/// @param species_tree_list Species tree from simulate_species_tree_r
/// @param lambda_d Duplication rate
/// @param lambda_t Transfer rate
/// @param lambda_l Loss rate
/// @param transfer_alpha Optional distance decay for assortative transfers (NULL = uniform)
/// @param replacement_transfer Optional probability of replacement transfer (NULL = no replacement)
/// @param require_extant If TRUE, retry until a tree with extant genes is produced (default FALSE)
/// @param seed Optional random seed
/// @return A list containing the gene tree data with reconciliation info
/// @export
#[extendr]
fn simulate_dtl_r(
    species_tree_list: List,
    lambda_d: f64,
    lambda_t: f64,
    lambda_l: f64,
    transfer_alpha: Robj,
    replacement_transfer: Robj,
    require_extant: bool,
    seed: Robj,
) -> Result<List> {
    crate::bindings_common::validate_dtl_rates(lambda_d, lambda_t, lambda_l)?;

    let species_tree = rlist_to_flattree(&species_tree_list)?;

    let mut rng = make_rng(&seed)?;

    let alpha = extract_alpha(&transfer_alpha)?;
    let repl = extract_replacement(&replacement_transfer)?;

    let origin_species = species_tree.root;
    let (rec_tree, events) = simulate_dtl(
        &species_tree,
        origin_species,
        lambda_d,
        lambda_t,
        lambda_l,
        alpha,
        repl,
        require_extant,
        &mut rng,
    )
    .map_err(|e| Error::Other(e.to_string()))?;

    let result = rectree_to_rlist(
        &species_tree,
        &rec_tree.gene_tree,
        &rec_tree.node_mapping,
        &rec_tree.event_mapping,
    )?;
    result.set_attrib("dtl_events", dtl_events_to_rlist(&events, &species_tree))?;
    Ok(result)
}

/// Simulate a batch of DTL gene trees efficiently.
///
/// @param species_tree_list Species tree from simulate_species_tree_r
/// @param n Number of gene trees to simulate
/// @param lambda_d Duplication rate
/// @param lambda_t Transfer rate
/// @param lambda_l Loss rate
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
    lambda_d: f64,
    lambda_t: f64,
    lambda_l: f64,
    transfer_alpha: Robj,
    replacement_transfer: Robj,
    require_extant: bool,
    seed: Robj,
) -> Result<List> {
    if n <= 0 {
        return Err("Number of trees must be positive".into());
    }
    crate::bindings_common::validate_dtl_rates(lambda_d, lambda_t, lambda_l)?;

    let species_tree = rlist_to_flattree(&species_tree_list)?;

    let mut rng = make_rng(&seed)?;

    let alpha = extract_alpha(&transfer_alpha)?;
    let repl = extract_replacement(&replacement_transfer)?;

    let origin_species = species_tree.root;
    let iter = simulate_dtl_iter(
        &species_tree,
        origin_species,
        lambda_d,
        lambda_t,
        lambda_l,
        alpha,
        repl,
        n as usize,
        require_extant,
        &mut rng,
    )
    .map_err(|e| Error::Other(e.to_string()))?;

    dtl_batch_to_rlist(iter, &species_tree)
}

/// Simulate a single DTL gene tree using the Zombi-style per-species model.
///
/// In this model, the event rate is proportional to the number of SPECIES
/// with gene copies, NOT the number of gene copies themselves.
///
/// @param species_tree_list Species tree from simulate_species_tree_r
/// @param lambda_d Duplication rate per species per unit time
/// @param lambda_t Transfer rate per species per unit time
/// @param lambda_l Loss rate per species per unit time
/// @param transfer_alpha Optional distance decay for assortative transfers (NULL = uniform)
/// @param replacement_transfer Optional probability of replacement transfer (NULL = no replacement)
/// @param require_extant If TRUE, retry until a tree with extant genes is produced (default FALSE)
/// @param seed Optional random seed
/// @return A list containing the gene tree data with reconciliation info
/// @export
#[extendr]
fn simulate_dtl_per_species_r(
    species_tree_list: List,
    lambda_d: f64,
    lambda_t: f64,
    lambda_l: f64,
    transfer_alpha: Robj,
    replacement_transfer: Robj,
    require_extant: bool,
    seed: Robj,
) -> Result<List> {
    crate::bindings_common::validate_dtl_rates(lambda_d, lambda_t, lambda_l)?;

    let species_tree = rlist_to_flattree(&species_tree_list)?;

    let mut rng = make_rng(&seed)?;

    let alpha = extract_alpha(&transfer_alpha)?;
    let repl = extract_replacement(&replacement_transfer)?;

    let origin_species = species_tree.root;
    let (rec_tree, events) = simulate_dtl_per_species(
        &species_tree,
        origin_species,
        lambda_d,
        lambda_t,
        lambda_l,
        alpha,
        repl,
        require_extant,
        &mut rng,
    )
    .map_err(|e| Error::Other(e.to_string()))?;

    let result = rectree_to_rlist(
        &species_tree,
        &rec_tree.gene_tree,
        &rec_tree.node_mapping,
        &rec_tree.event_mapping,
    )?;
    result.set_attrib("dtl_events", dtl_events_to_rlist(&events, &species_tree))?;
    Ok(result)
}

/// Simulate a batch of DTL gene trees using the Zombi-style per-species model.
///
/// @param species_tree_list Species tree from simulate_species_tree_r
/// @param n Number of gene trees to simulate
/// @param lambda_d Duplication rate per species per unit time
/// @param lambda_t Transfer rate per species per unit time
/// @param lambda_l Loss rate per species per unit time
/// @param transfer_alpha Optional distance decay for assortative transfers (NULL = uniform)
/// @param replacement_transfer Optional probability of replacement transfer (NULL = no replacement)
/// @param require_extant If TRUE, only include trees with extant genes (default FALSE)
/// @param seed Optional random seed
/// @return A list of gene tree lists
/// @export
#[extendr]
fn simulate_dtl_per_species_batch_r(
    species_tree_list: List,
    n: i32,
    lambda_d: f64,
    lambda_t: f64,
    lambda_l: f64,
    transfer_alpha: Robj,
    replacement_transfer: Robj,
    require_extant: bool,
    seed: Robj,
) -> Result<List> {
    if n <= 0 {
        return Err("Number of trees must be positive".into());
    }
    crate::bindings_common::validate_dtl_rates(lambda_d, lambda_t, lambda_l)?;

    let species_tree = rlist_to_flattree(&species_tree_list)?;

    let mut rng = make_rng(&seed)?;

    let alpha = extract_alpha(&transfer_alpha)?;
    let repl = extract_replacement(&replacement_transfer)?;

    let origin_species = species_tree.root;
    let iter = simulate_dtl_per_species_iter(
        &species_tree,
        origin_species,
        lambda_d,
        lambda_t,
        lambda_l,
        alpha,
        repl,
        n as usize,
        require_extant,
        &mut rng,
    )
    .map_err(|e| Error::Other(e.to_string()))?;

    dtl_batch_to_rlist(iter, &species_tree)
}

/// Simulate a single DTL gene tree and return the gene tree directly as an ape phylo object.
///
/// This is the fastest path when only the ape tree topology/branch lengths are needed;
/// reconciliation metadata is not returned.
///
/// @param species_tree_list Species tree from simulate_species_tree_r
/// @param lambda_d Duplication rate
/// @param lambda_t Transfer rate
/// @param lambda_l Loss rate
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
    lambda_d: f64,
    lambda_t: f64,
    lambda_l: f64,
    transfer_alpha: Robj,
    replacement_transfer: Robj,
    require_extant: bool,
    seed: Robj,
    order: &str,
    use_node_labels: bool,
    include_root_edge: bool,
) -> Result<Robj> {
    crate::bindings_common::validate_dtl_rates(lambda_d, lambda_t, lambda_l)?;

    let species_tree = rlist_to_flattree(&species_tree_list)?;
    let mut rng = make_rng(&seed)?;
    let alpha = extract_alpha(&transfer_alpha)?;
    let repl = extract_replacement(&replacement_transfer)?;

    let origin_species = species_tree.root;
    let iter = simulate_dtl_iter(
        &species_tree,
        origin_species,
        lambda_d,
        lambda_t,
        lambda_l,
        alpha,
        repl,
        1,
        require_extant,
        &mut rng,
    )
    .map_err(|e| Error::Other(e.to_string()))?;

    dtl_one_to_ape(
        iter,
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
/// @param lambda_d Duplication rate
/// @param lambda_t Transfer rate
/// @param lambda_l Loss rate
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
    lambda_d: f64,
    lambda_t: f64,
    lambda_l: f64,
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
    crate::bindings_common::validate_dtl_rates(lambda_d, lambda_t, lambda_l)?;

    let species_tree = rlist_to_flattree(&species_tree_list)?;
    let mut rng = make_rng(&seed)?;
    let alpha = extract_alpha(&transfer_alpha)?;
    let repl = extract_replacement(&replacement_transfer)?;

    let origin_species = species_tree.root;
    let iter = simulate_dtl_iter(
        &species_tree,
        origin_species,
        lambda_d,
        lambda_t,
        lambda_l,
        alpha,
        repl,
        n as usize,
        require_extant,
        &mut rng,
    )
    .map_err(|e| Error::Other(e.to_string()))?;

    dtl_batch_to_ape(iter, order, use_node_labels, include_root_edge)
}

/// Simulate a single DTL gene tree using the per-species model and return ape phylo.
///
/// Reconciliation metadata is not returned.
///
/// @export
#[extendr]
fn simulate_dtl_per_species_ape_r(
    species_tree_list: List,
    lambda_d: f64,
    lambda_t: f64,
    lambda_l: f64,
    transfer_alpha: Robj,
    replacement_transfer: Robj,
    require_extant: bool,
    seed: Robj,
    order: &str,
    use_node_labels: bool,
    include_root_edge: bool,
) -> Result<Robj> {
    crate::bindings_common::validate_dtl_rates(lambda_d, lambda_t, lambda_l)?;

    let species_tree = rlist_to_flattree(&species_tree_list)?;
    let mut rng = make_rng(&seed)?;
    let alpha = extract_alpha(&transfer_alpha)?;
    let repl = extract_replacement(&replacement_transfer)?;

    let origin_species = species_tree.root;
    let iter = simulate_dtl_per_species_iter(
        &species_tree,
        origin_species,
        lambda_d,
        lambda_t,
        lambda_l,
        alpha,
        repl,
        1,
        require_extant,
        &mut rng,
    )
    .map_err(|e| Error::Other(e.to_string()))?;

    dtl_one_to_ape(
        iter,
        order,
        use_node_labels,
        include_root_edge,
    )
}

/// Simulate a batch of DTL gene trees using the per-species model and return ape multiPhylo.
///
/// Reconciliation metadata is not returned.
///
/// @export
#[extendr]
fn simulate_dtl_per_species_batch_ape_r(
    species_tree_list: List,
    n: i32,
    lambda_d: f64,
    lambda_t: f64,
    lambda_l: f64,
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
    crate::bindings_common::validate_dtl_rates(lambda_d, lambda_t, lambda_l)?;

    let species_tree = rlist_to_flattree(&species_tree_list)?;
    let mut rng = make_rng(&seed)?;
    let alpha = extract_alpha(&transfer_alpha)?;
    let repl = extract_replacement(&replacement_transfer)?;

    let origin_species = species_tree.root;
    let iter = simulate_dtl_per_species_iter(
        &species_tree,
        origin_species,
        lambda_d,
        lambda_t,
        lambda_l,
        alpha,
        repl,
        n as usize,
        require_extant,
        &mut rng,
    )
    .map_err(|e| Error::Other(e.to_string()))?;

    dtl_batch_to_ape(iter, order, use_node_labels, include_root_edge)
}

/// Simulate a single DTL gene tree using full branch-specific rates.
///
/// `lambda_d`, `lambda_t`, `lambda_l`, and `origination_probability` must each
/// contain one value per species-tree node. Node indices identify branches; the
/// root node index represents the root stem branch.
///
/// @export
#[extendr]
fn simulate_dtl_with_branch_rates_r(
    species_tree_list: List,
    lambda_d: Vec<f64>,
    lambda_t: Vec<f64>,
    lambda_l: Vec<f64>,
    origination_probability: Vec<f64>,
    transfer_alpha: Robj,
    replacement_transfer: Robj,
    require_extant: bool,
    seed: Robj,
) -> Result<List> {
    let species_tree = rlist_to_flattree(&species_tree_list)?;
    let mut rng = make_rng(&seed)?;
    let alpha = extract_alpha(&transfer_alpha)?;
    let repl = extract_replacement(&replacement_transfer)?;
    let branch_rates = make_branch_rates(
        lambda_d,
        lambda_t,
        lambda_l,
        origination_probability,
    )?;

    let (rec_tree, events) = crate::dtl::simulate_dtl_with_branch_rates(
        &species_tree,
        branch_rates,
        alpha,
        repl,
        require_extant,
        &mut rng,
    )
    .map_err(|e| Error::Other(e.to_string()))?;

    let result = rectree_to_rlist(
        &species_tree,
        &rec_tree.gene_tree,
        &rec_tree.node_mapping,
        &rec_tree.event_mapping,
    )?;
    result.set_attrib("dtl_events", dtl_events_to_rlist(&events, &species_tree))?;
    Ok(result)
}

/// Simulate a batch of DTL gene trees using full branch-specific rates.
///
/// @export
#[extendr]
fn simulate_dtl_batch_with_branch_rates_r(
    species_tree_list: List,
    n: i32,
    lambda_d: Vec<f64>,
    lambda_t: Vec<f64>,
    lambda_l: Vec<f64>,
    origination_probability: Vec<f64>,
    transfer_alpha: Robj,
    replacement_transfer: Robj,
    require_extant: bool,
    seed: Robj,
) -> Result<List> {
    if n <= 0 {
        return Err("Number of trees must be positive".into());
    }

    let species_tree = rlist_to_flattree(&species_tree_list)?;
    let mut rng = make_rng(&seed)?;
    let alpha = extract_alpha(&transfer_alpha)?;
    let repl = extract_replacement(&replacement_transfer)?;
    let branch_rates = make_branch_rates(
        lambda_d,
        lambda_t,
        lambda_l,
        origination_probability,
    )?;

    let iter = crate::dtl::simulate_dtl_iter_with_branch_rates(
        &species_tree,
        branch_rates,
        alpha,
        repl,
        n as usize,
        require_extant,
        &mut rng,
    )
    .map_err(|e| Error::Other(e.to_string()))?;

    dtl_batch_to_rlist(iter, &species_tree)
}

/// Simulate a single per-species DTL gene tree using full branch-specific rates.
///
/// @export
#[extendr]
fn simulate_dtl_per_species_with_branch_rates_r(
    species_tree_list: List,
    lambda_d: Vec<f64>,
    lambda_t: Vec<f64>,
    lambda_l: Vec<f64>,
    origination_probability: Vec<f64>,
    transfer_alpha: Robj,
    replacement_transfer: Robj,
    require_extant: bool,
    seed: Robj,
) -> Result<List> {
    let species_tree = rlist_to_flattree(&species_tree_list)?;
    let mut rng = make_rng(&seed)?;
    let alpha = extract_alpha(&transfer_alpha)?;
    let repl = extract_replacement(&replacement_transfer)?;
    let branch_rates = make_branch_rates(
        lambda_d,
        lambda_t,
        lambda_l,
        origination_probability,
    )?;

    let (rec_tree, events) = crate::dtl::simulate_dtl_per_species_with_branch_rates(
        &species_tree,
        branch_rates,
        alpha,
        repl,
        require_extant,
        &mut rng,
    )
    .map_err(|e| Error::Other(e.to_string()))?;

    let result = rectree_to_rlist(
        &species_tree,
        &rec_tree.gene_tree,
        &rec_tree.node_mapping,
        &rec_tree.event_mapping,
    )?;
    result.set_attrib("dtl_events", dtl_events_to_rlist(&events, &species_tree))?;
    Ok(result)
}

/// Simulate a batch of per-species DTL gene trees using full branch-specific rates.
///
/// @export
#[extendr]
fn simulate_dtl_per_species_batch_with_branch_rates_r(
    species_tree_list: List,
    n: i32,
    lambda_d: Vec<f64>,
    lambda_t: Vec<f64>,
    lambda_l: Vec<f64>,
    origination_probability: Vec<f64>,
    transfer_alpha: Robj,
    replacement_transfer: Robj,
    require_extant: bool,
    seed: Robj,
) -> Result<List> {
    if n <= 0 {
        return Err("Number of trees must be positive".into());
    }

    let species_tree = rlist_to_flattree(&species_tree_list)?;
    let mut rng = make_rng(&seed)?;
    let alpha = extract_alpha(&transfer_alpha)?;
    let repl = extract_replacement(&replacement_transfer)?;
    let branch_rates = make_branch_rates(
        lambda_d,
        lambda_t,
        lambda_l,
        origination_probability,
    )?;

    let iter = crate::dtl::simulate_dtl_per_species_iter_with_branch_rates(
        &species_tree,
        branch_rates,
        alpha,
        repl,
        n as usize,
        require_extant,
        &mut rng,
    )
    .map_err(|e| Error::Other(e.to_string()))?;

    dtl_batch_to_rlist(iter, &species_tree)
}

/// Simulate a DTL gene tree with full branch-specific rates and return ape phylo.
///
/// @export
#[extendr]
fn simulate_dtl_ape_with_branch_rates_r(
    species_tree_list: List,
    lambda_d: Vec<f64>,
    lambda_t: Vec<f64>,
    lambda_l: Vec<f64>,
    origination_probability: Vec<f64>,
    transfer_alpha: Robj,
    replacement_transfer: Robj,
    require_extant: bool,
    seed: Robj,
    order: &str,
    use_node_labels: bool,
    include_root_edge: bool,
) -> Result<Robj> {
    let species_tree = rlist_to_flattree(&species_tree_list)?;
    let mut rng = make_rng(&seed)?;
    let alpha = extract_alpha(&transfer_alpha)?;
    let repl = extract_replacement(&replacement_transfer)?;
    let branch_rates = make_branch_rates(
        lambda_d,
        lambda_t,
        lambda_l,
        origination_probability,
    )?;

    let iter = crate::dtl::simulate_dtl_iter_with_branch_rates(
        &species_tree,
        branch_rates,
        alpha,
        repl,
        1,
        require_extant,
        &mut rng,
    )
    .map_err(|e| Error::Other(e.to_string()))?;

    dtl_one_to_ape(
        iter,
        order,
        use_node_labels,
        include_root_edge,
    )
}

/// Simulate a DTL batch with full branch-specific rates and return ape multiPhylo.
///
/// @export
#[extendr]
fn simulate_dtl_batch_ape_with_branch_rates_r(
    species_tree_list: List,
    n: i32,
    lambda_d: Vec<f64>,
    lambda_t: Vec<f64>,
    lambda_l: Vec<f64>,
    origination_probability: Vec<f64>,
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

    let species_tree = rlist_to_flattree(&species_tree_list)?;
    let mut rng = make_rng(&seed)?;
    let alpha = extract_alpha(&transfer_alpha)?;
    let repl = extract_replacement(&replacement_transfer)?;
    let branch_rates = make_branch_rates(
        lambda_d,
        lambda_t,
        lambda_l,
        origination_probability,
    )?;

    let iter = crate::dtl::simulate_dtl_iter_with_branch_rates(
        &species_tree,
        branch_rates,
        alpha,
        repl,
        n as usize,
        require_extant,
        &mut rng,
    )
    .map_err(|e| Error::Other(e.to_string()))?;

    dtl_batch_to_ape(iter, order, use_node_labels, include_root_edge)
}

/// Simulate a per-species DTL gene tree with full branch-specific rates and return ape phylo.
///
/// @export
#[extendr]
fn simulate_dtl_per_species_ape_with_branch_rates_r(
    species_tree_list: List,
    lambda_d: Vec<f64>,
    lambda_t: Vec<f64>,
    lambda_l: Vec<f64>,
    origination_probability: Vec<f64>,
    transfer_alpha: Robj,
    replacement_transfer: Robj,
    require_extant: bool,
    seed: Robj,
    order: &str,
    use_node_labels: bool,
    include_root_edge: bool,
) -> Result<Robj> {
    let species_tree = rlist_to_flattree(&species_tree_list)?;
    let mut rng = make_rng(&seed)?;
    let alpha = extract_alpha(&transfer_alpha)?;
    let repl = extract_replacement(&replacement_transfer)?;
    let branch_rates = make_branch_rates(
        lambda_d,
        lambda_t,
        lambda_l,
        origination_probability,
    )?;

    let iter = crate::dtl::simulate_dtl_per_species_iter_with_branch_rates(
        &species_tree,
        branch_rates,
        alpha,
        repl,
        1,
        require_extant,
        &mut rng,
    )
    .map_err(|e| Error::Other(e.to_string()))?;

    dtl_one_to_ape(
        iter,
        order,
        use_node_labels,
        include_root_edge,
    )
}

/// Simulate a per-species DTL batch with full branch-specific rates and return ape multiPhylo.
///
/// @export
#[extendr]
fn simulate_dtl_per_species_batch_ape_with_branch_rates_r(
    species_tree_list: List,
    n: i32,
    lambda_d: Vec<f64>,
    lambda_t: Vec<f64>,
    lambda_l: Vec<f64>,
    origination_probability: Vec<f64>,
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

    let species_tree = rlist_to_flattree(&species_tree_list)?;
    let mut rng = make_rng(&seed)?;
    let alpha = extract_alpha(&transfer_alpha)?;
    let repl = extract_replacement(&replacement_transfer)?;
    let branch_rates = make_branch_rates(
        lambda_d,
        lambda_t,
        lambda_l,
        origination_probability,
    )?;

    let iter = crate::dtl::simulate_dtl_per_species_iter_with_branch_rates(
        &species_tree,
        branch_rates,
        alpha,
        repl,
        n as usize,
        require_extant,
        &mut rng,
    )
    .map_err(|e| Error::Other(e.to_string()))?;

    dtl_batch_to_ape(iter, order, use_node_labels, include_root_edge)
}
