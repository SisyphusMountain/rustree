use crate::error::RustreeError;
use crate::node::gene_forest::GeneForest;
use crate::node::{map_node_indices_by_topology, FlatTree, RecTree};
/// ALERax integration module for gene tree reconciliation
///
/// This module provides functionality to call the external ALERax tool
/// for reconciling gene trees with species trees and parsing the results.
use std::collections::{HashMap, HashSet};
use std::fs;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::Arc;

const MIN_ALERAX_LEAVES: usize = 4;

/// Configuration for ALERax reconciliation
pub struct AleRaxConfig {
    pub species_tree_path: PathBuf,
    pub families: Vec<GeneFamily>,
    pub families_file_path: PathBuf,
    pub output_dir: PathBuf,
    pub num_samples: usize,
    pub model_parametrization: ModelType,
    pub gene_tree_rooting: Option<String>,
    pub seed: Option<u64>,
    pub alerax_path: String,
}

/// Options shared by every high-level ALERax reconciliation entry point.
///
/// Keeping these together prevents language bindings from rebuilding the
/// execution pipeline (working-directory lifetime, input preparation, result
/// parsing and species-name restoration) independently.
#[derive(Clone)]
pub struct AleRaxReconciliationOptions {
    pub output_dir: Option<PathBuf>,
    pub num_samples: usize,
    pub model: ModelType,
    pub gene_tree_rooting: Option<String>,
    pub seed: Option<u64>,
    pub alerax_path: String,
    pub keep_output: bool,
}

/// Model parametrization type for ALERax
#[derive(Clone, Copy)]
pub enum ModelType {
    PerFamily,
    Global,
}

impl ModelType {
    fn as_str(&self) -> &str {
        match self {
            ModelType::PerFamily => "PER-FAMILY",
            ModelType::Global => "GLOBAL",
        }
    }
}

/// Gene family definition
#[derive(Clone)]
pub struct GeneFamily {
    pub name: String,
    pub gene_tree_path: PathBuf,
    pub gene_tree_newick: String,
}

/// Summary statistics for reconciliation events
#[derive(Clone, Debug)]
pub struct ReconciliationStatistics {
    /// Mean event counts across all samples
    pub mean_event_counts: EventCounts,
    /// Mean transfers between species pairs (source -> destination -> count)
    pub mean_transfers: HashMap<String, HashMap<String, f64>>,
    /// Mean events per species node (species -> event type -> count)
    pub events_per_species: HashMap<String, EventCounts>,
}

/// Event counts for reconciliation
#[derive(Clone, Debug, Default)]
pub struct EventCounts {
    pub speciations: f64,
    pub speciation_losses: f64,
    pub duplications: f64,
    pub duplication_losses: f64,
    pub transfers: f64,
    pub transfer_losses: f64,
    pub losses: f64,
    pub leaves: f64,
}

impl std::ops::AddAssign for EventCounts {
    fn add_assign(&mut self, rhs: Self) {
        self.speciations += rhs.speciations;
        self.speciation_losses += rhs.speciation_losses;
        self.duplications += rhs.duplications;
        self.duplication_losses += rhs.duplication_losses;
        self.transfers += rhs.transfers;
        self.transfer_losses += rhs.transfer_losses;
        self.losses += rhs.losses;
        self.leaves += rhs.leaves;
    }
}

impl EventCounts {
    /// Multiply every count by `by`.
    ///
    /// Totals become means with `scaled(1.0 / n_samples)`.
    fn scaled(self, by: f64) -> Self {
        EventCounts {
            speciations: self.speciations * by,
            speciation_losses: self.speciation_losses * by,
            duplications: self.duplications * by,
            duplication_losses: self.duplication_losses * by,
            transfers: self.transfers * by,
            transfer_losses: self.transfer_losses * by,
            losses: self.losses * by,
            leaves: self.leaves * by,
        }
    }
}

/// Result of ALERax reconciliation for one family
pub struct AleRaxFamilyResult {
    pub family_name: String,
    pub reconciled_trees: Vec<RecTree>,
    pub duplication_rate: f64,
    pub loss_rate: f64,
    pub transfer_rate: f64,
    pub likelihood: f64,
    pub statistics: ReconciliationStatistics,
}

/// A gene family skipped before ALERax execution.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SkippedAleRaxFamily {
    pub family_name: String,
    pub leaf_count: usize,
    pub species_count: usize,
    pub reason: String,
}

/// Gene trees partitioned into ALERax-eligible inputs and skipped families.
pub type AleRaxGeneTreePartition = (Vec<(String, String)>, Vec<SkippedAleRaxFamily>);

/// A row from ALERax's meanSpeciesEventCounts.txt or totalSpeciesEventCounts.txt.
///
/// Represents the mean event counts for one species node across all
/// reconciliation samples.
#[derive(Clone, Debug)]
pub struct SpeciesEventRow {
    pub species_label: String,
    pub speciations: f64,
    pub duplications: f64,
    pub losses: f64,
    pub transfers: f64,
    pub presence: f64,
    pub origination: f64,
    pub copies: f64,
    pub singletons: f64,
    pub transfers_to: f64,
}

/// A transfer row from ALERax's totalTransfers.txt or meanTransfers.txt.
#[derive(Clone, Debug)]
pub struct TransferRow {
    pub source: String,
    pub destination: String,
    pub count: f64,
}

/// Full result of reconciling a GeneForest with ALERax.
///
/// Contains per-family results plus aggregate statistics across all families.
pub struct AleRaxForestResult {
    /// Per-family results (family_name -> result)
    pub family_results: HashMap<String, AleRaxFamilyResult>,
    /// Per-family mean species event counts (family_name -> `Vec<SpeciesEventRow>`)
    pub mean_species_event_counts: HashMap<String, Vec<SpeciesEventRow>>,
    /// Aggregate species event counts across all families
    pub total_species_event_counts: Vec<SpeciesEventRow>,
    /// Aggregate transfers across all families
    pub total_transfers: Vec<TransferRow>,
    /// The output directory (if keep_output=true)
    pub output_dir: Option<PathBuf>,
    /// Families skipped before ALERax because they do not meet ALERax input requirements.
    pub skipped_families: Vec<SkippedAleRaxFamily>,
}

/// Check if ALERax is installed and accessible
///
/// ALERax has no `--version`, so `--help` stands in. Two things are checked,
/// not one: that the binary can be executed at all, and that it exits
/// successfully. Without the second check any same-named binary on `PATH`
/// passes for ALERax and the failure only surfaces much later, as missing
/// output files. `stdin` is closed explicitly so a binary that ignores
/// `--help` and reads stdin cannot block the caller.
fn check_alerax_installed(alerax_path: &str) -> Result<(), RustreeError> {
    let output = Command::new(alerax_path)
        .arg("--help")
        .stdin(Stdio::null())
        .output()
        .map_err(|_| {
            RustreeError::ExternalTool(format!(
                "ALERax not found at '{}'. Please install ALERax:
  conda install -c bioconda alerax
  or download from: https://github.com/BenoitMorel/AleRax",
                alerax_path
            ))
        })?;

    if !output.status.success() {
        return Err(RustreeError::ExternalTool(format!(
            "'{}' is executable but exited with status {:?} when run with --help, \
             so it does not look like a working ALERax. Check that the path points at \
             the ALERax binary.\nStderr:\n{}",
            alerax_path,
            output.status.code(),
            String::from_utf8_lossy(&output.stderr)
        )));
    }

    Ok(())
}

/// Extract species name from gene name (format: species_geneid)
fn extract_species_from_gene_name(gene_name: &str) -> String {
    gene_name.split('_').next().unwrap_or(gene_name).to_string()
}

fn inspect_gene_tree_for_alerax(
    species_leaf_names: &HashSet<String>,
    family_name: &str,
    newick: &str,
) -> Result<Option<SkippedAleRaxFamily>, RustreeError> {
    let parseable_newick = if newick.ends_with(';') {
        newick.to_string()
    } else {
        format!("{newick};")
    };
    let gene_tree = crate::newick::parse_newick(&parseable_newick).map_err(|e| {
        RustreeError::Parse(format!(
            "Failed to parse gene tree '{}': {}",
            family_name, e
        ))
    })?;

    let gene_leaf_species: Vec<String> = gene_tree
        .nodes
        .iter()
        .filter(|n| n.left_child.is_none() && n.right_child.is_none())
        .map(|n| extract_species_from_gene_name(&n.name))
        .collect();

    let leaf_count = gene_leaf_species.len();
    let unique_species: HashSet<String> = gene_leaf_species.into_iter().collect();
    let species_count = unique_species.len();

    let mut unmapped: Vec<String> = unique_species
        .iter()
        .filter(|name| !species_leaf_names.contains(*name))
        .cloned()
        .collect();
    unmapped.sort();

    if !unmapped.is_empty() {
        return Err(RustreeError::Validation(format!(
            "Gene tree '{}' has leaves not in species tree: {:?}",
            family_name, unmapped
        )));
    }

    if leaf_count < MIN_ALERAX_LEAVES || species_count < MIN_ALERAX_LEAVES {
        let reason = match (
            leaf_count < MIN_ALERAX_LEAVES,
            species_count < MIN_ALERAX_LEAVES,
        ) {
            (true, true) => format!(
                "Gene tree has only {} leaves and covers only {} species; ALERax requires at least {} of each",
                leaf_count, species_count, MIN_ALERAX_LEAVES
            ),
            (true, false) => format!(
                "Gene tree has only {} leaves; ALERax requires at least {}",
                leaf_count, MIN_ALERAX_LEAVES
            ),
            (false, true) => format!(
                "Gene tree covers only {} species; ALERax requires at least {}",
                species_count, MIN_ALERAX_LEAVES
            ),
            (false, false) => unreachable!(),
        };

        return Ok(Some(SkippedAleRaxFamily {
            family_name: family_name.to_string(),
            leaf_count,
            species_count,
            reason,
        }));
    }

    Ok(None)
}

pub fn partition_gene_trees_for_alerax(
    species_tree: &FlatTree,
    gene_trees: &[(String, String)],
) -> Result<AleRaxGeneTreePartition, RustreeError> {
    let species_leaf_names: HashSet<String> = species_tree
        .nodes
        .iter()
        .filter(|n| n.left_child.is_none() && n.right_child.is_none())
        .map(|n| n.name.clone())
        .collect();

    if species_leaf_names.is_empty() {
        return Err(RustreeError::Validation(
            "Species tree has no leaves".to_string(),
        ));
    }

    let mut eligible = Vec::new();
    let mut skipped = Vec::new();

    for (family_name, newick) in gene_trees {
        match inspect_gene_tree_for_alerax(&species_leaf_names, family_name, newick)? {
            Some(skip) => skipped.push(skip),
            None => eligible.push((family_name.clone(), newick.clone())),
        }
    }

    Ok((eligible, skipped))
}

/// Partition families into ALERax-eligible and skipped, warn about the skipped
/// ones, and return the eligible names as a set ready for `retain`.
///
/// Shared by `run_alerax` and `reconcile_gene_trees`, which both need the same
/// partition, the same warning and the same name set.
fn select_eligible_families(
    species_tree: &FlatTree,
    family_inputs: &[(String, String)],
) -> Result<(HashSet<String>, Vec<SkippedAleRaxFamily>), RustreeError> {
    let (eligible_inputs, skipped_families) =
        partition_gene_trees_for_alerax(species_tree, family_inputs)?;

    if !skipped_families.is_empty() {
        log::warn!(
            "Skipping {} ALERax gene families that do not meet minimum size requirements: {}",
            skipped_families.len(),
            format_skipped_families(&skipped_families)
        );
    }

    let eligible_names = eligible_inputs
        .into_iter()
        .map(|(family_name, _)| family_name)
        .collect();
    Ok((eligible_names, skipped_families))
}

fn format_skipped_families(skipped: &[SkippedAleRaxFamily]) -> String {
    skipped
        .iter()
        .map(|family| {
            format!(
                "{} (leaves={}, species={})",
                family.family_name, family.leaf_count, family.species_count
            )
        })
        .collect::<Vec<_>>()
        .join(", ")
}

/// Create families.txt file in ALERax format
fn create_families_file(families: &[GeneFamily]) -> String {
    let mut content = String::from("[FAMILIES]\n");
    for family in families {
        content.push_str(&format!("- {}\n", family.name));
        content.push_str(&format!(
            "gene_tree = {}\n",
            family.gene_tree_path.display()
        ));
    }
    content
}

/// Prepare ALERax input files
fn prepare_alerax_input(
    config: &AleRaxConfig,
    species_tree_newick: &str,
) -> Result<(), RustreeError> {
    // Write species tree to file (ensure it ends with semicolon)
    let species_newick = if species_tree_newick.ends_with(';') {
        species_tree_newick.to_string()
    } else {
        format!("{species_tree_newick};")
    };

    fs::write(&config.species_tree_path, species_newick).map_err(|e| {
        RustreeError::ExternalTool(format!("Failed to write species tree file: {}", e))
    })?;

    // Write each gene tree to file (ensure they end with semicolon)
    for family in &config.families {
        let gene_newick = if family.gene_tree_newick.ends_with(';') {
            family.gene_tree_newick.clone()
        } else {
            format!("{};", family.gene_tree_newick)
        };

        fs::write(&family.gene_tree_path, gene_newick).map_err(|e| {
            RustreeError::ExternalTool(format!(
                "Failed to write gene tree for family '{}': {}",
                family.name, e
            ))
        })?;
    }

    // Create families.txt file
    let families_txt = create_families_file(&config.families);
    fs::write(&config.families_file_path, families_txt)
        .map_err(|e| RustreeError::ExternalTool(format!("Failed to write families file: {}", e)))?;

    Ok(())
}

/// Build ALERax command
fn build_alerax_command(config: &AleRaxConfig) -> Command {
    let mut cmd = Command::new(&config.alerax_path);

    cmd.arg("-s").arg(&config.species_tree_path);
    cmd.arg("-f").arg(&config.families_file_path);
    cmd.arg("-p").arg(&config.output_dir);
    cmd.arg("--model-parametrization")
        .arg(config.model_parametrization.as_str());
    cmd.arg("--gene-tree-samples")
        .arg(config.num_samples.to_string());

    if let Some(ref rooting) = config.gene_tree_rooting {
        cmd.arg("--gene-tree-rooting").arg(rooting);
    }

    if let Some(seed) = config.seed {
        cmd.arg("--seed").arg(seed.to_string());
    }

    cmd
}

/// Parse ALERax rates file (D L T)
fn parse_rates_file(path: &Path) -> Result<(f64, f64, f64), RustreeError> {
    let content = fs::read_to_string(path)
        .map_err(|e| RustreeError::ExternalTool(format!("Failed to read rates file: {}", e)))?;

    let lines: Vec<&str> = content.lines().collect();
    if lines.len() < 2 {
        return Err(RustreeError::Parse(
            "Invalid rates file format (expected at least 2 lines)".to_string(),
        ));
    }

    // Line 1: "D L T"
    // Line 2: "0.098 1e-10 0.066"
    let values: Vec<&str> = lines[1].split_whitespace().collect();
    if values.len() != 3 {
        return Err(RustreeError::Parse(format!(
            "Expected 3 rate values, found {}",
            values.len()
        )));
    }

    let d = values[0].parse().map_err(|_| {
        RustreeError::Parse(format!("Failed to parse duplication rate: {}", values[0]))
    })?;
    let l = values[1]
        .parse()
        .map_err(|_| RustreeError::Parse(format!("Failed to parse loss rate: {}", values[1])))?;
    let t = values[2].parse().map_err(|_| {
        RustreeError::Parse(format!("Failed to parse transfer rate: {}", values[2]))
    })?;

    Ok((d, l, t))
}

/// Parse ALERax per-family likelihoods file
fn parse_likelihoods_file(path: &Path) -> Result<HashMap<String, f64>, RustreeError> {
    let content = fs::read_to_string(path).map_err(|e| {
        RustreeError::ExternalTool(format!("Failed to read likelihoods file: {}", e))
    })?;

    let mut likelihoods = HashMap::new();
    for line in content.lines() {
        let parts: Vec<&str> = line.split_whitespace().collect();
        if parts.len() == 2 {
            let family_name = parts[0].to_string();
            let likelihood = parts[1].parse().map_err(|_| {
                RustreeError::Parse(format!(
                    "Failed to parse likelihood for family {}",
                    family_name
                ))
            })?;
            likelihoods.insert(family_name, likelihood);
        }
    }

    Ok(likelihoods)
}

/// Parse ALERax eventCounts file for a single sample
fn parse_event_counts_file(path: &Path) -> Result<EventCounts, RustreeError> {
    let content = fs::read_to_string(path).map_err(|e| {
        RustreeError::ExternalTool(format!("Failed to read eventCounts file: {}", e))
    })?;

    let mut counts = EventCounts::default();

    for line in content.lines() {
        let parts: Vec<&str> = line.split(':').collect();
        if parts.len() == 2 {
            let event_type = parts[0].trim();
            let count: f64 = parts[1].trim().parse().map_err(|_| {
                RustreeError::Parse(format!("Failed to parse count for {}", event_type))
            })?;

            match event_type {
                "S" => counts.speciations = count,
                "SL" => counts.speciation_losses = count,
                "D" => counts.duplications = count,
                "DL" => counts.duplication_losses = count,
                "T" => counts.transfers = count,
                "TL" => counts.transfer_losses = count,
                "L" => counts.losses = count,
                "Leaf" => counts.leaves = count,
                _ => {} // Ignore unknown event types
            }
        }
    }

    Ok(counts)
}

/// Parse ALERax transfers file for a single sample
fn parse_transfers_file(
    path: &Path,
) -> Result<HashMap<String, HashMap<String, f64>>, RustreeError> {
    let content = fs::read_to_string(path)
        .map_err(|e| RustreeError::ExternalTool(format!("Failed to read transfers file: {}", e)))?;

    let mut transfers: HashMap<String, HashMap<String, f64>> = HashMap::new();

    for line in content.lines() {
        let line = line.trim();
        if line.is_empty() {
            continue;
        }

        let parts: Vec<&str> = line.split_whitespace().collect();
        if parts.len() == 3 {
            let source = parts[0].to_string();
            let destination = parts[1].to_string();
            let count: f64 = parts[2].parse().map_err(|_| {
                RustreeError::Parse(format!("Failed to parse transfer count in line: {}", line))
            })?;

            transfers
                .entry(source)
                .or_default()
                .insert(destination, count);
        }
    }

    Ok(transfers)
}

/// Compute events per species from a reconciled tree
fn compute_events_per_species(rec_tree: &RecTree) -> HashMap<String, EventCounts> {
    use crate::node::Event;

    let mut species_events: HashMap<String, EventCounts> = HashMap::new();

    // Traverse all nodes in the reconciled tree
    for i in 0..rec_tree.gene_tree.nodes.len() {
        // Get the species node this gene node maps to
        let species_idx = match rec_tree.node_mapping[i] {
            Some(idx) => idx,
            None => continue, // skip unmapped nodes
        };
        let species_node = &rec_tree.species_tree.nodes[species_idx];
        let species_name = species_node.name.clone();

        // Get or create event counts for this species
        let counts = species_events.entry(species_name).or_default();

        // Increment count based on event type
        match rec_tree.event_mapping[i] {
            Event::Speciation => counts.speciations += 1.0,
            Event::Duplication => counts.duplications += 1.0,
            Event::Transfer => counts.transfers += 1.0,
            Event::Loss => counts.losses += 1.0,
            Event::Leaf => counts.leaves += 1.0,
        }
    }

    species_events
}

/// Parse every per-sample artefact ALERax wrote for one family.
///
/// ALERax writes three files per sample: `_sample_N.xml`, `_eventCounts_N.txt`
/// and `_transfers_N.txt`. All three are read in a single pass, so the samples
/// behind the numerator of a mean are exactly the samples behind its
/// denominator. Summing 60 of 100 eventCounts files and dividing by the 100 XML
/// samples that were found understates every statistic by 40% with nothing in
/// the result to say so.
///
/// ALERax legitimately produces fewer samples than requested, so an incomplete
/// sample is skipped — excluded from the totals *and* the divisor — and logged
/// as a warning. Only a family with no complete sample at all is an error.
fn parse_family_samples(
    output_dir: &Path,
    family_name: &str,
    num_samples: usize,
) -> Result<(Vec<RecTree>, ReconciliationStatistics), RustreeError> {
    let reconciliation_dir = output_dir.join("reconciliations").join("all");

    let mut reconciled_trees: Vec<RecTree> = Vec::new();
    let mut total_counts = EventCounts::default();
    let mut transfer_totals: HashMap<String, HashMap<String, f64>> = HashMap::new();
    let mut incomplete: Vec<String> = Vec::new();

    for sample_idx in 0..num_samples {
        let xml_path =
            reconciliation_dir.join(format!("{}_sample_{}.xml", family_name, sample_idx));
        let event_counts_path =
            reconciliation_dir.join(format!("{}_eventCounts_{}.txt", family_name, sample_idx));
        let transfers_path =
            reconciliation_dir.join(format!("{}_transfers_{}.txt", family_name, sample_idx));

        let mut absent: Vec<String> = [&xml_path, &event_counts_path, &transfers_path]
            .iter()
            .filter(|path| !path.exists())
            .map(|path| {
                path.file_name()
                    .map(|name| name.to_string_lossy().into_owned())
                    .unwrap_or_else(|| path.display().to_string())
            })
            .collect();
        // A zero-byte eventCounts file parses to all-zero counts, which would
        // drag the mean down exactly as a missing file used to. An empty
        // transfers file, by contrast, legitimately means "no transfers".
        if absent.is_empty()
            && event_counts_path
                .metadata()
                .map(|m| m.len() == 0)
                .unwrap_or(false)
        {
            absent.push(format!(
                "{} (present but empty)",
                event_counts_path
                    .file_name()
                    .map(|name| name.to_string_lossy().into_owned())
                    .unwrap_or_else(|| event_counts_path.display().to_string())
            ));
        }
        if !absent.is_empty() {
            incomplete.push(format!(
                "sample {} (missing {})",
                sample_idx,
                absent.join(", ")
            ));
            continue;
        }

        let xml_path_str = xml_path.to_str().ok_or_else(|| {
            RustreeError::ExternalTool(format!(
                "ALERax sample path for family '{}' sample {} is not valid UTF-8: {}",
                family_name,
                sample_idx,
                xml_path.display()
            ))
        })?;
        let rec_tree = RecTree::from_xml_file(xml_path_str).map_err(|e| {
            RustreeError::Parse(format!(
                "Failed to parse RecPhyloXML for family '{}' sample {}: {}",
                family_name, sample_idx, e
            ))
        })?;
        reconciled_trees.push(rec_tree);

        total_counts += parse_event_counts_file(&event_counts_path)?;

        for (source, destinations) in parse_transfers_file(&transfers_path)? {
            let by_destination = transfer_totals.entry(source).or_default();
            for (destination, count) in destinations {
                *by_destination.entry(destination).or_insert(0.0) += count;
            }
        }
    }

    if !incomplete.is_empty() {
        log::warn!(
            "ALERax produced {} of the {} reconciliation samples requested for family '{}'. \
             Statistics are means over the {} complete samples that were read; the incomplete \
             ones are excluded from both the totals and the divisor. Look in {} for a \
             partially written or interrupted run. Incomplete samples: {}.",
            reconciled_trees.len(),
            num_samples,
            family_name,
            reconciled_trees.len(),
            reconciliation_dir.display(),
            summarize_incomplete_samples(&incomplete)
        );
    }

    let found = reconciled_trees.len();
    if found == 0 {
        return Err(RustreeError::ExternalTool(format!(
            "No complete reconciliation samples were found for family '{}' ({} requested). \
             Look in {} for a failed or interrupted run.",
            family_name,
            num_samples,
            reconciliation_dir.display()
        )));
    }
    let scale = 1.0 / found as f64;

    let mut mean_transfers: HashMap<String, HashMap<String, f64>> = HashMap::new();
    for (source, destinations) in transfer_totals {
        let by_destination = mean_transfers.entry(source).or_default();
        for (destination, total) in destinations {
            by_destination.insert(destination, total * scale);
        }
    }

    let mut species_event_totals: HashMap<String, EventCounts> = HashMap::new();
    for rec_tree in &reconciled_trees {
        for (species, counts) in compute_events_per_species(rec_tree) {
            *species_event_totals.entry(species).or_default() += counts;
        }
    }
    let events_per_species = species_event_totals
        .into_iter()
        .map(|(species, totals)| (species, totals.scaled(scale)))
        .collect();

    let statistics = ReconciliationStatistics {
        mean_event_counts: total_counts.scaled(scale),
        mean_transfers,
        events_per_species,
    };

    Ok((reconciled_trees, statistics))
}

/// Render the missing-sample list for an error message, capped so that a run
/// that produced nothing does not print one line per requested sample.
fn summarize_incomplete_samples(incomplete: &[String]) -> String {
    const MAX_LISTED: usize = 10;
    if incomplete.len() <= MAX_LISTED {
        return incomplete.join("; ");
    }
    format!(
        "{}; and {} more",
        incomplete[..MAX_LISTED].join("; "),
        incomplete.len() - MAX_LISTED
    )
}

/// Parse ALERax reconciliation samples
fn parse_alerax_results(
    output_dir: &Path,
    families: &[GeneFamily],
    num_samples: usize,
) -> Result<HashMap<String, AleRaxFamilyResult>, RustreeError> {
    let mut results = HashMap::new();

    // Parse likelihoods file once
    let likelihoods_path = output_dir.join("per_fam_likelihoods.txt");
    let likelihoods = parse_likelihoods_file(&likelihoods_path)?;

    for family in families {
        // Parse rates
        let rates_path = output_dir
            .join("model_parameters")
            .join(format!("{}_rates.txt", family.name));
        let (d, l, t) = parse_rates_file(&rates_path)?;

        // Parse the reconciliation samples and the statistics derived from them
        let (reconciled_trees, statistics) =
            parse_family_samples(output_dir, &family.name, num_samples)?;

        let likelihood = likelihoods.get(&family.name).copied().ok_or_else(|| {
            RustreeError::Parse(format!("No likelihood found for family '{}'", family.name))
        })?;

        results.insert(
            family.name.clone(),
            AleRaxFamilyResult {
                family_name: family.name.clone(),
                reconciled_trees,
                duplication_rate: d,
                loss_rate: l,
                transfer_rate: t,
                likelihood,
                statistics,
            },
        );
    }

    Ok(results)
}

/// Run ALERax and return reconciliation results
pub fn run_alerax(
    config: AleRaxConfig,
    species_tree_newick: &str,
) -> Result<HashMap<String, AleRaxFamilyResult>, RustreeError> {
    let parseable_species_newick = if species_tree_newick.ends_with(';') {
        species_tree_newick.to_string()
    } else {
        format!("{species_tree_newick};")
    };
    let species_tree = crate::newick::parse_newick(&parseable_species_newick).map_err(|e| {
        RustreeError::Parse(format!(
            "Failed to parse species tree for ALERax validation: {}",
            e
        ))
    })?;
    let family_inputs: Vec<(String, String)> = config
        .families
        .iter()
        .map(|family| (family.name.clone(), family.gene_tree_newick.clone()))
        .collect();
    let (eligible_names, _skipped_families) =
        select_eligible_families(&species_tree, &family_inputs)?;

    if eligible_names.is_empty() {
        return Ok(HashMap::new());
    }

    // `config` is owned, so the eligible families can be kept in place rather
    // than rebuilt field by field.
    let mut config = config;
    config
        .families
        .retain(|family| eligible_names.contains(&family.name));

    // Installation check, input preparation, execution and the exit-status and
    // output-directory checks all live in run_alerax_streaming; this path gets
    // its progress logging and its bounded output buffering for free.
    run_alerax_streaming(&config, species_tree_newick)?;

    // Parse results
    parse_alerax_results(&config.output_dir, &config.families, config.num_samples).map_err(|e| {
        RustreeError::ExternalTool(format!(
            "{}.\n\nALERax output directory: {}",
            e,
            config.output_dir.display()
        ))
    })
}

/// Parse ALERax meanSpeciesEventCounts.txt or totalSpeciesEventCounts.txt.
///
/// Format: CSV with header
/// `species_label, speciations, duplications, losses, transfers, presence, origination, copies, singletons, transfers_to`
fn parse_species_event_counts_file(path: &Path) -> Result<Vec<SpeciesEventRow>, RustreeError> {
    let content = fs::read_to_string(path).map_err(|e| {
        RustreeError::ExternalTool(format!(
            "Failed to read species event counts file '{}': {}",
            path.display(),
            e
        ))
    })?;

    let mut rows = Vec::new();
    let mut lines = content.lines();

    // Skip header line
    let _header = lines.next().ok_or_else(|| {
        RustreeError::Parse(format!(
            "Empty species event counts file: {}",
            path.display()
        ))
    })?;

    for line in lines {
        let line = line.trim();
        if line.is_empty() {
            continue;
        }

        let parts: Vec<&str> = line.split(',').map(|s| s.trim()).collect();
        if parts.len() < 10 {
            return Err(RustreeError::Parse(format!(
                "Expected 10 columns in species event counts, got {}: {}",
                parts.len(),
                line
            )));
        }

        rows.push(SpeciesEventRow {
            species_label: parts[0].to_string(),
            speciations: parts[1].parse().map_err(|_| {
                RustreeError::Parse(format!("Bad speciations value: '{}'", parts[1]))
            })?,
            duplications: parts[2].parse().map_err(|_| {
                RustreeError::Parse(format!("Bad duplications value: '{}'", parts[2]))
            })?,
            losses: parts[3]
                .parse()
                .map_err(|_| RustreeError::Parse(format!("Bad losses value: '{}'", parts[3])))?,
            transfers: parts[4]
                .parse()
                .map_err(|_| RustreeError::Parse(format!("Bad transfers value: '{}'", parts[4])))?,
            presence: parts[5]
                .parse()
                .map_err(|_| RustreeError::Parse(format!("Bad presence value: '{}'", parts[5])))?,
            origination: parts[6].parse().map_err(|_| {
                RustreeError::Parse(format!("Bad origination value: '{}'", parts[6]))
            })?,
            copies: parts[7]
                .parse()
                .map_err(|_| RustreeError::Parse(format!("Bad copies value: '{}'", parts[7])))?,
            singletons: parts[8].parse().map_err(|_| {
                RustreeError::Parse(format!("Bad singletons value: '{}'", parts[8]))
            })?,
            transfers_to: parts[9].parse().map_err(|_| {
                RustreeError::Parse(format!("Bad transfers_to value: '{}'", parts[9]))
            })?,
        });
    }

    Ok(rows)
}

/// Parse ALERax totalTransfers.txt or meanTransfers.txt.
///
/// Format: space-separated `source destination count`
fn parse_transfer_rows_file(path: &Path) -> Result<Vec<TransferRow>, RustreeError> {
    let content = fs::read_to_string(path).map_err(|e| {
        RustreeError::ExternalTool(format!(
            "Failed to read transfers file '{}': {}",
            path.display(),
            e
        ))
    })?;

    let mut rows = Vec::new();
    for line in content.lines() {
        let line = line.trim();
        if line.is_empty() {
            continue;
        }

        let parts: Vec<&str> = line.split_whitespace().collect();
        if parts.len() != 3 {
            continue;
        }

        rows.push(TransferRow {
            source: parts[0].to_string(),
            destination: parts[1].to_string(),
            count: parts[2].parse().map_err(|_| {
                RustreeError::Parse(format!(
                    "Bad transfer count '{}' in file {}",
                    parts[2],
                    path.display()
                ))
            })?,
        });
    }

    Ok(rows)
}

/// Run ALERax with streaming stderr output.
///
/// Streams ALERax stderr to the terminal in real-time so the user can see progress.
/// Captures both stdout and stderr for error reporting.
fn run_alerax_streaming(
    config: &AleRaxConfig,
    species_tree_newick: &str,
) -> Result<(), RustreeError> {
    check_alerax_installed(&config.alerax_path)?;
    prepare_alerax_input(config, species_tree_newick)?;

    let mut cmd = build_alerax_command(config);
    cmd.stdout(Stdio::piped());
    cmd.stderr(Stdio::piped());

    let cmd_str = format!("{:?}", cmd);
    log::info!("Running ALERax: {}", cmd_str);

    let mut child = cmd
        .spawn()
        .map_err(|e| RustreeError::ExternalTool(format!("Failed to spawn ALERax: {}", e)))?;

    // Read stderr in a thread — print each line in real-time AND capture
    let stderr = child
        .stderr
        .take()
        .ok_or_else(|| RustreeError::ExternalTool("Failed to capture ALERax stderr".to_string()))?;
    let stderr_handle = std::thread::spawn(move || {
        let reader = BufReader::new(stderr);
        let mut captured = String::new();
        for line in reader.lines() {
            match line {
                Ok(line) => {
                    log::debug!("[ALERax] {}", line);
                    captured.push_str(&line);
                    captured.push('\n');
                }
                Err(_) => break,
            }
        }
        captured
    });

    // Read stdout in a thread — capture silently
    let stdout = child
        .stdout
        .take()
        .ok_or_else(|| RustreeError::ExternalTool("Failed to capture ALERax stdout".to_string()))?;
    let stdout_handle = std::thread::spawn(move || {
        let reader = BufReader::new(stdout);
        let mut captured = String::new();
        for line in reader.lines() {
            match line {
                Ok(line) => {
                    captured.push_str(&line);
                    captured.push('\n');
                }
                Err(_) => break,
            }
        }
        captured
    });

    let status = child
        .wait()
        .map_err(|e| RustreeError::ExternalTool(format!("Failed to wait for ALERax: {}", e)))?;

    let stderr_output = stderr_handle.join().map_err(|_| {
        RustreeError::ExternalTool("Failed to join stderr reader thread".to_string())
    })?;
    let stdout_output = stdout_handle.join().map_err(|_| {
        RustreeError::ExternalTool("Failed to join stdout reader thread".to_string())
    })?;

    if !status.success() {
        return Err(RustreeError::ExternalTool(format!(
            "ALERax failed with exit code {:?}:\nStderr:\n{}\nStdout:\n{}",
            status.code(),
            stderr_output,
            stdout_output
        )));
    }

    if !config.output_dir.exists() {
        return Err(RustreeError::ExternalTool(format!(
            "ALERax completed but output directory does not exist: {}\nStdout:\n{}\nStderr:\n{}",
            config.output_dir.display(),
            stdout_output,
            stderr_output
        )));
    }

    Ok(())
}

/// Rename species labels in SpeciesEventRow vectors using a name mapping.
fn rename_species_event_rows(rows: &mut [SpeciesEventRow], mapping: &HashMap<String, String>) {
    for row in rows {
        if let Some(orig) = mapping.get(&row.species_label) {
            row.species_label = orig.clone();
        }
    }
}

/// Rename source/destination in TransferRow vectors using a name mapping.
fn rename_transfer_rows(rows: &mut [TransferRow], mapping: &HashMap<String, String>) {
    for row in rows {
        if let Some(orig) = mapping.get(&row.source) {
            row.source = orig.clone();
        }
        if let Some(orig) = mapping.get(&row.destination) {
            row.destination = orig.clone();
        }
    }
}

/// Restore the caller's species names throughout every ALERax result surface.
///
/// ALERax renames species internally. Reconciled trees, per-family statistics
/// and aggregate summary files must all use the same topology-derived mapping;
/// doing this here avoids subtle drift between Rust and language bindings.
fn restore_original_species_names(
    original_species_tree: &FlatTree,
    result: &mut AleRaxForestResult,
) -> Result<(), RustreeError> {
    if result.family_results.is_empty() {
        return Ok(());
    }

    let alerax_species_tree = result
        .family_results
        .values()
        .find_map(|family| family.reconciled_trees.first())
        .map(|rec_tree| Arc::clone(&rec_tree.species_tree))
        .ok_or_else(|| {
            RustreeError::ExternalTool(
                "ALERax returned family results without reconciliation samples".to_string(),
            )
        })?;

    let topology_mapping =
        map_node_indices_by_topology(original_species_tree, &alerax_species_tree).map_err(|e| {
            RustreeError::ExternalTool(format!(
                "Failed to build topology mapping for auto-rename: {e}"
            ))
        })?;

    let alerax_to_original: HashMap<String, String> = topology_mapping
        .into_iter()
        .map(|(alerax_idx, original_idx)| {
            (
                alerax_species_tree.nodes[alerax_idx].name.clone(),
                original_species_tree.nodes[original_idx].name.clone(),
            )
        })
        .collect();

    let renamed_species_tree = Arc::new({
        let mut tree = (*alerax_species_tree).clone();
        for node in &mut tree.nodes {
            if let Some(original) = alerax_to_original.get(&node.name) {
                node.name.clone_from(original);
            }
        }
        tree
    });

    for family in result.family_results.values_mut() {
        for rec_tree in &mut family.reconciled_trees {
            rec_tree.species_tree = Arc::clone(&renamed_species_tree);
            for node in &mut rec_tree.gene_tree.nodes {
                if node.left_child.is_some() || node.right_child.is_some() {
                    continue;
                }
                let Some(separator) = node.name.rfind('_') else {
                    continue;
                };
                let (alerax_species, suffix) = node.name.split_at(separator);
                if let Some(original_species) = alerax_to_original.get(alerax_species) {
                    node.name = format!("{original_species}{suffix}");
                }
            }
        }

        family.statistics.events_per_species =
            std::mem::take(&mut family.statistics.events_per_species)
                .into_iter()
                .map(|(species, counts)| {
                    let species = alerax_to_original.get(&species).cloned().unwrap_or(species);
                    (species, counts)
                })
                .collect();

        family.statistics.mean_transfers = std::mem::take(&mut family.statistics.mean_transfers)
            .into_iter()
            .map(|(source, destinations)| {
                let source = alerax_to_original.get(&source).cloned().unwrap_or(source);
                let destinations = destinations
                    .into_iter()
                    .map(|(destination, count)| {
                        let destination = alerax_to_original
                            .get(&destination)
                            .cloned()
                            .unwrap_or(destination);
                        (destination, count)
                    })
                    .collect();
                (source, destinations)
            })
            .collect();
    }

    for rows in result.mean_species_event_counts.values_mut() {
        rename_species_event_rows(rows, &alerax_to_original);
    }
    rename_species_event_rows(&mut result.total_species_event_counts, &alerax_to_original);
    rename_transfer_rows(&mut result.total_transfers, &alerax_to_original);

    Ok(())
}

/// Decide what happens to the working directory once a run is over.
///
/// Returns the path when it is kept. Dropping a `TempDir` is what deletes it,
/// so this must be called on failure too: the paths named in an ALERax error
/// message — the output directory, the half-written sample files — have to
/// still exist when the message is read. On the failure path the caller passes
/// `keep = true` only when the directory is non-empty, so a run that failed
/// before writing anything does not leave an empty directory behind.
fn retain_output(temp: Option<tempfile::TempDir>, path: PathBuf, keep: bool) -> Option<PathBuf> {
    if !keep {
        // Dropping `temp` here removes the directory it created. A caller-supplied
        // directory is left alone; it is simply not reported.
        return None;
    }
    if let Some(temp_dir) = temp {
        let _ = temp_dir.keep(); // prevents cleanup; `path` is this directory
    }
    Some(path)
}

/// Reconcile a GeneForest with ALERax.
///
/// This function:
/// 1. Creates a temp directory (or uses provided `output_dir`)
/// 2. Writes species tree and gene trees as Newick files
/// 3. Creates families.txt for ALERax
/// 4. Runs ALERax with streaming console output
/// 5. Parses all results (RecPhyloXML, rates, likelihoods, summary stats)
/// 6. Auto-renames species tree nodes and gene tree leaf names back to original names
/// 7. Returns a comprehensive result object
///
/// On failure the working directory is kept regardless of `keep_output`, and
/// its location is logged: a failed run is exactly when its contents are worth
/// reading, and deleting it would make the paths in the error message dangle.
/// The caller is responsible for removing it.
// Keep the established Rust API as a compatibility adapter. New callers should
// use `reconcile_gene_trees` and `AleRaxReconciliationOptions`.
#[allow(clippy::too_many_arguments)]
pub fn reconcile_forest(
    forest: &GeneForest,
    output_dir: Option<PathBuf>,
    num_samples: usize,
    model: ModelType,
    gene_tree_rooting: Option<String>,
    seed: Option<u64>,
    alerax_path: &str,
    keep_output: bool,
) -> Result<AleRaxForestResult, RustreeError> {
    if forest.is_empty() {
        return Err(RustreeError::Validation(
            "GeneForest has no gene trees to reconcile".to_string(),
        ));
    }

    let gene_trees = forest
        .iter()
        .enumerate()
        .map(|(index, rec_tree)| {
            rec_tree
                .gene_tree
                .to_newick()
                .map(|newick| (format!("family_{index}"), newick))
                .map_err(|e| {
                    RustreeError::ExternalTool(format!(
                        "Failed to serialize gene tree {index}: {e}"
                    ))
                })
        })
        .collect::<Result<Vec<_>, _>>()?;

    reconcile_gene_trees(
        forest.species_tree(),
        gene_trees,
        AleRaxReconciliationOptions {
            output_dir,
            num_samples,
            model,
            gene_tree_rooting,
            seed,
            alerax_path: alerax_path.to_string(),
            keep_output,
        },
    )
}

/// Reconcile named Newick gene trees against a species tree.
///
/// This is the single high-level ALERax service used by Rust, Python and other
/// bindings. Callers are responsible only for adapting their input values and
/// presenting the returned domain result.
pub fn reconcile_gene_trees(
    species_tree: &FlatTree,
    gene_trees: Vec<(String, String)>,
    options: AleRaxReconciliationOptions,
) -> Result<AleRaxForestResult, RustreeError> {
    if gene_trees.is_empty() {
        return Err(RustreeError::Validation(
            "No gene trees to reconcile".to_string(),
        ));
    }

    let (output_path, temp_dir) = match options.output_dir.as_ref() {
        Some(dir) => {
            fs::create_dir_all(dir).map_err(|e| {
                RustreeError::ExternalTool(format!("Failed to create output directory: {e}"))
            })?;
            (dir.clone(), None)
        }
        None => {
            let temp_dir = tempfile::TempDir::new().map_err(|e| {
                RustreeError::ExternalTool(format!("Failed to create temp directory: {e}"))
            })?;
            (temp_dir.path().to_path_buf(), Some(temp_dir))
        }
    };

    match reconcile_gene_trees_in_dir(species_tree, &gene_trees, &output_path, &options) {
        Ok(mut result) => {
            result.output_dir = retain_output(temp_dir, output_path, options.keep_output);
            Ok(result)
        }
        Err(error) => {
            let wrote_something = fs::read_dir(&output_path)
                .map(|mut entries| entries.next().is_some())
                .unwrap_or(false);
            if let Some(kept) = retain_output(temp_dir, output_path, wrote_something) {
                log::warn!(
                    "ALERax reconciliation failed; keeping its working directory for inspection: {}",
                    kept.display()
                );
            }
            Err(error)
        }
    }
}

/// The directory-scoped body of [`reconcile_gene_trees`].
fn reconcile_gene_trees_in_dir(
    original_species_tree: &FlatTree,
    gene_trees: &[(String, String)],
    output_path: &Path,
    options: &AleRaxReconciliationOptions,
) -> Result<AleRaxForestResult, RustreeError> {
    let species_newick = original_species_tree.to_newick().map_err(|e| {
        RustreeError::ExternalTool(format!("Failed to serialize species tree: {}", e))
    })?;

    let input_dir = output_path.join("input");
    fs::create_dir_all(&input_dir).map_err(|e| {
        RustreeError::ExternalTool(format!("Failed to create input directory: {}", e))
    })?;

    let species_tree_path = input_dir.join("species_tree.newick");
    let families_file_path = input_dir.join("families.txt");

    let mut families: Vec<GeneFamily> = gene_trees
        .iter()
        .map(|(name, newick)| GeneFamily {
            name: name.clone(),
            gene_tree_path: input_dir.join(format!("{name}.newick")),
            gene_tree_newick: newick.clone(),
        })
        .collect();

    let family_inputs: Vec<(String, String)> = families
        .iter()
        .map(|family| (family.name.clone(), family.gene_tree_newick.clone()))
        .collect();
    let (eligible_names, skipped_families) =
        select_eligible_families(original_species_tree, &family_inputs)?;
    families.retain(|family| eligible_names.contains(&family.name));

    if families.is_empty() {
        return Ok(AleRaxForestResult {
            family_results: HashMap::new(),
            mean_species_event_counts: HashMap::new(),
            total_species_event_counts: Vec::new(),
            total_transfers: Vec::new(),
            output_dir: None,
            skipped_families,
        });
    }

    let alerax_output_dir = output_path.join("alerax_output");

    let config = AleRaxConfig {
        species_tree_path,
        families: families.clone(),
        families_file_path,
        output_dir: alerax_output_dir.clone(),
        num_samples: options.num_samples,
        model_parametrization: options.model,
        gene_tree_rooting: options.gene_tree_rooting.clone(),
        seed: options.seed,
        alerax_path: options.alerax_path.clone(),
    };

    // Run ALERax with streaming output
    run_alerax_streaming(&config, &species_newick)?;

    // Parse per-family results (existing logic)
    let family_results = parse_alerax_results(&alerax_output_dir, &families, options.num_samples)?;

    // Parse summary statistics files
    let summaries_dir = alerax_output_dir.join("reconciliations").join("summaries");
    let mut mean_species_event_counts: HashMap<String, Vec<SpeciesEventRow>> = HashMap::new();

    for family in &families {
        let path = summaries_dir.join(format!("{}_meanSpeciesEventCounts.txt", family.name));
        if path.exists() {
            let rows = parse_species_event_counts_file(&path)?;
            mean_species_event_counts.insert(family.name.clone(), rows);
        }
    }

    let total_event_counts_path = alerax_output_dir
        .join("reconciliations")
        .join("totalSpeciesEventCounts.txt");
    let total_species_event_counts = if total_event_counts_path.exists() {
        parse_species_event_counts_file(&total_event_counts_path)?
    } else {
        Vec::new()
    };

    let total_transfers_path = alerax_output_dir
        .join("reconciliations")
        .join("totalTransfers.txt");
    let total_transfers = if total_transfers_path.exists() {
        parse_transfer_rows_file(&total_transfers_path)?
    } else {
        Vec::new()
    };

    let mut result = AleRaxForestResult {
        family_results,
        mean_species_event_counts,
        total_species_event_counts,
        total_transfers,
        // Filled in by `reconcile_gene_trees`, which owns the directory's lifetime.
        output_dir: None,
        skipped_families,
    };
    restore_original_species_names(original_species_tree, &mut result)?;
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::node::Event;
    use std::sync::Arc;

    fn make_tree(newick: &str) -> FlatTree {
        let mut tree = crate::newick::parse_newick(newick).unwrap();
        tree.assign_depths();
        tree
    }

    fn event_mapping_for_tree(tree: &FlatTree) -> Vec<Event> {
        tree.nodes
            .iter()
            .map(|node| {
                if node.left_child.is_none() && node.right_child.is_none() {
                    Event::Leaf
                } else {
                    Event::Speciation
                }
            })
            .collect()
    }

    #[test]
    fn test_extract_species_from_gene_name() {
        assert_eq!(extract_species_from_gene_name("n5_20"), "n5");
        assert_eq!(
            extract_species_from_gene_name("species_A_gene123"),
            "species"
        );
        assert_eq!(extract_species_from_gene_name("single"), "single");
    }

    #[test]
    fn test_create_families_file() {
        let families = vec![
            GeneFamily {
                name: "fam1".to_string(),
                gene_tree_path: PathBuf::from("/tmp/tree1.nwk"),
                gene_tree_newick: "".to_string(),
            },
            GeneFamily {
                name: "fam2".to_string(),
                gene_tree_path: PathBuf::from("/tmp/tree2.nwk"),
                gene_tree_newick: "".to_string(),
            },
        ];

        let content = create_families_file(&families);
        assert!(content.contains("[FAMILIES]"));
        assert!(content.contains("- fam1"));
        assert!(content.contains("gene_tree = /tmp/tree1.nwk"));
        assert!(content.contains("- fam2"));
        assert!(content.contains("gene_tree = /tmp/tree2.nwk"));
    }

    #[test]
    fn test_model_type_as_str() {
        assert_eq!(ModelType::PerFamily.as_str(), "PER-FAMILY");
        assert_eq!(ModelType::Global.as_str(), "GLOBAL");
    }

    #[test]
    fn test_partition_skips_families_with_less_than_four_leaves() {
        let species_tree = make_tree("((A:1,B:1)AB:1,(C:1,D:1)CD:1)root:0;");
        let gene_trees = vec![
            (
                "small".to_string(),
                "((A_0:1,B_0:1):1,C_0:1)g:0;".to_string(),
            ),
            (
                "eligible".to_string(),
                "((A_0:1,B_0:1):1,(C_0:1,D_0:1):1)g:0;".to_string(),
            ),
        ];

        let (eligible, skipped) =
            partition_gene_trees_for_alerax(&species_tree, &gene_trees).unwrap();

        assert_eq!(eligible.len(), 1);
        assert_eq!(eligible[0].0, "eligible");
        assert_eq!(skipped.len(), 1);
        assert_eq!(skipped[0].family_name, "small");
        assert_eq!(skipped[0].leaf_count, 3);
        assert_eq!(skipped[0].species_count, 3);
    }

    #[test]
    fn test_partition_skips_families_with_less_than_four_species() {
        let species_tree = make_tree("((A:1,B:1)AB:1,(C:1,D:1)CD:1)root:0;");
        let gene_trees = vec![(
            "duplicates".to_string(),
            "((A_0:1,A_1:1):1,(B_0:1,C_0:1):1)g:0;".to_string(),
        )];

        let (eligible, skipped) =
            partition_gene_trees_for_alerax(&species_tree, &gene_trees).unwrap();

        assert!(eligible.is_empty());
        assert_eq!(skipped.len(), 1);
        assert_eq!(skipped[0].leaf_count, 4);
        assert_eq!(skipped[0].species_count, 3);
        assert!(skipped[0].reason.contains("covers only 3 species"));
    }

    #[test]
    fn test_partition_errors_on_unmapped_species() {
        let species_tree = make_tree("((A:1,B:1)AB:1,(C:1,D:1)CD:1)root:0;");
        let gene_trees = vec![(
            "bad".to_string(),
            "((A_0:1,B_0:1):1,(C_0:1,X_0:1):1)g:0;".to_string(),
        )];

        let err = partition_gene_trees_for_alerax(&species_tree, &gene_trees)
            .unwrap_err()
            .to_string();
        assert!(err.contains("bad"));
        assert!(err.contains("X"));
    }

    #[test]
    fn test_reconcile_forest_all_skipped_does_not_require_alerax() {
        let species_tree = make_tree("((A:1,B:1)AB:1,(C:1,D:1)CD:1)root:0;");
        let species_arc = Arc::new(species_tree);
        let small_gene_1 = make_tree("(A_0:1,B_0:1)g1:0;");
        let small_gene_2 = make_tree("((A_0:1,B_0:1):1,C_0:1)g2:0;");

        let rec_trees = vec![small_gene_1, small_gene_2]
            .into_iter()
            .map(|gene_tree| {
                let len = gene_tree.nodes.len();
                let event_mapping = event_mapping_for_tree(&gene_tree);
                RecTree::try_new(
                    Arc::clone(&species_arc),
                    gene_tree,
                    vec![None; len],
                    event_mapping,
                )
                .expect("test RecTree mappings should be valid")
            })
            .collect();
        let forest = GeneForest::from_rec_trees(Arc::clone(&species_arc), rec_trees);

        let result = reconcile_forest(
            &forest,
            None,
            10,
            ModelType::PerFamily,
            None,
            Some(42),
            "definitely-not-an-alerax-binary",
            false,
        )
        .unwrap();

        assert!(result.family_results.is_empty());
        assert!(result.mean_species_event_counts.is_empty());
        assert!(result.total_species_event_counts.is_empty());
        assert!(result.total_transfers.is_empty());
        assert!(result.output_dir.is_none());
        assert_eq!(result.skipped_families.len(), 2);
    }

    const SPECIES_EVENT_COUNTS_FIXTURE: &str = "\
species_label, speciations, duplications, losses, transfers, presence, origination, copies, singletons, transfers_to
Root, 3.5, 0.5, 1.0, 0.25, 1.0, 1.0, 2.0, 0.0, 0.25
n1, 2.0, 1.5, 0.0, 0.75, 1.0, 0.0, 3.0, 1.0, 0.5
A, 0.0, 0.0, 0.5, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0
";

    fn write_fixture(path: &Path, contents: &str) {
        if let Some(parent) = path.parent() {
            fs::create_dir_all(parent).expect("fixture directory should be creatable");
        }
        fs::write(path, contents).expect("fixture should be writable");
    }

    #[test]
    fn test_parse_species_event_counts_file() {
        let dir = tempfile::TempDir::new().unwrap();
        let path = dir.path().join("family_1_meanSpeciesEventCounts.txt");
        write_fixture(&path, SPECIES_EVENT_COUNTS_FIXTURE);

        let rows = parse_species_event_counts_file(&path).unwrap();
        assert_eq!(rows.len(), 3);

        let root = rows
            .iter()
            .find(|r| r.species_label == "Root")
            .expect("Root row should be parsed");
        assert_eq!(root.speciations, 3.5);
        assert_eq!(root.duplications, 0.5);
        assert_eq!(root.losses, 1.0);
        assert_eq!(root.transfers, 0.25);
        assert_eq!(root.presence, 1.0);
        assert_eq!(root.origination, 1.0);
        assert_eq!(root.copies, 2.0);
        assert_eq!(root.singletons, 0.0);
        assert_eq!(root.transfers_to, 0.25);

        assert_eq!(rows[1].species_label, "n1");
        assert_eq!(rows[1].duplications, 1.5);
        assert_eq!(rows[2].species_label, "A");
        assert_eq!(rows[2].losses, 0.5);
    }

    #[test]
    fn test_parse_species_event_counts_rejects_short_rows() {
        let dir = tempfile::TempDir::new().unwrap();
        let path = dir.path().join("truncated.txt");
        write_fixture(&path, "header\nRoot, 1.0, 2.0\n");

        let err = parse_species_event_counts_file(&path).unwrap_err();
        assert!(
            err.to_string().contains("Expected 10 columns"),
            "unexpected error: {}",
            err
        );
    }

    #[test]
    fn test_parse_total_species_event_counts() {
        let dir = tempfile::TempDir::new().unwrap();
        let path = dir.path().join("totalSpeciesEventCounts.txt");
        // Totals carry the same species labels as the per-family files.
        write_fixture(&path, SPECIES_EVENT_COUNTS_FIXTURE);

        let rows = parse_species_event_counts_file(&path).unwrap();
        let labels: Vec<&str> = rows.iter().map(|r| r.species_label.as_str()).collect();
        assert_eq!(labels, vec!["Root", "n1", "A"]);
    }

    #[test]
    fn test_parse_transfer_rows_file() {
        let dir = tempfile::TempDir::new().unwrap();
        let path = dir.path().join("totalTransfers.txt");
        // Blank lines and rows with the wrong arity are skipped by the parser.
        write_fixture(&path, "n9 n8 1\nn8 A 2.5\n\nnot_a_row\n");

        let rows = parse_transfer_rows_file(&path).unwrap();
        assert_eq!(rows.len(), 2);
        assert_eq!(rows[0].source, "n9");
        assert_eq!(rows[0].destination, "n8");
        assert_eq!(rows[0].count, 1.0);
        assert_eq!(rows[1].source, "n8");
        assert_eq!(rows[1].destination, "A");
        assert_eq!(rows[1].count, 2.5);
    }

    #[test]
    fn test_parse_transfer_rows_file_rejects_bad_count() {
        let dir = tempfile::TempDir::new().unwrap();
        let path = dir.path().join("totalTransfers.txt");
        write_fixture(&path, "n9 n8 many\n");

        let err = parse_transfer_rows_file(&path).unwrap_err();
        assert!(
            err.to_string().contains("Bad transfer count"),
            "unexpected error: {}",
            err
        );
    }

    #[test]
    fn test_event_counts_add_assign_and_scaled() {
        let mut total = EventCounts::default();
        total += EventCounts {
            speciations: 4.0,
            duplications: 2.0,
            transfers: 1.0,
            ..EventCounts::default()
        };
        total += EventCounts {
            speciations: 6.0,
            duplications: 4.0,
            transfers: 3.0,
            ..EventCounts::default()
        };
        assert_eq!(total.speciations, 10.0);

        let mean = total.scaled(0.5);
        assert_eq!(mean.speciations, 5.0);
        assert_eq!(mean.duplications, 3.0);
        assert_eq!(mean.transfers, 2.0);
        assert_eq!(mean.losses, 0.0);
    }

    /// A minimal reconciled tree whose XML stands in for one ALERax sample.
    fn sample_rec_tree() -> RecTree {
        let species = Arc::new(make_tree("((A:1,B:1)n1:1,C:1)Root:0;"));
        let gene_tree = make_tree("((A_1:1,B_1:1)g1:1,C_1:1)g0:0;");
        let len = gene_tree.nodes.len();
        let event_mapping = event_mapping_for_tree(&gene_tree);
        RecTree::try_new(species, gene_tree, vec![None; len], event_mapping)
            .expect("test RecTree mappings should be valid")
    }

    /// Write the three artefacts ALERax produces for one sample.
    fn write_sample(dir: &Path, family: &str, idx: usize, event_counts: &str, transfers: &str) {
        write_fixture(
            &dir.join(format!("{}_sample_{}.xml", family, idx)),
            &sample_rec_tree().to_xml(),
        );
        write_fixture(
            &dir.join(format!("{}_eventCounts_{}.txt", family, idx)),
            event_counts,
        );
        write_fixture(
            &dir.join(format!("{}_transfers_{}.txt", family, idx)),
            transfers,
        );
    }

    #[test]
    fn test_parse_family_samples_averages_over_all_samples() {
        let root = tempfile::TempDir::new().unwrap();
        let all_dir = root.path().join("reconciliations").join("all");
        write_sample(
            &all_dir,
            "family_0",
            0,
            "S:4\nD:2\nT:1\nLeaf:3\n",
            "n1 A 2\n",
        );
        write_sample(
            &all_dir,
            "family_0",
            1,
            "S:6\nD:4\nT:3\nLeaf:3\n",
            "n1 A 4\n",
        );

        let (trees, stats) = parse_family_samples(root.path(), "family_0", 2).unwrap();

        assert_eq!(trees.len(), 2);
        assert_eq!(stats.mean_event_counts.speciations, 5.0);
        assert_eq!(stats.mean_event_counts.duplications, 3.0);
        assert_eq!(stats.mean_event_counts.transfers, 2.0);
        assert_eq!(stats.mean_event_counts.leaves, 3.0);
        assert_eq!(stats.mean_transfers["n1"]["A"], 3.0);
        assert!(!stats.events_per_species.is_empty());
    }

    #[test]
    fn test_parse_family_samples_excludes_incomplete_samples_from_the_mean() {
        // The exact shape of the old bug: every XML sample present, one
        // eventCounts file missing. Summing 1 file and dividing by 2 trees
        // halved every mean silently. The incomplete sample must now be
        // excluded from BOTH the totals and the divisor, so the mean equals
        // the one complete sample rather than half of it.
        let root = tempfile::TempDir::new().unwrap();
        let all_dir = root.path().join("reconciliations").join("all");
        write_sample(&all_dir, "family_0", 0, "S:4\n", "n1 A 2\n");
        write_sample(&all_dir, "family_0", 1, "S:6\n", "n1 A 4\n");
        fs::remove_file(all_dir.join("family_0_eventCounts_1.txt")).unwrap();

        let (trees, stats) = parse_family_samples(root.path(), "family_0", 2).unwrap();
        assert_eq!(trees.len(), 1, "only the complete sample should be read");
        assert_eq!(
            stats.mean_event_counts.speciations, 4.0,
            "mean must be over the complete sample only, not diluted to 2.0"
        );
        assert_eq!(
            stats.mean_transfers.get("n1").and_then(|m| m.get("A")),
            Some(&2.0),
            "transfer means must use the same divisor as the event counts"
        );
    }

    #[test]
    fn test_parse_family_samples_treats_an_empty_event_counts_file_as_incomplete() {
        // A zero-byte file from a crash mid-write parses to all-zero counts,
        // which would drag the mean down exactly as a missing file used to.
        let root = tempfile::TempDir::new().unwrap();
        let all_dir = root.path().join("reconciliations").join("all");
        write_sample(&all_dir, "family_0", 0, "S:4\n", "n1 A 2\n");
        write_sample(&all_dir, "family_0", 1, "", "n1 A 4\n");

        let (trees, stats) = parse_family_samples(root.path(), "family_0", 2).unwrap();
        assert_eq!(trees.len(), 1);
        assert_eq!(stats.mean_event_counts.speciations, 4.0);
    }

    #[test]
    fn test_parse_family_samples_errors_when_no_sample_is_complete() {
        // ALERax was asked for 4 samples and wrote none completely.
        let root = tempfile::TempDir::new().unwrap();
        let all_dir = root.path().join("reconciliations").join("all");
        fs::create_dir_all(&all_dir).unwrap();

        let err = parse_family_samples(root.path(), "family_0", 4).unwrap_err();
        let msg = err.to_string();
        assert!(
            msg.contains("No complete reconciliation samples"),
            "unexpected error: {}",
            msg
        );
    }

    #[test]
    fn test_summarize_incomplete_samples_caps_the_list() {
        let many: Vec<String> = (0..25).map(|i| format!("sample {}", i)).collect();
        let summary = summarize_incomplete_samples(&many);
        assert!(summary.contains("sample 9"));
        assert!(!summary.contains("sample 10"));
        assert!(summary.ends_with("and 15 more"));
    }

    #[test]
    fn test_rename_species_event_rows() {
        let mut rows = vec![
            SpeciesEventRow {
                species_label: "n1".to_string(),
                speciations: 1.0,
                duplications: 0.0,
                losses: 0.0,
                transfers: 0.0,
                presence: 1.0,
                origination: 0.0,
                copies: 1.0,
                singletons: 1.0,
                transfers_to: 0.0,
            },
            SpeciesEventRow {
                species_label: "n2".to_string(),
                speciations: 2.0,
                duplications: 0.0,
                losses: 0.0,
                transfers: 0.0,
                presence: 1.0,
                origination: 0.0,
                copies: 2.0,
                singletons: 0.0,
                transfers_to: 0.0,
            },
        ];

        let mut mapping = HashMap::new();
        mapping.insert("n1".to_string(), "SpeciesA".to_string());
        mapping.insert("n2".to_string(), "SpeciesB".to_string());

        rename_species_event_rows(&mut rows, &mapping);
        assert_eq!(rows[0].species_label, "SpeciesA");
        assert_eq!(rows[1].species_label, "SpeciesB");
    }

    #[test]
    fn test_rename_transfer_rows() {
        let mut rows = vec![TransferRow {
            source: "n1".to_string(),
            destination: "n2".to_string(),
            count: 1.0,
        }];

        let mut mapping = HashMap::new();
        mapping.insert("n1".to_string(), "SpeciesA".to_string());
        mapping.insert("n2".to_string(), "SpeciesB".to_string());

        rename_transfer_rows(&mut rows, &mapping);
        assert_eq!(rows[0].source, "SpeciesA");
        assert_eq!(rows[0].destination, "SpeciesB");
    }
}
