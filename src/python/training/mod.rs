//! Neural-network training data for the Python bindings (feature `training`, not in published
//! builds): training samples, tensors, GCN normalization, batch collation, inference batches.

mod collation;
mod extraction;
mod tensors;

pub use collation::{
    build_batch_from_samples, build_inference_batch, build_otf_batch, compute_gcn_norm,
};
pub use extraction::{create_training_sample, create_training_sample_from_sim};
pub use tensors::build_training_tensors;
