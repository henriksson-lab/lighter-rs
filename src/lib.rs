pub mod bloom_filter;
pub mod error_correction;
pub mod error_correction_h;
pub mod file;
pub mod get_kmers;
pub mod get_kmers_h;
pub mod kmer_code;
pub mod old_bloom_filter;
pub mod reads;
pub mod store;
pub mod utils;

#[path = "main.rs"]
mod driver;

#[cfg(feature = "cli")]
pub use driver::run_cli;
pub use driver::{run, run_in_memory, CorrectionConfig, Corrector, Options, Summary};
pub use reads::{Read, TrainingReads};
