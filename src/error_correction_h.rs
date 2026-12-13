//! Worker arguments from ErrorCorrection.h.
use std::slice::IterMut;
use std::sync::Mutex;

use crate::reads::Read;
use crate::store::Store;

#[derive(Clone, Copy)]
pub struct CorrectionOptions {
    pub max_correction: i32,
    pub allow_trimming: bool,
    pub new_quality: Option<u8>,
    pub bad_quality: u8,
}

pub struct ErrorCorrectionThreadArg<'a, 'batch> {
    pub kmer_length: usize,
    pub trusted_kmers: &'a Store,
    pub read_batch: &'a Mutex<IterMut<'batch, Read>>,
    pub options: CorrectionOptions,
}

pub use crate::error_correction::{error_correction_thread, error_correction_wrapper};
