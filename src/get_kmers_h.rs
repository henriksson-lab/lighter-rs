//! Constants and worker arguments from GetKmers.h.
use std::sync::Mutex;

use crate::reads::{Reads, TrainingReads};
use crate::store::Store;
use crate::utils::{MAX_KMER_LENGTH, MAX_READ_LENGTH};

pub const SAMPLE_PATTERN_COUNT: usize = 65536;
pub type SamplePattern = [u8; MAX_READ_LENGTH / 8];

pub struct SampleKmersThreadArg<'a, S: TrainingReads = Reads> {
    pub kmer_length: usize,
    pub kmers: &'a Store,
    pub reads: &'a Mutex<&'a mut S>,
    pub sample_patterns: &'a [SamplePattern],
}

pub struct StoreKmersThreadArg<'a, S: TrainingReads = Reads> {
    pub kmer_length: usize,
    pub threshold: &'a [usize; MAX_KMER_LENGTH + 1],
    pub kmers: &'a Store,
    pub trusted_kmers: &'a Store,
    pub reads: &'a Mutex<&'a mut S>,
    pub bad_quality: u8,
}

pub use crate::get_kmers::{
    sample_kmers_in_read, sample_kmers_thread, store_kmers_thread, store_trusted_kmers,
};
