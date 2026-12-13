//! Port of Store.h.
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Write};
use std::sync::RwLock;

use crate::bloom_filter::{BloomFilter, BloomParameters, DEFAULT_SEED};
use crate::kmer_code::{KmerCode, K_BLOCK_NUM};
use crate::utils::CRand;

pub struct Store {
    bloom: BloomFilter,
    exact: Option<RwLock<BTreeMap<u64, i32>>>,
    num_of_threads: usize,
}

impl Store {
    pub fn new(size: u64, fprate: f64, rng: &mut CRand) -> io::Result<Self> {
        let parameters = BloomParameters::new(size, fprate, DEFAULT_SEED);
        Ok(Self {
            bloom: BloomFilter::new(&parameters, rng)?,
            exact: None,
            num_of_threads: 1,
        })
    }

    pub fn new_default(rng: &mut CRand) -> io::Result<Self> {
        Self::new(10_000_003, 0.01, rng)
    }

    /// Selects the original single-word map backend. The Lighter driver
    /// always uses the blocked Bloom filter.
    pub fn new_exact(size: u64, fprate: f64, rng: &mut CRand) -> io::Result<Self> {
        let mut store = Self::new(size, fprate, rng)?;
        store.exact = Some(RwLock::new(BTreeMap::new()));
        Ok(store)
    }

    pub fn occupancy(&self) -> f64 {
        self.bloom.occupancy()
    }

    pub fn get_fp(&self) -> f64 {
        if self.exact.is_some() {
            0.0
        } else {
            self.bloom.get_actual_fp()
        }
    }

    #[inline]
    pub fn put(&self, code: KmerCode, test_first: bool) {
        if code.is_valid() {
            self.put_code(code.get_code(), code.get_kmer_length(), test_first);
        }
    }

    #[inline]
    fn put_code(&self, code: [u64; K_BLOCK_NUM], k: usize, test_first: bool) {
        let value = get_canonical_kmer_code(code, k);
        if let Some(exact) = &self.exact {
            if K_BLOCK_NUM == 1 {
                exact.write().unwrap().insert(value[0], 1);
            }
            return;
        }
        let test_first = self.num_of_threads > 1 && test_first;
        if K_BLOCK_NUM == 1 {
            if !test_first || !self.bloom.contains_word(value[0]) {
                self.bloom.insert_word(value[0]);
            }
            return;
        }
        let bytes = value.map(u64::to_le_bytes);
        let key = &bytes.as_flattened()[..8 * k.div_ceil(32)];
        if !test_first || !self.bloom.contains(key) {
            self.bloom.insert(key);
        }
    }

    #[inline]
    pub fn is_in(&self, code: KmerCode) -> bool {
        if !code.is_valid() {
            return false;
        }
        self.is_code_in(code.get_code(), code.get_kmer_length())
    }

    #[inline]
    fn is_code_in(&self, code: [u64; K_BLOCK_NUM], k: usize) -> bool {
        let value = get_canonical_kmer_code(code, k);
        if K_BLOCK_NUM == 1 {
            if let Some(exact) = &self.exact {
                return exact.read().unwrap().contains_key(&value[0]);
            }
            return self.bloom.contains_word(value[0]);
        }
        let bytes = value.map(u64::to_le_bytes);
        self.bloom
            .contains(&bytes.as_flattened()[..8 * k.div_ceil(32)])
    }

    pub fn set_num_of_threads(&mut self, count: usize) {
        self.num_of_threads = count;
        self.bloom.set_num_of_threads(count);
    }

    pub(crate) fn freeze(&mut self) {
        self.bloom.freeze();
    }

    pub fn bloom_output(&self, path: &std::path::Path) -> io::Result<()> {
        let mut output = BufWriter::new(File::create(path)?);
        self.bloom.output(&mut output)?;
        output.flush()
    }

    pub fn bloom_input(&mut self, path: &std::path::Path) -> io::Result<()> {
        self.bloom.input(BufReader::new(File::open(path)?))
    }

    pub fn clear(&mut self) -> i32 {
        0
    }
}

#[inline]
pub fn get_canonical_kmer_code(code: [u64; K_BLOCK_NUM], k: usize) -> [u64; K_BLOCK_NUM] {
    if K_BLOCK_NUM == 1 {
        // Reverse two-bit symbols within nibbles, then within bytes, then
        // reverse the bytes. Complement both bits of each base.
        const PAIRS: u64 = 0x3333_3333_3333_3333;
        const NIBBLES: u64 = 0x0f0f_0f0f_0f0f_0f0f;
        let pairs = ((code[0] & PAIRS) << 2) | ((code[0] >> 2) & PAIRS);
        let nibbles = ((pairs & NIBBLES) << 4) | ((pairs >> 4) & NIBBLES);
        let reverse = !nibbles.swap_bytes() >> (64 - 2 * k);
        let mut result = code;
        result[0] = reverse.min(code[0]);
        return result;
    }
    let mut reverse = [0; K_BLOCK_NUM];
    for i in 0..k {
        let j = k - 1 - i;
        let digit = (code[i / 32] >> (2 * (i % 32))) & 3;
        reverse[j / 32] |= (3 - digit) << (2 * (j % 32));
    }
    if reverse.iter().rev().cmp(code.iter().rev()).is_lt() {
        reverse
    } else {
        code
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn canonical_code_matches_upstream_serial_reverse_complement() {
        let mut state = 0x8bc4_b799_4cf3_6132_u64;
        for k in 1..=32 {
            for _ in 0..1_000 {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                let mut code = [0; K_BLOCK_NUM];
                code[0] = state & (u64::MAX >> (64 - 2 * k));
                let mut reverse = 0;
                for i in 0..k {
                    reverse = (reverse << 2) | (3 - ((code[0] >> (2 * i)) & 3));
                }
                assert_eq!(get_canonical_kmer_code(code, k)[0], code[0].min(reverse));
            }
        }
    }
}
