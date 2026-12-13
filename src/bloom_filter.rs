//! Port of bloom_filter.hpp, based on Arash Partow's Open Bloom Filter.
use std::io::{self, Read, Write};
use std::sync::atomic::{AtomicU32, AtomicU64, Ordering::Relaxed};

use crate::utils::CRand;

pub const BLOCK_SIZE: usize = 256;
pub const NUM_OF_PATTERN: usize = 65536;
pub const DEFAULT_SEED: u64 = 0xA5A5A5A55A5A5A5A;

#[derive(Clone, Copy, Debug, Default)]
pub struct OptimalParameters {
    pub number_of_hashes: usize,
    pub table_size: usize,
}

#[derive(Clone, Debug)]
pub struct BloomParameters {
    pub minimum_size: usize,
    pub maximum_size: usize,
    pub minimum_number_of_hashes: usize,
    pub maximum_number_of_hashes: usize,
    pub projected_element_count: u64,
    pub false_positive_probability: f64,
    pub random_seed: u64,
    pub optimal_parameters: OptimalParameters,
}

impl Default for BloomParameters {
    fn default() -> Self {
        Self {
            minimum_size: 1,
            maximum_size: usize::MAX,
            minimum_number_of_hashes: 1,
            maximum_number_of_hashes: u32::MAX as usize,
            projected_element_count: 10000,
            false_positive_probability: 0.0001,
            random_seed: DEFAULT_SEED,
            optimal_parameters: OptimalParameters::default(),
        }
    }
}

impl BloomParameters {
    pub fn new(count: u64, fprate: f64, seed: u64) -> Self {
        let mut parameters = Self {
            projected_element_count: count,
            false_positive_probability: fprate,
            random_seed: seed,
            ..Self::default()
        };
        parameters.compute_optimal_parameters();
        parameters
    }

    pub fn is_valid(&self) -> bool {
        self.minimum_size <= self.maximum_size
            && self.minimum_number_of_hashes > 0
            && self.minimum_number_of_hashes <= self.maximum_number_of_hashes
            && self.projected_element_count > 0
            && (0.0..1.0).contains(&self.false_positive_probability)
            && !matches!(self.random_seed, 0 | u64::MAX)
    }

    pub fn compute_optimal_parameters(&mut self) -> bool {
        self.compute_parameters(2, BLOCK_SIZE)
    }

    pub(crate) fn compute_parameters(&mut self, first_hash_count: usize, padding: usize) -> bool {
        if !self.is_valid() {
            return false;
        }
        let mut min_bits = f64::INFINITY;
        let mut hash_count = 0;
        for hashes in first_hash_count..1000 {
            let count = hashes as f64;
            let bits = (-count * self.projected_element_count as f64)
                / (1.0 - self.false_positive_probability.powf(1.0 / count)).ln()
                + padding as f64;
            if bits < min_bits {
                min_bits = bits;
                hash_count = hashes;
            }
        }
        let bits = (min_bits as usize).saturating_add(7) & !7;
        self.optimal_parameters = OptimalParameters {
            number_of_hashes: hash_count
                .clamp(self.minimum_number_of_hashes, self.maximum_number_of_hashes),
            table_size: bits.clamp(self.minimum_size, self.maximum_size),
        };
        true
    }
}

#[derive(Default)]
pub struct BloomFilter {
    salt: Vec<u64>,
    block_salts: [u64; 2],
    table: Vec<AtomicU64>,
    lookup_table: Option<Vec<u8>>,
    table_size: usize,
    start_count: u64,
    start_reciprocal: u64,
    raw_table_size: usize,
    projected_element_count: u64,
    inserted_element_count: AtomicU32,
    random_seed: u64,
    desired_false_positive_probability: f64,
    patterns: Vec<[u64; BLOCK_SIZE / 64]>,
    parallel_insert: bool,
}

impl BloomFilter {
    pub fn new(parameters: &BloomParameters, rng: &mut CRand) -> io::Result<Self> {
        let hash_count = parameters.optimal_parameters.number_of_hashes;
        let table_size = parameters.optimal_parameters.table_size;
        if !(2..=BLOCK_SIZE).contains(&hash_count)
            || table_size < BLOCK_SIZE
            || !table_size.is_multiple_of(8)
        {
            return Err(io::Error::other("invalid blocked Bloom filter dimensions"));
        }
        let random_seed = parameters
            .random_seed
            .wrapping_mul(0xA5A5A5A5)
            .wrapping_add(1);
        let salt = generate_unique_salt(hash_count, random_seed, rng);
        let block_salts = [salt[0], salt[1]];
        let start_count = (table_size - BLOCK_SIZE + 1) as u64;
        let raw_table_size = table_size / 8;
        let mut table = Vec::new();
        table.try_reserve_exact(raw_table_size.div_ceil(8))?;
        table.resize_with(raw_table_size.div_ceil(8), || AtomicU64::new(0));
        let mut patterns = vec![[0; BLOCK_SIZE / 64]; NUM_OF_PATTERN];
        let mut random_array: [usize; BLOCK_SIZE] = std::array::from_fn(|i| i);
        for pattern in &mut patterns {
            for j in 0..hash_count {
                let k = j + rng.rand() as usize % (BLOCK_SIZE - j);
                random_array.swap(j, k);
            }
            for &r in &random_array[..hash_count] {
                pattern[r / 64] |= 1 << (r % 64);
            }
        }
        Ok(Self {
            salt,
            block_salts,
            table,
            lookup_table: None,
            table_size,
            start_count,
            start_reciprocal: u64::MAX / start_count,
            raw_table_size,
            projected_element_count: parameters.projected_element_count,
            inserted_element_count: AtomicU32::new(0),
            random_seed,
            desired_false_positive_probability: parameters.false_positive_probability,
            patterns,
            parallel_insert: false,
        })
    }

    pub fn is_empty(&self) -> bool {
        self.table_size == 0
    }

    pub fn clear(&mut self) {
        self.lookup_table = None;
        for word in &mut self.table {
            *word.get_mut() = 0;
        }
        *self.inserted_element_count.get_mut() = 0;
    }

    pub fn occupancy(&self) -> f64 {
        let used: u64 = self
            .table
            .iter()
            .map(|word| u64::from(word.load(Relaxed).count_ones()))
            .sum();
        used as f64 / self.table_size as f64
    }

    pub fn get_actual_fp(&self) -> f64 {
        let block_fp: [f64; BLOCK_SIZE + 1] = std::array::from_fn(|used| {
            (used as f64 / BLOCK_SIZE as f64).powf(self.salt.len() as f64)
        });
        let bytes = self.table_with_limit(1_000_000);
        let bit = |index: usize| usize::from((bytes[index / 8] >> (7 - index % 8)) & 1);
        let mut used = 0;
        let mut sum = 0.0;
        for index in 0..bytes.len() * 8 {
            used += bit(index);
            if index >= BLOCK_SIZE {
                used -= bit(index - BLOCK_SIZE);
            }
            sum += block_fp[used];
        }
        sum / (bytes.len() * 8) as f64
    }

    #[inline]
    pub fn insert(&self, key: &[u8]) {
        self.insert_hashes(
            hash_ap(key, self.block_salts[0]),
            hash_ap(key, self.block_salts[1]),
        );
    }

    #[inline]
    pub(crate) fn insert_word(&self, key: u64) {
        self.insert_hashes(
            hash_word(key, self.block_salts[0]),
            hash_word(key, self.block_salts[1]),
        );
    }

    #[inline]
    fn insert_hashes(&self, position: u64, pattern: u64) {
        debug_assert!(self.lookup_table.is_none());
        let start = self.block_start(position);
        let pattern = &self.patterns[pattern as usize & (NUM_OF_PATTERN - 1)];
        let offset = start % 8 * 8;
        let index = start / 8;
        // An upstream block starts at a byte boundary. Split it across aligned
        // words so overlapping inserts can use atomic OR without unaligned loads.
        let mut carry = 0;
        for (j, &word) in pattern.iter().enumerate() {
            let bits = (word << offset) | carry;
            self.or_word(index + j, bits);
            if offset != 0 {
                carry = word >> (64 - offset);
            }
        }
        if offset != 0 {
            self.or_word(index + pattern.len(), carry);
        }
        if self.parallel_insert {
            self.inserted_element_count.fetch_add(1, Relaxed);
        } else {
            self.inserted_element_count.store(
                self.inserted_element_count.load(Relaxed).wrapping_add(1),
                Relaxed,
            );
        }
    }

    pub fn insert_range<'a>(&self, keys: impl IntoIterator<Item = &'a [u8]>) {
        for key in keys {
            self.insert(key);
        }
    }

    #[inline]
    fn or_word(&self, index: usize, bits: u64) {
        let word = &self.table[index];
        if self.parallel_insert {
            word.fetch_or(bits, Relaxed);
        } else {
            word.store(word.load(Relaxed) | bits, Relaxed);
        }
    }

    #[inline]
    pub fn contains(&self, key: &[u8]) -> bool {
        self.contains_hashes(
            hash_ap(key, self.block_salts[0]),
            hash_ap(key, self.block_salts[1]),
        )
    }

    #[inline]
    pub(crate) fn contains_word(&self, key: u64) -> bool {
        self.contains_hashes(
            hash_word(key, self.block_salts[0]),
            hash_word(key, self.block_salts[1]),
        )
    }

    #[inline]
    fn block_start(&self, position: u64) -> usize {
        // The high product estimates the quotient from below, within one.
        // This is the original modulo, with the divisor fixed per filter.
        let quotient = ((u128::from(position) * u128::from(self.start_reciprocal)) >> 64) as u64;
        let remainder = position - quotient * self.start_count;
        (remainder.min(remainder.wrapping_sub(self.start_count)) / 8) as usize
    }

    #[inline]
    fn contains_hashes(&self, position: u64, pattern: u64) -> bool {
        let start = self.block_start(position);
        let pattern = &self.patterns[pattern as usize & (NUM_OF_PATTERN - 1)];
        if let Some(table) = &self.lookup_table {
            // Read-only filters can use the byte-aligned loads of the
            // original lookup without racing an overlapping insertion.
            let block = &table[start..start + BLOCK_SIZE / 8];
            return block
                .as_chunks::<8>()
                .0
                .iter()
                .zip(pattern)
                .all(|(&bytes, &mask)| u64::from_le_bytes(bytes) & mask == mask);
        }
        let offset = start % 8 * 8;
        let index = start / 8;
        let mut carry = 0;
        for (j, &word) in pattern.iter().enumerate() {
            let bits = (word << offset) | carry;
            if self.table[index + j].load(Relaxed) & bits != bits {
                return false;
            }
            if offset != 0 {
                carry = word >> (64 - offset);
            }
        }
        offset == 0 || self.table[index + pattern.len()].load(Relaxed) & carry == carry
    }

    pub fn contains_all<'a>(&self, keys: impl IntoIterator<Item = &'a [u8]>) -> Option<&'a [u8]> {
        keys.into_iter().find(|key| !self.contains(key))
    }

    pub fn contains_none<'a>(&self, keys: impl IntoIterator<Item = &'a [u8]>) -> Option<&'a [u8]> {
        keys.into_iter().find(|key| self.contains(key))
    }

    pub fn size(&self) -> usize {
        self.table_size
    }

    pub fn element_count(&self) -> u32 {
        self.inserted_element_count.load(Relaxed)
    }

    pub fn effective_fpp(&self) -> f64 {
        (1.0 - (-(self.hash_count() as f64) * f64::from(self.element_count()) / self.size() as f64)
            .exp())
        .powf(self.hash_count() as f64)
    }

    pub fn table(&self) -> Vec<u8> {
        self.table_with_limit(self.raw_table_size)
    }

    fn table_with_limit(&self, limit: usize) -> Vec<u8> {
        let limit = limit.min(self.raw_table_size);
        self.table
            .iter()
            .take(limit.div_ceil(8))
            .flat_map(|word| word.load(Relaxed).to_le_bytes())
            .take(limit)
            .collect()
    }

    pub fn hash_count(&self) -> usize {
        self.salt.len()
    }

    pub(crate) fn freeze(&mut self) {
        self.lookup_table = Some(self.table());
    }

    pub fn compute_indices(&self, hash: u64) -> (usize, usize) {
        let index = (hash % self.table_size as u64) as usize;
        (index, index % 8)
    }

    pub fn compute_block_indices(hash: u64, start: usize) -> (usize, usize) {
        let index = start + (hash as usize & (BLOCK_SIZE - 1));
        (index, index % 8)
    }

    pub fn set_num_of_threads(&mut self, count: usize) {
        self.parallel_insert = count > 1;
    }

    pub fn output(&self, mut file: impl Write) -> io::Result<()> {
        for pattern in &self.patterns {
            for word in pattern {
                file.write_all(&word.to_le_bytes())?;
            }
        }
        let mut remaining = self.raw_table_size;
        for word in &self.table {
            let count = remaining.min(8);
            file.write_all(&word.load(Relaxed).to_le_bytes()[..count])?;
            remaining -= count;
        }
        Ok(())
    }

    pub fn input(&mut self, mut file: impl Read) -> io::Result<()> {
        self.lookup_table = None;
        for pattern in &mut self.patterns {
            for word in pattern {
                let mut bytes = [0; 8];
                file.read_exact(&mut bytes)?;
                *word = u64::from_le_bytes(bytes);
            }
        }
        let mut remaining = self.raw_table_size;
        for word in &mut self.table {
            let mut bytes = [0; 8];
            let count = remaining.min(8);
            file.read_exact(&mut bytes[..count])?;
            *word.get_mut() = u64::from_le_bytes(bytes);
            remaining -= count;
        }
        Ok(())
    }
}

impl Clone for BloomFilter {
    fn clone(&self) -> Self {
        Self {
            salt: self.salt.clone(),
            block_salts: self.block_salts,
            lookup_table: self.lookup_table.clone(),
            table: self
                .table
                .iter()
                .map(|word| AtomicU64::new(word.load(Relaxed)))
                .collect(),
            table_size: self.table_size,
            start_count: self.start_count,
            start_reciprocal: self.start_reciprocal,
            raw_table_size: self.raw_table_size,
            projected_element_count: self.projected_element_count,
            inserted_element_count: AtomicU32::new(self.element_count()),
            random_seed: self.random_seed,
            desired_false_positive_probability: self.desired_false_positive_probability,
            patterns: self.patterns.clone(),
            parallel_insert: self.parallel_insert,
        }
    }
}

impl PartialEq for BloomFilter {
    fn eq(&self, other: &Self) -> bool {
        std::ptr::eq(self, other)
            || (self.salt == other.salt
                && self.table_size == other.table_size
                && self.projected_element_count == other.projected_element_count
                && self.element_count() == other.element_count()
                && self.random_seed == other.random_seed
                && self.desired_false_positive_probability
                    == other.desired_false_positive_probability
                && self
                    .table
                    .iter()
                    .zip(&other.table)
                    .all(|(a, b)| a.load(Relaxed) == b.load(Relaxed)))
    }
}

macro_rules! bit_operation {
    ($trait:ident, $method:ident, $assign_trait:ident, $assign_method:ident, $operation:tt) => {
        impl std::ops::$assign_trait<&BloomFilter> for BloomFilter {
            fn $assign_method(&mut self, rhs: &BloomFilter) {
                if self.hash_count() == rhs.hash_count() && self.table_size == rhs.table_size && self.random_seed == rhs.random_seed {
                    self.lookup_table = None;
                    for (left, right) in self.table.iter_mut().zip(&rhs.table) {
                        *left.get_mut() $operation right.load(Relaxed);
                    }
                }
            }
        }

        impl std::ops::$trait for &BloomFilter {
            type Output = BloomFilter;

            fn $method(self, rhs: Self) -> BloomFilter {
                let mut result = self.clone();
                std::ops::$assign_trait::$assign_method(&mut result, rhs);
                result
            }
        }
    };
}

bit_operation!(BitAnd, bitand, BitAndAssign, bitand_assign, &=);
bit_operation!(BitOr, bitor, BitOrAssign, bitor_assign, |=);
bit_operation!(BitXor, bitxor, BitXorAssign, bitxor_assign, ^=);

/// The vendored compressible variant is separate from Lighter's two stores.
pub struct CompressibleBloomFilter {
    filter: BloomFilter,
    size_list: Vec<usize>,
}

impl CompressibleBloomFilter {
    pub fn new(parameters: &BloomParameters, rng: &mut CRand) -> io::Result<Self> {
        let filter = BloomFilter::new(parameters, rng)?;
        let size_list = vec![filter.size()];
        Ok(Self { filter, size_list })
    }

    pub fn size(&self) -> usize {
        *self.size_list.last().unwrap()
    }

    pub fn compress(&mut self, percentage: f64) -> bool {
        if !(0.0 < percentage && percentage < 100.0) {
            return false;
        }
        let original = self.size();
        let size = (original as f64 * (1.0 - percentage / 100.0)) as usize & !7;
        if size < BLOCK_SIZE || size >= original {
            return false;
        }
        self.filter.desired_false_positive_probability = self.filter.effective_fpp();
        let mut table = self.filter.table();
        self.filter.lookup_table = None;
        let bytes = size / 8;
        let (prefix, tail) = table.split_at_mut(bytes);
        for (i, &mut byte) in tail.iter_mut().enumerate() {
            prefix[i % bytes] |= byte;
        }
        table.truncate(bytes);
        self.filter.table = table
            .chunks(8)
            .map(|chunk| {
                let mut word = [0; 8];
                word[..chunk.len()].copy_from_slice(chunk);
                AtomicU64::new(u64::from_le_bytes(word))
            })
            .collect();
        self.filter.table_size = size;
        self.filter.start_count = (size - BLOCK_SIZE + 1) as u64;
        self.filter.start_reciprocal = u64::MAX / self.filter.start_count;
        self.filter.raw_table_size = bytes;
        self.size_list.push(size);
        true
    }

    pub fn compute_indices(&self, hash: u64) -> (usize, usize) {
        let index = self
            .size_list
            .iter()
            .fold(hash, |value, &size| value % size as u64) as usize;
        (index, index % 8)
    }
}

impl std::ops::Deref for CompressibleBloomFilter {
    type Target = BloomFilter;

    fn deref(&self) -> &Self::Target {
        &self.filter
    }
}

impl std::ops::DerefMut for CompressibleBloomFilter {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.filter
    }
}

pub(crate) const PREDEFINED_SALT: [u32; 128] = [
    0xAAAAAAAA, 0x55555555, 0x33333333, 0xCCCCCCCC, 0x66666666, 0x99999999, 0xB5B5B5B5, 0x4B4B4B4B,
    0xAA55AA55, 0x55335533, 0x33CC33CC, 0xCC66CC66, 0x66996699, 0x99B599B5, 0xB54BB54B, 0x4BAA4BAA,
    0xAA33AA33, 0x55CC55CC, 0x33663366, 0xCC99CC99, 0x66B566B5, 0x994B994B, 0xB5AAB5AA, 0xAAAAAA33,
    0x555555CC, 0x33333366, 0xCCCCCC99, 0x666666B5, 0x9999994B, 0xB5B5B5AA, 0xFFFFFFFF, 0xFFFF0000,
    0xB823D5EB, 0xC1191CDF, 0xF623AEB3, 0xDB58499F, 0xC8D42E70, 0xB173F616, 0xA91A5967, 0xDA427D63,
    0xB1E8A2EA, 0xF6C0D155, 0x4909FEA3, 0xA68CC6A7, 0xC395E782, 0xA26057EB, 0x0CD5DA28, 0x467C5492,
    0xF15E6982, 0x61C6FAD3, 0x9615E352, 0x6E9E355A, 0x689B563E, 0x0C9831A8, 0x6753C18B, 0xA622689B,
    0x8CA63C47, 0x42CC2884, 0x8E89919B, 0x6EDBD7D3, 0x15B6796C, 0x1D6FDFE4, 0x63FF9092, 0xE7401432,
    0xEFFE9412, 0xAEAEDF79, 0x9F245A31, 0x83C136FC, 0xC3DA4A8C, 0xA5112C8C, 0x5271F491, 0x9A948DAB,
    0xCEE59A8D, 0xB5F525AB, 0x59D13217, 0x24E7C331, 0x697C2103, 0x84B0A460, 0x86156DA9, 0xAEF2AC68,
    0x23243DA5, 0x3F649643, 0x5FA495A8, 0x67710DF8, 0x9A6C499E, 0xDCFB0227, 0x46A43433, 0x1832B07A,
    0xC46AFF3C, 0xB9C8FFF0, 0xC9500467, 0x34431BDF, 0xB652432B, 0xE367F12B, 0x427F4C1B, 0x224C006E,
    0x2E7E5A89, 0x96F99AA5, 0x0BEB452A, 0x2FD87C39, 0x74B2E1FB, 0x222EFD24, 0xF357F60C, 0x440FCB1E,
    0x8BBE030F, 0x6704DC29, 0x1144D12F, 0x948B1355, 0x6D8FD7E9, 0x1C11A014, 0xADD1592F, 0xFB3C712E,
    0xFC77642F, 0xF9C4CE8C, 0x31312FB9, 0x08B0DD79, 0x318FA6E7, 0xC040D23D, 0xC0589AA7, 0x0CA5C075,
    0xF874B172, 0x0CF914D5, 0x784D3280, 0x4E8CFEBC, 0xC569F575, 0xCDB2A091, 0x2CC016B4, 0x5C5F4421,
];

pub(crate) fn generate_unique_salt(count: usize, seed: u64, rng: &mut CRand) -> Vec<u64> {
    let mut salt: Vec<u64> = PREDEFINED_SALT[..count.min(PREDEFINED_SALT.len())]
        .iter()
        .map(|&salt| u64::from(salt))
        .collect();
    if count <= PREDEFINED_SALT.len() {
        for i in 0..count {
            salt[i] = salt[i]
                .wrapping_mul(salt[(i + 3) % count])
                .wrapping_add(seed);
        }
    } else {
        *rng = CRand::new(seed as u32);
        while salt.len() < count {
            let next = u64::from(rng.rand()) * u64::from(rng.rand());
            if next != 0 && !salt.contains(&next) {
                salt.push(next);
            }
        }
    }
    salt
}

#[inline]
fn hash_word(key: u64, hash: u64) -> u64 {
    let low = key & u64::from(u32::MAX);
    let high = key >> 32;
    hash ^ (hash << 7)
        ^ low.wrapping_mul(hash >> 3)
        ^ !(hash << 11).wrapping_add(high ^ (hash >> 5))
}

#[inline]
pub(crate) fn hash_ap(mut key: &[u8], mut hash: u64) -> u64 {
    while key.len() >= 8 {
        hash = hash_word(u64::from_le_bytes(key[..8].try_into().unwrap()), hash);
        key = &key[8..];
    }
    let mut count = 0;
    if key.len() >= 4 {
        let value = u64::from(u32::from_le_bytes(key[..4].try_into().unwrap()));
        hash ^= !(hash << 11).wrapping_add(value ^ (hash >> 5));
        key = &key[4..];
        count += 1;
    }
    if key.len() >= 2 {
        let value = u64::from(u16::from_le_bytes(key[..2].try_into().unwrap()));
        if count == 0 {
            hash ^= !(hash << 11).wrapping_add(value ^ (hash >> 5));
        } else {
            hash ^= (hash << 7) ^ value.wrapping_mul(hash >> 3);
        }
        key = &key[2..];
        count += 1;
    }
    if let Some(&value) = key.first() {
        hash = hash
            .wrapping_add((u64::from(value) ^ hash.wrapping_mul(0xA5A5A5A5)).wrapping_add(count));
    }
    hash
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hash_ap_matches_upstream_for_partial_words() {
        let key = b"ACGTTGCAAGGCTATTTGACCGT";
        let salt = 5_773_029_475_449_599_719;
        // Generated with the pinned C++ bloom_filter::hash_ap.
        let expected = [
            5_773_029_475_449_599_719,
            2_708_793_211_073_264_777,
            6_790_478_712_835_977_710,
            9_669_549_696_504_808_976,
            6_790_478_718_276_579_822,
            6_342_763_833_978_635_809,
            8_638_135_515_168_240_106,
            3_727_694_448_343_166_845,
            8_298_314_518_437_207_975,
        ];
        for (len, hash) in expected.into_iter().enumerate() {
            assert_eq!(hash_ap(&key[..len], salt), hash, "length {len}");
        }
    }

    #[test]
    fn block_start_matches_upstream_modulo() {
        let mut position = 1_u64;
        for start_count in [1, 9, 257, 805_437, 67_108_865, u64::MAX / 2, u64::MAX] {
            let filter = BloomFilter {
                start_count,
                start_reciprocal: u64::MAX / start_count,
                ..BloomFilter::default()
            };
            for value in [0, 1, start_count - 1, start_count, u64::MAX] {
                assert_eq!(
                    filter.block_start(value),
                    (value % start_count / 8) as usize
                );
            }
            for _ in 0..1000 {
                position = position.wrapping_mul(6364136223846793005).wrapping_add(1);
                assert_eq!(
                    filter.block_start(position),
                    (position % start_count / 8) as usize
                );
            }
        }
    }
}
