//! Port of old_bloom_filter.hpp. Lighter's executable uses bloom_filter.rs;
//! this earlier implementation retains one position lookup per salt.
use std::io;
use std::sync::atomic::{AtomicU32, AtomicU8, Ordering::Relaxed};

use crate::bloom_filter::PREDEFINED_SALT;
use crate::utils::CRand;

#[derive(Clone, Debug, Default)]
pub struct BloomParameters(pub crate::bloom_filter::BloomParameters);

impl BloomParameters {
    pub fn new(count: u64, fprate: f64, seed: u64) -> Self {
        let mut parameters = crate::bloom_filter::BloomParameters {
            projected_element_count: count,
            false_positive_probability: fprate,
            random_seed: seed,
            ..Default::default()
        };
        parameters.compute_parameters(1, 0);
        Self(parameters)
    }

    pub fn is_valid(&self) -> bool {
        self.0.is_valid()
    }

    pub fn compute_optimal_parameters(&mut self) -> bool {
        self.0.compute_parameters(1, 0)
    }
}

#[derive(Default)]
pub struct BloomFilter {
    salt: Vec<u32>,
    bit_table: Vec<AtomicU8>,
    table_size: usize,
    projected_element_count: u64,
    inserted_element_count: AtomicU32,
    random_seed: u64,
    desired_false_positive_probability: f64,
    parallel_insert: bool,
    size_list: Vec<usize>,
}

impl BloomFilter {
    pub fn new(parameters: &BloomParameters, rng: &mut CRand) -> io::Result<Self> {
        let p = &parameters.0;
        let table_size = p.optimal_parameters.table_size;
        if table_size == 0
            || !table_size.is_multiple_of(8)
            || p.optimal_parameters.number_of_hashes == 0
        {
            return Err(io::Error::other("invalid Bloom filter dimensions"));
        }
        let random_seed = p.random_seed.wrapping_mul(0xA5A5A5A5).wrapping_add(1);
        let salt = generate_unique_salt(p.optimal_parameters.number_of_hashes, random_seed, rng);
        let mut bit_table = Vec::new();
        bit_table.try_reserve_exact(table_size / 8)?;
        bit_table.resize_with(table_size / 8, || AtomicU8::new(0));
        Ok(Self {
            salt,
            bit_table,
            table_size,
            projected_element_count: p.projected_element_count,
            random_seed,
            desired_false_positive_probability: p.false_positive_probability,
            ..Self::default()
        })
    }

    pub fn is_empty(&self) -> bool {
        self.table_size == 0
    }

    pub fn clear(&mut self) {
        for byte in &mut self.bit_table {
            *byte.get_mut() = 0;
        }
        *self.inserted_element_count.get_mut() = 0;
    }

    pub fn occupancy(&self) -> f64 {
        let used: u64 = self
            .bit_table
            .iter()
            .map(|byte| u64::from(byte.load(Relaxed).count_ones()))
            .sum();
        used as f64 / self.size() as f64
    }

    pub fn get_actual_fp(&self) -> f64 {
        self.occupancy().powf(self.hash_count() as f64)
    }

    pub fn insert(&self, key: &[u8]) {
        for &salt in &self.salt {
            let (index, bit) = self.compute_indices(hash_ap(key, salt));
            let byte = &self.bit_table[index / 8];
            if self.parallel_insert {
                byte.fetch_or(1 << bit, Relaxed);
            } else {
                byte.store(byte.load(Relaxed) | (1 << bit), Relaxed);
            }
        }
        self.inserted_element_count.fetch_add(1, Relaxed);
    }

    pub fn insert_range<'a>(&self, keys: impl IntoIterator<Item = &'a [u8]>) {
        for key in keys {
            self.insert(key);
        }
    }

    pub fn contains(&self, key: &[u8]) -> bool {
        for &salt in &self.salt {
            let (index, bit) = self.compute_indices(hash_ap(key, salt));
            if self.bit_table[index / 8].load(Relaxed) & (1 << bit) == 0 {
                return false;
            }
        }
        true
    }

    pub fn contains_all<'a>(&self, keys: impl IntoIterator<Item = &'a [u8]>) -> Option<&'a [u8]> {
        keys.into_iter().find(|key| !self.contains(key))
    }

    pub fn contains_none<'a>(&self, keys: impl IntoIterator<Item = &'a [u8]>) -> Option<&'a [u8]> {
        keys.into_iter().find(|key| self.contains(key))
    }

    pub fn size(&self) -> usize {
        self.size_list.last().copied().unwrap_or(self.table_size)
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
        self.bit_table
            .iter()
            .map(|byte| byte.load(Relaxed))
            .collect()
    }

    pub fn hash_count(&self) -> usize {
        self.salt.len()
    }

    fn compute_indices(&self, hash: u32) -> (usize, usize) {
        let mut index = u64::from(hash) % self.table_size as u64;
        for &size in self.size_list.iter().skip(1) {
            index %= size as u64;
        }
        (index as usize, index as usize % 8)
    }

    pub fn set_num_of_threads(&mut self, count: usize) {
        self.parallel_insert = count > 1;
    }
}

fn generate_unique_salt(count: usize, seed: u64, rng: &mut CRand) -> Vec<u32> {
    let seed = seed as u32;
    let mut salt = PREDEFINED_SALT[..count.min(PREDEFINED_SALT.len())].to_vec();
    if count <= PREDEFINED_SALT.len() {
        for i in 0..count {
            salt[i] = salt[i]
                .wrapping_mul(salt[(i + 3) % count])
                .wrapping_add(seed);
        }
    } else {
        *rng = CRand::new(seed);
        while salt.len() < count {
            let next = rng.rand().wrapping_mul(rng.rand());
            if next != 0 && !salt.contains(&next) {
                salt.push(next);
            }
        }
    }
    salt
}

fn hash_ap(mut key: &[u8], mut hash: u32) -> u32 {
    while let Some((chunk, rest)) = key.split_first_chunk::<8>() {
        let low = u32::from_le_bytes(chunk[..4].try_into().unwrap());
        let high = u32::from_le_bytes(chunk[4..].try_into().unwrap());
        hash ^= (hash << 7)
            ^ low.wrapping_mul(hash >> 3)
            ^ !(hash << 11).wrapping_add(high ^ (hash >> 5));
        key = rest;
    }
    let mut count = 0;
    if let Some((chunk, rest)) = key.split_first_chunk::<4>() {
        let value = u32::from_le_bytes(*chunk);
        hash ^= !(hash << 11).wrapping_add(value ^ (hash >> 5));
        key = rest;
        count += 1;
    }
    if let Some((chunk, rest)) = key.split_first_chunk::<2>() {
        let value = u32::from(u16::from_le_bytes(*chunk));
        if count == 0 {
            hash ^= !(hash << 11).wrapping_add(value ^ (hash >> 5));
        } else {
            hash ^= (hash << 7) ^ value.wrapping_mul(hash >> 3);
        }
        key = rest;
        count += 1;
    }
    if let Some(&value) = key.first() {
        hash = hash
            .wrapping_add((u32::from(value) ^ hash.wrapping_mul(0xA5A5A5A5)).wrapping_add(count));
    }
    hash
}

impl Clone for BloomFilter {
    fn clone(&self) -> Self {
        Self {
            salt: self.salt.clone(),
            bit_table: self
                .bit_table
                .iter()
                .map(|byte| AtomicU8::new(byte.load(Relaxed)))
                .collect(),
            table_size: self.table_size,
            projected_element_count: self.projected_element_count,
            inserted_element_count: AtomicU32::new(self.element_count()),
            random_seed: self.random_seed,
            desired_false_positive_probability: self.desired_false_positive_probability,
            parallel_insert: self.parallel_insert,
            size_list: self.size_list.clone(),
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
                && self.bit_table.len() == other.bit_table.len()
                && self
                    .bit_table
                    .iter()
                    .zip(&other.bit_table)
                    .all(|(a, b)| a.load(Relaxed) == b.load(Relaxed)))
    }
}

macro_rules! bit_operation {
    ($trait:ident, $method:ident, $assign_trait:ident, $assign_method:ident, $operation:tt) => {
        impl std::ops::$assign_trait<&BloomFilter> for BloomFilter {
            fn $assign_method(&mut self, rhs: &BloomFilter) {
                if self.hash_count() == rhs.hash_count() && self.table_size == rhs.table_size && self.random_seed == rhs.random_seed {
                    for (left, right) in self.bit_table.iter_mut().zip(&rhs.bit_table) {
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

pub struct CompressibleBloomFilter(BloomFilter);

impl CompressibleBloomFilter {
    pub fn new(parameters: &BloomParameters, rng: &mut CRand) -> io::Result<Self> {
        let mut filter = BloomFilter::new(parameters, rng)?;
        filter.size_list.push(filter.table_size);
        Ok(Self(filter))
    }

    pub fn size(&self) -> usize {
        self.0.size()
    }

    pub fn compress(&mut self, percentage: f64) -> bool {
        if !(0.0 < percentage && percentage < 100.0) {
            return false;
        }
        let original = self.size();
        let size = (original as f64 * (1.0 - percentage / 100.0)) as usize & !7;
        if size < 8 || size >= original {
            return false;
        }
        self.0.desired_false_positive_probability = self.0.effective_fpp();
        let bytes = size / 8;
        let (prefix, tail) = self.0.bit_table.split_at_mut(bytes);
        for (i, byte) in tail.iter_mut().enumerate() {
            *prefix[i % bytes].get_mut() |= *byte.get_mut();
        }
        self.0.bit_table.truncate(bytes);
        self.0.size_list.push(size);
        true
    }
}

impl std::ops::Deref for CompressibleBloomFilter {
    type Target = BloomFilter;

    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

impl std::ops::DerefMut for CompressibleBloomFilter {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bloom_filter::DEFAULT_SEED;

    #[test]
    fn legacy_filter_matches_upstream_hash_and_compression() -> io::Result<()> {
        let params = BloomParameters::new(8, 0.1, DEFAULT_SEED);
        let mut filter = CompressibleBloomFilter::new(&params, &mut CRand::new(1))?;
        let bytes = b"ACGTTGCAAGGCTATTTGACCGT";
        let keys = [3, 7, 9, 16].map(|len| &bytes[..len]);
        filter.insert_range(keys);
        // Generated using the pinned C++ old_bloom_filter.hpp.
        assert_eq!(filter.0.salt[0], 2_584_245_991);
        assert_eq!(filter.table(), [0x02, 0x22, 0x32, 0x33, 0x10]);
        assert!(filter.compress(25.0));
        assert_eq!(filter.size(), 24);
        assert_eq!(filter.table(), [0x33, 0x32, 0x32]);
        assert_eq!(filter.contains_all(keys), None);
        Ok(())
    }
}
