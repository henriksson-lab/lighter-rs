//! Port of KmerCode.h. The one-word and compile-time multiword representations
//! share their storage so the single-word build can inline the same hot path.
use crate::utils::MAX_KMER_LENGTH;

pub const K_BLOCK_NUM: usize = (MAX_KMER_LENGTH - 1) / 32 + 1;
pub const NUM_TO_NUC: [u8; 4] = *b"ACGT";

#[inline]
pub fn nuc_to_num(base: u8) -> i32 {
    match base {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => -1,
    }
}

#[derive(Clone, Copy)]
pub struct KmerCode {
    kmer_length: usize,
    invalid_pos: i32,
    code: [u64; K_BLOCK_NUM],
    mask: u64,
}

impl KmerCode {
    pub fn new(kmer_length: usize) -> Self {
        assert!((1..=MAX_KMER_LENGTH).contains(&kmer_length));
        let mask = u64::MAX >> (2 * (31 - (kmer_length - 1) % 32));
        Self {
            kmer_length,
            invalid_pos: -1,
            code: [0; K_BLOCK_NUM],
            mask,
        }
    }

    #[inline]
    pub fn restart(&mut self) {
        self.code.fill(0);
        self.invalid_pos = -1;
    }

    #[inline]
    pub fn get_code(&self) -> [u64; K_BLOCK_NUM] {
        self.code
    }

    pub fn get_code_i(&self, index: usize) -> u64 {
        self.code[index]
    }

    #[inline]
    pub fn get_kmer_length(&self) -> usize {
        self.kmer_length
    }

    #[inline]
    pub fn is_valid(&self) -> bool {
        self.invalid_pos == -1
    }

    #[inline]
    pub fn append(&mut self, base: u8) {
        self.shift_left();
        let digit = nuc_to_num(base);
        self.code[0] |= (digit & 3) as u64;
        if digit == -1 {
            self.invalid_pos = 0;
        }
    }

    #[inline]
    pub fn prepend(&mut self, base: u8) {
        self.shift_right();
        let digit = nuc_to_num(base);
        if digit == -1 {
            self.invalid_pos = self.kmer_length as i32 - 1;
        }
        let block = (self.kmer_length - 1) / 32;
        self.code[block] |= ((digit & 3) as u64) << (2 * ((self.kmer_length - 1) % 32));
    }

    /// Substitute a base in a window whose other bases are known to be valid.
    #[inline]
    pub(crate) fn substitute(mut self, offset: usize, digit: usize) -> Self {
        let position = self.kmer_length - 1 - offset;
        let shift = 2 * (position % 32);
        let word = &mut self.code[position / 32];
        *word = (*word & !(3 << shift)) | ((digit as u64) << shift);
        self.invalid_pos = -1;
        self
    }

    #[inline]
    pub fn shift_left(&mut self) {
        if self.invalid_pos != -1 {
            self.invalid_pos += 1;
        }
        let largest_block = (self.kmer_length - 1) / 32;
        for block in (1..=largest_block).rev() {
            self.code[block] = (self.code[block] << 2) | (self.code[block - 1] >> 62);
        }
        self.code[0] <<= 2;
        self.code[largest_block] &= self.mask;
        if self.invalid_pos >= self.kmer_length as i32 {
            self.invalid_pos = -1;
        }
    }

    #[inline]
    pub fn shift_right(&mut self) {
        if self.invalid_pos != -1 {
            self.invalid_pos -= 1;
        }
        let largest_block = (self.kmer_length - 1) / 32;
        for block in 0..largest_block {
            self.code[block] = (self.code[block] >> 2) | (self.code[block + 1] << 62);
        }
        self.code[largest_block] >>= 2;
    }
}
