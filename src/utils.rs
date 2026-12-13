//! Port of utils.h.
pub const MAX_READ_LENGTH: usize = 1024;
pub const MAX_ID_LENGTH: usize = 512;
pub const MAX_KMER_LENGTH: usize = 32;
pub const READ_BUFFER_PER_THREAD: usize = 1024;

/// The glibc rand/srand sequence used by the Linux reference executable.
/// Keep the state per run so concurrent callers cannot disturb sampling.
pub struct CRand {
    state: [u32; 31],
    front: usize,
    rear: usize,
}

impl CRand {
    pub fn new(seed: u32) -> Self {
        let mut rng = Self {
            state: [0; 31],
            front: 3,
            rear: 0,
        };
        rng.state[0] = seed.max(1);
        let mut word = rng.state[0] as i32 as i64;
        for value in &mut rng.state[1..] {
            word = (16807 * word).rem_euclid(2147483647);
            *value = word as u32;
        }
        for _ in 0..310 {
            rng.rand();
        }
        rng
    }

    pub fn rand(&mut self) -> u32 {
        let value = self.state[self.front].wrapping_add(self.state[self.rear]);
        self.state[self.front] = value;
        self.front = (self.front + 1) % 31;
        self.rear = (self.rear + 1) % 31;
        value >> 1
    }

    pub fn probability(&mut self) -> f64 {
        f64::from(self.rand()) / f64::from(i32::MAX)
    }
}
