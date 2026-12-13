//! Port of GetKmers.cpp.
use std::{io, thread};

use crate::get_kmers_h::{SampleKmersThreadArg, StoreKmersThreadArg, SAMPLE_PATTERN_COUNT};
use crate::kmer_code::KmerCode;
use crate::reads::TrainingReads;
use crate::store::Store;
use crate::utils::{CRand, MAX_KMER_LENGTH, MAX_READ_LENGTH, READ_BUFFER_PER_THREAD};

struct SampleKmersPutThreadArg<'a> {
    kmers: &'a Store,
    kmer_codes: &'a [KmerCode],
}

fn sample_kmers_put_thread(arg: SampleKmersPutThreadArg<'_>) {
    for &code in arg.kmer_codes {
        arg.kmers.put(code, true);
    }
}

pub fn sample_kmers_thread<S: TrainingReads>(arg: &SampleKmersThreadArg<'_, S>) -> io::Result<()> {
    thread::scope(|scope| {
        let mut read_batch = Vec::with_capacity(128);
        let mut kmer_code = KmerCode::new(arg.kmer_length);
        let buffer_capacity = 10 * MAX_READ_LENGTH;
        let mut buffer = Vec::with_capacity(buffer_capacity);
        let mut spare_buffer = Some(Vec::with_capacity(buffer_capacity));
        let mut put_thread: Option<thread::ScopedJoinHandle<'_, Vec<KmerCode>>> = None;
        loop {
            let (used, file_index) = arg
                .reads
                .lock()
                .unwrap()
                .training_batch(&mut read_batch, 128)?;
            if used == 0 {
                break;
            }
            for record in &read_batch[..used] {
                let read = record.as_ref();
                let seq_len = read.seq.len() + usize::from(S::MEMORY);
                let seq = read.seq.strip_suffix(b"\n").unwrap_or(&read.seq);
                // The upstream worker hashes the raw header, including the newline.
                // C++ trims the quality newline at the sequence line's index.
                let qual = if read.qual.get(seq_len - 1) == Some(&b'\n') {
                    &read.qual[..seq_len - 1]
                } else {
                    &read.qual
                };
                let mut tag = file_index as i32;
                if S::MEMORY && !read.id.starts_with(b"@") && !read.id.starts_with(b">") {
                    let marker = if qual.is_empty() { b'>' } else { b'@' };
                    tag = tag
                        .wrapping_mul(17)
                        .wrapping_add(i32::from(marker) - i32::from(b'A'));
                }
                for &base in &read.id {
                    tag = tag
                        .wrapping_mul(17)
                        .wrapping_add(i32::from(base as i8) - i32::from(b'A'));
                }
                if S::MEMORY {
                    tag = tag
                        .wrapping_mul(17)
                        .wrapping_add(i32::from(b'\n') - i32::from(b'A'));
                }
                for &base in seq {
                    tag = tag
                        .wrapping_mul(7)
                        .wrapping_add(i32::from(base as i8) - i32::from(b'A'));
                }
                for &base in qual {
                    tag = tag
                        .wrapping_mul(17)
                        .wrapping_add(i32::from(base as i8) - i32::from(b'A'));
                }
                let pattern =
                    &arg.sample_patterns[tag.rem_euclid(SAMPLE_PATTERN_COUNT as i32) as usize];
                if seq_len - 1 < arg.kmer_length {
                    continue;
                }
                for (i, &base) in seq.iter().enumerate() {
                    kmer_code.append(base);
                    if i + 1 >= arg.kmer_length && pattern[i / 8] & (1 << (i % 8)) != 0 {
                        buffer.push(kmer_code);
                    }
                }
                if buffer.len() >= 9 * MAX_READ_LENGTH {
                    let mut next = match put_thread.take() {
                        Some(worker) => worker.join().unwrap(),
                        None => spare_buffer.take().unwrap(),
                    };
                    next.clear();
                    std::mem::swap(&mut buffer, &mut next);
                    put_thread = Some(scope.spawn(move || {
                        sample_kmers_put_thread(SampleKmersPutThreadArg {
                            kmers: arg.kmers,
                            kmer_codes: &next,
                        });
                        next
                    }));
                }
            }
        }
        if let Some(worker) = put_thread {
            worker.join().unwrap();
        }
        sample_kmers_put_thread(SampleKmersPutThreadArg {
            kmers: arg.kmers,
            kmer_codes: &buffer,
        });
        Ok(())
    })
}

pub fn sample_kmers_in_read(
    read: &[u8],
    kmer_length: usize,
    alpha: f64,
    kmer_code: &mut KmerCode,
    kmers: &Store,
    rng: &mut CRand,
) {
    kmer_code.restart();
    for (i, &base) in read.iter().enumerate() {
        kmer_code.append(base);
        if i + 1 >= kmer_length && rng.probability() < alpha {
            kmers.put(*kmer_code, false);
        }
    }
}

pub fn store_kmers_thread<S: TrainingReads>(arg: &StoreKmersThreadArg<'_, S>) -> io::Result<()> {
    let mut read_batch = Vec::with_capacity(READ_BUFFER_PER_THREAD);
    let mut kmer_code = KmerCode::new(arg.kmer_length);
    loop {
        let (used, _) = arg
            .reads
            .lock()
            .unwrap()
            .training_batch(&mut read_batch, READ_BUFFER_PER_THREAD)?;
        if used == 0 {
            return Ok(());
        }
        for record in &read_batch[..used] {
            let read = record.as_ref();
            store_trusted_kmers(
                read.seq.strip_suffix(b"\n").unwrap_or(&read.seq),
                read.qual.strip_suffix(b"\n").unwrap_or(&read.qual),
                arg.kmer_length,
                arg.bad_quality,
                arg.threshold,
                &mut kmer_code,
                arg.kmers,
                arg.trusted_kmers,
            );
        }
    }
}

#[allow(clippy::too_many_arguments)]
pub fn store_trusted_kmers(
    read: &[u8],
    qual: &[u8],
    kmer_length: usize,
    bad_quality: u8,
    threshold: &[usize; MAX_KMER_LENGTH + 1],
    kmer_code: &mut KmerCode,
    kmers: &Store,
    trusted_kmers: &Store,
) {
    if read.len() < kmer_length {
        return;
    }
    let occur_count = read.len() - kmer_length + 1;
    let mut occur = [false; MAX_READ_LENGTH];
    let mut trusted_position = [false; MAX_READ_LENGTH];
    kmer_code.restart();
    for (i, &base) in read.iter().enumerate() {
        kmer_code.append(base);
        if i + 1 >= kmer_length {
            occur[i + 1 - kmer_length] = kmers.is_in(*kmer_code);
        }
    }

    let (mut zero_count, mut one_count) = (0, 0);
    for i in 0..read.len() {
        if i >= kmer_length {
            if occur[i - kmer_length] {
                one_count -= 1;
            } else {
                zero_count -= 1;
            }
        }
        if i < occur_count {
            if occur[i] {
                one_count += 1;
            } else {
                zero_count += 1;
            }
        }
        if !qual.is_empty() && qual[i] <= bad_quality {
            continue;
        }
        trusted_position[i] = one_count > threshold[one_count + zero_count];
    }

    one_count = 0;
    kmer_code.restart();
    for (i, &base) in read.iter().enumerate() {
        one_count += usize::from(trusted_position[i]);
        if i >= kmer_length {
            one_count -= usize::from(trusted_position[i - kmer_length]);
        }
        kmer_code.append(base);
        if one_count == kmer_length {
            trusted_kmers.put(*kmer_code, true);
        }
    }
}
