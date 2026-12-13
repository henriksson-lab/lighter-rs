//! Port of ErrorCorrection.cpp.
use crate::error_correction_h::{CorrectionOptions, ErrorCorrectionThreadArg};
use crate::kmer_code::{nuc_to_num, KmerCode, NUM_TO_NUC};
use crate::reads::Read;
use crate::store::Store;
use crate::utils::MAX_READ_LENGTH;

pub(crate) const CORRECTION_CHUNK: usize = 16;

pub fn error_correction_thread(arg: &ErrorCorrectionThreadArg<'_, '_>) {
    let mut kmer_code = KmerCode::new(arg.kmer_length);
    loop {
        let chunk = {
            let mut work = arg.read_batch.lock().unwrap();
            let pending = std::mem::take(&mut *work).into_slice();
            let size = pending.len().min(CORRECTION_CHUNK);
            let (chunk, remaining) = pending.split_at_mut(size);
            *work = remaining.iter_mut();
            chunk
        };
        if chunk.is_empty() {
            break;
        }
        for read in chunk {
            error_correction_wrapper(read, &mut kmer_code, arg.options, arg.trusted_kmers);
        }
    }
}

/// Recover an anchor when no original k-mer is trusted. Screen each candidate
/// with a small subset of windows before searching for its longest trusted run.
fn create_anchor(
    read: &mut [u8],
    qual: &[u8],
    fix: &mut [i32],
    stored_kmer: &mut [bool],
    kmer_code: &mut KmerCode,
    kmers: &Store,
) -> Option<usize> {
    let kmer_length = kmer_code.get_kmer_length();
    let mut max_len = 0;
    let mut max_position = 0;
    let mut max_change = 0;
    let mut tag = 0;
    let mut stored = [[false; MAX_READ_LENGTH]; 2];

    // Reuse the packed windows for the single-base probes. Each probe checks
    // the same window as upstream, with the candidate's two bits replaced.
    let mut windows = [*kmer_code; MAX_READ_LENGTH];
    let mut invalid_count = [0; MAX_READ_LENGTH];
    let mut rolling = *kmer_code;
    rolling.restart();
    let mut invalid = [false; MAX_READ_LENGTH];
    let mut count = 0;
    for (i, &base) in read.iter().enumerate() {
        let is_invalid = nuc_to_num(base) < 0;
        invalid[i] = is_invalid;
        count += usize::from(is_invalid);
        rolling.append(base);
        if i >= kmer_length {
            count -= usize::from(invalid[i - kmer_length]);
        }
        if i + 1 >= kmer_length {
            let left = i + 1 - kmer_length;
            windows[left] = rolling;
            invalid_count[left] = count;
        }
    }

    for (i, &is_invalid) in invalid[..read.len()].iter().enumerate() {
        let from = (i + 1).saturating_sub(kmer_length);
        for (j, base) in NUM_TO_NUC.into_iter().enumerate() {
            if base == read[i] {
                continue;
            }
            let loops = kmer_length.div_ceil(32);
            let mut candidate = false;
            for t in 0..loops {
                let left = (i + 1)
                    .saturating_sub((2 * loops - t - 1) * kmer_length / (2 * loops))
                    .min(read.len() - kmer_length);
                let offset = i.wrapping_sub(left);
                let code = if offset >= kmer_length {
                    // The single-base probe can lie just after the candidate.
                    Some(windows[left])
                } else if invalid_count[left] == usize::from(is_invalid) {
                    Some(windows[left].substitute(offset, j))
                } else {
                    None
                };
                if let Some(code) = code {
                    if !kmers.is_in(code) {
                        continue;
                    }
                    *kmer_code = code;
                    candidate = true;
                    break;
                }
            }
            if !candidate {
                continue;
            }

            let original = std::mem::replace(&mut read[i], base);
            for &base in &read[from..from + kmer_length - 1] {
                kmer_code.append(base);
            }
            let mut scanned = 0;
            let mut misses = 0;
            for &base in &read[from + kmer_length - 1..read.len().min(i + kmer_length)] {
                kmer_code.append(base);
                let found = kmers.is_in(*kmer_code);
                stored[tag][scanned] = found;
                if !found {
                    misses += 1;
                    if kmer_length - misses < max_len {
                        break;
                    }
                }
                scanned += 1;
            }

            let (mut run, mut longest) = (0, 0);
            for &found in &stored[tag][..scanned] {
                if found {
                    run += 1;
                } else {
                    longest = longest.max(run);
                    run = 0;
                }
            }
            longest = longest.max(run);
            if longest > max_len
                || (longest > 0
                    && longest == max_len
                    && !qual.is_empty()
                    && qual[i] < qual[max_position])
            {
                max_len = longest;
                max_position = i;
                max_change = j;
                tag = 1 - tag;
            }
            read[i] = original;
        }
    }

    if max_len == 0 {
        return None;
    }
    fix[max_position] = max_change as i32;
    let from = (max_position + 1).saturating_sub(kmer_length);
    let end = (max_position + 1).min(read.len() - kmer_length + 1);
    stored_kmer[from..end].copy_from_slice(&stored[1 - tag][..end - from]);
    Some(max_position)
}

#[derive(Default)]
struct Correction {
    count: i32,
    bad_prefix: usize,
    bad_suffix: usize,
    info: i32,
}

fn error_correction(
    read: &mut [u8],
    qual: &mut [u8],
    kmer_code: &mut KmerCode,
    options: CorrectionOptions,
    kmers: &Store,
) -> Correction {
    let mut result = Correction::default();
    let kmer_length = kmer_code.get_kmer_length();
    let read_length = read.len();
    if read_length < kmer_length {
        return result;
    }

    let kmer_count = read_length - kmer_length + 1;
    let mut stored_kmer = [false; MAX_READ_LENGTH];
    let mut fix = [-1; MAX_READ_LENGTH];
    let mut trusted = [false; MAX_READ_LENGTH];
    let mut trim_start = read_length;
    let mut ambiguous_count = 0;
    let mut alternative_count = 0;
    let mut no_candidate_kmer = false;

    kmer_code.restart();
    let mut has_anchor = false;
    for (i, &base) in read.iter().enumerate() {
        kmer_code.append(base);
        if i + 1 >= kmer_length {
            let found = kmers.is_in(*kmer_code);
            stored_kmer[i + 1 - kmer_length] = found;
            has_anchor |= found;
        }
    }

    let mut start = None;
    for (i, &stored) in stored_kmer[..kmer_count].iter().enumerate() {
        if stored {
            start.get_or_insert(i);
        } else if let Some(start) = start.take() {
            trusted[start..i + kmer_length - 1].fill(true);
        }
    }

    let mut create_anchor_pos = None;
    if !has_anchor {
        create_anchor_pos = create_anchor(read, qual, &mut fix, &mut stored_kmer, kmer_code, kmers);
        if create_anchor_pos.is_none() {
            result.info = 3;
            result.count = -1;
            return result;
        }
        alternative_count += 1;
    }
    if stored_kmer[..kmer_count].iter().all(|&stored| stored) {
        return result;
    }

    let mut longest_stored_kmer_count = 0;
    let mut stored_kmer_count = 0;
    let mut tag = 0;
    for (i, &stored) in stored_kmer[..kmer_count].iter().enumerate() {
        if stored {
            stored_kmer_count += 1;
        } else {
            if stored_kmer_count > longest_stored_kmer_count {
                longest_stored_kmer_count = stored_kmer_count;
                tag = i - stored_kmer_count;
            }
            stored_kmer_count = 0;
        }
    }
    if stored_kmer_count > longest_stored_kmer_count {
        longest_stored_kmer_count = stored_kmer_count;
        tag = kmer_count - stored_kmer_count;
    }
    if longest_stored_kmer_count == 0 {
        result.info = 3;
        result.count = -1;
        return result;
    }

    // Prepare the rolling code at the right side of the anchor.
    let mut k = tag + 1;
    while k < kmer_count && stored_kmer[k] {
        k += 1;
    }
    kmer_code.restart();
    let mut i = read_length + 1;
    if k < kmer_count {
        let backup = create_anchor_pos
            .map(|pos| std::mem::replace(&mut read[pos], NUM_TO_NUC[fix[pos] as usize]));
        if longest_stored_kmer_count < kmer_length {
            i = k + kmer_length - 1;
            for &base in &read[k..i] {
                kmer_code.append(base);
            }
        } else {
            i = k + kmer_length;
            for &base in &read[k..i] {
                kmer_code.append(base);
            }
            let mut found = false;
            for base in NUM_TO_NUC {
                if base == read[i - 1] {
                    continue;
                }
                let mut candidate = *kmer_code;
                candidate.shift_right();
                candidate.append(base);
                if kmers.is_in(candidate) {
                    let mut t = 0;
                    while t < kmer_length && i + t < read_length {
                        candidate.append(read[i + t]);
                        if !kmers.is_in(candidate) {
                            break;
                        }
                        t += 1;
                    }
                    if i + t == read_length || t >= kmer_length {
                        found = true;
                        break;
                    }
                }
            }
            if found {
                i = k + kmer_length - 1;
                for &base in &read[k - 1..i] {
                    kmer_code.append(base);
                }
            } else {
                for j in (0..kmer_length / 2).rev() {
                    i = k - j + kmer_length - 1;
                    for &base in &read[k - j - 1..i] {
                        kmer_code.append(base);
                    }
                    let mut found = false;
                    for base in NUM_TO_NUC {
                        if base == read[i - 1] {
                            continue;
                        }
                        let mut candidate = *kmer_code;
                        candidate.shift_right();
                        candidate.append(base);
                        if kmers.is_in(candidate) {
                            alternative_count += 1;
                            let mut t = 0;
                            while t <= kmer_length / 2 && i + t < read_length {
                                candidate.append(read[i + t]);
                                if !kmers.is_in(candidate) {
                                    break;
                                }
                                t += 1;
                            }
                            if t > kmer_length / 2 {
                                found = true;
                                break;
                            }
                        }
                    }
                    if found {
                        i -= 1;
                        kmer_code.shift_right();
                        break;
                    }
                }
            }
        }
        if let Some((pos, original)) = create_anchor_pos.zip(backup) {
            read[pos] = original;
        }
    }

    // Extend right, preferring the candidate that reaches farthest.
    while i < read_length {
        let fixed_kmer_code = *kmer_code;
        let mut max_to = None;
        let mut max_change = -1;
        let mut max_count = 0;
        let mut test_count = 0;
        let from = i + 1;
        let to = (i + kmer_length - 1).min(read_length - 1);
        let mut best_code = *kmer_code;
        for (j, base) in NUM_TO_NUC.into_iter().enumerate() {
            *kmer_code = fixed_kmer_code;
            kmer_code.append(base);
            if !kmers.is_in(*kmer_code) {
                continue;
            }
            max_to.get_or_insert(i);
            test_count += 1;
            k = from;
            while k <= to {
                kmer_code.append(read[k]);
                if !kmers.is_in(*kmer_code) {
                    break;
                }
                k += 1;
            }
            if k > to && to == read_length - 1 {
                for _ in 0..(kmer_length - 1 - (to + 1 - from)) {
                    for extension in NUM_TO_NUC {
                        let mut candidate = *kmer_code;
                        candidate.append(extension);
                        if kmers.is_in(candidate) {
                            kmer_code.append(extension);
                            k += 1;
                            break;
                        }
                    }
                }
            }
            let j = j as i32;
            if k > max_to.unwrap() {
                max_count = 1;
                max_to = Some(k);
                max_change = j;
                best_code = *kmer_code;
            } else if k == max_to.unwrap() {
                max_count += 1;
                if k == i + 1 && j == nuc_to_num(read[i]) {
                    max_count = 1;
                    max_change = j;
                    best_code = *kmer_code;
                } else if k == i + 1 && max_change == nuc_to_num(read[i]) {
                    max_count = 1;
                }
            }
        }
        if test_count > 1 {
            alternative_count += test_count - 1;
        }
        if max_to.is_none()
            || (max_count > 1 && (max_to.unwrap() <= to || to - i + 1 < kmer_length))
        {
            no_candidate_kmer |= max_to.is_none();
            trim_start = i;
            result.info = 2;
            break;
        }
        let max_to = max_to.unwrap();
        fix[i] = max_change;
        if max_count > 1 {
            fix[i] = -2;
            ambiguous_count += 1;
        }
        if max_to >= read_length {
            break;
        }
        if max_to <= to {
            *kmer_code = best_code;
            kmer_code.shift_right();
            i = max_to;
        } else {
            k = to + 2 - kmer_length;
            while k < kmer_count && stored_kmer[k] {
                k += 1;
            }
            if k >= kmer_count {
                break;
            }
            kmer_code.restart();
            i = k + kmer_length - 1;
            for pos in k..i {
                let base = if fix[pos] < 0 {
                    read[pos]
                } else {
                    NUM_TO_NUC[fix[pos] as usize]
                };
                kmer_code.append(base);
            }
        }
    }

    // Prepare the code at the other end of the anchor.
    if tag > 0 {
        let backup = create_anchor_pos
            .map(|pos| std::mem::replace(&mut read[pos], NUM_TO_NUC[fix[pos] as usize]));
        if longest_stored_kmer_count < kmer_length {
            kmer_code.restart();
            for &base in &read[tag..tag + kmer_length - 1] {
                kmer_code.append(base);
            }
            kmer_code.append(b'A');
        } else {
            for &base in &read[tag - 1..tag - 1 + kmer_length] {
                kmer_code.append(base);
            }
            let mut found = false;
            for base in NUM_TO_NUC {
                if base == read[tag - 1] {
                    continue;
                }
                let mut candidate = *kmer_code;
                candidate.append(b'A');
                candidate.prepend(base);
                if kmers.is_in(candidate) {
                    let mut t = 0;
                    while t < kmer_length && t + 1 < tag {
                        candidate.prepend(read[tag - t - 2]);
                        if !kmers.is_in(candidate) {
                            break;
                        }
                        t += 1;
                    }
                    if t == kmer_length || t + 1 >= tag {
                        found = true;
                        break;
                    }
                }
            }
            if found {
                kmer_code.restart();
                for &base in &read[tag..tag + kmer_length] {
                    kmer_code.append(base);
                }
            } else {
                for j in (0..kmer_length / 2).rev() {
                    kmer_code.restart();
                    for &base in &read[tag + j..tag + j + kmer_length] {
                        kmer_code.append(base);
                    }
                    let mut found = false;
                    for base in NUM_TO_NUC {
                        if base == read[tag + j] {
                            continue;
                        }
                        let mut candidate = *kmer_code;
                        candidate.append(b'A');
                        candidate.prepend(base);
                        if kmers.is_in(candidate) {
                            alternative_count += 1;
                            let mut t = 0;
                            while t <= kmer_length / 2 && t < tag + j {
                                candidate.prepend(read[tag + j - t - 1]);
                                if !kmers.is_in(candidate) {
                                    break;
                                }
                                t += 1;
                            }
                            if t > kmer_length / 2 {
                                found = true;
                                break;
                            }
                        }
                    }
                    if found {
                        tag += j + 1;
                        kmer_code.append(b'A');
                        break;
                    }
                }
            }
        }
        if let Some((pos, original)) = create_anchor_pos.zip(backup) {
            read[pos] = original;
        }
    }

    // Extend left. Signed coordinates preserve the upstream probe positions
    // when the candidate extends past the first base.
    let mut position = tag as i32 - 1;
    while position >= 0 {
        let i = position as usize;
        let fixed_kmer_code = *kmer_code;
        let mut min_to = read_length as i32 + 1;
        let mut min_change = -1;
        let mut min_count = 0;
        let mut test_count = 0;
        let mut best_code = *kmer_code;
        let from = position - 1;
        let to = (position - kmer_length as i32 + 1).max(0);
        for (j, base) in NUM_TO_NUC.into_iter().enumerate() {
            *kmer_code = fixed_kmer_code;
            kmer_code.prepend(base);
            if !kmers.is_in(*kmer_code) {
                continue;
            }
            if min_to == tag as i32 + 1 {
                min_to = position;
            }
            test_count += 1;
            let mut k = from;
            while k >= to {
                kmer_code.prepend(read[k as usize]);
                if !kmers.is_in(*kmer_code) {
                    break;
                }
                k -= 1;
            }
            if k < to && to == 0 {
                for _ in 0..(kmer_length as i32 - 1 - (from - to + 1)) {
                    for extension in NUM_TO_NUC {
                        let mut candidate = *kmer_code;
                        candidate.prepend(extension);
                        if kmers.is_in(candidate) {
                            kmer_code.prepend(extension);
                            k -= 1;
                            break;
                        }
                    }
                }
            }
            let j = j as i32;
            if k < min_to {
                min_count = 1;
                min_to = k;
                min_change = j;
                best_code = *kmer_code;
            } else if k == min_to {
                min_count += 1;
                if k == position - 1 && j == nuc_to_num(read[i]) {
                    min_count = 1;
                    min_change = j;
                    best_code = *kmer_code;
                } else if k == position - 1 && min_change == nuc_to_num(read[i]) {
                    min_count = 1;
                }
            }
        }
        if test_count > 1 {
            alternative_count += test_count - 1;
        }
        if min_to == read_length as i32 + 1
            || (min_count > 1 && (min_to >= to || position - to + 1 < kmer_length as i32))
        {
            no_candidate_kmer |= min_to == read_length as i32 + 1;
            result.bad_prefix = i + 1;
            result.info = 2;
            break;
        }
        fix[i] = min_change;
        if min_count > 1 {
            fix[i] = -2;
            ambiguous_count += 1;
        }
        if min_to < 0 {
            break;
        }
        if min_to >= to {
            *kmer_code = best_code;
            kmer_code.append(b'A');
            position = min_to;
        } else {
            let mut k = to - 1;
            while k >= 0 && stored_kmer[k as usize] {
                k -= 1;
            }
            if k < 0 {
                break;
            }
            kmer_code.restart();
            for i in k as usize + 1..k as usize + kmer_length {
                let base = if fix[i] < 0 {
                    read[i]
                } else {
                    NUM_TO_NUC[fix[i] as usize]
                };
                kmer_code.append(base);
            }
            position = k;
            kmer_code.append(b'A');
        }
    }

    // Limit correction density in a 20-base window. Low-quality bases count
    // half and ambiguous N calls do not count toward the limit.
    let adjust_max_cor = i32::from(
        alternative_count == 0
            && !trusted[..read_length]
                .iter()
                .zip(&fix)
                .any(|(&trusted, &fix)| trusted && fix != -1),
    );
    let mut correct_count = 0.0;
    let mut over_corrected = false;
    const OVER_CORRECT_WINDOW: usize = 20;
    for i in 0..read_length {
        if i >= OVER_CORRECT_WINDOW {
            let past = i - OVER_CORRECT_WINDOW;
            if fix[past] >= 0 && read[past] != b'N' {
                correct_count -= if !qual.is_empty() && qual[past] <= options.bad_quality {
                    0.5
                } else {
                    1.0
                };
            }
        }
        if fix[i] >= 0 && read[i] != b'N' {
            correct_count += if !qual.is_empty() && qual[i] <= options.bad_quality {
                0.5
            } else {
                1.0
            };
        }
        let mut maximum = options.max_correction;
        if i >= OVER_CORRECT_WINDOW && i + OVER_CORRECT_WINDOW - 1 < read_length {
            maximum += adjust_max_cor;
        }
        if correct_count > f64::from(maximum) && fix[i] >= 0 {
            fix[i] = 4;
            over_corrected = true;
        }
    }

    if over_corrected {
        let mut i = 0;
        while i < read_length {
            if fix[i] == 4 {
                fix[i] = -1;
                let mut tag = i as i32;
                let mut j = tag - 1;
                while j >= 0 && j > tag - kmer_length as i32 {
                    if fix[j as usize] >= 0 {
                        fix[j as usize] = -1;
                        tag = j;
                    }
                    j -= 1;
                }
                let mut tag = i;
                let mut j = i + 1;
                while j < read_length && j < tag + kmer_length {
                    if fix[j] >= 0 {
                        fix[j] = -1;
                        tag = j;
                    }
                    j += 1;
                }
                i = j;
            } else {
                i += 1;
            }
        }
    }

    for i in result.bad_prefix..trim_start {
        if fix[i] < 0 {
            continue;
        }
        let base = NUM_TO_NUC[fix[i] as usize];
        if read[i] != base {
            read[i] = base;
            if let Some(quality) = options.new_quality {
                if !qual.is_empty() {
                    qual[i] = quality;
                }
            }
            result.count += 1;
        }
    }
    result.bad_suffix = read_length - trim_start;
    if result.count == 0 && result.bad_prefix == 0 && result.bad_suffix == 0 {
        if ambiguous_count > 0 {
            result.info = 2;
            result.count = -1;
        } else if over_corrected {
            result.info = 1;
            result.count = -1;
        }
    }
    if no_candidate_kmer {
        result.info = 3;
    }
    result
}

pub fn error_correction_wrapper(
    read: &mut Read,
    kmer_code: &mut KmerCode,
    options: CorrectionOptions,
    kmers: &Store,
) {
    let len = read.seq.len();
    let mut result = error_correction(&mut read.seq, &mut read.qual, kmer_code, options, kmers);
    let mut interim = 0;
    if result.count == -1 {
        result.bad_prefix = 0;
        result.bad_suffix = 0;
    } else {
        if result.bad_prefix > len / 2 || result.bad_prefix > kmer_code.get_kmer_length() * 2 {
            let prefix = result.bad_prefix;
            let qual_end = prefix.min(read.qual.len());
            let partial = error_correction(
                &mut read.seq[..prefix],
                &mut read.qual[..qual_end],
                kmer_code,
                options,
                kmers,
            );
            if partial.count != -1 {
                result.bad_prefix = partial.bad_prefix;
                result.count += partial.count;
                interim += partial.bad_suffix;
            }
            result.info = result.info.max(partial.info);
        }
        if result.bad_suffix > len / 2 || result.bad_suffix > kmer_code.get_kmer_length() * 2 {
            let start = len - result.bad_suffix;
            let qual_start = start.min(read.qual.len());
            let partial = error_correction(
                &mut read.seq[start..],
                &mut read.qual[qual_start..],
                kmer_code,
                options,
                kmers,
            );
            if partial.count != -1 {
                result.bad_suffix = partial.bad_suffix;
                result.count += partial.count;
                interim += partial.bad_prefix;
            }
            result.info = result.info.max(partial.info);
        }
        if result.count == 0 && interim > 0 {
            result.count = -1;
            result.bad_prefix = 0;
            result.bad_suffix = 0;
        } else if options.allow_trimming {
            read.seq.truncate(len - result.bad_suffix);
        }
    }
    read.correction = result.count;
    read.bad_prefix = result.bad_prefix;
    read.bad_suffix = result.bad_suffix;
    read.info = result.info;
}
