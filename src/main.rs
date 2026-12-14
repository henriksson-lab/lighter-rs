//! Port of main.cpp. The executable in src/bin delegates to this driver.
#[cfg(feature = "cli")]
use std::ffi::OsString;
use std::io;
use std::path::PathBuf;
#[cfg(feature = "cli")]
use std::process::ExitCode;
use std::sync::Mutex;
use std::thread;

use crate::error_correction::{
    error_correction_thread, error_correction_wrapper, CORRECTION_CHUNK,
};
use crate::error_correction_h::{CorrectionOptions, ErrorCorrectionThreadArg};
use crate::get_kmers::{
    sample_kmers_in_read, sample_kmers_thread, store_kmers_thread, store_trusted_kmers,
};
use crate::get_kmers_h::{
    SampleKmersThreadArg, SamplePattern, StoreKmersThreadArg, SAMPLE_PATTERN_COUNT,
};
use crate::kmer_code::KmerCode;
use crate::reads::{MemoryReads, Outputs, Read, Reads, TrainingReads};
use crate::store::Store;
use crate::utils::{CRand, MAX_KMER_LENGTH, MAX_READ_LENGTH, READ_BUFFER_PER_THREAD};

#[cfg(feature = "cli")]
const LIGHTER_VERSION: &str = "Lighter v1.1.3";

#[derive(Clone, Debug)]
pub struct Options {
    pub read_files: Vec<PathBuf>,
    pub kmer_length: usize,
    pub genome_size: u64,
    pub alpha: Option<f64>,
    pub output_directory: PathBuf,
    pub threads: usize,
    pub max_correction: Option<i32>,
    pub allow_trimming: bool,
    pub discard: bool,
    pub ignore_quality: bool,
    pub new_quality: Option<u8>,
    pub zlib_level: u32,
    pub save_trusted_kmers: Option<PathBuf>,
    pub load_trusted_kmers: Option<PathBuf>,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            read_files: Vec::new(),
            kmer_length: 0,
            genome_size: 0,
            alpha: None,
            output_directory: PathBuf::from("./"),
            threads: 1,
            max_correction: None,
            allow_trimming: false,
            discard: false,
            ignore_quality: false,
            new_quality: None,
            zlib_level: 1,
            save_trusted_kmers: None,
            load_trusted_kmers: None,
        }
    }
}

/// Algorithm settings shared by the file and in-memory workflows.
#[derive(Clone, Debug)]
pub struct CorrectionConfig {
    pub kmer_length: usize,
    pub genome_size: u64,
    /// Set to `None` to estimate the sampling rate from the reads.
    pub alpha: Option<f64>,
    pub threads: usize,
    pub max_correction: Option<i32>,
    pub allow_trimming: bool,
    /// Remove unfixable reads independently in each group. This can break pairing.
    pub discard: bool,
    pub ignore_quality: bool,
    pub new_quality: Option<u8>,
}

impl CorrectionConfig {
    pub fn new(kmer_length: usize, genome_size: u64) -> Self {
        Self::from(&Options {
            kmer_length,
            genome_size,
            ..Options::default()
        })
    }
}

impl From<&Options> for CorrectionConfig {
    fn from(options: &Options) -> Self {
        Self {
            kmer_length: options.kmer_length,
            genome_size: options.genome_size,
            alpha: options.alpha,
            threads: options.threads,
            max_correction: options.max_correction,
            allow_trimming: options.allow_trimming,
            discard: options.discard,
            ignore_quality: options.ignore_quality,
            new_quality: options.new_quality,
        }
    }
}

#[derive(Default, Debug, Clone, Copy, PartialEq, Eq)]
pub struct Summary {
    pub corrected_bases: u64,
    pub trimmed_reads: u64,
    pub trimmed_bases: u64,
    pub discarded_reads: u64,
    pub total_reads: u64,
    pub error_free_reads: u64,
}

struct OutputThreadArg<'a> {
    summary: &'a mut Summary,
    read_batch: &'a [Read],
    options: &'a Options,
    outputs: &'a mut Outputs,
    file_index: usize,
}

#[cfg(feature = "cli")]
fn print_help() {
    print!(concat!(
        "Usage: ./lighter [OPTIONS]\n",
        "OPTIONS:\n",
        "Required parameters:\n",
        "\t-r seq_file: seq_file is the path to the sequence file. Can use multiple -r to specifiy multiple sequence files\n",
        "\t             The file can be fasta and fastq, and can be gzip'ed with extension *.gz.\n",
        "\t             When the input file is *.gz, the corresponding output file will also be gzip'ed.\n",
        "\t-k kmer_length genome_size alpha: (see README for information on setting alpha)\n",
        "\t\t\t\t\tor\n",
        "\t-K kmer_length genom_size: in this case, the genome size should be relative accurate.\n",
        "Other parameters:\n",
        "\t-od output_file_directory: (default: ./)\n",
        "\t-t num_of_threads: number of threads to use (default: 1)\n",
        "\t-maxcor INT: the maximum number of corrections within a 20bp window (default: 4)\n",
        "\t-trim: allow trimming (default: false)\n",
        "\t-discard: discard unfixable reads. Will LOSE paired-end matching when discarding (default: false)\n",
        "\t-noQual: ignore the quality socre (default: false)\n",
        "\t-newQual ascii_quality_score: set the quality for the bases corrected to the specified score (default: not used)\n",
        "\t-saveTrustedKmers file: save the trusted kmers to specified file then stop (default: not used)\n",
        "\t-loadTrustedKmers file: directly get solid kmers from specified file (default: not used)\n",
        "\t-zlib compress_level: set the compression level(0-9) of gzip (default: 1)\n",
        "\t-h: print the help message and quit\n",
        "\t-v: print the version information and quit\n"
    ));
}

#[cfg(feature = "cli")]
fn string_to_uint64(value: &std::ffi::OsStr) -> io::Result<u64> {
    value
        .to_str()
        .and_then(|value| value.parse().ok())
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "expected a numeric genome size",
            )
        })
}

#[allow(dead_code)]
fn extract_kmer(sequence: &[u8], offset: usize, kmer_length: usize, buffer: &mut [u8]) {
    buffer[..kmer_length].copy_from_slice(&sequence[offset..offset + kmer_length]);
    buffer[kmer_length] = 0;
}

fn get_cumulative_binomial_distribution(f: &mut [f64], length: usize, p: f64) {
    let mut coefficient = 1.0;
    let mut exponent = (1.0 - p).powf(length as f64);
    f[0] = exponent;
    for i in 1..=length {
        coefficient = coefficient / i as f64 * (length - i + 1) as f64;
        exponent = exponent / (1.0 - p) * p;
        f[i] = f[i - 1] + coefficient * exponent;
    }
}

#[allow(dead_code)]
fn get_good_quality(reads: &mut Reads) -> io::Result<u8> {
    if !reads.has_quality() {
        return Ok(127);
    }
    let mut histogram = [0; 300];
    let mut read = Read::default();
    let mut total = 0;
    while total < 1_000_000 && reads.next(&mut read)? {
        let quality = read.qual.first().copied().unwrap_or(0);
        histogram[usize::from(quality)] += 1;
        total += 1;
    }
    let mut count = 0;
    for (i, frequency) in histogram.into_iter().enumerate() {
        count += frequency;
        if f64::from(count) > f64::from(total) * 0.25 {
            return Ok(i as u8);
        }
    }
    Ok(300_u16 as u8)
}

fn get_bad_quality<S: TrainingReads>(reads: &mut S) -> io::Result<u8> {
    if !reads.has_quality() {
        return Ok(0);
    }
    let mut last_histogram = [0; 300];
    let mut first_histogram = [0; 300];
    let mut record = S::Record::default();
    let mut total = 0;
    while total < 1_000_000 && reads.next_record(&mut record)? {
        let read = record.as_ref();
        let last = read.qual.last().copied().unwrap_or(0);
        let first = read.qual.first().copied().unwrap_or(0);
        last_histogram[usize::from(last)] += 1;
        first_histogram[usize::from(first)] += 1;
        total += 1;
    }
    let percentile = |histogram: [i32; 300]| {
        let mut count = 0;
        for (i, frequency) in histogram.into_iter().enumerate() {
            count += frequency;
            if f64::from(count) > f64::from(total) * 0.05 {
                return i;
            }
        }
        300
    };
    Ok(percentile(last_histogram).min(percentile(first_histogram).saturating_sub(1)) as u8)
}

fn infer_alpha<S: TrainingReads>(reads: &mut S, genome_size: u64) -> io::Result<f64> {
    let mut record = S::Record::default();
    let mut total_len = 0_u64;
    while reads.next_record(&mut record)? {
        total_len += record.as_ref().seq.len() as u64;
    }
    Ok(7.0 / (total_len as f64 / genome_size as f64))
}

fn print_log(message: &str) {
    eprintln!("[{}] {message}", chrono::Local::now().format("%F %T"));
}

fn update_summary(read: &Read, discard: bool, allow_trimming: bool, summary: &mut Summary) {
    if read.correction == 0 {
        summary.error_free_reads += 1;
    } else if read.correction > 0 {
        summary.corrected_bases += read.correction as u64;
    } else if discard {
        summary.discarded_reads += 1;
    }
    if allow_trimming && read.bad_suffix > 0 {
        summary.trimmed_reads += 1;
        summary.trimmed_bases += read.bad_suffix as u64;
    }
    summary.total_reads += 1;
}

fn print_summary(summary: &Summary) {
    let errors = summary.total_reads - summary.error_free_reads;
    let avg_corrections = if errors == 0 {
        0.0
    } else {
        summary.corrected_bases as f64 / errors as f64
    };
    let avg_trimmed = if summary.trimmed_reads == 0 {
        0.0
    } else {
        summary.trimmed_bases as f64 / summary.trimmed_reads as f64
    };
    eprintln!(
        "Processed {} reads:\n\t{} are error-free\n\tCorrected {} bases({avg_corrections:.6} corrections for reads with errors)\n\tTrimmed {} reads with average trimmed bases {avg_trimmed:.6}\n\tDiscard {} reads",
        summary.total_reads, summary.error_free_reads, summary.corrected_bases, summary.trimmed_reads, summary.discarded_reads,
    );
}

fn output_thread(arg: OutputThreadArg<'_>) -> io::Result<()> {
    for read in arg.read_batch {
        update_summary(
            read,
            arg.options.discard,
            arg.options.allow_trimming,
            arg.summary,
        );
    }
    arg.outputs
        .output_batch(arg.read_batch, arg.options.allow_trimming, arg.file_index)
}

#[cfg(feature = "cli")]
pub fn run_cli(args: impl IntoIterator<Item = OsString>) -> ExitCode {
    let mut args = args.into_iter().peekable();
    if args.peek().is_none() {
        print_help();
        return ExitCode::FAILURE;
    }
    match main(&mut args) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("{error}");
            ExitCode::FAILURE
        }
    }
}

#[cfg(feature = "cli")]
fn main(args: &mut impl Iterator<Item = OsString>) -> io::Result<()> {
    let mut options = Options::default();
    let mut explicit_alpha = false;
    let mut infer_alpha = false;
    while let Some(argument) = args.next() {
        let mut next = || {
            args.next().ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("missing value after {}", argument.to_string_lossy()),
                )
            })
        };
        match argument.to_str() {
            Some("-r") => options.read_files.push(next()?.into()),
            Some("-od") => options.output_directory = next()?.into(),
            Some("-t") => options.threads = parse_number(next()?, "thread count")?,
            Some("-maxcor") => {
                options.max_correction = Some(parse_number(next()?, "maximum correction count")?)
            }
            Some("-k" | "-K") => {
                options.kmer_length = parse_number(next()?, "k-mer length")?;
                options.genome_size = string_to_uint64(&next()?)?;
                if argument == "-k" {
                    explicit_alpha = true;
                    options.alpha = Some(parse_number(next()?, "alpha")?);
                } else {
                    infer_alpha = true;
                }
            }
            Some("-trim") => options.allow_trimming = true,
            Some("-discard") => options.discard = true,
            Some("-noQual") => options.ignore_quality = true,
            Some("-newQual") => options.new_quality = next()?.as_encoded_bytes().first().copied(),
            Some("-stable") => {}
            Some("-saveTrustedKmers") => options.save_trusted_kmers = Some(next()?.into()),
            Some("-loadTrustedKmers") => options.load_trusted_kmers = Some(next()?.into()),
            Some("-zlib") => options.zlib_level = parse_number(next()?, "compression level")?,
            Some("-h") => {
                print_help();
                return Ok(());
            }
            Some("-v") => {
                println!("{LIGHTER_VERSION}");
                return Ok(());
            }
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("Unknown argument {}", argument.to_string_lossy()),
                ))
            }
        }
    }
    if explicit_alpha && infer_alpha {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "Can not use both -k and -K.",
        ));
    }
    if !explicit_alpha && !infer_alpha {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "Require -k or -K parameter!",
        ));
    }
    run(&options)?;
    Ok(())
}

#[cfg(feature = "cli")]
fn parse_number<T: std::str::FromStr>(value: OsString, name: &str) -> io::Result<T> {
    value
        .to_str()
        .and_then(|value| value.parse().ok())
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("invalid {name}: {}", value.to_string_lossy()),
            )
        })
}

/// Run the three passes with independent per-run state. The file names and
/// summary follow Lighter even when invoked directly as a Rust library.
pub fn run(options: &Options) -> io::Result<Summary> {
    validate(options)?;
    let mut directory = std::fs::DirBuilder::new();
    directory.recursive(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::DirBuilderExt;
        directory.mode(0o700);
    }
    directory.create(&options.output_directory)?;
    let mut reads = Reads::default();
    let mut outputs = Outputs::new();
    reads.set_output_directory(options.output_directory.clone());
    reads.set_compress_level(options.zlib_level);
    reads.set_discard(options.discard);
    for path in &options.read_files {
        reads.add_read_file(path, &mut outputs)?;
    }

    print_log("=============Start====================");
    let config = CorrectionConfig::from(options);
    let (trusted_kmers, correction_options) = train(
        &mut reads,
        &config,
        options.load_trusted_kmers.as_deref(),
        print_log,
    )?;
    if let Some(path) = &options.save_trusted_kmers {
        trusted_kmers.bloom_output(path)?;
        outputs.close()?;
        print_log(&format!(
            "The trusted kmers are saved in file {}.",
            path.display()
        ));
        return Ok(Summary::default());
    }

    reads.rewind()?;
    let mut kmer_code = KmerCode::new(options.kmer_length);
    let mut summary = Summary::default();
    if options.threads == 1 {
        let mut read = Read::default();
        while reads.next(&mut read)? {
            error_correction_wrapper(
                &mut read,
                &mut kmer_code,
                correction_options,
                &trusted_kmers,
            );
            update_summary(&read, options.discard, options.allow_trimming, &mut summary);
            outputs.output(&read, options.allow_trimming, reads.current_file())?;
        }
    } else if options.threads == 2 {
        let capacity = READ_BUFFER_PER_THREAD * options.threads;
        let mut batch = Vec::with_capacity(capacity);
        loop {
            let (used, file_index) = reads.get_batch(&mut batch, capacity, true, true)?;
            if used == 0 {
                break;
            }
            correct_batch(
                &mut batch[..used],
                2,
                options.kmer_length,
                correction_options,
                &trusted_kmers,
            );
            output_thread(OutputThreadArg {
                summary: &mut summary,
                read_batch: &batch[..used],
                options,
                outputs: &mut outputs,
                file_index,
            })?;
        }
    } else {
        correct_pipeline(
            &mut reads,
            &mut outputs,
            &mut summary,
            options,
            correction_options,
            &trusted_kmers,
        )?;
    }
    outputs.close()?;
    print_log("Finish error correction");
    print_summary(&summary);
    Ok(summary)
}

fn train<S: TrainingReads>(
    reads: &mut S,
    options: &CorrectionConfig,
    loading: Option<&std::path::Path>,
    log: impl Fn(&str),
) -> io::Result<(Store, CorrectionOptions)> {
    let mut alpha = options.alpha.unwrap_or(-1.0);
    if options.alpha.is_none() && loading.is_none() {
        log("Scanning the input files to infer alpha(sampling rate)");
        alpha = infer_alpha(reads, options.genome_size)?;
        log(&format!(
            "Average coverage is {:.3} and alpha is {:.3}",
            7.0 / alpha,
            alpha
        ));
        reads.rewind()?;
    }

    let bloom_size = (options.genome_size as f64 * 1.5) as u64;
    let mut rng = CRand::new(1);
    let mut kmers = Store::new(bloom_size, 0.01, &mut rng)?;
    let mut trusted_kmers = Store::new(bloom_size, 0.0005, &mut rng)?;
    trusted_kmers.set_num_of_threads(options.threads);
    let mut bad_quality = if options.ignore_quality {
        0
    } else {
        get_bad_quality(reads)?
    };
    if bad_quality == 0 {
        log("No quality score used.");
    } else {
        log(&format!(
            "Bad quality threshold is \"{}\"",
            char::from(bad_quality)
        ));
    }
    reads.rewind()?;

    let mut max_correction = options.max_correction.unwrap_or(4);
    let mut kmer_code = KmerCode::new(options.kmer_length);
    if let Some(path) = loading {
        trusted_kmers.bloom_input(path)?;
        log(&format!(
            "Finish loading trusted kmers from file {}.",
            path.display()
        ));
    } else {
        rng = CRand::new(17);
        if options.threads == 1 {
            let mut record = S::Record::default();
            while reads.next_record(&mut record)? {
                let read = record.as_ref();
                sample_kmers_in_read(
                    &read.seq,
                    options.kmer_length,
                    alpha,
                    &mut kmer_code,
                    &kmers,
                    &mut rng,
                );
            }
        } else {
            let mut patterns: Vec<SamplePattern> =
                vec![[0; MAX_READ_LENGTH / 8]; SAMPLE_PATTERN_COUNT];
            for pattern in &mut patterns {
                for k in 0..MAX_READ_LENGTH {
                    if rng.probability() < alpha {
                        pattern[k / 8] |= 1 << (k % 8);
                    }
                }
            }
            kmers.set_num_of_threads(options.threads);
            let reads = Mutex::new(&mut *reads);
            let arg = SampleKmersThreadArg {
                kmer_length: options.kmer_length,
                kmers: &kmers,
                reads: &reads,
                sample_patterns: &patterns,
            };
            thread::scope(|scope| {
                let workers: Vec<_> = (0..options.threads / 2)
                    .map(|_| scope.spawn(|| sample_kmers_thread(&arg)))
                    .collect();
                for worker in workers {
                    worker.join().unwrap()?;
                }
                Ok::<_, io::Error>(())
            })?;
        }

        let table_afp = kmers.get_fp();
        kmers.freeze();
        let mut threshold = [0; MAX_KMER_LENGTH + 1];
        for (i, threshold) in threshold
            .iter_mut()
            .enumerate()
            .take(options.kmer_length + 1)
            .skip(1)
        {
            let d = ((0.1 / alpha * 2.0) as i32).max(2);
            let p = 1.0 - (1.0 - alpha).powf(f64::from(d));
            let mut distribution = [0.0; MAX_KMER_LENGTH + 1];
            get_cumulative_binomial_distribution(
                &mut distribution,
                i,
                p + table_afp - p * table_afp,
            );
            *threshold = distribution[..=i]
                .iter()
                .position(|&value| value >= 1.0 - 0.5 * 1e-2)
                .unwrap_or(i);
        }
        log("Finish sampling kmers");
        log(&format!(
            "Bloom filter A's false positive rate: {table_afp:.6}"
        ));
        if options.max_correction.is_none() && table_afp > 0.1 {
            max_correction += 1;
            if bad_quality != 0 {
                bad_quality += 1;
                log(&format!("The error rate is high. Lighter adjusts -maxcor to {max_correction} and bad quality threshold to \"{}\".", char::from(bad_quality)));
            } else {
                log(&format!(
                    "The error rate is high. Lighter adjusts -maxcor to {max_correction}."
                ));
            }
        }
        reads.rewind()?;
        if options.threads == 1 {
            let mut record = S::Record::default();
            while reads.next_record(&mut record)? {
                let read = record.as_ref();
                store_trusted_kmers(
                    &read.seq,
                    &read.qual,
                    options.kmer_length,
                    bad_quality,
                    &threshold,
                    &mut kmer_code,
                    &kmers,
                    &trusted_kmers,
                );
            }
        } else {
            let reads = Mutex::new(&mut *reads);
            let arg = StoreKmersThreadArg {
                kmer_length: options.kmer_length,
                threshold: &threshold,
                kmers: &kmers,
                trusted_kmers: &trusted_kmers,
                reads: &reads,
                bad_quality,
            };
            thread::scope(|scope| {
                let workers: Vec<_> = (0..options.threads)
                    .map(|_| scope.spawn(|| store_kmers_thread(&arg)))
                    .collect();
                for worker in workers {
                    worker.join().unwrap()?;
                }
                Ok::<_, io::Error>(())
            })?;
        }
        log("Finish storing trusted kmers");
    }

    drop(kmers);
    trusted_kmers.freeze();
    Ok((
        trusted_kmers,
        CorrectionOptions {
            max_correction,
            allow_trimming: options.allow_trimming,
            new_quality: options.new_quality,
            bad_quality,
        },
    ))
}

/// Train and correct the supplied reads in place without opening or writing files.
///
/// Each group corresponds to one upstream `-r` input. Use separate groups for
/// paired FASTQ mates. Within a group the original order is preserved, and the
/// read fields report the correction count, bad ends, and failure reason.
/// Headers and Phred ASCII quality bytes should be supplied without newlines.
/// An initial FASTA/FASTQ marker is optional for in-memory records.
pub fn run_in_memory(groups: &mut [Vec<Read>], config: &CorrectionConfig) -> io::Result<Summary> {
    validate_config(config)?;
    validate_records(groups.iter().flatten())?;
    if groups.iter().all(Vec::is_empty) {
        return Ok(Summary::default());
    }

    let corrector = Corrector::train(&mut MemoryReads::new(groups), config)?;
    let mut summary = Summary::default();
    for group in groups {
        corrector.correct_validated(group, &mut summary);
        if config.discard {
            group.retain(|read| read.correction >= 0);
        }
    }
    Ok(summary)
}

/// A trained set of trusted k-mers that can correct one reusable chunk at a time.
/// Training makes multiple passes over the supplied source.
pub struct Corrector {
    trusted: Store,
    config: CorrectionConfig,
    options: CorrectionOptions,
}

impl Corrector {
    /// Train from a replayable source of valid reads, starting from its beginning.
    pub fn train(source: &mut impl TrainingReads, config: &CorrectionConfig) -> io::Result<Self> {
        validate_config(config)?;
        source.rewind()?;
        let (trusted, options) = train(source, config, None, |_| {})?;
        Ok(Self {
            trusted,
            config: config.clone(),
            options,
        })
    }

    /// Correct a batch in place and accumulate statistics. Records with a
    /// negative correction count stay in the slice so callers can keep mates
    /// together and choose how to handle failures.
    pub fn correct_chunk(&self, reads: &mut [Read], summary: &mut Summary) -> io::Result<()> {
        validate_records(reads.iter())?;
        self.correct_validated(reads, summary);
        Ok(())
    }

    fn correct_validated(&self, reads: &mut [Read], summary: &mut Summary) {
        correct_batch(
            reads,
            self.config.threads,
            self.config.kmer_length,
            self.options,
            &self.trusted,
        );
        for read in reads {
            if self.config.allow_trimming && read.correction >= 0 {
                read.qual.truncate(read.seq.len());
            }
            update_summary(
                read,
                self.config.discard,
                self.config.allow_trimming,
                summary,
            );
        }
    }
}

fn validate_records<'a>(reads: impl IntoIterator<Item = &'a Read>) -> io::Result<()> {
    for read in reads {
        let marker_len = usize::from(!read.id.starts_with(b"@") && !read.id.starts_with(b">"));
        if read.id.len() + marker_len + 1 >= crate::utils::MAX_ID_LENGTH
            || read.seq.is_empty()
            || read.seq.len() + 1 >= MAX_READ_LENGTH
            || (!read.qual.is_empty() && read.qual.len() != read.seq.len())
            || [&read.id, &read.seq, &read.qual]
                .iter()
                .any(|field| field.contains(&b'\n') || field.contains(&0))
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "invalid or oversized in-memory read",
            ));
        }
    }
    Ok(())
}

fn correct_batch(
    batch: &mut [Read],
    workers: usize,
    kmer_length: usize,
    options: CorrectionOptions,
    trusted_kmers: &Store,
) {
    let workers = workers.min(batch.len().div_ceil(CORRECTION_CHUNK));
    if workers <= 1 {
        let mut kmer_code = KmerCode::new(kmer_length);
        for read in batch {
            error_correction_wrapper(read, &mut kmer_code, options, trusted_kmers);
        }
        return;
    }
    let read_batch = Mutex::new(batch.iter_mut());
    let arg = ErrorCorrectionThreadArg {
        kmer_length,
        trusted_kmers,
        read_batch: &read_batch,
        options,
    };
    thread::scope(|scope| {
        for _ in 1..workers {
            scope.spawn(|| error_correction_thread(&arg));
        }
        error_correction_thread(&arg);
    });
}

fn correct_pipeline(
    reads: &mut Reads,
    outputs: &mut Outputs,
    summary: &mut Summary,
    options: &Options,
    correction_options: CorrectionOptions,
    trusted_kmers: &Store,
) -> io::Result<()> {
    let capacity = READ_BUFFER_PER_THREAD * (options.threads - 1);
    let use_output_thread = options.threads >= 6;
    let workers = options.threads - 1 - usize::from(use_output_thread);
    thread::scope(|scope| {
        let mut batch = Vec::with_capacity(capacity);
        let mut spare = Some(Vec::with_capacity(capacity));
        let mut spare_output = Some(Vec::with_capacity(capacity));
        let mut output_state = Some((outputs, summary));
        let mut correction_worker: Option<thread::ScopedJoinHandle<'_, (Vec<Read>, usize, usize)>> =
            None;
        let mut output_worker: Option<thread::ScopedJoinHandle<'_, _>> = None;
        loop {
            let (used, file_index) = reads.get_batch(&mut batch, capacity, true, true)?;
            let previous = correction_worker
                .take()
                .map(|worker| worker.join().unwrap());
            if let Some(worker) = output_worker.take() {
                let (buffer, outputs, summary) = worker.join().unwrap()?;
                output_state = Some((outputs, summary));
                spare_output = Some(buffer);
            }
            if used > 0 {
                let mut next = spare.take().or_else(|| spare_output.take()).unwrap();
                std::mem::swap(&mut batch, &mut next);
                correction_worker = Some(scope.spawn(move || {
                    correct_batch(
                        &mut next[..used],
                        workers,
                        options.kmer_length,
                        correction_options,
                        trusted_kmers,
                    );
                    (next, used, file_index)
                }));
            }
            if let Some((previous, used, file_index)) = previous {
                let (outputs, summary) = output_state.take().unwrap();
                if use_output_thread {
                    output_worker = Some(scope.spawn(move || {
                        output_thread(OutputThreadArg {
                            summary,
                            read_batch: &previous[..used],
                            options,
                            outputs,
                            file_index,
                        })?;
                        Ok::<_, io::Error>((previous, outputs, summary))
                    }));
                } else {
                    output_thread(OutputThreadArg {
                        summary,
                        read_batch: &previous[..used],
                        options,
                        outputs,
                        file_index,
                    })?;
                    spare = Some(previous);
                    output_state = Some((outputs, summary));
                }
            }
            if used == 0 {
                if let Some(worker) = output_worker {
                    worker.join().unwrap()?;
                }
                return Ok(());
            }
        }
    })
}

fn validate(options: &Options) -> io::Result<()> {
    validate_config(&CorrectionConfig::from(options))?;
    let invalid = |message| Err(io::Error::new(io::ErrorKind::InvalidInput, message));
    if options.read_files.is_empty() {
        return invalid("specify at least one -r input");
    }
    if options.zlib_level > 9 {
        return invalid("Compress level must be 0-9.");
    }
    if options.save_trusted_kmers.is_some() && options.load_trusted_kmers.is_some() {
        return invalid("Can't use both -saveTrustedKmers and -loadTrustedKmers at the same time.");
    }
    Ok(())
}

fn validate_config(options: &CorrectionConfig) -> io::Result<()> {
    let invalid = |message| Err(io::Error::new(io::ErrorKind::InvalidInput, message));
    if !(1..=MAX_KMER_LENGTH).contains(&options.kmer_length) {
        return invalid("k-mer length is outside the configured range");
    }
    if options.genome_size == 0 || options.threads == 0 {
        return invalid("genome size and thread count must be positive");
    }
    if options
        .alpha
        .is_some_and(|alpha| !alpha.is_finite() || alpha <= 0.0 || alpha > 1.0)
    {
        return invalid("alpha must be greater than zero and at most one");
    }
    Ok(())
}
