# lighter-rs

A Rust translation of [Lighter v1.1.3](https://github.com/mourisl/Lighter/tree/d8621db12352895662404b38a4b61862eaf60f6a)
(`d8621db`) for correcting sequencing reads using sampled k-mers and Bloom
filters. The package provides the `lighter` executable and library.

* 2026-12-13 — Moved out of the Shovill workspace into a standalone Cargo package.

## About this translation

This experimental, LLM-assisted port keeps the upstream sampling, filter
construction, and correction passes. The in-memory API lets Rust callers
correct reads they have already loaded. Please report discrepancies with
the upstream version, options, and a small set of reads.
[Henriksson Lab’s Rust translation notes](https://github.com/henriksson-lab/rustification)

## Verification snapshot

The C++ and Rust executables produced byte-identical corrected reads after
decompression on Shovill’s 25× SKESA fixture. The upstream conformance harness
also checks the correction summaries and whether each executable can load
the other’s trusted-filter snapshot. [Shovill fixture results](https://github.com/henriksson-lab/shovill-rs#verification-snapshot)

## Build and run

```sh
cargo build --features cli --release --locked
target/release/lighter -r R1.fq.gz -r R2.fq.gz -K 32 5000000 -t 4 -maxcor 1 -od corrected
```

For file-based workflows in Rust, call `lighter::run(&Options)`.

## In-memory reads

`run_in_memory` accepts one vector per input library file. Put paired mates in separate vectors and keep them in the same order. Supply sequence, header, and Phred ASCII quality bytes without line terminators. Use an empty quality vector for FASTA. The header marker is optional.

```rust
use lighter::{run_in_memory, CorrectionConfig, Read, Summary};

fn correct(mate1: Vec<Read>, mate2: Vec<Read>, genome_size: u64)
    -> std::io::Result<([Vec<Read>; 2], Summary)>
{
    let mut groups = [mate1, mate2];
    let mut config = CorrectionConfig::new(32, genome_size);
    config.threads = 4;
    config.max_correction = Some(1);
    let summary = run_in_memory(&mut groups, &config)?;
    Ok((groups, summary))
}
```

Construct records with `Read::new(id, sequence, quality)`. Training borrows the input bytes. Correction updates sequences, qualities, and per-read metadata in place. Input order is preserved within each group. Enabling `discard` removes unfixable reads independently from each group and can break pairing.

## Source mapping

| Upstream | Rust |
| --- | --- |
| `main.cpp` | `src/main.rs` |
| `ErrorCorrection.cpp` | `src/error_correction.rs` |
| `ErrorCorrection.h` | `src/error_correction_h.rs` |
| `GetKmers.cpp` | `src/get_kmers.rs` |
| `GetKmers.h` | `src/get_kmers_h.rs` |
| `File.h` | `src/file.rs` |
| `Reads.h` | `src/reads.rs` |
| `KmerCode.h` | `src/kmer_code.rs` |
| `Store.h` | `src/store.rs` |
| `bloom_filter.hpp` | `src/bloom_filter.rs` |
| `old_bloom_filter.hpp` | `src/old_bloom_filter.rs` |
| `utils.h` | `src/utils.rs` |

Rust functions use snake case. Overloads for byte keys share a slice API, and Rust constructors, `Clone`, operators, and ownership represent the corresponding C++ special members. `src/lib.rs` and `src/bin/lighter.rs` are Cargo entry points. The active workflow retains separate sampling, trusted k-mer collection, and correction passes. It uses the original blocked Bloom filters, sampling patterns, batched work, double-buffered insertion, and ordered output pipeline. Anchor recovery reuses packed k-mer windows while testing the same substitutions and candidate windows as upstream. The vendored legacy Bloom filter is also available as a separate module.

The PRNG reproduces Linux glibc's `rand` sequence using run-local state. The blocked filter uses aligned atomic words for overlapping concurrent writes and a byte-aligned lookup table after each write pass. The legacy filter uses its original 32-bit salt and hash arithmetic. Trusted-filter snapshots use the Linux little-endian layout and must be loaded with the same genome size. File rewinds reuse the original open input. Gzip uses flate2 with zlib-rs, so compressed bytes can differ while the FASTA or FASTQ records match. Rust returns errors for malformed records and parameters whose handling in the reference depended on unchecked buffers or uninitialized values.

## Verify against upstream

```sh
git clone --branch v1.1.3 --depth 1 https://github.com/mourisl/Lighter.git /tmp/lighter-v1.1.3
make -C /tmp/lighter-v1.1.3
cargo build --features cli --release --locked
python3 tests/upstream_conformance.py /tmp/lighter-v1.1.3/lighter target/release/lighter
```

The check compares decompressed records and correction summaries across the sequential and parallel paths. It also checks output names (including a hidden gzip input), compares trusted-filter snapshots byte for byte, and loads each implementation's snapshot into the other. The unit tests include hash and legacy filter byte vectors generated from the pinned C++ headers.

## License

See the upstream [LICENSE](LICENSE) and [NOTICE](NOTICE).
