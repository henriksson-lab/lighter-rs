# Verification

## Verification snapshot

The C++ and Rust executables produced byte-identical corrected reads after
decompression on Shovill’s 25× SKESA fixture. The upstream conformance harness
also checks the correction summaries and whether each executable can load
the other’s trusted-filter snapshot. [Shovill fixture results](https://github.com/henriksson-lab/shovill-rs/blob/main/VERIFICATION.md#verification-snapshot)

## Verify against upstream

```sh
git clone --branch v1.1.3 --depth 1 https://github.com/mourisl/Lighter.git /tmp/lighter-v1.1.3
make -C /tmp/lighter-v1.1.3
cargo build --features cli --release --locked
python3 tests/upstream_conformance.py /tmp/lighter-v1.1.3/lighter target/release/lighter
```

The check compares decompressed records and correction summaries across the sequential and parallel paths. It also checks output names (including a hidden gzip input), compares trusted-filter snapshots byte for byte, and loads each implementation's snapshot into the other. The unit tests include hash and legacy filter byte vectors generated from the pinned C++ headers.
