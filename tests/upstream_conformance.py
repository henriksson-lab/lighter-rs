#!/usr/bin/env python3
"""Compare the Rust CLI with a locally built Lighter v1.1.3 reference."""

import argparse
import gzip
from pathlib import Path
import random
import shutil
import subprocess
import tempfile


def fixture(workdir):
    rng = random.Random(13)
    genome_size = 18000
    genome = "".join(rng.choices("ACGT", k=genome_size))
    complement = str.maketrans("ACGT", "TGCA")

    def reads(mate):
        for index in range(13000):
            start = rng.randrange(genome_size - 150)
            length = rng.choice([85, 100, 150])
            sequence = genome[start : start + length]
            if mate == 2:
                sequence = sequence.translate(complement)[::-1]
            sequence = list(sequence)
            quality = ["I"] * length
            errors = rng.choices([0, 1, 2, 3, 7, 14], [25, 32, 25, 10, 6, 2])[0]
            for position in rng.sample(range(length), errors):
                sequence[position] = rng.choice("ACGTN")
                quality[position] = rng.choice("I##%")
            yield f"test:{index}/{mate}", "".join(sequence), "".join(quality)

    mates = [workdir / "R1.fq.gz", workdir / "R2.fq.gz"]
    for mate, path in enumerate(mates, 1):
        with gzip.open(path, "wt", encoding="ascii") as output:
            for name, sequence, quality in reads(mate):
                output.write(f"@{name}\n{sequence}\n+\n{quality}\n")
    fasta = workdir / "reads.fa"
    with fasta.open("w", encoding="ascii") as output:
        for name, sequence, _quality in reads(1):
            output.write(f">{name}\n{sequence}\n")
    return str(genome_size), mates, fasta


def run(binary, output, reads, options):
    output.mkdir(parents=True)
    inputs = []
    for path in reads:
        inputs.extend(["-r", str(path)])
    command = [str(binary), "-od", str(output), *inputs, *map(str, options)]
    process = subprocess.run(command, capture_output=True, text=True, check=False)
    if process.returncode:
        raise AssertionError(f"{command} exited {process.returncode}\n{process.stderr}")
    return process.stderr.partition("Processed ")[2]


def output_bytes(path):
    if path.suffix == ".gz":
        return gzip.decompress(path.read_bytes())
    return path.read_bytes()


def compare_reads(reference, actual):
    expected_files = sorted(reference.glob("*.cor.*"))
    assert expected_files, f"no output reads in {reference}"
    assert [path.name for path in expected_files] == [
        path.name for path in sorted(actual.glob("*.cor.*"))
    ]
    for expected in expected_files:
        left = output_bytes(expected)
        right = output_bytes(actual / expected.name)
        if left != right:
            offset = next(
                (i for i, (a, b) in enumerate(zip(left, right)) if a != b),
                min(len(left), len(right)),
            )
            raise AssertionError(
                f"{expected.name} differs at decompressed byte {offset}\n"
                f"upstream {left[offset:offset+80]!r}\nRust {right[offset:offset+80]!r}"
            )


def check(workdir, upstream, rust):
    genome_size, mates, fasta = fixture(workdir)
    dotfile = workdir / ".fq.gz"
    shutil.copyfile(mates[0], dotfile)
    shovill_options = ["-K", 32, genome_size, "-maxcor", 1]
    cases = [
        (f"threads-{threads}", mates, [*shovill_options, "-t", threads])
        for threads in (1, 2, 3, 4, 6)
    ]
    cases += [
        (
            "trim",
            mates,
            ["-k", 21, genome_size, ".1", "-trim", "-newQual", "B", "-noQual", "-discard", "-zlib", 0],
        ),
        ("fasta", [fasta], ["-k", 25, genome_size, ".1", "-t", 4]),
        ("dotfile", [dotfile], ["-k", 21, genome_size, ".1"]),
    ]

    for name, reads, options in cases:
        reference, actual = workdir / "cpp" / name, workdir / "rust" / name
        expected_summary = run(upstream, reference, reads, options)
        actual_summary = run(rust, actual, reads, options)
        assert expected_summary == actual_summary, (expected_summary, actual_summary)
        assert "Corrected 0 bases" not in actual_summary, name
        compare_reads(reference, actual)
        print(f"{name}: matching reads and correction summary", flush=True)

    for threads in (1, 4):
        options = [*shovill_options, "-t", threads]
        cpp_filter = workdir / f"cpp-{threads}.bloom"
        rust_filter = workdir / f"rust-{threads}.bloom"
        run(upstream, workdir / f"save-cpp-{threads}", mates, [*options, "-saveTrustedKmers", cpp_filter])
        run(rust, workdir / f"save-rust-{threads}", mates, [*options, "-saveTrustedKmers", rust_filter])
        assert cpp_filter.read_bytes() == rust_filter.read_bytes(), threads

        inputs = [(upstream, rust_filter), (rust, cpp_filter)]
        for index, (binary, other_filter) in enumerate(inputs):
            output = workdir / f"load-{threads}-{index}"
            run(binary, output, mates, [*options, "-loadTrustedKmers", other_filter])
            compare_reads(workdir / "cpp" / f"threads-{threads}", output)
        print(f"threads-{threads}: identical filters and cross-loading in both directions", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("upstream", type=Path)
    parser.add_argument("rust", type=Path)
    options = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="lighter-conformance-") as workdir:
        check(Path(workdir), options.upstream.resolve(strict=True), options.rust.resolve(strict=True))


if __name__ == "__main__":
    main()
