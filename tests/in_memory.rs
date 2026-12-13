use std::fs;
use std::io::{self, Write};
use std::path::PathBuf;
use std::time::{SystemTime, UNIX_EPOCH};

use lighter::{run, run_in_memory, CorrectionConfig, Options, Read};

struct TempDir(PathBuf);

impl TempDir {
    fn new() -> io::Result<Self> {
        let path = std::env::temp_dir().join(format!(
            "lighter-memory-{}-{}",
            std::process::id(),
            SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        fs::create_dir(&path)?;
        Ok(Self(path))
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn fixture() -> [Vec<Read>; 2] {
    let mut random = 17_u64;
    let mut next = || {
        random = random.wrapping_mul(6364136223846793005).wrapping_add(1);
        (random >> 32) as usize
    };
    let genome: Vec<_> = (0..1800).map(|_| b"ACGT"[next() % 4]).collect();
    std::array::from_fn(|group| {
        (0..(950 + group * 11))
            .map(|i| {
                let start = next() % (genome.len() - 100);
                let mut sequence = genome[start..start + 100].to_vec();
                let mut quality = vec![b'I'; sequence.len()];
                let error = next() % sequence.len();
                sequence[error] = b"ACGTN"[next() % 5];
                quality[error] = b'#';
                if i % 23 == 0 {
                    sequence[60..].fill(b'N');
                    quality[60..].fill(b'#');
                }
                Read::new(format!("read-{group}-{i}/{}", group + 1), sequence, quality)
            })
            .collect()
    })
}

#[test]
fn memory_and_files_have_the_same_reads_and_summary() -> io::Result<()> {
    let temp = TempDir::new()?;
    let read_files: Vec<_> = (0..2).map(|i| temp.0.join(format!("R{i}.fq"))).collect();

    for threads in [1, 4] {
        let mut reads = fixture();
        for (group, path) in reads.iter().zip(&read_files) {
            let mut output = io::BufWriter::new(fs::File::create(path)?);
            for read in group {
                output.write_all(b"@")?;
                output.write_all(&read.id)?;
                output.write_all(b"\n")?;
                output.write_all(&read.seq)?;
                output.write_all(b"\n+\n")?;
                output.write_all(&read.qual)?;
                output.write_all(b"\n")?;
            }
            output.flush()?;
        }
        let options = Options {
            read_files: read_files.clone(),
            kmer_length: 21,
            genome_size: 1800,
            output_directory: temp.0.join(format!("out-{threads}")),
            threads,
            allow_trimming: true,
            discard: threads > 1,
            new_quality: Some(b'B'),
            max_correction: Some(1),
            ..Options::default()
        };
        let expected = run(&options)?;
        let summary = run_in_memory(&mut reads, &CorrectionConfig::from(&options))?;
        assert_eq!(expected, summary);
        assert!(summary.corrected_bases > 0);
        assert!(summary.trimmed_reads > 0);
        for (index, group) in reads.iter().enumerate() {
            let bytes = fs::read(options.output_directory.join(format!("R{index}.cor.fq")))?;
            let lines: Vec<_> = bytes
                .strip_suffix(b"\n")
                .unwrap()
                .split(|&c| c == b'\n')
                .collect();
            assert_eq!(lines.len(), group.len() * 4);
            for (record, read) in lines.as_chunks::<4>().0.iter().zip(group) {
                let header = record[0].split(|&c| c == b' ').next().unwrap();
                assert_eq!(&header[1..], read.id);
                assert_eq!(record[1], read.seq);
                assert_eq!(record[3], read.qual);
            }
        }
    }
    Ok(())
}

#[test]
fn invalid_memory_input_returns_before_correction() {
    let mut groups = [vec![Read::new(b"id", b"ACGT", b"I")]];
    let config = CorrectionConfig::new(21, 1000);
    assert_eq!(
        run_in_memory(&mut groups, &config).unwrap_err().kind(),
        io::ErrorKind::InvalidInput
    );
    assert_eq!(groups[0][0].seq, b"ACGT");
}

#[cfg(unix)]
#[test]
fn rewinding_reuses_the_open_fastx_stream() -> io::Result<()> {
    let temp = TempDir::new()?;
    for extension in ["fa", "fa.gz"] {
        let path = temp.0.join(format!("reads.{extension}"));
        let mut file = lighter::file::File::default();
        file.open(&path, true)?;
        file.puts(b">read\nACGT\n")?;
        file.close()?;
        file.open(&path, false)?;
        let mut line = Vec::new();
        assert!(file.gets(&mut line)?);
        assert_eq!(line, b">read\n");
        fs::rename(&path, temp.0.join(format!("moved.{extension}")))?;
        file.rewind()?;
        assert!(file.gets(&mut line)?);
        assert_eq!(line, b">read\n");
        assert!(file.gets(&mut line)?);
        assert_eq!(line, b"ACGT\n");
    }
    Ok(())
}

#[test]
fn rewinding_plain_output_seeks_to_start() -> io::Result<()> {
    let temp = TempDir::new()?;
    let path = temp.0.join("reads.fa");
    let mut file = lighter::file::File::default();
    file.open(&path, true)?;
    file.puts(b">read\nACGT\n")?;
    file.rewind()?;
    file.puts(b">test\n")?;
    file.close()?;
    assert_eq!(fs::read(path)?, b">test\nACGT\n");
    Ok(())
}
