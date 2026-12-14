//! Port of Reads.h.
use std::ffi::OsStr;
use std::io::{self, Write};
use std::path::{Path, PathBuf};

use crate::file::File;
use crate::utils::{MAX_ID_LENGTH, MAX_READ_LENGTH};

const MAX_READ_FILE: usize = 100;

#[derive(Default)]
pub struct Read {
    pub id: Vec<u8>,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
    /// Number of changed bases, or -1 for an unfixable read.
    pub correction: i32,
    /// Length of the unresolved prefix in bases.
    pub bad_prefix: usize,
    /// Length of the unresolved suffix in bases, removed when trimming is enabled.
    pub bad_suffix: usize,
    /// Lighter status code. 0 is none, 1 is overcorrection, 2 is ambiguity,
    /// and 3 means no trusted candidate.
    pub info: i32,
}

impl Read {
    /// Construct a record from byte strings, without line terminators.
    /// Use an empty quality string for FASTA.
    pub fn new(id: impl Into<Vec<u8>>, seq: impl Into<Vec<u8>>, qual: impl Into<Vec<u8>>) -> Self {
        Self {
            id: id.into(),
            seq: seq.into(),
            qual: qual.into(),
            ..Self::default()
        }
    }

    /// Write the original identifier and Lighter's correction annotations.
    /// The identifier retains its existing FASTA or FASTQ marker. The caller
    /// supplies the line terminator when serializing a record.
    pub fn write_corrected_id(
        &self,
        writer: &mut impl Write,
        allow_trimming: bool,
    ) -> io::Result<()> {
        let reason = match self.info {
            1 => b" oc".as_slice(),
            2 => b" ak".as_slice(),
            3 => b" lc".as_slice(),
            _ => b"".as_slice(),
        };
        writer.write_all(&self.id)?;
        if self.correction == -1 {
            writer.write_all(b" unfixable_error")?;
            writer.write_all(reason)?;
        } else if self.correction != 0 || self.bad_prefix != 0 || self.bad_suffix != 0 {
            if self.correction > 0 {
                writer.write_all(b" cor")?;
            }
            if self.bad_prefix > 0 {
                write!(writer, " bad_prefix={}", self.bad_prefix)?;
            }
            if self.bad_suffix > 0 {
                let tag = if allow_trimming {
                    "trimmed"
                } else {
                    "bad_suffix"
                };
                write!(writer, " {tag}={}", self.bad_suffix)?;
            }
            writer.write_all(reason)?;
        }
        Ok(())
    }
}

impl AsRef<Read> for Read {
    fn as_ref(&self) -> &Read {
        self
    }
}

struct Input {
    file: File,
    fastq: bool,
}

pub struct Reads {
    inputs: Vec<Input>,
    current_fp_ind: usize,
    output_directory: PathBuf,
    discard: bool,
    compress_level: u32,
    separator: Vec<u8>,
}

pub struct Outputs {
    files: Vec<(File, bool)>,
    discard: bool,
}

impl Default for Reads {
    fn default() -> Self {
        Self {
            inputs: Vec::new(),
            current_fp_ind: 0,
            output_directory: PathBuf::from("./"),
            discard: false,
            compress_level: 1,
            separator: Vec::new(),
        }
    }
}

impl Reads {
    fn get_file_name(path: &Path) -> PathBuf {
        let name = Path::new(path.file_name().unwrap_or_default());
        let (stem, extension) = Self::split_extension(name);
        if extension == Some(b"gz") {
            let (base, extension) = Self::split_extension(Path::new(stem));
            if matches!(extension, Some(b"fastq" | b"fasta" | b"fq" | b"fa")) {
                return PathBuf::from(base);
            }
        }
        PathBuf::from(stem)
    }

    fn split_extension(name: &Path) -> (&OsStr, Option<&[u8]>) {
        let stem = name.file_stem().unwrap_or(name.as_os_str());
        if let Some(extension) = name.extension() {
            return (stem, Some(extension.as_encoded_bytes()));
        }
        // GetFileName also treats a leading dot as the extension separator.
        if let Some(extension) = stem.as_encoded_bytes().strip_prefix(b".") {
            return (OsStr::new(""), Some(extension));
        }
        (stem, None)
    }

    pub fn set_discard(&mut self, discard: bool) {
        self.discard = discard;
    }

    pub fn set_compress_level(&mut self, level: u32) {
        self.compress_level = level;
    }

    pub fn add_read_file(&mut self, path: &Path, outputs: &mut Outputs) -> io::Result<()> {
        if self.inputs.len() == MAX_READ_FILE {
            return Err(io::Error::other(format!(
                "The number of read files exceeds the limit {MAX_READ_FILE}."
            )));
        }
        let mut file = File::default();
        file.open(path, false)?;
        file.gets(&mut self.separator)?;
        let fastq = match self.separator.first() {
            Some(b'>') => false,
            Some(b'@') => true,
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("\"{}\"'s format is wrong.", path.display()),
                ))
            }
        };
        file.rewind()?;
        let mut output_name = Self::get_file_name(path).into_os_string();
        output_name.push(if fastq { ".cor.fq" } else { ".cor.fa" });
        if path.as_os_str().as_encoded_bytes().ends_with(b"gz") && self.compress_level > 0 {
            output_name.push(".gz");
        }
        let mut output = File::default();
        output.set_compress_level(self.compress_level)?;
        output.open(&self.output_directory.join(output_name), true)?;
        self.inputs.push(Input { file, fastq });
        outputs.files.push((output, fastq));
        outputs.discard = self.discard;
        Ok(())
    }

    pub fn set_output_directory(&mut self, path: PathBuf) {
        self.output_directory = path;
    }

    pub fn has_quality(&self) -> bool {
        self.inputs
            .get(self.current_fp_ind)
            .is_some_and(|input| input.fastq)
    }

    pub fn rewind(&mut self) -> io::Result<()> {
        for input in &mut self.inputs {
            input.file.rewind()?;
        }
        self.current_fp_ind = 0;
        Ok(())
    }

    pub fn next(&mut self, read: &mut Read) -> io::Result<bool> {
        Ok(self.next_with_buffer(read, true, false)? == 1)
    }

    pub fn next_with_buffer(
        &mut self,
        read: &mut Read,
        remove_return: bool,
        stop_when_file_ends: bool,
    ) -> io::Result<i32> {
        while let Some(input) = self.inputs.get_mut(self.current_fp_ind) {
            if !input.file.gets(&mut read.id)? {
                self.current_fp_ind += 1;
                if stop_when_file_ends {
                    return Ok(-1);
                }
                continue;
            }
            if !input.file.gets(&mut read.seq)? {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "missing read sequence",
                ));
            }
            if input.fastq {
                if !input.file.gets(&mut self.separator)? || !input.file.gets(&mut read.qual)? {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "incomplete FASTQ record",
                    ));
                }
            } else {
                read.qual.clear();
            }
            let seq_len = read.seq.len() - usize::from(read.seq.ends_with(b"\n"));
            let qual_len = read.qual.len() - usize::from(read.qual.ends_with(b"\n"));
            if read.id.len() >= MAX_ID_LENGTH
                || read.seq.len() >= MAX_READ_LENGTH
                || (input.fastq && qual_len != seq_len)
                || seq_len == 0
            {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "invalid or oversized read record",
                ));
            }

            if remove_return {
                strip_return(&mut read.id);
                strip_return(&mut read.seq);
                strip_return(&mut read.qual);
            }
            return Ok(1);
        }
        Ok(0)
    }

    pub fn get_batch(
        &mut self,
        read_batch: &mut Vec<Read>,
        max_batch_size: usize,
        trim_return: bool,
        stop_when_file_ends: bool,
    ) -> io::Result<(usize, usize)> {
        let mut used = 0;
        while used < max_batch_size {
            if used == read_batch.len() {
                read_batch.push(Read::default());
            }
            match self.next_with_buffer(&mut read_batch[used], trim_return, stop_when_file_ends)? {
                1 => used += 1,
                _ if used > 0 => {
                    // C++ decrements the index on a partial batch and moves
                    // past the exhausted file on the next call.
                    self.current_fp_ind -= 1;
                    return Ok((used, self.current_fp_ind));
                }
                -1 => continue,
                _ => break,
            }
        }
        Ok((used, self.current_fp_ind))
    }

    pub fn current_file(&self) -> usize {
        self.current_fp_ind
    }
}

impl Outputs {
    pub fn new() -> Self {
        Self {
            files: Vec::new(),
            discard: false,
        }
    }

    pub fn output(
        &mut self,
        read: &Read,
        allow_trimming: bool,
        file_index: usize,
    ) -> io::Result<()> {
        if read.correction == -1 && self.discard {
            return Ok(());
        }
        let (file, fastq) = &mut self.files[file_index];
        read.write_corrected_id(file, allow_trimming)?;
        file.puts(b"\n")?;
        file.puts(&read.seq)?;
        file.puts(b"\n")?;
        if *fastq {
            let len = if allow_trimming && read.correction >= 0 {
                read.qual.len().saturating_sub(read.bad_suffix)
            } else {
                read.qual.len()
            };
            file.puts(b"+\n")?;
            file.puts(&read.qual[..len])?;
            file.puts(b"\n")?;
        }
        Ok(())
    }

    pub fn output_batch(
        &mut self,
        reads: &[Read],
        allow_trimming: bool,
        file_index: usize,
    ) -> io::Result<()> {
        for read in reads {
            self.output(read, allow_trimming, file_index)?;
        }
        Ok(())
    }

    pub fn close(&mut self) -> io::Result<()> {
        for (file, _) in &mut self.files {
            file.close()?;
        }
        Ok(())
    }
}

impl Default for Outputs {
    fn default() -> Self {
        Self::new()
    }
}

pub(crate) fn strip_return(line: &mut Vec<u8>) {
    if line.ends_with(b"\n") {
        line.pop();
    }
}

/// Replayable input for Lighter's training passes.
///
/// Provide identical reads in identical group order after each rewind.
/// With `MEMORY = true`, use nonempty bounded-length sequences and supply
/// headers and Phred ASCII qualities without line breaks. Training batches may
/// reuse owned records or borrow them from a stable read store.
pub trait TrainingReads: Send {
    type Record: AsRef<Read> + Default;
    /// In-memory records omit the FASTX line breaks used by parallel sampling.
    const MEMORY: bool;

    fn has_quality(&self) -> bool;
    fn rewind(&mut self) -> io::Result<()>;
    fn next_record(&mut self, record: &mut Self::Record) -> io::Result<bool>;
    /// Fill up to `capacity` records and return the count and input group index
    /// used by the training pass. A zero count signals end of input.
    fn training_batch(
        &mut self,
        batch: &mut Vec<Self::Record>,
        capacity: usize,
    ) -> io::Result<(usize, usize)>;
}

impl TrainingReads for Reads {
    type Record = Read;
    const MEMORY: bool = false;

    fn has_quality(&self) -> bool {
        self.has_quality()
    }

    fn rewind(&mut self) -> io::Result<()> {
        self.rewind()
    }

    fn next_record(&mut self, record: &mut Read) -> io::Result<bool> {
        self.next(record)
    }

    fn training_batch(
        &mut self,
        batch: &mut Vec<Read>,
        capacity: usize,
    ) -> io::Result<(usize, usize)> {
        self.get_batch(batch, capacity, false, false)
    }
}

#[derive(Default)]
pub(crate) struct MemoryRecord<'a>(Option<&'a Read>);

impl AsRef<Read> for MemoryRecord<'_> {
    fn as_ref(&self) -> &Read {
        self.0.expect("training batch slot is in use")
    }
}

pub(crate) struct MemoryReads<'a> {
    groups: &'a [Vec<Read>],
    current_group: usize,
    index: usize,
}

impl<'a> MemoryReads<'a> {
    pub(crate) fn new(groups: &'a [Vec<Read>]) -> Self {
        Self {
            groups,
            current_group: 0,
            index: 0,
        }
    }
}

impl<'a> TrainingReads for MemoryReads<'a> {
    type Record = MemoryRecord<'a>;
    const MEMORY: bool = true;

    fn has_quality(&self) -> bool {
        self.groups
            .iter()
            .find_map(|group| group.first())
            .is_some_and(|read| !read.qual.is_empty())
    }

    fn rewind(&mut self) -> io::Result<()> {
        self.current_group = 0;
        self.index = 0;
        Ok(())
    }

    fn next_record(&mut self, record: &mut Self::Record) -> io::Result<bool> {
        while let Some(group) = self.groups.get(self.current_group) {
            if let Some(read) = group.get(self.index) {
                record.0 = Some(read);
                self.index += 1;
                return Ok(true);
            }
            self.current_group += 1;
            self.index = 0;
        }
        Ok(false)
    }

    fn training_batch(
        &mut self,
        batch: &mut Vec<Self::Record>,
        capacity: usize,
    ) -> io::Result<(usize, usize)> {
        batch.clear();
        let mut index = self.current_group;
        for _ in 0..capacity {
            let mut record = MemoryRecord::default();
            if !self.next_record(&mut record)? {
                break;
            }
            index = self.current_group;
            batch.push(record);
        }
        Ok((batch.len(), index))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn output_stem_treats_the_leading_dot_as_upstream_does() {
        for (input, stem) in [
            (".fq", ""),
            (".fq.gz", ""),
            (".custom", ""),
            (".custom.gz", ".custom"),
            ("lane.fq.gz", "lane"),
            ("lane.custom.gz", "lane.custom"),
        ] {
            assert_eq!(Reads::get_file_name(Path::new(input)), Path::new(stem));
        }
    }
}
