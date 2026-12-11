use crate::seq::{Base, SeqFormat};
use crate::utils::OptionPair;
use flate2::bufread::MultiGzDecoder;
use std::fmt;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Result, Seek};
use std::path::Path;

/// Creates a dynamic reader that can handle both gzipped and non-gzipped files.
///
/// # Examples
///
/// ```
/// use seqkmer::dyn_reader;
/// use std::path::Path;
///
/// # fn main() -> std::io::Result<()> {
/// let path = Path::new("tests/data/test.fasta");
/// let reader = dyn_reader(path)?;
/// # Ok(())
/// # }
/// ```
pub fn dyn_reader<P: AsRef<Path>>(path: P) -> Result<Box<dyn Read + Send>> {
    let mut file = open_file(path)?;
    if is_gzipped(&mut file)? {
        let buffered = BufReader::with_capacity(256 * 1024, file);
        let decoder = MultiGzDecoder::new(buffered);
        Ok(Box::new(decoder))
    } else {
        Ok(Box::new(file))
    }
}

/// Checks if a file is gzipped.
///
/// # Examples
///
/// ```
/// use seqkmer::is_gzipped;
/// use std::fs::File;
///
/// # fn main() -> std::io::Result<()> {
/// let mut file = File::open("tests/data/test.fasta")?;
/// let is_gz = is_gzipped(&mut file)?;
/// println!("Is gzipped: {}", is_gz);
/// # Ok(())
/// # }
/// ```
pub fn is_gzipped(file: &mut File) -> Result<bool> {
    let mut buffer = [0; 2];
    file.read_exact(&mut buffer)?;
    file.rewind()?; // 重置文件指针到开头
    Ok(buffer == [0x1F, 0x8B])
}

/// Trims pair information from a sequence ID.
///
/// # Examples
///
/// ```
/// use seqkmer::trim_pair_info;
///
/// let id = "seq1/1";
/// let trimmed = trim_pair_info(id);
/// assert_eq!(trimmed, "seq1");
/// ```
#[inline]
pub fn trim_pair_info_str(id: &str) -> &str {
    let bytes = id.as_bytes();
    let sz = bytes.len();
    if sz > 2 && bytes[sz - 2] == b'/' && (bytes[sz - 1] == b'1' || bytes[sz - 1] == b'2') {
        return &id[0..sz - 2];
    }
    id
}

#[inline]
pub fn trim_pair_info(id: &str) -> String {
    trim_pair_info_str(id).to_string()
}

/// Opens a file and provides a more informative error message if the file is not found.
///
/// # Examples
///
/// ```
/// use seqkmer::open_file;
/// use std::path::Path;
///
/// # fn main() -> std::io::Result<()> {
/// let path = Path::new("tests/data/test.fasta");
/// let file = open_file(path)?;
/// # Ok(())
/// # }
/// ```
pub fn open_file<P: AsRef<Path>>(path: P) -> Result<File> {
    File::open(&path).map_err(|e| {
        if e.kind() == io::ErrorKind::NotFound {
            io::Error::new(e.kind(), format!("File not found: {:?}", path.as_ref()))
        } else {
            e
        }
    })
}

/// Detects the format of a sequence file (FASTA or FASTQ).
///
/// # Examples
///
/// ```
/// use seqkmer::{detect_file_format, SeqFormat};
/// use std::path::Path;
///
/// # fn main() -> std::io::Result<()> {
/// let path = Path::new("tests/data/test.fasta");
/// let format = detect_file_format(path)?;
/// assert_eq!(format, SeqFormat::Fasta);
/// # Ok(())
/// # }
/// ```
pub fn detect_file_format<P: AsRef<Path>>(path: P) -> io::Result<SeqFormat> {
    let read1: Box<dyn io::Read + Send> = dyn_reader(path)?;
    let reader = BufReader::new(read1);
    let mut lines = reader.lines();

    if let Some(first_line) = lines.next() {
        let line = first_line?;

        if line.starts_with('>') {
            return Ok(SeqFormat::Fasta);
        } else if line.starts_with('@') {
            let _ = lines.next();
            if let Some(third_line) = lines.next() {
                let line: String = third_line?;
                if line.starts_with('+') {
                    return Ok(SeqFormat::Fastq);
                }
            }
        } else {
            return Err(io::Error::new(
                io::ErrorKind::Other,
                "Unrecognized fasta(fastq) file format",
            ));
        }
    }

    Err(io::Error::new(
        io::ErrorKind::Other,
        "Unrecognized fasta(fastq) file format",
    ))
}

/// Trims trailing newline and carriage return characters from a buffer.
///
/// # Examples
///
/// ```
/// use seqkmer::reader::trim_end;
///
/// let mut buffer = b"ACGT\n\r".to_vec();
/// trim_end(&mut buffer);
/// assert_eq!(buffer, b"ACGT");
/// ```
#[inline(always)]
pub fn trim_end(buffer: &mut Vec<u8>) {
    while let Some(&b'\n' | &b'\r') = buffer.last() {
        buffer.pop();
    }
}

/// Reads a single line (up to and including `\n`) from `reader` into `out` using SIMD `memchr`,
/// stripping trailing `\r` and `\n`. Returns total bytes consumed from `reader` (0 on EOF).
#[inline]
pub(crate) fn read_line_trimmed<R: Read>(
    reader: &mut BufReader<R>,
    out: &mut Vec<u8>,
) -> Result<usize> {
    let mut total = 0usize;
    loop {
        let available = reader.fill_buf()?;
        if available.is_empty() {
            break;
        }
        if let Some(nl) = memchr::memchr(b'\n', available) {
            let mut end = nl;
            if end > 0 && available[end - 1] == b'\r' {
                end -= 1;
            }
            out.extend_from_slice(&available[..end]);
            let consumed = nl + 1;
            reader.consume(consumed);
            total += consumed;
            break;
        } else {
            let len = available.len();
            out.extend_from_slice(available);
            reader.consume(len);
            total += len;
        }
    }
    if total > 0 {
        trim_end(out);
    }
    Ok(total)
}

/// Skips a single line (up to and including `\n`) in `reader` without copying bytes.
/// Returns total bytes consumed from `reader` (0 on EOF).
#[inline]
pub(crate) fn skip_line<R: Read>(reader: &mut BufReader<R>) -> Result<usize> {
    let mut total = 0usize;
    loop {
        let available = reader.fill_buf()?;
        if available.is_empty() {
            break;
        }
        if let Some(nl) = memchr::memchr(b'\n', available) {
            let consumed = nl + 1;
            reader.consume(consumed);
            total += consumed;
            break;
        } else {
            let len = available.len();
            reader.consume(len);
            total += len;
        }
    }
    Ok(total)
}

pub const BUFSIZE: usize = 16 * 1024 * 1024;

/// A record-aligned raw byte chunk produced by readers that support worker-side parallel parsing.
pub enum RawChunk {
    Fasta {
        data: Vec<u8>,
        file_index: usize,
        start_reads_index: usize,
    },
    FastqSingle {
        data: Vec<u8>,
        file_index: usize,
        start_reads_index: usize,
        quality_score: i32,
        interleaved: bool,
    },
    FastqPair {
        data1: Vec<u8>,
        data2: Vec<u8>,
        file_index: usize,
        start_reads_index: usize,
        quality_score: i32,
    },
}

/// A trait for reading sequences.
pub trait Reader: Send {
    fn next(&mut self) -> Result<Option<Vec<Base<Vec<u8>>>>>;

    /// Returns `true` if this reader supports raw-chunk reading for worker-side parallel parsing.
    fn supports_raw_chunks(&self) -> bool {
        false
    }

    /// Reads the next record-aligned raw byte chunk for parallel worker-side parsing.
    fn next_raw_chunk(&mut self) -> Result<Option<RawChunk>> {
        Ok(None)
    }

    /// Reads the next record-aligned raw byte chunk, reusing caller-provided backing buffers
    /// to avoid repeated large allocations across threads.
    fn next_raw_chunk_with_buf(
        &mut self,
        _buf1: Vec<u8>,
        _buf2: Vec<u8>,
    ) -> Result<Option<RawChunk>> {
        self.next_raw_chunk()
    }
}

impl Reader for Box<dyn Reader + Send> {
    fn next(&mut self) -> Result<Option<Vec<Base<Vec<u8>>>>> {
        (**self).next()
    }

    fn supports_raw_chunks(&self) -> bool {
        (**self).supports_raw_chunks()
    }

    fn next_raw_chunk(&mut self) -> Result<Option<RawChunk>> {
        (**self).next_raw_chunk()
    }

    fn next_raw_chunk_with_buf(
        &mut self,
        buf1: Vec<u8>,
        buf2: Vec<u8>,
    ) -> Result<Option<RawChunk>> {
        (**self).next_raw_chunk_with_buf(buf1, buf2)
    }
}

/// Represents position data for a sequence.
///
/// # Examples
///
/// ```
/// use seqkmer::PosData;
///
/// let pos_data = PosData::new(42, 5);
/// assert_eq!(pos_data.ext_code, 42);
/// assert_eq!(pos_data.count, 5);
/// ```
#[derive(Debug)]
pub struct PosData {
    /// 外部 taxonomy id
    pub ext_code: u64,
    /// 连续命中次数
    pub count: usize,
}

impl PosData {
    pub fn new(ext_code: u64, count: usize) -> Self {
        Self { ext_code, count }
    }
}

impl fmt::Display for PosData {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}:{}", self.ext_code, self.count)
    }
}

/// Represents the distribution of positions in a sequence.
///
/// # Examples
///
/// ```
/// use seqkmer::SpaceDist;
///
/// let mut dist = SpaceDist::new((0, 10));
/// dist.add(42, 5);
/// dist.add(42, 6);
/// dist.add(43, 8);
/// dist.fill_tail_with_zeros();
///
/// println!("{}", dist); // Output: 0:4 42:2 0:1 43:1 0:2
/// ```
#[derive(Debug)]
pub struct SpaceDist {
    pub value: Vec<PosData>,
    /// example: (0, 10], 左开右闭
    pub range: (usize, usize),
    pos: usize,
}

impl SpaceDist {
    pub fn new(range: (usize, usize)) -> Self {
        Self {
            value: Vec::new(),
            range,
            pos: range.0,
        }
    }

    #[inline]
    fn fill_with_zeros(&mut self, gap: usize) {
        if gap > 0 {
            self.value.push(PosData::new(0, gap));
        }
    }

    #[inline]
    pub fn add(&mut self, ext_code: u64, pos: usize) {
        if pos <= self.pos || pos > self.range.1 {
            return; // 早期返回，不做任何处理
        }
        let gap = pos - self.pos - 1;

        if gap > 0 {
            self.fill_with_zeros(gap);
        }

        if let Some(last) = self.value.last_mut() {
            if last.ext_code == ext_code {
                last.count += 1;
            } else {
                self.value.push(PosData::new(ext_code, 1));
            }
        } else {
            self.value.push(PosData::new(ext_code, 1));
        }
        self.pos = pos;
    }

    /// Fills the end of the distribution with zeros if there is remaining space.
    pub fn fill_tail_with_zeros(&mut self) {
        if self.pos < self.range.1 {
            self.fill_with_zeros(self.range.1 - self.pos);
            self.pos = self.range.1;
        }
    }
}

impl fmt::Display for SpaceDist {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        for (i, data) in self.value.iter().enumerate() {
            if i > 0 {
                write!(f, " ")?;
            }
            write!(f, "{}", data)?;
        }
        write!(f, "")
    }
}

impl OptionPair<SpaceDist> {
    #[inline]
    pub fn add(&mut self, ext_code: u64, pos: usize) {
        match self {
            OptionPair::Single(sd) => sd.add(ext_code, pos),
            OptionPair::Pair(sd1, sd2) => {
                if pos > sd1.range.1 {
                    sd2.add(ext_code, pos)
                } else {
                    sd1.add(ext_code, pos)
                }
            }
        }
    }

    pub fn fill_tail_with_zeros(&mut self) {
        self.apply_mut(|sd| sd.fill_tail_with_zeros());
    }
}
