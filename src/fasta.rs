use crate::reader::{dyn_reader, read_line_trimmed, RawChunk, Reader, BUFSIZE};
use crate::seq::{Base, SeqFormat, SeqHeader};
use crate::utils::OptionPair;
use std::io::{BufRead, BufReader, Read, Result};
use std::path::Path;

const SEQ_LIMIT: u64 = u64::pow(2, 32);
const FASTA_RAW_CHUNK_BYTES: usize = 1024 * 1024;

fn read_fasta_raw_chunk<R: Read>(
    reader: &mut BufReader<R>,
    target_bytes: usize,
    mut buf: Vec<u8>,
) -> Result<Option<(Vec<u8>, usize)>> {
    buf.clear();
    if buf.capacity() < target_bytes + 4096 {
        buf.reserve(target_bytes + 4096 - buf.capacity());
    }
    let mut records = 0usize;
    let mut at_line_start = true;

    loop {
        let avail = reader.fill_buf()?;
        if avail.is_empty() {
            break;
        }

        let mut scan_from = 0usize;
        let mut cut = None;

        while scan_from < avail.len() {
            if at_line_start {
                // Skip leading ASCII whitespace on this line (spaces/tabs)
                let mut p = scan_from;
                while p < avail.len() && (avail[p] == b' ' || avail[p] == b'\t') {
                    p += 1;
                }
                if p < avail.len() {
                    if avail[p] == b'>' {
                        if records > 0 && buf.len() + scan_from >= target_bytes {
                            cut = Some(scan_from);
                            break;
                        }
                        records += 1;
                    }
                    at_line_start = false;
                } else {
                    break;
                }
            }

            if let Some(rel_nl) = memchr::memchr(b'\n', &avail[scan_from..]) {
                scan_from += rel_nl + 1;
                at_line_start = true;
            } else {
                break;
            }
        }

        if let Some(n) = cut {
            if n > 0 {
                buf.extend_from_slice(&avail[..n]);
                reader.consume(n);
            }
            break;
        } else {
            let len = avail.len();
            buf.extend_from_slice(avail);
            reader.consume(len);
        }
    }

    if records == 0 {
        Ok(None)
    } else {
        Ok(Some((buf, records)))
    }
}

#[inline(always)]
fn first_non_whitespace(bytes: &[u8]) -> Option<usize> {
    if let Some(&first) = bytes.first() {
        if !first.is_ascii_whitespace() {
            return Some(0);
        }
    }
    bytes.iter().position(|b| !b.is_ascii_whitespace())
}

#[inline(always)]
fn is_comment(bytes: &[u8], start: usize) -> bool {
    matches!(bytes.get(start), Some(b';'))
}

#[inline(always)]
fn append_seq_line(seq: &mut Vec<u8>, line: &[u8], start: usize) {
    let slice = &line[start..];
    if !slice.iter().any(|b| b.is_ascii_whitespace()) {
        seq.extend_from_slice(slice);
    } else {
        seq.reserve(slice.len());
        for &base in slice {
            if !base.is_ascii_whitespace() {
                seq.push(base);
            }
        }
    }
}

#[inline]
pub(crate) fn extract_fasta_id_str(header: &[u8]) -> &str {
    let slice = if header.first() == Some(&b'>') {
        &header[1..]
    } else {
        header
    };
    let end = slice
        .iter()
        .position(|&b| b.is_ascii_whitespace() || b == 1)
        .unwrap_or(slice.len());
    unsafe { std::str::from_utf8_unchecked(&slice[..end]) }
}

#[inline]
pub(crate) fn extract_fasta_id(header: &[u8]) -> String {
    extract_fasta_id_str(header).to_owned()
}

fn read_next_record<R: Read>(
    reader: &mut BufReader<R>,
    pending_header: &mut Vec<u8>,
    header: &mut Vec<u8>,
    seq: &mut Vec<u8>,
    line_buf: &mut Vec<u8>,
) -> Result<Option<usize>> {
    header.clear();
    seq.clear();

    if !pending_header.is_empty() {
        std::mem::swap(header, pending_header);
    } else {
        loop {
            line_buf.clear();
            let bytes_read = read_line_trimmed(reader, line_buf)?;
            if bytes_read == 0 {
                return Ok(None);
            }
            let Some(start) = first_non_whitespace(line_buf) else {
                continue;
            };
            if is_comment(line_buf, start) {
                continue;
            }
            if line_buf[start] == b'>' {
                if start == 0 {
                    std::mem::swap(header, line_buf);
                } else {
                    header.extend_from_slice(&line_buf[start..]);
                }
                break;
            }
        }
    }

    let mut seq_lines = 0usize;

    loop {
        line_buf.clear();
        let bytes_read = read_line_trimmed(reader, line_buf)?;
        if bytes_read == 0 {
            break;
        }
        let Some(start) = first_non_whitespace(line_buf) else {
            continue;
        };
        if is_comment(line_buf, start) {
            continue;
        }
        if line_buf[start] == b'>' {
            pending_header.clear();
            if start == 0 {
                std::mem::swap(pending_header, line_buf);
            } else {
                pending_header.extend_from_slice(&line_buf[start..]);
            }
            break;
        }
        append_seq_line(seq, line_buf, start);
        seq_lines += 1;
    }

    Ok(Some(seq_lines))
}

/// FastaReader for reading FASTA format files.
///
/// # Examples
///
/// ```
/// use seqkmer::{FastaReader, Reader};
/// use std::path::Path;
///
/// # fn main() -> std::io::Result<()> {
/// let path = Path::new("tests/data/test.fasta");
/// let mut reader = FastaReader::from_path(path, 0)?;
///
/// while let Some(sequences) = reader.next()? {
///     for sequence in sequences {
///         println!("Sequence ID: {}", sequence.header.id);
///         println!("Sequence length: {}", sequence.body.single().unwrap().len());
///     }
/// }
/// # Ok(())
/// # }
/// ```
pub struct FastaReader<R>
where
    R: Read + Send,
{
    reader: BufReader<R>,
    file_index: usize,
    reads_index: usize,
    header: Vec<u8>,
    seq: Vec<u8>,
    line_buf: Vec<u8>,
    pending_header: Vec<u8>,

    // 批量读取
    batch_size: usize,
}

impl<R> FastaReader<R>
where
    R: Read + Send,
{
    /// Creates a new FastaReader with default capacity and batch size.
    ///
    /// # Examples
    ///
    /// ```
    /// use seqkmer::FastaReader;
    /// use std::fs::File;
    ///
    /// # fn main() -> std::io::Result<()> {
    /// let file = File::open("tests/data/test.fasta")?;
    /// let reader = FastaReader::new(file, 0);
    /// # Ok(())
    /// # }
    /// ```
    pub fn new(reader: R, file_index: usize) -> Self {
        Self::with_capacity(reader, file_index, BUFSIZE, 30)
    }

    /// Creates a new FastaReader with specified capacity and batch size.
    ///
    /// # Examples
    ///
    /// ```
    /// use seqkmer::FastaReader;
    /// use std::fs::File;
    ///
    /// # fn main() -> std::io::Result<()> {
    /// let file = File::open("tests/data/test.fasta")?;
    /// let reader = FastaReader::with_capacity(file, 0, 4096, 50);
    /// # Ok(())
    /// # }
    /// ```
    pub fn with_capacity(reader: R, file_index: usize, capacity: usize, batch_size: usize) -> Self {
        assert!(capacity >= 3);
        Self {
            reader: BufReader::with_capacity(capacity, reader),
            file_index,
            reads_index: 0,
            header: Vec::new(),
            seq: Vec::new(),
            line_buf: Vec::new(),
            pending_header: Vec::new(),
            batch_size,
        }
    }

    pub fn read_next(&mut self) -> Result<Option<()>> {
        read_next_record(
            &mut self.reader,
            &mut self.pending_header,
            &mut self.header,
            &mut self.seq,
            &mut self.line_buf,
        )
        .map(|opt| opt.map(|_| ()))
    }

    pub fn _next(&mut self) -> Result<Option<(usize, Base<Vec<u8>>)>> {
        if self.read_next()?.is_none() {
            return Ok(None);
        }

        let seq_len = self.seq.len();
        // 检查seq的长度是否大于2的32次方
        if seq_len as u64 > SEQ_LIMIT {
            eprintln!("Sequence length exceeds 2^32, which is not handled.");
            return Ok(None);
        }

        let seq_id = extract_fasta_id(&self.header);
        self.reads_index += 1;

        let seq_header = SeqHeader {
            file_index: self.file_index,
            reads_index: self.reads_index,
            format: SeqFormat::Fasta,
            id: seq_id,
        };
        let owned_seq = std::mem::replace(&mut self.seq, Vec::with_capacity(seq_len.min(1024 * 1024)));
        Ok(Some((
            seq_len,
            Base::new(seq_header, OptionPair::Single(owned_seq)),
        )))
    }
}

impl FastaReader<Box<dyn Read + Send>> {
    /// Creates a new FastaReader from a file path.
    ///
    /// # Examples
    ///
    /// ```
    /// use seqkmer::FastaReader;
    /// use std::path::Path;
    ///
    /// # fn main() -> std::io::Result<()> {
    /// let path = Path::new("tests/data/test.fasta");
    /// let reader = FastaReader::from_path(path, 0)?;
    /// # Ok(())
    /// # }
    /// ```
    #[inline]
    pub fn from_path<P: AsRef<Path>>(path: P, file_index: usize) -> Result<Self> {
        let reader = dyn_reader(path)?;
        Ok(Self::new(reader, file_index))
    }
}

impl<R: Read + Send> Reader for FastaReader<R> {
    fn next(&mut self) -> Result<Option<Vec<Base<Vec<u8>>>>> {
        let mut seqs = Vec::with_capacity(self.batch_size);
        let mut total_bytes = 0;
        let max_bytes = 10 * 1024 * 1024;

        for _ in 0..self.batch_size {
            if let Some((seq_len, seq)) = self._next()? {
                seqs.push(seq);
                total_bytes += seq_len;
                if total_bytes > max_bytes {
                    break;
                }
            } else {
                break;
            }
        }

        Ok(if seqs.is_empty() { None } else { Some(seqs) })
    }

    fn supports_raw_chunks(&self) -> bool {
        self.pending_header.is_empty()
    }

    fn next_raw_chunk(&mut self) -> Result<Option<RawChunk>> {
        self.next_raw_chunk_with_buf(Vec::new(), Vec::new())
    }

    fn next_raw_chunk_with_buf(
        &mut self,
        buf1: Vec<u8>,
        _buf2: Vec<u8>,
    ) -> Result<Option<RawChunk>> {
        match read_fasta_raw_chunk(&mut self.reader, FASTA_RAW_CHUNK_BYTES, buf1)? {
            Some((data, count)) => {
                let start_reads_index = self.reads_index;
                self.reads_index += count;
                Ok(Some(RawChunk::Fasta {
                    data,
                    file_index: self.file_index,
                    start_reads_index,
                }))
            }
            None => Ok(None),
        }
    }
}

/// BufferFastaReader for reading FASTA format files with buffering.
///
/// # Examples
///
/// ```
/// use seqkmer::{BufferFastaReader, Reader};
/// use std::path::Path;
///
/// # fn main() -> std::io::Result<()> {
/// let path = Path::new("tests/data/test.fasta");
/// let mut reader = BufferFastaReader::from_path(path, 0)?;
///
/// while let Some(sequences) = reader.next()? {
///     for sequence in sequences {
///         println!("Sequence ID: {}", sequence.header.id);
///         println!("Sequence length: {}", sequence.body.single().unwrap().len());
///     }
/// }
/// # Ok(())
/// # }
/// ```
pub struct BufferFastaReader<R>
where
    R: Read + Send,
{
    reader: BufReader<R>,
    file_index: usize,
    reads_index: usize,
    header: Vec<u8>,
    seq: Vec<u8>,
    line_buf: Vec<u8>,
    pending_header: Vec<u8>,
    line_num: usize,

    // 批量读取
    batch_size: usize,
}

impl<R> BufferFastaReader<R>
where
    R: Read + Send,
{
    /// Creates a new BufferFastaReader with default capacity and batch size.
    ///
    /// # Examples
    ///
    /// ```
    /// use seqkmer::BufferFastaReader;
    /// use std::fs::File;
    ///
    /// # fn main() -> std::io::Result<()> {
    /// let file = File::open("tests/data/test.fasta")?;
    /// let reader = BufferFastaReader::new(file, 0);
    /// # Ok(())
    /// # }
    /// ```
    pub fn new(reader: R, file_index: usize) -> Self {
        Self::with_capacity(reader, file_index, BUFSIZE, 60)
    }

    /// Creates a new BufferFastaReader with specified capacity and batch size.
    ///
    /// # Examples
    ///
    /// ```
    /// use seqkmer::BufferFastaReader;
    /// use std::fs::File;
    ///
    /// # fn main() -> std::io::Result<()> {
    /// let file = File::open("tests/data/test.fasta")?;
    /// let reader = BufferFastaReader::with_capacity(file, 0, 4096, 50);
    /// # Ok(())
    /// # }
    /// ```
    pub fn with_capacity(reader: R, file_index: usize, capacity: usize, batch_size: usize) -> Self {
        assert!(capacity >= 3);
        Self {
            reader: BufReader::with_capacity(capacity, reader),
            file_index,
            reads_index: 0,
            header: Vec::new(),
            seq: Vec::new(),
            line_buf: Vec::new(),
            pending_header: Vec::new(),
            line_num: 0,
            batch_size,
        }
    }

    pub fn read_next(&mut self) -> Result<Option<()>> {
        self.line_num = 0;
        read_next_record(
            &mut self.reader,
            &mut self.pending_header,
            &mut self.header,
            &mut self.seq,
            &mut self.line_buf,
        )
        .map(|opt| opt.map(|count| {
            self.line_num = count;
        }))
    }

    pub fn _next(&mut self) -> Result<Option<Base<Vec<u8>>>> {
        if self.read_next()?.is_none() {
            return Ok(None);
        }

        let seq_len = self.seq.len();
        // 检查seq的长度是否大于2的32次方
        if seq_len as u64 > SEQ_LIMIT {
            eprintln!("Sequence length exceeds 2^32, which is not handled.");
            return Ok(None);
        }

        let seq_id = extract_fasta_id(&self.header);
        self.reads_index += 1;

        let seq_header = SeqHeader {
            file_index: self.file_index,
            reads_index: self.reads_index,
            format: SeqFormat::Fasta,
            id: seq_id,
        };
        let owned_seq = std::mem::replace(&mut self.seq, Vec::with_capacity(seq_len.min(1024 * 1024)));
        Ok(Some(Base::new(
            seq_header,
            OptionPair::Single(owned_seq),
        )))
    }
}

impl BufferFastaReader<Box<dyn Read + Send>> {
    /// Creates a new BufferFastaReader from a file path.
    ///
    /// # Examples
    ///
    /// ```
    /// use seqkmer::BufferFastaReader;
    /// use std::path::Path;
    ///
    /// # fn main() -> std::io::Result<()> {
    /// let path = Path::new("tests/data/test.fasta");
    /// let reader = BufferFastaReader::from_path(path, 0)?;
    /// # Ok(())
    /// # }
    /// ```
    #[inline]
    pub fn from_path<P: AsRef<Path>>(path: P, file_index: usize) -> Result<Self> {
        let reader = dyn_reader(path)?;
        Ok(Self::new(reader, file_index))
    }
}

impl<R: Read + Send> Reader for BufferFastaReader<R> {
    fn next(&mut self) -> Result<Option<Vec<Base<Vec<u8>>>>> {
        let mut seqs = Vec::with_capacity(self.batch_size);
        for _ in 0..self.batch_size {
            match self._next()? {
                Some(seq) => seqs.push(seq),
                None => break,
            }
        }

        Ok(if seqs.is_empty() { None } else { Some(seqs) })
    }

    fn supports_raw_chunks(&self) -> bool {
        self.pending_header.is_empty()
    }

    fn next_raw_chunk(&mut self) -> Result<Option<RawChunk>> {
        self.next_raw_chunk_with_buf(Vec::new(), Vec::new())
    }

    fn next_raw_chunk_with_buf(
        &mut self,
        buf1: Vec<u8>,
        _buf2: Vec<u8>,
    ) -> Result<Option<RawChunk>> {
        match read_fasta_raw_chunk(&mut self.reader, FASTA_RAW_CHUNK_BYTES, buf1)? {
            Some((data, count)) => {
                let start_reads_index = self.reads_index;
                self.reads_index += count;
                Ok(Some(RawChunk::Fasta {
                    data,
                    file_index: self.file_index,
                    start_reads_index,
                }))
            }
            None => Ok(None),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    fn collect_all<R: Read + Send, F: FnOnce(R) -> T, T: Reader>(
        reader_builder: F,
        source: R,
    ) -> Result<Vec<Base<Vec<u8>>>> {
        let mut reader = reader_builder(source);
        let mut collected = Vec::new();
        while let Some(batch) = reader.next()? {
            collected.extend(batch);
        }
        Ok(collected)
    }

    #[test]
    fn fasta_reader_handles_multiline_sequences() -> Result<()> {
        let data = b">seq1 desc\nACGT\nA T G C \n; comment line\n>seq2\nNNNN\r\n\r\nNN\tNN\n>seq3\n"
            .to_vec();
        let cursor = Cursor::new(data.clone());
        let mut reader = FastaReader::with_capacity(cursor, 0, 128, 4);
        let mut collected = Vec::new();
        while let Some(batch) = reader.next()? {
            collected.extend(batch);
        }

        assert_eq!(collected.len(), 3);

        let seq1 = collected[0].body.single().unwrap();
        assert_eq!(collected[0].header.id, "seq1");
        assert_eq!(seq1.as_slice(), b"ACGTATGC");

        let seq2 = collected[1].body.single().unwrap();
        assert_eq!(collected[1].header.id, "seq2");
        assert_eq!(seq2.as_slice(), b"NNNNNNNN");

        let seq3 = collected[2].body.single().unwrap();
        assert_eq!(collected[2].header.id, "seq3");
        assert!(seq3.is_empty());

        Ok(())
    }

    #[test]
    fn buffer_fasta_reader_matches_standard_reader() -> Result<()> {
        let data = b">seq1 desc\nACGT\nA T G C \n; comment line\n>seq2\nNNNN\r\n\r\nNN\tNN\n>seq3\n"
            .to_vec();

        let collected_fast = collect_all(
            |reader| FastaReader::with_capacity(reader, 0, 128, 4),
            Cursor::new(data.clone()),
        )?;
        let collected_buffered = collect_all(
            |reader| BufferFastaReader::with_capacity(reader, 0, 128, 4),
            Cursor::new(data),
        )?;

        assert_eq!(collected_fast.len(), collected_buffered.len());
        for (a, b) in collected_fast.iter().zip(collected_buffered.iter()) {
            assert_eq!(a.header.id, b.header.id);
            assert_eq!(a.body.single().unwrap(), b.body.single().unwrap());
        }

        Ok(())
    }

    #[test]
    fn fasta_reader_handles_empty_sequences() -> Result<()> {
        let data = b">empty\n>non_empty\nAC\r\n".to_vec();
        let sequences = collect_all(|reader| FastaReader::new(reader, 0), Cursor::new(data))?;

        assert_eq!(sequences.len(), 2);
        assert_eq!(sequences[0].header.id, "empty");
        assert!(sequences[0].body.single().unwrap().is_empty());
        assert_eq!(sequences[1].header.id, "non_empty");
        assert_eq!(
            sequences[1].body.single().unwrap().as_slice(),
            b"AC"
        );

        Ok(())
    }

    #[test]
    fn buffer_fasta_reader_trims_whitespace_and_comments() -> Result<()> {
        let data = b">seq1\n; comment before data\nA C G T \r\n\n\t; another comment\r\n>seq2\nTTTT\n"
            .to_vec();
        let sequences =
            collect_all(|reader| BufferFastaReader::new(reader, 0), Cursor::new(data))?;

        assert_eq!(sequences.len(), 2);
        assert_eq!(sequences[0].header.id, "seq1");
        assert_eq!(
            sequences[0].body.single().unwrap().as_slice(),
            b"ACGT"
        );
        assert_eq!(
            sequences[1].body.single().unwrap().as_slice(),
            b"TTTT"
        );

        Ok(())
    }
}
