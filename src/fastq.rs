use crate::reader::{dyn_reader, read_line_trimmed, skip_line, trim_pair_info, RawChunk, Reader, BUFSIZE};
use crate::seq::{Base, SeqFormat, SeqHeader};
use crate::utils::OptionPair;
use std::io::{BufRead, BufReader, Read, Result};
use std::path::Path;

const FASTQ_RAW_CHUNK_BYTES: usize = 512 * 1024;

/// Reads complete FASTQ record groups (4 lines for single-end, 8 lines for interleaved)
/// until at least `target_bytes` have been buffered or EOF is reached.
fn read_fastq_raw_chunk_by_bytes<R: Read>(
    reader: &mut BufReader<R>,
    target_bytes: usize,
    lines_per_unit: usize,
    mut buf: Vec<u8>,
) -> Result<Option<(Vec<u8>, usize)>> {
    buf.clear();
    if buf.capacity() < target_bytes + 4096 {
        buf.reserve(target_bytes + 4096 - buf.capacity());
    }
    let mut lines = 0usize;

    loop {
        let avail = reader.fill_buf()?;
        if avail.is_empty() {
            if buf.is_empty() {
                return Ok(None);
            }
            if !buf.ends_with(b"\n") {
                buf.push(b'\n');
                lines += 1;
            }
            let total_records = lines / 4;
            if lines_per_unit == 8 && total_records % 2 != 0 {
                return Err(std::io::Error::new(
                    std::io::ErrorKind::UnexpectedEof,
                    "Truncated interleaved FASTQ: R1 found but R2 is missing.",
                ));
            }
            let units = lines / lines_per_unit;
            return if units == 0 {
                Ok(None)
            } else {
                Ok(Some((buf, units)))
            };
        }

        let mut cut = None;
        for nl in memchr::memchr_iter(b'\n', avail) {
            lines += 1;
            if lines % lines_per_unit == 0 && buf.len() + nl + 1 >= target_bytes {
                cut = Some(nl + 1);
                break;
            }
        }

        if let Some(n) = cut {
            buf.extend_from_slice(&avail[..n]);
            reader.consume(n);
            return Ok(Some((buf, lines / lines_per_unit)));
        } else {
            let len = avail.len();
            buf.extend_from_slice(avail);
            reader.consume(len);
        }
    }
}

/// Reads up to `max_records` complete 4-line FASTQ records into a raw byte buffer.
fn read_fastq_raw_records_up_to<R: Read>(
    reader: &mut BufReader<R>,
    max_records: usize,
    mut buf: Vec<u8>,
) -> Result<(Vec<u8>, usize)> {
    let target_lines = max_records * 4;
    buf.clear();
    let desired = max_records * 340;
    if buf.capacity() < desired {
        buf.reserve(desired - buf.capacity());
    }
    let mut lines = 0usize;

    loop {
        let avail = reader.fill_buf()?;
        if avail.is_empty() {
            if !buf.is_empty() && !buf.ends_with(b"\n") {
                buf.push(b'\n');
                lines += 1;
            }
            return Ok((buf, lines / 4));
        }

        let mut cut = None;
        for nl in memchr::memchr_iter(b'\n', avail) {
            lines += 1;
            if lines == target_lines {
                cut = Some(nl + 1);
                break;
            }
        }

        if let Some(n) = cut {
            buf.extend_from_slice(&avail[..n]);
            reader.consume(n);
            return Ok((buf, max_records));
        } else {
            let len = avail.len();
            buf.extend_from_slice(avail);
            reader.consume(len);
        }
    }
}


/// 读取模式，用于判断是单端读取还是双端读取
enum SingleReadMode {
    Unknown,
    Interleaved,
    SingleEnd,
}


struct QReader<R: Read + Send> {
    reader: BufReader<R>,
    quality_score: i32,
    min_qual_byte: u8,

    header: Vec<u8>,
    seq: Vec<u8>,
    quals: Vec<u8>,
}

impl<R> QReader<R>
where
    R: Read + Send,
{
    pub fn with_capacity(reader: R, capacity: usize, quality_score: i32) -> Self {
        assert!(capacity >= 3);
        let min_qual_byte = if quality_score > 0 {
            (b'!' as i32 + quality_score).clamp(0, 255) as u8
        } else {
            0
        };
        Self {
            reader: BufReader::with_capacity(capacity, reader),
            header: Vec::with_capacity(128),
            seq: Vec::with_capacity(256),
            quals: Vec::new(),
            quality_score,
            min_qual_byte,
        }
    }

    #[inline]
    pub fn read_next(&mut self) -> Result<Option<()>> {
        // 读取fastq文件header部分
        self.header.clear();
        if read_line_trimmed(&mut self.reader, &mut self.header)? == 0 {
            return Ok(None);
        }
        // 读取fastq文件seq部分
        self.seq.clear();
        if read_line_trimmed(&mut self.reader, &mut self.seq)? == 0 {
            return Ok(None);
        }

        // 跳过fastq文件+部分（零拷贝）
        if skip_line(&mut self.reader)? == 0 {
            return Ok(None);
        }

        // 读取或跳过fastq文件quals部分
        if self.quality_score > 0 {
            self.quals.clear();
            if read_line_trimmed(&mut self.reader, &mut self.quals)? == 0 {
                return Ok(None);
            }
            let min_q = self.min_qual_byte;
            for (base, &qscore) in self.seq.iter_mut().zip(self.quals.iter()) {
                if qscore < min_q {
                    *base = b'x';
                }
            }
        } else if skip_line(&mut self.reader)? == 0 {
            return Ok(None);
        }

        Ok(Some(()))
    }

    #[inline]
    fn take_seq(&mut self) -> Vec<u8> {
        let cap = self.seq.len();
        std::mem::replace(&mut self.seq, Vec::with_capacity(cap))
    }
}

/// FastqReader for reading FASTQ format files.
///
/// # Examples
///
/// ```
/// use seqkmer::{FastqReader, Reader, OptionPair};
/// use std::path::Path;
///
/// # fn main() -> std::io::Result<()> {
/// let path = Path::new("tests/data/test.fastq");
/// let mut reader = FastqReader::from_path(OptionPair::Single(path), 0, 0)?;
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
pub struct FastqReader<R: Read + Send> {
    inner: OptionPair<QReader<R>>,
    file_index: usize,
    reads_index: usize,
    // 批量读取
    batch_size: usize,

    // 新增：用于 Single 模式的状态
    single_mode: SingleReadMode,
    // 保留：用于“预读”的状态转换缓冲区 (header, seq)
    read_ahead_buffer: Option<(Vec<u8>, Vec<u8>)>,
}

impl<R> FastqReader<R>
where
    R: Read + Send,
{
    /// Creates a new FastqReader with default capacity and batch size.
    ///
    /// # Examples
    ///
    /// ```
    /// use seqkmer::{FastqReader, OptionPair};
    /// use std::fs::File;
    ///
    /// # fn main() -> std::io::Result<()> {
    /// let file = File::open("tests/data/test.fastq")?;
    /// let reader = FastqReader::new(OptionPair::Single(file), 0, 0);
    /// # Ok(())
    /// # }
    /// ```
    pub fn new(readers: OptionPair<R>, file_index: usize, quality_score: i32) -> Self {
        Self::with_capacity(readers, file_index, BUFSIZE, quality_score, 512)
    }

    /// Creates a new FastqReader with specified capacity and batch size.
    ///
    /// # Examples
    ///
    /// ```
    /// use seqkmer::{FastqReader, OptionPair};
    /// use std::fs::File;
    ///
    /// # fn main() -> std::io::Result<()> {
    /// let file = File::open("tests/data/test.fastq")?;
    /// let reader = FastqReader::with_capacity(OptionPair::Single(file), 0, 4096, 0, 50);
    /// # Ok(())
    /// # }
    /// ```
    pub fn with_capacity(
        readers: OptionPair<R>,
        file_index: usize,
        capacity: usize,
        quality_score: i32,
        batch_size: usize,
    ) -> Self {
        assert!(capacity >= 3);
        let inner = match readers {
            OptionPair::Single(reader) => {
                OptionPair::Single(QReader::with_capacity(reader, capacity, quality_score))
            }
            OptionPair::Pair(reader1, reader2) => OptionPair::Pair(
                QReader::with_capacity(reader1, capacity, quality_score),
                QReader::with_capacity(reader2, capacity, quality_score),
            ),
        };
        Self {
            inner,
            file_index,
            reads_index: 0,
            batch_size,
            single_mode: SingleReadMode::Unknown, // <-- 新增
            read_ahead_buffer: None,             // <-- 新增 (或保留)
        }
    }


    /// 辅助函数：从 header 字节中提取原始 ID 和基础 ID
    fn read_number_from_token(token: &str) -> Option<u8> {
        if token.is_empty() {
            return None;
        }

        if token.ends_with("/1") {
            return Some(1);
        }
        if token.ends_with("/2") {
            return Some(2);
        }

        let rest = token.as_bytes().get(1..);
        match token.as_bytes().first() {
            Some(b'1') if rest.map_or(true, |r| matches!(r.first(), Some(b':') | Some(b'/') | Some(b'#'))) => {
                Some(1)
            }
            Some(b'2') if rest.map_or(true, |r| matches!(r.first(), Some(b':') | Some(b'/') | Some(b'#'))) => {
                Some(2)
            }
            _ => None,
        }
    }

    fn get_ids_from_header(header_vec: &[u8]) -> (String, String, Option<u8>) {
        // 确保它能正确处理换行符
        if header_vec.is_empty() || header_vec[0] != b'@' {
            return (String::new(), String::new(), None);
        }

        let mut end = header_vec.len();
        if end > 0 && header_vec[end - 1] == b'\n' { end -= 1; }
        if end > 0 && header_vec[end - 1] == b'\r' { end -= 1; }
        
        if end <= 1 { return (String::new(), String::new(), None); }

        let s = unsafe {
            std::str::from_utf8_unchecked(&header_vec[1..end])
        };
        
        let first_space_index = s
            .find(|c: char| c.is_whitespace() || c == '\u{1}')
            .unwrap_or(s.len());
        
        let raw_id_str = &s[..first_space_index];
        let raw_id = raw_id_str.to_string();
        let base_id = trim_pair_info(raw_id_str);

        let mut read_number = Self::read_number_from_token(raw_id_str);
        if read_number.is_none() && first_space_index < s.len() {
            let rest = s[first_space_index..].trim_start();
            for token in rest.split_whitespace() {
                if let Some(num) = Self::read_number_from_token(token) {
                    read_number = Some(num);
                    break;
                }
            }
        }
        
        (raw_id, base_id, read_number)
    }


    #[inline]
    fn create_seq_header(reader: &QReader<R>, file_index: usize, reads_index: usize) -> SeqHeader {
        let slice = if reader.header.len() > 1 {
            &reader.header[1..]
        } else {
            &[]
        };
        let end = slice
            .iter()
            .position(|&b| b.is_ascii_whitespace() || b == 1)
            .unwrap_or(slice.len());
        let seq_id = unsafe { std::str::from_utf8_unchecked(&slice[..end]) };
        SeqHeader {
            file_index,
            reads_index,
            format: SeqFormat::Fastq,
            id: trim_pair_info(seq_id),
        }
    }

    /// # Examples
    ///
    /// ```
    /// // 假设这些 struct 都在 crate 根部被 pub use
    /// use seqkmer::{FastqReader, OptionPair, Base, SeqHeader, SeqFormat};
    /// use std::io::Result;
    ///
    /// # fn main() -> Result<()> {
    ///
    /// // --- Test 1: Standard Paired-End (Two Files) ---
    /// let r1_data: &[u8] = b"@read1/1\nAAC\n+\nFFF\n";
    /// let r2_data: &[u8] = b"@read1/2\nTTG\n+\nIII\n";
    /// let readers_pair = OptionPair::Pair(r1_data, r2_data);
    /// let mut reader_pair = FastqReader::new(readers_pair, 0, 0);
    ///
    /// // 读取唯一的配对
    /// if let Some(seq_pair) = reader_pair.read_next()? {
    ///     assert_eq!(seq_pair.header.id, "read1"); // ID 被 trim_pair_info 修剪
    ///     match seq_pair.body {
    ///         OptionPair::Pair(r1, r2) => {
    ///             assert_eq!(r1, b"AAC");
    ///             assert_eq!(r2, b"TTG");
    ///         }
    ///         _ => panic!("Test 1 Failed: Expected Pair"),
    ///     }
    /// } else {
    ///     panic!("Test 1 Failed: Did not read any sequence");
    /// }
    /// // 检查文件是否结束
    /// assert!(reader_pair.read_next()?.is_none());
    ///
    ///
    /// // --- Test 2: Interleaved Paired-End (One File) ---
    /// let interleaved_data: &[u8] = b"@pairA/1\nGG\n+\n!!\n@pairA/2\nCC\n+\n!!\n@pairB/1\nT\n+\n#\n@pairB/2\nA\n+\n#\n";
    /// let mut reader_interleaved = FastqReader::new(OptionPair::Single(interleaved_data), 1, 0);
    ///
    /// // 读取第一个配对 (测试 Unknown -> Interleaved 状态转换)
    /// if let Some(seq_a) = reader_interleaved.read_next()? {
    ///     assert_eq!(seq_a.header.id, "pairA");
    ///     match seq_a.body {
    ///         OptionPair::Pair(r1, r2) => {
    ///             assert_eq!(r1, b"GG");
    ///             assert_eq!(r2, b"CC");
    ///         }
    ///         _ => panic!("Test 2 Failed: Expected Pair for seq_a"),
    ///     }
    /// } else {
    ///     panic!("Test 2 Failed: Did not read seq_a");
    /// }
    ///
    /// // 读取第二个配对 (测试 Interleaved 快速路径)
    /// if let Some(seq_b) = reader_interleaved.read_next()? {
    ///     assert_eq!(seq_b.header.id, "pairB");
    ///     match seq_b.body {
    ///         OptionPair::Pair(r1, r2) => {
    ///             assert_eq!(r1, b"T");
    ///             assert_eq!(r2, b"A");
    ///         }
    ///         _ => panic!("Test 2 Failed: Expected Pair for seq_b"),
    ///     }
    /// } else {
    ///     panic!("Test 2 Failed: Did not read seq_b");
    /// }
    ///
    /// // 检查文件是否结束
    /// assert!(reader_interleaved.read_next()?.is_none());
    ///
    ///
    /// // --- Test 3: Standard Single-End (One File) ---
    /// // ID 没有 /1 或 /2
    /// let single_data: &[u8] = b"@seq1\nATAT\n+\nFFFF\n@seq2_no_pair\nCGCG\n+\nIIII\n";
    /// let mut reader_single = FastqReader::new(OptionPair::Single(single_data), 2, 0);
    ///
    /// // 读取第一个 read (测试 Unknown -> SingleEnd 状态转换)
    /// if let Some(seq1) = reader_single.read_next()? {
    ///     assert_eq!(seq1.header.id, "seq1");
    ///     match seq1.body {
    ///         OptionPair::Single(r) => assert_eq!(r, b"ATAT"),
    ///         _ => panic!("Test 3 Failed: Expected Single for seq1"),
    ///     }
    /// } else {
    ///     panic!("Test 3 Failed: Did not read seq1");
    /// }
    ///
    /// // 读取第二个 read (测试 read_ahead_buffer 和 SingleEnd 快速路径)
    /// if let Some(seq2) = reader_single.read_next()? {
    ///     assert_eq!(seq2.header.id, "seq2_no_pair");
    ///     match seq2.body {
    ///         OptionPair::Single(r) => assert_eq!(r, b"CGCG"),
    ///         _ => panic!("Test 3 Failed: Expected Single for seq2"),
    ///     }
    /// } else {
    ///     panic!("Test 3 Failed: Did not read seq2");
    /// }
    ///
    /// // 检查文件是否结束
    /// assert!(reader_single.read_next()?.is_none());
    ///
    /// # Ok(())
    /// # }
    /// ```
    pub fn read_next(&mut self) -> Result<Option<Base<Vec<u8>>>> {
        match &mut self.inner {
            OptionPair::Single(reader) => {
                
                // --- 状态机 ---
                match self.single_mode {
                    
                    // --- 快速路径 1: Interleaved ---
                    SingleReadMode::Interleaved => {
                        // 我们已“锁定”为 Interleaved 模式。
                        // 假设文件格式是正确的，我们只管成对读取。
                        
                        // 读取 R1
                        if reader.read_next()?.is_none() {
                            return Ok(None); // 正常的文件结尾
                        }
                        self.reads_index += 1;
                        let seq_header = Self::create_seq_header(reader, self.file_index, self.reads_index);
                        let r1_seq = reader.take_seq();
                        
                        // 读取 R2
                        if reader.read_next()?.is_none() {
                            // 错误：文件不完整，R1 缺少 R2
                            return Err(std::io::Error::new(
                                std::io::ErrorKind::UnexpectedEof,
                                "Truncated interleaved FASTQ: R1 found but R2 is missing.",
                            ));
                        }
                        let r2_seq = reader.take_seq();

                        Ok(Some(Base::new(
                            seq_header, // 使用 R1 的 header
                            OptionPair::Pair(r1_seq, r2_seq),
                        )))
                    }
                    
                    // --- 快速路径 2: SingleEnd ---
                    SingleReadMode::SingleEnd => {
                        // 我们已“锁定”为 SingleEnd 模式。
                        
                        // 首先检查缓冲区（仅在第一次转换时使用）
                        if let Some(buffered) = self.read_ahead_buffer.take() {
                             self.reads_index += 1;
                             let (_, base_id, _) = Self::get_ids_from_header(&buffered.0); // (buffered.0 is header)
                             let seq_header = SeqHeader {
                                file_index: self.file_index,
                                reads_index: self.reads_index,
                                format: SeqFormat::Fastq,
                                id: base_id,
                             };
                             return Ok(Some(Base::new(
                                seq_header,
                                OptionPair::Single(buffered.1), // (buffered.1 is seq)
                             )));
                        }

                        // 缓冲区为空，正常从文件读取
                        if reader.read_next()?.is_none() {
                            return Ok(None);
                        }
                        self.reads_index += 1;
                        let seq_header = Self::create_seq_header(reader, self.file_index, self.reads_index);
                        let seq = reader.take_seq();
                        Ok(Some(Base::new(
                            seq_header,
                            OptionPair::Single(seq),
                        )))
                    }
                    
                    // --- 状态 3: Unknown (仅运行一次) ---
                    SingleReadMode::Unknown => {
                        // 这是第一次调用，执行昂贵的检测
                        
                        // 1. 读取 R1
                        if reader.read_next()?.is_none() {
                            return Ok(None); // 空文件
                        }
                        let r1_header_vec = reader.header.to_owned();
                        let r1_seq_vec = reader.seq.to_owned();
                        
                        // 2. 解析 R1
                        let (r1_raw_id, r1_base_id, r1_read_num) =
                            Self::get_ids_from_header(&r1_header_vec);
                        self.reads_index += 1;
                        let seq_header = SeqHeader {
                            file_index: self.file_index,
                            reads_index: self.reads_index,
                            format: SeqFormat::Fastq,
                            id: r1_base_id.clone(),
                        };

                        // 3. 尝试读取 R2
                        if reader.read_next()?.is_none() {
                            // 文件只有 1 条 read。它必须是 SingleEnd。
                            self.single_mode = SingleReadMode::SingleEnd;
                            return Ok(Some(Base::new(
                                seq_header,
                                OptionPair::Single(r1_seq_vec),
                            )));
                        }

                        // 4. 解析 R2 并检查
                        let (r2_raw_id, r2_base_id, r2_read_num) =
                            Self::get_ids_from_header(&reader.header);
                        let is_pair = r1_base_id == r2_base_id
                            && match (r1_read_num, r2_read_num) {
                                (Some(1), Some(2)) => true,
                                _ => r1_raw_id.ends_with("/1") && r2_raw_id.ends_with("/2"),
                            };

                        if is_pair {
                            // --- 检测为 Interleaved ---
                            self.single_mode = SingleReadMode::Interleaved;
                            let r2_seq = reader.take_seq();
                            Ok(Some(Base::new(
                                seq_header,
                                OptionPair::Pair(r1_seq_vec, r2_seq),
                            )))
                        } else {
                            // --- 检测为 SingleEnd ---
                            self.single_mode = SingleReadMode::SingleEnd;
                            
                            // 必须将 R2 存入缓冲区！
                            self.read_ahead_buffer = Some((
                                reader.header.to_owned(),
                                reader.take_seq(),
                            ));
                            
                            // 仅返回 R1
                            Ok(Some(Base::new(
                                seq_header,
                                OptionPair::Single(r1_seq_vec),
                            )))
                        }
                    }
                }
            }
            OptionPair::Pair(reader1, reader2) => {
                // --- 双文件模式逻辑不变 ---
                if reader1.read_next()?.is_none() {
                    return Ok(None);
                }
                if reader2.read_next()?.is_none() {
                    return Err(std::io::Error::new(
                        std::io::ErrorKind::UnexpectedEof,
                        "R2 file is shorter than R1 file.",
                    ));
                }

                self.reads_index += 1;
                let seq_header =
                    Self::create_seq_header(reader1, self.file_index, self.reads_index);
                let s1 = reader1.take_seq();
                let s2 = reader2.take_seq();
                
                Ok(Some(Base::new(
                    seq_header,
                    OptionPair::Pair(s1, s2),
                )))
            }
        }
    }
}

impl FastqReader<Box<dyn Read + Send>> {
    /// Creates a new FastqReader from file paths.
    ///
    /// # Examples
    ///
    /// ```
    /// use seqkmer::{FastqReader, OptionPair};
    /// use std::path::Path;
    ///
    /// # fn main() -> std::io::Result<()> {
    /// let path = Path::new("tests/data/test.fastq");
    /// let reader = FastqReader::from_path(OptionPair::Single(path), 0, 0)?;
    /// # Ok(())
    /// # }
    /// ```
    #[inline]
    pub fn from_path<P: AsRef<Path>>(
        paths: OptionPair<P>,
        file_index: usize,
        quality_score: i32,
    ) -> Result<Self> {
        let readers = paths.map(|path| dyn_reader(path))?;
        Ok(Self::new(readers, file_index, quality_score))
    }
}

impl<R> Reader for FastqReader<R>
where
    R: Read + Send,
{
    fn next(&mut self) -> Result<Option<Vec<Base<Vec<u8>>>>> {
        const MAX_BATCH_BYTES: usize = 2 * 1024 * 1024;
        let mut seqs = Vec::with_capacity(self.batch_size);
        let mut total_bytes = 0usize;

        for _ in 0..self.batch_size {
            match self.read_next()? {
                Some(seq) => {
                    total_bytes += match &seq.body {
                        OptionPair::Single(s) => s.len(),
                        OptionPair::Pair(s1, s2) => s1.len() + s2.len(),
                    };
                    seqs.push(seq);
                    if total_bytes >= MAX_BATCH_BYTES {
                        break;
                    }
                }
                None => break,
            }
        }

        if seqs.is_empty() {
            Ok(None)
        } else {
            Ok(Some(seqs))
        }
    }

    fn supports_raw_chunks(&self) -> bool {
        self.read_ahead_buffer.is_none()
    }

    fn next_raw_chunk(&mut self) -> Result<Option<RawChunk>> {
        self.next_raw_chunk_with_buf(Vec::new(), Vec::new())
    }

    fn next_raw_chunk_with_buf(
        &mut self,
        buf1: Vec<u8>,
        buf2: Vec<u8>,
    ) -> Result<Option<RawChunk>> {
        match &mut self.inner {
            OptionPair::Single(reader) => {
                if matches!(self.single_mode, SingleReadMode::Unknown) {
                    let (probe, n_rec) =
                        read_fastq_raw_records_up_to(&mut reader.reader, 2, buf1)?;
                    if n_rec == 0 {
                        return Ok(None);
                    }
                    if n_rec == 1 {
                        self.single_mode = SingleReadMode::SingleEnd;
                        let start_reads_index = self.reads_index;
                        self.reads_index += 1;
                        return Ok(Some(RawChunk::FastqSingle {
                            data: probe,
                            file_index: self.file_index,
                            start_reads_index,
                            quality_score: reader.quality_score,
                            interleaved: false,
                        }));
                    }

                    // Extract the 1st and 5th lines (headers of R1 and R2) to detect mode
                    let mut line_starts = [0usize; 6];
                    let mut idx = 1usize;
                    for nl in memchr::memchr_iter(b'\n', &probe) {
                        if idx < line_starts.len() {
                            line_starts[idx] = nl + 1;
                            idx += 1;
                        }
                        if idx == line_starts.len() {
                            break;
                        }
                    }
                    let h1 = &probe[line_starts[0]..line_starts[1]];
                    let h2 = &probe[line_starts[4]..line_starts[5]];
                    let (r1_raw_id, r1_base_id, r1_num) = Self::get_ids_from_header(h1);
                    let (r2_raw_id, r2_base_id, r2_num) = Self::get_ids_from_header(h2);
                    let is_pair = r1_base_id == r2_base_id
                        && match (r1_num, r2_num) {
                            (Some(1), Some(2)) => true,
                            _ => r1_raw_id.ends_with("/1") && r2_raw_id.ends_with("/2"),
                        };

                    let interleaved = is_pair;
                    self.single_mode = if interleaved {
                        SingleReadMode::Interleaved
                    } else {
                        SingleReadMode::SingleEnd
                    };

                    let start_reads_index = self.reads_index;
                    self.reads_index += if interleaved { 1 } else { 2 };
                    return Ok(Some(RawChunk::FastqSingle {
                        data: probe,
                        file_index: self.file_index,
                        start_reads_index,
                        quality_score: reader.quality_score,
                        interleaved,
                    }));
                }

                let interleaved = matches!(self.single_mode, SingleReadMode::Interleaved);
                let lines_per_unit = if interleaved { 8 } else { 4 };
                match read_fastq_raw_chunk_by_bytes(
                    &mut reader.reader,
                    FASTQ_RAW_CHUNK_BYTES,
                    lines_per_unit,
                    buf1,
                )? {
                    Some((data, count)) => {
                        let start_reads_index = self.reads_index;
                        self.reads_index += count;
                        Ok(Some(RawChunk::FastqSingle {
                            data,
                            file_index: self.file_index,
                            start_reads_index,
                            quality_score: reader.quality_score,
                            interleaved,
                        }))
                    }
                    None => Ok(None),
                }
            }
            OptionPair::Pair(reader1, reader2) => {
                match read_fastq_raw_chunk_by_bytes(
                    &mut reader1.reader,
                    FASTQ_RAW_CHUNK_BYTES,
                    4,
                    buf1,
                )? {
                    Some((data1, count)) => {
                        let (data2, count2) =
                            read_fastq_raw_records_up_to(&mut reader2.reader, count, buf2)?;
                        if count2 < count {
                            return Err(std::io::Error::new(
                                std::io::ErrorKind::UnexpectedEof,
                                "R2 file is shorter than R1 file.",
                            ));
                        }
                        let start_reads_index = self.reads_index;
                        self.reads_index += count;
                        Ok(Some(RawChunk::FastqPair {
                            data1,
                            data2,
                            file_index: self.file_index,
                            start_reads_index,
                            quality_score: reader1.quality_score,
                        }))
                    }
                    None => Ok(None),
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn detects_interleaved_with_space_delimited_read_numbers() -> std::io::Result<()> {
        let data: &[u8] = b"@pairA 1:N:0:1\nAC\n+\n!!\n@pairA 2:N:0:1\nTG\n+\n!!\n";
        let mut reader = FastqReader::new(OptionPair::Single(data), 0, 0);

        let first_pair = reader.read_next()?;
        let base = first_pair.expect("expected a paired read");
        match base.body {
            OptionPair::Pair(r1, r2) => {
                assert_eq!(r1, b"AC");
                assert_eq!(r2, b"TG");
            }
            other => panic!("expected paired reads, got {:?}", other),
        }

        Ok(())
    }

    #[test]
    fn detects_interleaved_with_slash_suffixes() -> std::io::Result<()> {
        let data: &[u8] = b"@pair1/1\nAC\n+\n!!\n@pair1/2\nTG\n+\n!!\n";
        let mut reader = FastqReader::new(OptionPair::Single(data), 0, 0);

        let base = reader
            .read_next()?
            .expect("expected a paired read in interleaved mode");
        assert_eq!(base.header.id, "pair1");
        match base.body {
            OptionPair::Pair(r1, r2) => {
                assert_eq!(r1, b"AC");
                assert_eq!(r2, b"TG");
            }
            other => panic!("expected paired reads, got {:?}", other),
        }

        Ok(())
    }

    #[test]
    fn single_end_fastq_remains_single() -> std::io::Result<()> {
        let data: &[u8] =
            b"@seq1\nAC\n+\n!!\n@seq2\nTT\n+\n!!\n";
        let mut reader = FastqReader::new(OptionPair::Single(data), 0, 0);

        let first = reader
            .read_next()?
            .expect("expected first single-end read");
        assert_eq!(first.header.id, "seq1");
        match first.body {
            OptionPair::Single(seq) => assert_eq!(seq, b"AC"),
            other => panic!("expected single body, got {:?}", other),
        }

        let second = reader
            .read_next()?
            .expect("expected second single-end read");
        assert_eq!(second.header.id, "seq2");
        match second.body {
            OptionPair::Single(seq) => assert_eq!(seq, b"TT"),
            other => panic!("expected single body, got {:?}", other),
        }

        assert!(reader.read_next()?.is_none());

        Ok(())
    }

    #[test]
    fn interleaved_reader_errors_when_r2_missing() {
        let data: &[u8] = b"@pair/1\nAA\n+\n!!\n@pair/2\nTT\n+\n!!\n@broken/1\nGG\n+\n!!\n";
        let mut reader = FastqReader::new(OptionPair::Single(data), 0, 0);

        // First pair should succeed.
        assert!(reader.read_next().unwrap().is_some());

        // Second pair is truncated: expect an UnexpectedEof error.
        let err = reader.read_next().unwrap_err();
        assert_eq!(err.kind(), std::io::ErrorKind::UnexpectedEof);
    }

    #[test]
    fn paired_files_mode_requires_balanced_lengths() {
        let r1: &[u8] = b"@r1/1\nAC\n+\n!!\n";
        let r2: &[u8] = b"";
        let mut reader = FastqReader::new(OptionPair::Pair(r1, r2), 0, 0);

        let err = reader.read_next().unwrap_err();
        assert_eq!(err.kind(), std::io::ErrorKind::UnexpectedEof);
    }

    #[test]
    fn quality_threshold_masks_low_quality_bases() -> std::io::Result<()> {
        let data: &[u8] = b"@seq\nACGT\n+\n!I!I\n";
        let mut reader = FastqReader::new(OptionPair::Single(data), 0, 10);

        let base = reader
            .read_next()?
            .expect("expected single read after quality filtering");

        match base.body {
            OptionPair::Single(seq) => assert_eq!(seq, b"xCxT"),
            other => panic!("expected single body, got {:?}", other),
        }

        Ok(())
    }
}
