use crate::fasta::{extract_fasta_id, extract_fasta_id_str};
use crate::feat::Meros;
use crate::mmscanner::{scan_sequence_take_header, Cursor, MinimizerWindow};
use crate::reader::{detect_file_format, trim_pair_info_str, RawChunk, Reader};
use crate::seq::{Base, BaseRef, SeqFormat, SeqHeader, SeqHeaderRef};
use crate::{FastaReader, FastqReader, MinimizerIterator, OptionPair};
use crossbeam_channel::{bounded, Receiver};
use std::collections::HashMap;
use std::io::Result;
use std::thread;

#[inline(always)]
fn trim_cr(bytes: &[u8], end: usize) -> usize {
    if end > 0 && bytes[end - 1] == b'\r' {
        end - 1
    } else {
        end
    }
}

#[inline]
fn next_line_bounds(data: &[u8], pos: &mut usize) -> Option<(usize, usize)> {
    if *pos >= data.len() {
        return None;
    }
    let start = *pos;
    if let Some(rel) = memchr::memchr(b'\n', &data[start..]) {
        let nl = start + rel;
        *pos = nl + 1;
        Some((start, trim_cr(data, nl)))
    } else {
        let end = data.len();
        *pos = end;
        Some((start, trim_cr(data, end)))
    }
}

#[inline]
fn extract_fastq_header_ref<'a>(
    header_line: &'a [u8],
    file_index: usize,
    reads_index: usize,
) -> SeqHeaderRef<'a> {
    let slice = if header_line.len() > 1 {
        &header_line[1..]
    } else {
        &[]
    };
    let end = slice
        .iter()
        .position(|&b| b.is_ascii_whitespace() || b == 1)
        .unwrap_or(slice.len());
    let seq_id = unsafe { std::str::from_utf8_unchecked(&slice[..end]) };
    SeqHeaderRef {
        file_index,
        reads_index,
        format: SeqFormat::Fastq,
        id: trim_pair_info_str(seq_id),
    }
}

#[inline]
fn extract_fastq_header(header_line: &[u8], file_index: usize, reads_index: usize) -> SeqHeader {
    let h = extract_fastq_header_ref(header_line, file_index, reads_index);
    SeqHeader {
        file_index: h.file_index,
        reads_index: h.reads_index,
        format: h.format,
        id: h.id.to_owned(),
    }
}

#[inline]
fn parse_fastq_record_bounds(
    data: &[u8],
    pos: &mut usize,
) -> Option<((usize, usize), (usize, usize), (usize, usize))> {
    let hdr = next_line_bounds(data, pos)?;
    let seq = next_line_bounds(data, pos)?;
    let _plus = next_line_bounds(data, pos)?;
    let qual = next_line_bounds(data, pos)?;
    Some((hdr, seq, qual))
}

#[inline]
fn mask_quality_in_place(data: &mut [u8], seq: (usize, usize), qual: (usize, usize), min_q: u8) {
    let (seq_s, seq_e) = seq;
    let (qual_s, qual_e) = qual;
    debug_assert!(seq_e <= qual_s);
    let (left, right) = data.split_at_mut(qual_s);
    let seq_slice = &mut left[seq_s..seq_e];
    let qual_slice = &right[..(qual_e - qual_s)];
    for (base, &q) in seq_slice.iter_mut().zip(qual_slice.iter()) {
        if q < min_q {
            *base = b'x';
        }
    }
}

fn process_raw_chunk<W, O>(chunk: &mut RawChunk, meros: &Meros, work: &W) -> O
where
    W: Send + Sync + Fn(&mut Vec<Base<MinimizerIterator>>) -> O,
{
    let window_size = meros.window_size();
    match chunk {
        RawChunk::Fasta {
            data,
            file_index,
            start_reads_index,
        } => {
            const SEQ_LIMIT: u64 = u64::pow(2, 32);
            let mut records: Vec<(SeqHeader, usize, usize)> = Vec::with_capacity(64);
            let mut read_pos = 0usize;
            let mut write_pos = 0usize;
            let mut reads_index = *start_reads_index;
            let mut current_header: Option<SeqHeader> = None;
            let mut current_seq_start = 0usize;

            while read_pos < data.len() {
                let line_start = read_pos;
                let line_end = match memchr::memchr(b'\n', &data[line_start..]) {
                    Some(rel) => {
                        let nl = line_start + rel;
                        read_pos = nl + 1;
                        trim_cr(data, nl)
                    }
                    None => {
                        read_pos = data.len();
                        trim_cr(data, data.len())
                    }
                };

                let line = &data[line_start..line_end];
                let first_rel = if let Some(&b) = line.first() {
                    if !b.is_ascii_whitespace() {
                        Some(0)
                    } else {
                        line.iter().position(|c| !c.is_ascii_whitespace())
                    }
                } else {
                    None
                };
                let Some(rel) = first_rel else {
                    continue;
                };
                let first = line_start + rel;
                let first_byte = data[first];
                if first_byte == b';' {
                    continue;
                }
                if first_byte == b'>' {
                    if let Some(hdr) = current_header.take() {
                        let seq_len = write_pos - current_seq_start;
                        if (seq_len as u64) <= SEQ_LIMIT {
                            records.push((hdr, current_seq_start, write_pos));
                        } else {
                            eprintln!("Sequence length exceeds 2^32, which is not handled.");
                        }
                    }
                    reads_index += 1;
                    let id = extract_fasta_id(&data[first..line_end]);
                    current_header = Some(SeqHeader {
                        file_index: *file_index,
                        reads_index,
                        format: SeqFormat::Fasta,
                        id,
                    });
                    current_seq_start = write_pos;
                } else if current_header.is_some() {
                    let slice = &data[first..line_end];
                    if !slice.iter().any(|b| b.is_ascii_whitespace()) {
                        let len = line_end - first;
                        if write_pos != first {
                            data.copy_within(first..line_end, write_pos);
                        }
                        write_pos += len;
                    } else {
                        for idx in first..line_end {
                            let b = data[idx];
                            if !b.is_ascii_whitespace() {
                                data[write_pos] = b;
                                write_pos += 1;
                            }
                        }
                    }
                }
            }

            if let Some(hdr) = current_header.take() {
                let seq_len = write_pos - current_seq_start;
                if (seq_len as u64) <= SEQ_LIMIT {
                    records.push((hdr, current_seq_start, write_pos));
                } else {
                    eprintln!("Sequence length exceeds 2^32, which is not handled.");
                }
            }

            let mut markers: Vec<Base<MinimizerIterator<'_>>> = Vec::with_capacity(records.len());
            for (hdr, s, e) in records {
                let iter = MinimizerIterator::new(
                    &data[s..e],
                    Cursor::new(meros),
                    MinimizerWindow::new(window_size),
                    meros,
                );
                markers.push(Base::new(hdr, OptionPair::Single(iter)));
            }
            work(&mut markers)
        }
        RawChunk::FastqSingle {
            data,
            file_index,
            start_reads_index,
            quality_score,
            interleaved,
        } => {
            let min_q = if *quality_score > 0 {
                (b'!' as i32 + *quality_score).clamp(0, 255) as u8
            } else {
                0
            };
            let mut reads_index = *start_reads_index;

            if min_q > 0 {
                // Pass 1: parse bounds & mask quality in-place
                let est_recs = (data.len() / if *interleaved { 640 } else { 320 }).max(16);
                let mut records: Vec<(SeqHeader, OptionPair<(usize, usize)>)> =
                    Vec::with_capacity(est_recs);
                let mut pos = 0usize;
                if *interleaved {
                    while let Some((h1, s1, q1)) = parse_fastq_record_bounds(data, &mut pos) {
                        let Some((_h2, s2, q2)) = parse_fastq_record_bounds(data, &mut pos) else {
                            break;
                        };
                        reads_index += 1;
                        let hdr = extract_fastq_header(&data[h1.0..h1.1], *file_index, reads_index);
                        mask_quality_in_place(data, s1, q1, min_q);
                        mask_quality_in_place(data, s2, q2, min_q);
                        records.push((hdr, OptionPair::Pair(s1, s2)));
                    }
                } else {
                    while let Some((h1, s1, q1)) = parse_fastq_record_bounds(data, &mut pos) {
                        reads_index += 1;
                        let hdr = extract_fastq_header(&data[h1.0..h1.1], *file_index, reads_index);
                        mask_quality_in_place(data, s1, q1, min_q);
                        records.push((hdr, OptionPair::Single(s1)));
                    }
                }
                let mut markers: Vec<Base<MinimizerIterator<'_>>> =
                    Vec::with_capacity(records.len());
                for (hdr, body) in records {
                    let iter_pair = match body {
                        OptionPair::Single((s, e)) => OptionPair::Single(MinimizerIterator::new(
                            &data[s..e],
                            Cursor::new(meros),
                            MinimizerWindow::new(window_size),
                            meros,
                        )),
                        OptionPair::Pair((s1, e1), (s2, e2)) => OptionPair::Pair(
                            MinimizerIterator::new(
                                &data[s1..e1],
                                Cursor::new(meros),
                                MinimizerWindow::new(window_size),
                                meros,
                            ),
                            MinimizerIterator::new(
                                &data[s2..e2],
                                Cursor::new(meros),
                                MinimizerWindow::new(window_size),
                                meros,
                            ),
                        ),
                    };
                    markers.push(Base::new(hdr, iter_pair));
                }
                work(&mut markers)
            } else {
                // Single-pass zero-copy parse directly into MinimizerIterators
                let est_recs = (data.len() / if *interleaved { 640 } else { 320 }).max(16);
                let mut markers: Vec<Base<MinimizerIterator<'_>>> = Vec::with_capacity(est_recs);
                let mut pos = 0usize;
                if *interleaved {
                    while let Some((h1, s1, _q1)) = parse_fastq_record_bounds(data, &mut pos) {
                        let Some((_h2, s2, _q2)) = parse_fastq_record_bounds(data, &mut pos) else {
                            break;
                        };
                        reads_index += 1;
                        let hdr = extract_fastq_header(&data[h1.0..h1.1], *file_index, reads_index);
                        let it1 = MinimizerIterator::new(
                            &data[s1.0..s1.1],
                            Cursor::new(meros),
                            MinimizerWindow::new(window_size),
                            meros,
                        );
                        let it2 = MinimizerIterator::new(
                            &data[s2.0..s2.1],
                            Cursor::new(meros),
                            MinimizerWindow::new(window_size),
                            meros,
                        );
                        markers.push(Base::new(hdr, OptionPair::Pair(it1, it2)));
                    }
                } else {
                    while let Some((h1, s1, _q1)) = parse_fastq_record_bounds(data, &mut pos) {
                        reads_index += 1;
                        let hdr = extract_fastq_header(&data[h1.0..h1.1], *file_index, reads_index);
                        let it1 = MinimizerIterator::new(
                            &data[s1.0..s1.1],
                            Cursor::new(meros),
                            MinimizerWindow::new(window_size),
                            meros,
                        );
                        markers.push(Base::new(hdr, OptionPair::Single(it1)));
                    }
                }
                work(&mut markers)
            }
        }
        RawChunk::FastqPair {
            data1,
            data2,
            file_index,
            start_reads_index,
            quality_score,
        } => {
            let min_q = if *quality_score > 0 {
                (b'!' as i32 + *quality_score).clamp(0, 255) as u8
            } else {
                0
            };
            let mut reads_index = *start_reads_index;

            if min_q > 0 {
                let est_recs = (data1.len() / 320).max(16);
                let mut records: Vec<(SeqHeader, (usize, usize), (usize, usize))> =
                    Vec::with_capacity(est_recs);
                let mut pos1 = 0usize;
                let mut pos2 = 0usize;
                while let (Some((h1, s1, q1)), Some((_h2, s2, q2))) = (
                    parse_fastq_record_bounds(data1, &mut pos1),
                    parse_fastq_record_bounds(data2, &mut pos2),
                ) {
                    reads_index += 1;
                    let hdr = extract_fastq_header(&data1[h1.0..h1.1], *file_index, reads_index);
                    mask_quality_in_place(data1, s1, q1, min_q);
                    mask_quality_in_place(data2, s2, q2, min_q);
                    records.push((hdr, s1, s2));
                }
                let mut markers: Vec<Base<MinimizerIterator<'_>>> =
                    Vec::with_capacity(records.len());
                for (hdr, (s1, e1), (s2, e2)) in records {
                    let it1 = MinimizerIterator::new(
                        &data1[s1..e1],
                        Cursor::new(meros),
                        MinimizerWindow::new(window_size),
                        meros,
                    );
                    let it2 = MinimizerIterator::new(
                        &data2[s2..e2],
                        Cursor::new(meros),
                        MinimizerWindow::new(window_size),
                        meros,
                    );
                    markers.push(Base::new(hdr, OptionPair::Pair(it1, it2)));
                }
                work(&mut markers)
            } else {
                let est_recs = (data1.len() / 320).max(16);
                let mut markers: Vec<Base<MinimizerIterator<'_>>> = Vec::with_capacity(est_recs);
                let mut pos1 = 0usize;
                let mut pos2 = 0usize;
                while let (Some((h1, s1, _q1)), Some((_h2, s2, _q2))) = (
                    parse_fastq_record_bounds(data1, &mut pos1),
                    parse_fastq_record_bounds(data2, &mut pos2),
                ) {
                    reads_index += 1;
                    let hdr = extract_fastq_header(&data1[h1.0..h1.1], *file_index, reads_index);
                    let it1 = MinimizerIterator::new(
                        &data1[s1.0..s1.1],
                        Cursor::new(meros),
                        MinimizerWindow::new(window_size),
                        meros,
                    );
                    let it2 = MinimizerIterator::new(
                        &data2[s2.0..s2.1],
                        Cursor::new(meros),
                        MinimizerWindow::new(window_size),
                        meros,
                    );
                    markers.push(Base::new(hdr, OptionPair::Pair(it1, it2)));
                }
                work(&mut markers)
            }
        }
    }
}

/// A wrapper for parallel processing items.
///
/// # Examples
///
/// ```
/// use seqkmer::ParallelItem;
///
/// let item = ParallelItem(42);
/// assert_eq!(item.unwrap(), 42);
/// ```
pub struct ParallelItem<P>(pub P);

impl<P> ParallelItem<P> {
    /// Unwraps the inner value.
    pub fn unwrap(self) -> P {
        self.0
    }
}

/// Represents the result of a parallel operation.
pub struct ParallelResult<P>
where
    P: Send,
{
    recv: Receiver<P>,
}

impl<P> ParallelResult<P>
where
    P: Send,
{
    /// Retrieves the next item from the parallel result.
    #[inline]
    pub fn next(&mut self) -> Option<ParallelItem<P>> {
        self.recv.recv().ok().map(ParallelItem)
    }
}

/// Creates a reader based on the file format.
///
/// # Examples
///
/// ```
/// use seqkmer::create_reader;
/// use std::path::Path;
///
/// # fn main() -> std::io::Result<()> {
/// let file_path = Path::new("tests/data/test.fasta").to_str().unwrap().to_string();
/// let reader = create_reader(&[file_path], 0, 0)?;
/// # Ok(())
/// # }
/// ```
pub fn create_reader(
    file_pair: &[String],
    file_index: usize,
    score: i32,
) -> Result<Box<dyn Reader + Send>> {
    // let mut files_iter = file_pair.iter();
    let paths = crate::OptionPair::from_slice(file_pair);

    match detect_file_format(&file_pair[0])? {
        SeqFormat::Fastq => Ok(Box::new(FastqReader::from_path(paths, file_index, score)?)),
        SeqFormat::Fasta => Ok(Box::new(FastaReader::from_path(&file_pair[0], file_index)?)),
    }
}

/// Performs parallel reading and processing of sequences.
///
/// # Examples
///
/// ```
/// use seqkmer::{read_parallel, FastaReader, Meros, Base, MinimizerIterator};
/// use std::path::Path;
///
/// # fn main() -> std::io::Result<()> {
/// let path = Path::new("tests/data/test.fasta");
/// let mut reader = FastaReader::from_path(path, 0)?;
/// let meros = Meros::new(11, 3, Some(0), None, None);
///
/// let work = |seqs: &mut Vec<Base<MinimizerIterator>>| {
///     // Process sequences
///     seqs.len()
/// };
///
/// let func = |result: &mut seqkmer::ParallelResult<usize>| {
///     let mut total = 0;
///     while let Some(count) = result.next() {
///         total += count.unwrap();
///     }
///     total
/// };
///
/// let total = read_parallel(&mut reader, 4, &meros, work, func)?;
/// println!("Total sequences processed: {:?}", total);
/// # Ok(())
/// # }
/// ```
pub fn read_parallel<R, W, O, F, Out>(
    reader: &mut R,
    n_threads: usize,
    meros: &Meros,
    work: W,
    func: F,
) -> Result<()>
where
    R: Reader,
    O: Send,
    Out: Send + Default,
    W: Send + Sync + Fn(&mut Vec<Base<MinimizerIterator>>) -> O,
    F: FnOnce(&mut ParallelResult<O>) -> Out + Send,
{
    assert!(n_threads > 2);
    let buffer_len = (n_threads * 2).max(8);
    let (done_send, done_recv) = bounded::<O>(buffer_len);
    let mut parallel_result = ParallelResult { recv: done_recv };

    if reader.supports_raw_chunks() {
        let (sender, receiver) = bounded::<RawChunk>(buffer_len);
        let (recycle_send, recycle_recv) = bounded::<(Vec<u8>, Vec<u8>)>(buffer_len);

        thread::scope(|s| {
            // 生产者线程：复用已回收的大块缓冲区，仅做记录边界对齐的原始 I/O
            s.spawn(move || {
                loop {
                    let (buf1, buf2) = recycle_recv.try_recv().unwrap_or_default();
                    match reader.next_raw_chunk_with_buf(buf1, buf2) {
                        Ok(Some(chunk)) => {
                            if sender.send(chunk).is_err() {
                                break;
                            }
                        }
                        _ => break,
                    }
                }
            });

            // 消费者线程：并行完成 FASTA/FASTQ 解析、质量屏蔽与 minimizer 扫描，并将缓冲区归还池中
            let work_ref = &work;
            for _ in 0..n_threads - 2 {
                let receiver = receiver.clone();
                let done_send = done_send.clone();
                let recycle_send = recycle_send.clone();
                s.spawn(move || {
                    while let Ok(mut chunk) = receiver.recv() {
                        let output = process_raw_chunk(&mut chunk, meros, work_ref);
                        let recycled = match chunk {
                            RawChunk::Fasta { data, .. } => (data, Vec::new()),
                            RawChunk::FastqSingle { data, .. } => (data, Vec::new()),
                            RawChunk::FastqPair { data1, data2, .. } => (data1, data2),
                        };
                        let _ = recycle_send.try_send(recycled);
                        if done_send.send(output).is_err() {
                            break;
                        }
                    }
                });
            }

            drop(recycle_send);
            drop(done_send);
            let _ = func(&mut parallel_result);
        });

        return Ok(());
    }

    let (sender, receiver) = bounded::<Vec<Base<Vec<u8>>>>(buffer_len);

    thread::scope(|s| {
        // 生产者线程
        s.spawn(move || {
            while let Ok(Some(seqs)) = reader.next() {
                if sender.send(seqs).is_err() {
                    break;
                }
            }
        });

        // 消费者线程
        let work_ref = &work;
        for _ in 0..n_threads - 2 {
            let receiver = receiver.clone();
            let done_send = done_send.clone();
            s.spawn(move || {
                while let Ok(mut seqs) = receiver.recv() {
                    let mut markers: Vec<Base<MinimizerIterator<'_>>> =
                        Vec::with_capacity(seqs.len());
                    for seq in seqs.iter_mut() {
                        markers.push(scan_sequence_take_header(seq, meros));
                    }
                    let output = work_ref(&mut markers);
                    if done_send.send(output).is_err() {
                        break;
                    }
                }
            });
        }

        // 释放主线程持有的 done_send，使消费者全部退出后 done_recv 自动关闭
        drop(done_send);
        let _ = func(&mut parallel_result);
    });

    Ok(())
}

fn process_raw_chunk_ref<W, O>(chunk: &mut RawChunk, meros: &Meros, work: &W) -> O
where
    W: Send + Sync + Fn(&mut Vec<BaseRef<'_, MinimizerIterator<'_>>>) -> O,
{
    let window_size = meros.window_size();
    match chunk {
        RawChunk::Fasta {
            data,
            file_index,
            start_reads_index,
        } => {
            const SEQ_LIMIT: u64 = u64::pow(2, 32);
            let mut hdr_arena: Vec<u8> = Vec::with_capacity(4096);
            let mut records: Vec<((usize, usize), usize, usize, usize)> = Vec::with_capacity(64);
            let mut read_pos = 0usize;
            let mut write_pos = 0usize;
            let mut reads_index = *start_reads_index;
            let mut current_hdr: Option<((usize, usize), usize)> = None;
            let mut current_seq_start = 0usize;

            while read_pos < data.len() {
                let line_start = read_pos;
                let line_end = match memchr::memchr(b'\n', &data[line_start..]) {
                    Some(rel) => {
                        let nl = line_start + rel;
                        read_pos = nl + 1;
                        trim_cr(data, nl)
                    }
                    None => {
                        read_pos = data.len();
                        trim_cr(data, data.len())
                    }
                };

                let line = &data[line_start..line_end];
                let first_rel = if let Some(&b) = line.first() {
                    if !b.is_ascii_whitespace() {
                        Some(0)
                    } else {
                        line.iter().position(|c| !c.is_ascii_whitespace())
                    }
                } else {
                    None
                };
                let Some(rel) = first_rel else {
                    continue;
                };
                let first = line_start + rel;
                let first_byte = data[first];
                if first_byte == b';' {
                    continue;
                }
                if first_byte == b'>' {
                    if let Some((hdr_range, r_idx)) = current_hdr.take() {
                        let seq_len = write_pos - current_seq_start;
                        if (seq_len as u64) <= SEQ_LIMIT {
                            records.push((hdr_range, r_idx, current_seq_start, write_pos));
                        } else {
                            eprintln!("Sequence length exceeds 2^32, which is not handled.");
                        }
                    }
                    reads_index += 1;
                    let id_str = extract_fasta_id_str(&data[first..line_end]);
                    let h_start = hdr_arena.len();
                    hdr_arena.extend_from_slice(id_str.as_bytes());
                    let h_end = hdr_arena.len();
                    current_hdr = Some(((h_start, h_end), reads_index));
                    current_seq_start = write_pos;
                } else if current_hdr.is_some() {
                    let slice = &data[first..line_end];
                    if !slice.iter().any(|b| b.is_ascii_whitespace()) {
                        let len = line_end - first;
                        if write_pos != first {
                            data.copy_within(first..line_end, write_pos);
                        }
                        write_pos += len;
                    } else {
                        for idx in first..line_end {
                            let b = data[idx];
                            if !b.is_ascii_whitespace() {
                                data[write_pos] = b;
                                write_pos += 1;
                            }
                        }
                    }
                }
            }

            if let Some((hdr_range, r_idx)) = current_hdr.take() {
                let seq_len = write_pos - current_seq_start;
                if (seq_len as u64) <= SEQ_LIMIT {
                    records.push((hdr_range, r_idx, current_seq_start, write_pos));
                } else {
                    eprintln!("Sequence length exceeds 2^32, which is not handled.");
                }
            }

            let mut markers: Vec<BaseRef<'_, MinimizerIterator<'_>>> =
                Vec::with_capacity(records.len());
            for ((hs, he), r_idx, s, e) in records {
                let id = unsafe { std::str::from_utf8_unchecked(&hdr_arena[hs..he]) };
                let hdr = SeqHeaderRef {
                    id,
                    file_index: *file_index,
                    reads_index: r_idx,
                    format: SeqFormat::Fasta,
                };
                let iter = MinimizerIterator::new(
                    &data[s..e],
                    Cursor::new(meros),
                    MinimizerWindow::new(window_size),
                    meros,
                );
                markers.push(BaseRef::new(hdr, OptionPair::Single(iter)));
            }
            work(&mut markers)
        }
        RawChunk::FastqSingle {
            data,
            file_index,
            start_reads_index,
            quality_score,
            interleaved,
        } => {
            let min_q = if *quality_score > 0 {
                (b'!' as i32 + *quality_score).clamp(0, 255) as u8
            } else {
                0
            };
            let mut reads_index = *start_reads_index;
            let est_recs = (data.len() / if *interleaved { 640 } else { 320 }).max(16);

            if min_q > 0 {
                let mut records: Vec<((usize, usize), usize, OptionPair<(usize, usize)>)> =
                    Vec::with_capacity(est_recs);
                let mut pos = 0usize;
                if *interleaved {
                    while let Some((h1, s1, q1)) = parse_fastq_record_bounds(data, &mut pos) {
                        let Some((_h2, s2, q2)) = parse_fastq_record_bounds(data, &mut pos) else {
                            break;
                        };
                        reads_index += 1;
                        mask_quality_in_place(data, s1, q1, min_q);
                        mask_quality_in_place(data, s2, q2, min_q);
                        records.push((h1, reads_index, OptionPair::Pair(s1, s2)));
                    }
                } else {
                    while let Some((h1, s1, q1)) = parse_fastq_record_bounds(data, &mut pos) {
                        reads_index += 1;
                        mask_quality_in_place(data, s1, q1, min_q);
                        records.push((h1, reads_index, OptionPair::Single(s1)));
                    }
                }
                let mut markers: Vec<BaseRef<'_, MinimizerIterator<'_>>> =
                    Vec::with_capacity(records.len());
                for ((hs, he), r_idx, body) in records {
                    let hdr = extract_fastq_header_ref(&data[hs..he], *file_index, r_idx);
                    let iter_pair = match body {
                        OptionPair::Single((s, e)) => OptionPair::Single(MinimizerIterator::new(
                            &data[s..e],
                            Cursor::new(meros),
                            MinimizerWindow::new(window_size),
                            meros,
                        )),
                        OptionPair::Pair((s1, e1), (s2, e2)) => OptionPair::Pair(
                            MinimizerIterator::new(
                                &data[s1..e1],
                                Cursor::new(meros),
                                MinimizerWindow::new(window_size),
                                meros,
                            ),
                            MinimizerIterator::new(
                                &data[s2..e2],
                                Cursor::new(meros),
                                MinimizerWindow::new(window_size),
                                meros,
                            ),
                        ),
                    };
                    markers.push(BaseRef::new(hdr, iter_pair));
                }
                work(&mut markers)
            } else {
                let mut markers: Vec<BaseRef<'_, MinimizerIterator<'_>>> =
                    Vec::with_capacity(est_recs);
                let mut pos = 0usize;
                if *interleaved {
                    while let Some((h1, s1, _q1)) = parse_fastq_record_bounds(data, &mut pos) {
                        let Some((_h2, s2, _q2)) = parse_fastq_record_bounds(data, &mut pos) else {
                            break;
                        };
                        reads_index += 1;
                        let hdr =
                            extract_fastq_header_ref(&data[h1.0..h1.1], *file_index, reads_index);
                        let it1 = MinimizerIterator::new(
                            &data[s1.0..s1.1],
                            Cursor::new(meros),
                            MinimizerWindow::new(window_size),
                            meros,
                        );
                        let it2 = MinimizerIterator::new(
                            &data[s2.0..s2.1],
                            Cursor::new(meros),
                            MinimizerWindow::new(window_size),
                            meros,
                        );
                        markers.push(BaseRef::new(hdr, OptionPair::Pair(it1, it2)));
                    }
                } else {
                    while let Some((h1, s1, _q1)) = parse_fastq_record_bounds(data, &mut pos) {
                        reads_index += 1;
                        let hdr =
                            extract_fastq_header_ref(&data[h1.0..h1.1], *file_index, reads_index);
                        let it1 = MinimizerIterator::new(
                            &data[s1.0..s1.1],
                            Cursor::new(meros),
                            MinimizerWindow::new(window_size),
                            meros,
                        );
                        markers.push(BaseRef::new(hdr, OptionPair::Single(it1)));
                    }
                }
                work(&mut markers)
            }
        }
        RawChunk::FastqPair {
            data1,
            data2,
            file_index,
            start_reads_index,
            quality_score,
        } => {
            let min_q = if *quality_score > 0 {
                (b'!' as i32 + *quality_score).clamp(0, 255) as u8
            } else {
                0
            };
            let mut reads_index = *start_reads_index;
            let est_recs = (data1.len() / 320).max(16);

            if min_q > 0 {
                let mut records: Vec<((usize, usize), usize, (usize, usize), (usize, usize))> =
                    Vec::with_capacity(est_recs);
                let mut pos1 = 0usize;
                let mut pos2 = 0usize;
                while let (Some((h1, s1, q1)), Some((_h2, s2, q2))) = (
                    parse_fastq_record_bounds(data1, &mut pos1),
                    parse_fastq_record_bounds(data2, &mut pos2),
                ) {
                    reads_index += 1;
                    mask_quality_in_place(data1, s1, q1, min_q);
                    mask_quality_in_place(data2, s2, q2, min_q);
                    records.push((h1, reads_index, s1, s2));
                }
                let mut markers: Vec<BaseRef<'_, MinimizerIterator<'_>>> =
                    Vec::with_capacity(records.len());
                for ((hs, he), r_idx, (s1, e1), (s2, e2)) in records {
                    let hdr = extract_fastq_header_ref(&data1[hs..he], *file_index, r_idx);
                    let it1 = MinimizerIterator::new(
                        &data1[s1..e1],
                        Cursor::new(meros),
                        MinimizerWindow::new(window_size),
                        meros,
                    );
                    let it2 = MinimizerIterator::new(
                        &data2[s2..e2],
                        Cursor::new(meros),
                        MinimizerWindow::new(window_size),
                        meros,
                    );
                    markers.push(BaseRef::new(hdr, OptionPair::Pair(it1, it2)));
                }
                work(&mut markers)
            } else {
                let mut markers: Vec<BaseRef<'_, MinimizerIterator<'_>>> =
                    Vec::with_capacity(est_recs);
                let mut pos1 = 0usize;
                let mut pos2 = 0usize;
                while let (Some((h1, s1, _q1)), Some((_h2, s2, _q2))) = (
                    parse_fastq_record_bounds(data1, &mut pos1),
                    parse_fastq_record_bounds(data2, &mut pos2),
                ) {
                    reads_index += 1;
                    let hdr =
                        extract_fastq_header_ref(&data1[h1.0..h1.1], *file_index, reads_index);
                    let it1 = MinimizerIterator::new(
                        &data1[s1.0..s1.1],
                        Cursor::new(meros),
                        MinimizerWindow::new(window_size),
                        meros,
                    );
                    let it2 = MinimizerIterator::new(
                        &data2[s2.0..s2.1],
                        Cursor::new(meros),
                        MinimizerWindow::new(window_size),
                        meros,
                    );
                    markers.push(BaseRef::new(hdr, OptionPair::Pair(it1, it2)));
                }
                work(&mut markers)
            }
        }
    }
}

/// Zero-copy parallel reading and processing of sequences using borrowed `BaseRef<'_, MinimizerIterator<'_>>`.
/// Avoids per-read `String` header allocations on high-concurrency short-read FASTQ/FASTA pipelines.
pub fn read_parallel_ref<R, W, O, F, Out>(
    reader: &mut R,
    n_threads: usize,
    meros: &Meros,
    work: W,
    func: F,
) -> Result<()>
where
    R: Reader,
    O: Send,
    Out: Send + Default,
    W: Send + Sync + Fn(&mut Vec<BaseRef<'_, MinimizerIterator<'_>>>) -> O,
    F: FnOnce(&mut ParallelResult<O>) -> Out + Send,
{
    assert!(n_threads > 2);
    let buffer_len = (n_threads * 2).max(8);
    let (done_send, done_recv) = bounded::<O>(buffer_len);
    let mut parallel_result = ParallelResult { recv: done_recv };

    if reader.supports_raw_chunks() {
        let (sender, receiver) = bounded::<RawChunk>(buffer_len);
        let (recycle_send, recycle_recv) = bounded::<(Vec<u8>, Vec<u8>)>(buffer_len);

        thread::scope(|s| {
            s.spawn(move || loop {
                let (buf1, buf2) = recycle_recv.try_recv().unwrap_or_default();
                match reader.next_raw_chunk_with_buf(buf1, buf2) {
                    Ok(Some(chunk)) => {
                        if sender.send(chunk).is_err() {
                            break;
                        }
                    }
                    _ => break,
                }
            });

            let work_ref = &work;
            for _ in 0..n_threads - 2 {
                let receiver = receiver.clone();
                let done_send = done_send.clone();
                let recycle_send = recycle_send.clone();
                s.spawn(move || {
                    while let Ok(mut chunk) = receiver.recv() {
                        let output = process_raw_chunk_ref(&mut chunk, meros, work_ref);
                        let recycled = match chunk {
                            RawChunk::Fasta { data, .. } => (data, Vec::new()),
                            RawChunk::FastqSingle { data, .. } => (data, Vec::new()),
                            RawChunk::FastqPair { data1, data2, .. } => (data1, data2),
                        };
                        let _ = recycle_send.try_send(recycled);
                        if done_send.send(output).is_err() {
                            break;
                        }
                    }
                });
            }

            drop(recycle_send);
            drop(done_send);
            let _ = func(&mut parallel_result);
        });

        return Ok(());
    }

    let (sender, receiver) = bounded::<Vec<Base<Vec<u8>>>>(buffer_len);
    let window_size = meros.window_size();

    thread::scope(|s| {
        s.spawn(move || {
            while let Ok(Some(seqs)) = reader.next() {
                if sender.send(seqs).is_err() {
                    break;
                }
            }
        });

        let work_ref = &work;
        for _ in 0..n_threads - 2 {
            let receiver = receiver.clone();
            let done_send = done_send.clone();
            s.spawn(move || {
                while let Ok(seqs) = receiver.recv() {
                    let mut markers: Vec<BaseRef<'_, MinimizerIterator<'_>>> =
                        Vec::with_capacity(seqs.len());
                    for seq in &seqs {
                        let hdr = SeqHeaderRef {
                            id: seq.header.id.as_str(),
                            file_index: seq.header.file_index,
                            reads_index: seq.header.reads_index,
                            format: seq.header.format,
                        };
                        let body = match &seq.body {
                            OptionPair::Single(s1) => OptionPair::Single(MinimizerIterator::new(
                                s1,
                                Cursor::new(meros),
                                MinimizerWindow::new(window_size),
                                meros,
                            )),
                            OptionPair::Pair(s1, s2) => OptionPair::Pair(
                                MinimizerIterator::new(
                                    s1,
                                    Cursor::new(meros),
                                    MinimizerWindow::new(window_size),
                                    meros,
                                ),
                                MinimizerIterator::new(
                                    s2,
                                    Cursor::new(meros),
                                    MinimizerWindow::new(window_size),
                                    meros,
                                ),
                            ),
                        };
                        markers.push(BaseRef::new(hdr, body));
                    }
                    let output = work_ref(&mut markers);
                    if done_send.send(output).is_err() {
                        break;
                    }
                }
            });
        }

        drop(done_send);
        let _ = func(&mut parallel_result);
    });

    Ok(())
}

/// Performs parallel reading and processing of buffered data.
///
/// # Examples
///
/// ```
/// use seqkmer::{buffer_read_parallel, FastaReader};
/// use std::path::Path;
/// use std::fs::File;
///
/// # fn main() -> std::io::Result<()> {
/// let path = Path::new("tests/data/test.fasta");
/// let mut file = File::open(path)?;
///
/// let work = |data: Vec<u8>| {
///     // Process data
///     data.len()
/// };
///
/// let func = |result: &mut seqkmer::ParallelResult<usize>| {
///     let mut total = 0;
///     while let Some(count) = result.next() {
///         total += count.unwrap();
///     }
///     total
/// };
///
/// let _ = buffer_read_parallel(&mut file, 4, 1024, work, func)?;
/// # Ok(())
/// # }
/// ```
pub fn buffer_read_parallel<R, D, W, O, F, Out>(
    reader: &mut R,
    n_threads: usize,
    buffer_size: usize,
    work: W,
    func: F,
) -> Result<()>
where
    D: Send + Sized + Sync + Clone,
    R: std::io::Read + Send,
    O: Send,
    Out: Send + Default,
    W: Send + Sync + Fn(Vec<D>) -> O,
    F: FnOnce(&mut ParallelResult<O>) -> Out + Send,
{
    assert!(n_threads > 2);
    let buffer_len = (n_threads * 2).max(8);
    let (sender, receiver) = bounded::<Vec<D>>(buffer_len);
    let (done_send, done_recv) = bounded::<O>(buffer_len);

    let slot_size = std::mem::size_of::<D>();
    assert!(slot_size > 0);
    let mut parallel_result = ParallelResult { recv: done_recv };

    thread::scope(|s| {
        // 生产者线程：循环填满批次缓冲区，处理短读并保留不完整槽位字节
        s.spawn(move || {
            let total_cap = slot_size * buffer_size;
            let mut batch_buffer = vec![0u8; total_cap];
            let mut filled = 0usize;

            loop {
                let mut eof = false;
                while filled < total_cap {
                    match reader.read(&mut batch_buffer[filled..]) {
                        Ok(0) => {
                            eof = true;
                            break;
                        }
                        Ok(n) => filled += n,
                        Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
                        Err(_) => {
                            eof = true;
                            break;
                        }
                    }
                }

                let slots_in_batch = filled / slot_size;
                if slots_in_batch > 0 {
                    let valid_bytes = slots_in_batch * slot_size;
                    let mut out = Vec::<D>::with_capacity(slots_in_batch);
                    unsafe {
                        std::ptr::copy_nonoverlapping(
                            batch_buffer.as_ptr(),
                            out.as_mut_ptr() as *mut u8,
                            valid_bytes,
                        );
                        out.set_len(slots_in_batch);
                    }
                    if sender.send(out).is_err() {
                        break;
                    }
                    let rem = filled - valid_bytes;
                    if rem > 0 {
                        batch_buffer.copy_within(valid_bytes..filled, 0);
                    }
                    filled = rem;
                }

                if eof {
                    break;
                }
            }
        });

        // 消费者线程
        let work_ref = &work;
        for _ in 0..n_threads - 2 {
            let receiver = receiver.clone();
            let done_send = done_send.clone();
            s.spawn(move || {
                while let Ok(seqs) = receiver.recv() {
                    let output = work_ref(seqs);
                    if done_send.send(output).is_err() {
                        break;
                    }
                }
            });
        }

        drop(done_send);
        let _ = func(&mut parallel_result);
    });

    Ok(())
}

/// Performs parallel processing on a HashMap.
///
/// # Examples
///
/// ```
/// use seqkmer::buffer_map_parallel;
/// use std::collections::HashMap;
///
/// # fn main() -> std::io::Result<()> {
/// let mut map = HashMap::new();
/// map.insert(1, vec![1, 2, 3]);
/// map.insert(2, vec![4, 5, 6]);
///
/// let work = |(key, value): (&u32, &Vec<i32>)| {
///     // Process data
///     value.iter().sum::<i32>()
/// };
///
/// let func = |result: &mut seqkmer::ParallelResult<i32>| {
///     let mut total = 0;
///     while let Some(sum) = result.next() {
///         total += sum.unwrap();
///     }
///     total
/// };
///
/// let total = buffer_map_parallel(&map, 4, work, func)?;
/// println!("Total sum: {:?}", total);
/// # Ok(())
/// # }
/// ```
pub fn buffer_map_parallel<D, W, O, F, Out>(
    map: &HashMap<u32, Vec<D>>,
    n_threads: usize,
    work: W,
    func: F,
) -> Result<()>
where
    D: Send + Sized + Sync,
    O: Send,
    Out: Send + Default,
    W: Send + Sync + Fn((&u32, &Vec<D>)) -> O,
    F: FnOnce(&mut ParallelResult<O>) -> Out + Send,
{
    assert!(n_threads > 2);
    let buffer_len = (n_threads * 2).max(8);
    let (sender, receiver) = bounded::<(&u32, &Vec<D>)>(buffer_len);
    let (done_send, done_recv) = bounded::<O>(buffer_len);

    let mut parallel_result = ParallelResult { recv: done_recv };

    thread::scope(|s| {
        // 生产者线程
        s.spawn(move || {
            for entry in map {
                if sender.send(entry).is_err() {
                    break;
                }
            }
        });

        // 消费者线程
        let work_ref = &work;
        for _ in 0..n_threads - 2 {
            let receiver = receiver.clone();
            let done_send = done_send.clone();
            s.spawn(move || {
                while let Ok(seqs) = receiver.recv() {
                    let output = work_ref(seqs);
                    if done_send.send(output).is_err() {
                        break;
                    }
                }
            });
        }

        drop(done_send);
        let _ = func(&mut parallel_result);
    });

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mmscanner::scan_sequence;
    use std::io::Cursor as IoCursor;

    fn collect_sequential<R: Reader>(
        mut reader: R,
        meros: &Meros,
    ) -> Vec<(usize, String, Vec<usize>, Vec<(usize, u64)>)> {
        let mut out = Vec::new();
        while let Some(batch) = reader.next().unwrap() {
            for base in batch {
                let mut m = scan_sequence(&base, meros);
                let mut sizes = Vec::new();
                let mut hashes = Vec::new();
                match &mut m.body {
                    OptionPair::Single(it) => {
                        sizes.push(it.seq_size());
                        hashes.extend(it);
                    }
                    OptionPair::Pair(it1, it2) => {
                        sizes.push(it1.seq_size());
                        sizes.push(it2.seq_size());
                        hashes.extend(it1);
                        hashes.extend(it2);
                    }
                }
                out.push((m.header.reads_index, m.header.id, sizes, hashes));
            }
        }
        out
    }

    fn collect_parallel<R: Reader>(
        mut reader: R,
        meros: &Meros,
    ) -> Vec<(usize, String, Vec<usize>, Vec<(usize, u64)>)> {
        let mut out = Vec::new();
        read_parallel(
            &mut reader,
            4,
            meros,
            |markers| {
                let mut batch = Vec::with_capacity(markers.len());
                for m in markers.iter_mut() {
                    let mut sizes = Vec::new();
                    let mut hashes = Vec::new();
                    match &mut m.body {
                        OptionPair::Single(it) => {
                            sizes.push(it.seq_size());
                            hashes.extend(it);
                        }
                        OptionPair::Pair(it1, it2) => {
                            sizes.push(it1.seq_size());
                            sizes.push(it2.seq_size());
                            hashes.extend(it1);
                            hashes.extend(it2);
                        }
                    }
                    batch.push((m.header.reads_index, m.header.id.clone(), sizes, hashes));
                }
                batch
            },
            |res| {
                while let Some(item) = res.next() {
                    out.extend(item.unwrap());
                }
            },
        )
        .unwrap();
        out.sort_by_key(|x| x.0);
        out
    }

    #[test]
    fn raw_chunk_fasta_matches_sequential() {
        let meros = Meros::new(11, 5, Some(0), None, None);
        let data = b">seq1 desc\nACGTACGTACGT\nT G C A T G C A\r\n; comment line\n>empty\n>seq3\r\nAAAACCCCGGGGTTTTACGTACGT\n".to_vec();
        let seq = collect_sequential(FastaReader::new(IoCursor::new(data.clone()), 0), &meros);
        let par = collect_parallel(FastaReader::new(IoCursor::new(data), 0), &meros);
        assert_eq!(seq, par);
    }

    #[test]
    fn raw_chunk_fastq_single_and_quality_matches_sequential() {
        let meros = Meros::new(11, 5, Some(0), None, None);
        let data = b"@r1 desc\nACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIII\n@r2\nTTTTGGGGCCCCAAAA\n+\n!!!!IIIIIIIIIIII\n@r3\nACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIII\n".to_vec();
        for q in [0, 20] {
            let seq = collect_sequential(
                FastqReader::new(OptionPair::Single(IoCursor::new(data.clone())), 0, q),
                &meros,
            );
            let par = collect_parallel(
                FastqReader::new(OptionPair::Single(IoCursor::new(data.clone())), 0, q),
                &meros,
            );
            assert_eq!(seq, par, "mismatch at quality_score={}", q);
        }
    }

    #[test]
    fn raw_chunk_fastq_interleaved_matches_sequential() {
        let meros = Meros::new(11, 5, Some(0), None, None);
        let data = b"@p1/1\nACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIII\n@p1/2\nTGCATGCATGCATGCA\n+\nIIII!!!!IIIIIIII\n@p2/1\nAAAACCCCGGGGTTTT\n+\nIIIIIIIIIIIIIIII\n@p2/2\nTTTTGGGGCCCCAAAA\n+\nIIIIIIIIIIIIIIII\n".to_vec();
        for q in [0, 15] {
            let seq = collect_sequential(
                FastqReader::new(OptionPair::Single(IoCursor::new(data.clone())), 0, q),
                &meros,
            );
            let par = collect_parallel(
                FastqReader::new(OptionPair::Single(IoCursor::new(data.clone())), 0, q),
                &meros,
            );
            assert_eq!(seq, par, "mismatch at quality_score={}", q);
        }
    }

    #[test]
    fn raw_chunk_fastq_paired_files_matches_sequential() {
        let meros = Meros::new(11, 5, Some(0), None, None);
        let r1 = b"@p1/1\nACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIII\n@p2/1\nAAAACCCCGGGGTTTT\n+\nIIII!!!!IIIIIIII\n".to_vec();
        let r2 = b"@p1/2\nTGCATGCATGCATGCA\n+\nIIIIIIIIIIIIIIII\n@p2/2\nTTTTGGGGCCCCAAAA\n+\nIIIIIIIIIIIIIIII\n".to_vec();
        for q in [0, 15] {
            let seq = collect_sequential(
                FastqReader::new(
                    OptionPair::Pair(IoCursor::new(r1.clone()), IoCursor::new(r2.clone())),
                    0,
                    q,
                ),
                &meros,
            );
            let par = collect_parallel(
                FastqReader::new(
                    OptionPair::Pair(IoCursor::new(r1.clone()), IoCursor::new(r2.clone())),
                    0,
                    q,
                ),
                &meros,
            );
            assert_eq!(seq, par, "mismatch at quality_score={}", q);
        }
    }
}
