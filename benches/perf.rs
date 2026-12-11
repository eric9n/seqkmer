use flate2::write::GzEncoder;
use flate2::Compression;
use seqkmer::{
    buffer_read_parallel, read_parallel, read_parallel_ref, scan_sequence, Base, BaseRef,
    BufferFastaReader, FastaReader, FastqReader, Meros, MinimizerIterator, OptionPair,
    ParallelResult, Reader, SeqFormat, SeqHeader,
};
use std::hint::black_box;
use std::io::{Cursor, Write};
use std::time::Instant;

fn make_dna(len: usize, seed: u64) -> Vec<u8> {
    const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
    let mut state = seed;
    let mut out = Vec::with_capacity(len);
    for i in 0..len {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        if i % 250 == 123 {
            out.push(b'N');
        } else {
            out.push(BASES[((state >> 32) & 3) as usize]);
        }
    }
    out
}

fn make_fasta_bytes(n_records: usize, seq_len: usize, line_width: usize) -> Vec<u8> {
    let mut buf = Vec::with_capacity(n_records * (seq_len + seq_len / line_width + 32));
    for i in 0..n_records {
        let _ = writeln!(buf, ">seq_{} description metadata here", i);
        let dna = make_dna(seq_len, 1000 + i as u64);
        for chunk in dna.chunks(line_width) {
            buf.extend_from_slice(chunk);
            buf.push(b'\n');
        }
    }
    buf
}

fn make_fastq_bytes(n_reads: usize, read_len: usize) -> Vec<u8> {
    let mut buf = Vec::with_capacity(n_reads * (read_len * 2 + 40));
    let quals = vec![b'I'; read_len];
    for i in 0..n_reads {
        let _ = writeln!(buf, "@read_{}/1 1:N:0:ATCG", i);
        let dna = make_dna(read_len, 50000 + i as u64);
        buf.extend_from_slice(&dna);
        buf.extend_from_slice(b"\n+\n");
        buf.extend_from_slice(&quals);
        buf.push(b'\n');
    }
    buf
}

fn gzip_bytes(data: &[u8]) -> Vec<u8> {
    let mut enc = GzEncoder::new(Vec::new(), Compression::fast());
    enc.write_all(data).unwrap();
    enc.finish().unwrap()
}

fn bench_minimizer_long_seq() {
    let meros = Meros::default(); // k=35, l=31
    let dna = make_dna(50_000_000, 42); // 50 MB DNA
    let base = Base::new(
        SeqHeader {
            id: "chr1".to_string(),
            file_index: 0,
            reads_index: 1,
            format: SeqFormat::Fasta,
        },
        OptionPair::Single(dna),
    );

    let t0 = Instant::now();
    let mut iter_base = scan_sequence(&base, &meros);
    let mut count = 0u64;
    let mut xor_sum = 0u64;
    if let OptionPair::Single(ref mut it) = iter_base.body {
        for (pos, h) in it {
            count += 1;
            xor_sum ^= h.wrapping_add(pos as u64);
        }
    }
    let dt = t0.elapsed().as_secs_f64();
    let mb_s = 50.0 / dt;
    println!(
        "[minimizer_50MB_long]      {:6.1} MB/s  ({:.3}s)  count={} checksum={:#x}",
        mb_s,
        dt,
        count,
        black_box(xor_sum)
    );
}

fn bench_minimizer_short_reads() {
    let meros = Meros::default();
    let n_reads = 200_000;
    let read_len = 150; // 30 MB total
    let reads: Vec<Base<Vec<u8>>> = (0..n_reads)
        .map(|i| {
            Base::new(
                SeqHeader {
                    id: format!("read_{}", i),
                    file_index: 0,
                    reads_index: i + 1,
                    format: SeqFormat::Fastq,
                },
                OptionPair::Single(make_dna(read_len, 100 + i as u64)),
            )
        })
        .collect();

    let t0 = Instant::now();
    let mut count = 0u64;
    let mut xor_sum = 0u64;
    for r in &reads {
        let mut iter_base = scan_sequence(r, &meros);
        if let OptionPair::Single(ref mut it) = iter_base.body {
            for (pos, h) in it {
                count += 1;
                xor_sum ^= h.wrapping_add(pos as u64);
            }
        }
    }
    let dt = t0.elapsed().as_secs_f64();
    let mb_s = (n_reads * read_len) as f64 / 1e6 / dt;
    println!(
        "[minimizer_200k_150bp]     {:6.1} MB/s  ({:.3}s)  count={} checksum={:#x}",
        mb_s,
        dt,
        count,
        black_box(xor_sum)
    );
}

fn bench_fasta_parse(data: &[u8]) {
    let t0 = Instant::now();
    let mut reader = FastaReader::new(Cursor::new(data), 0);
    let mut total_bases = 0usize;
    let mut n_seqs = 0usize;
    while let Some(batch) = reader.next().unwrap() {
        for s in batch {
            n_seqs += 1;
            total_bases += s.body.single().unwrap().len();
        }
    }
    let dt = t0.elapsed().as_secs_f64();
    let mb_s = data.len() as f64 / 1e6 / dt;
    println!(
        "[fasta_reader_parse]       {:6.1} MB/s  ({:.3}s)  seqs={} bases={}",
        mb_s,
        dt,
        n_seqs,
        black_box(total_bases)
    );
}

fn bench_buffer_fasta_parse(data: &[u8]) {
    let t0 = Instant::now();
    let mut reader = BufferFastaReader::new(Cursor::new(data), 0);
    let mut total_bases = 0usize;
    let mut n_seqs = 0usize;
    while let Some(batch) = reader.next().unwrap() {
        for s in batch {
            n_seqs += 1;
            total_bases += s.body.single().unwrap().len();
        }
    }
    let dt = t0.elapsed().as_secs_f64();
    let mb_s = data.len() as f64 / 1e6 / dt;
    println!(
        "[buffer_fasta_parse]       {:6.1} MB/s  ({:.3}s)  seqs={} bases={}",
        mb_s,
        dt,
        n_seqs,
        black_box(total_bases)
    );
}

fn bench_fastq_parse(data: &[u8], qscore: i32, label: &str) {
    let t0 = Instant::now();
    let mut reader = FastqReader::new(OptionPair::Single(Cursor::new(data)), 0, qscore);
    let mut total_bases = 0usize;
    let mut n_seqs = 0usize;
    while let Some(batch) = reader.next().unwrap() {
        for s in batch {
            n_seqs += 1;
            total_bases += s.body.single().unwrap().len();
        }
    }
    let dt = t0.elapsed().as_secs_f64();
    let mb_s = data.len() as f64 / 1e6 / dt;
    println!(
        "[{:<24}] {:6.1} MB/s  ({:.3}s)  seqs={} bases={}",
        label,
        mb_s,
        dt,
        n_seqs,
        black_box(total_bases)
    );
}

fn bench_fastq_gz_parallel(gz_data: &[u8], raw_len: usize, threads: usize) {
    let meros = Meros::default();
    let t0 = Instant::now();
    let decoder = flate2::read::MultiGzDecoder::new(Cursor::new(gz_data));
    let mut reader = FastqReader::new(OptionPair::Single(decoder), 0, 0);

    let mut total_count = 0u64;
    let mut total_xor = 0u64;
    read_parallel(
        &mut reader,
        threads,
        &meros,
        |seqs: &mut Vec<Base<MinimizerIterator>>| {
            let mut c = 0u64;
            let mut x = 0u64;
            for seq in seqs.iter_mut() {
                if let OptionPair::Single(ref mut it) = seq.body {
                    for (pos, h) in it {
                        c += 1;
                        x ^= h.wrapping_add(pos as u64);
                    }
                }
            }
            (c, x)
        },
        |res: &mut ParallelResult<(u64, u64)>| {
            while let Some(item) = res.next() {
                let (c, x) = item.unwrap();
                total_count += c;
                total_xor ^= x;
            }
        },
    )
    .unwrap();
    let dt = t0.elapsed().as_secs_f64();
    let mb_s = raw_len as f64 / 1e6 / dt;
    println!(
        "[fastq_gz_parallel_{}t]     {:6.1} MB/s  ({:.3}s)  count={} checksum={:#x}",
        threads,
        mb_s,
        dt,
        total_count,
        black_box(total_xor)
    );
}

fn bench_fastq_raw_parallel(data: &[u8], threads: usize) {
    let meros = Meros::default();
    let t0 = Instant::now();
    let mut reader = FastqReader::new(OptionPair::Single(Cursor::new(data)), 0, 0);

    let mut total_count = 0u64;
    let mut total_xor = 0u64;
    read_parallel(
        &mut reader,
        threads,
        &meros,
        |seqs: &mut Vec<Base<MinimizerIterator>>| {
            let mut c = 0u64;
            let mut x = 0u64;
            for seq in seqs.iter_mut() {
                if let OptionPair::Single(ref mut it) = seq.body {
                    for (pos, h) in it {
                        c += 1;
                        x ^= h.wrapping_add(pos as u64);
                    }
                }
            }
            (c, x)
        },
        |res: &mut ParallelResult<(u64, u64)>| {
            while let Some(item) = res.next() {
                let (c, x) = item.unwrap();
                total_count += c;
                total_xor ^= x;
            }
        },
    )
    .unwrap();
    let dt = t0.elapsed().as_secs_f64();
    let mb_s = data.len() as f64 / 1e6 / dt;
    println!(
        "[fastq_raw_parallel_{}t]    {:6.1} MB/s  ({:.3}s)  count={} checksum={:#x}",
        threads,
        mb_s,
        dt,
        total_count,
        black_box(total_xor)
    );
}

fn bench_buffer_read_parallel() {
    let n_items = 2_000_000usize;
    let bytes: Vec<u8> = (0..n_items * 8).map(|i| (i & 0xFF) as u8).collect();
    let mut cursor = Cursor::new(bytes.as_slice());

    let t0 = Instant::now();
    let mut sum = 0u64;
    buffer_read_parallel::<_, u64, _, _, _, _>(
        &mut cursor,
        6,
        65536,
        |chunk: Vec<u64>| chunk.iter().fold(0u64, |a, &b| a.wrapping_add(b)),
        |res: &mut ParallelResult<u64>| {
            while let Some(item) = res.next() {
                sum = sum.wrapping_add(item.unwrap());
            }
        },
    )
    .unwrap();
    let dt = t0.elapsed().as_secs_f64();
    let mb_s = bytes.len() as f64 / 1e6 / dt;
    println!(
        "[buffer_read_parallel_6t]  {:6.1} MB/s  ({:.3}s)  sum={:#x}",
        mb_s,
        dt,
        black_box(sum)
    );
}

fn main() {
    println!("=== seqkmer performance benchmark ===");
    bench_minimizer_long_seq();
    bench_minimizer_short_reads();

    let fasta_data = make_fasta_bytes(200, 200_000, 80); // ~40 MB FASTA
    bench_fasta_parse(&fasta_data);
    bench_buffer_fasta_parse(&fasta_data);
    bench_fasta_parallel(&fasta_data, 6);

    let fastq_data = make_fastq_bytes(200_000, 150); // ~66 MB FASTQ
    bench_fastq_parse(&fastq_data, 0, "fastq_parse_q0");
    bench_fastq_parse(&fastq_data, 20, "fastq_parse_q20");
    bench_fastq_raw_parallel(&fastq_data, 6);
    bench_fastq_raw_parallel(&fastq_data, 10);
    bench_fastq_raw_parallel_ref(&fastq_data, 10);

    let fastq_gz = gzip_bytes(&fastq_data);
    bench_fastq_gz_parallel(&fastq_gz, fastq_data.len(), 6);

    bench_buffer_read_parallel();
}

fn bench_fasta_parallel(data: &[u8], threads: usize) {
    let meros = Meros::default();
    let t0 = Instant::now();
    let mut reader = BufferFastaReader::new(Cursor::new(data), 0);

    let mut total_count = 0u64;
    let mut total_xor = 0u64;
    read_parallel(
        &mut reader,
        threads,
        &meros,
        |seqs: &mut Vec<Base<MinimizerIterator>>| {
            let mut c = 0u64;
            let mut x = 0u64;
            for seq in seqs.iter_mut() {
                if let OptionPair::Single(ref mut it) = seq.body {
                    for (pos, h) in it {
                        c += 1;
                        x ^= h.wrapping_add(pos as u64);
                    }
                }
            }
            (c, x)
        },
        |res: &mut ParallelResult<(u64, u64)>| {
            while let Some(item) = res.next() {
                let (c, x) = item.unwrap();
                total_count += c;
                total_xor ^= x;
            }
        },
    )
    .unwrap();
    let dt = t0.elapsed().as_secs_f64();
    let mb_s = data.len() as f64 / 1e6 / dt;
    println!(
        "[fasta_parallel_{}t]        {:6.1} MB/s  ({:.3}s)  count={} checksum={:#x}",
        threads,
        mb_s,
        dt,
        total_count,
        black_box(total_xor)
    );
}

fn bench_fastq_raw_parallel_ref(data: &[u8], threads: usize) {
    let meros = Meros::default();
    let t0 = Instant::now();
    let mut reader = FastqReader::new(OptionPair::Single(Cursor::new(data)), 0, 0);

    let mut total_count = 0u64;
    let mut total_xor = 0u64;
    read_parallel_ref(
        &mut reader,
        threads,
        &meros,
        |seqs: &mut Vec<BaseRef<'_, MinimizerIterator<'_>>>| {
            let mut c = 0u64;
            let mut x = 0u64;
            for seq in seqs.iter_mut() {
                if let OptionPair::Single(ref mut it) = seq.body {
                    for (pos, h) in it {
                        c += 1;
                        x ^= h.wrapping_add(pos as u64);
                    }
                }
            }
            (c, x)
        },
        |res: &mut ParallelResult<(u64, u64)>| {
            while let Some(item) = res.next() {
                let (c, x) = item.unwrap();
                total_count += c;
                total_xor ^= x;
            }
        },
    )
    .unwrap();
    let dt = t0.elapsed().as_secs_f64();
    let mb_s = data.len() as f64 / 1e6 / dt;
    println!(
        "[fastq_raw_par_ref_{}t]    {:6.1} MB/s  ({:.3}s)  count={} checksum={:#x}",
        threads,
        mb_s,
        dt,
        total_count,
        black_box(total_xor)
    );
}
