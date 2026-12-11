// kraken 2 使用的是murmur_hash3 算法的 fmix64作为 hash
use crate::feat::Meros;
#[cfg(feature = "dna")]
use crate::feat::DNA_LUT;
#[cfg(not(feature = "dna"))]
use crate::feat::{canonical_representation, char_to_value};
use crate::feat::fmix64 as murmur_hash3;
use crate::Base;
use crate::OptionPair;
use crate::BITS_PER_CHAR;
use std::collections::VecDeque;

/// Converts an l-mer to a candidate l-mer using the given Meros configuration.
#[inline(always)]
#[cfg(test)]
fn to_candidate_lmer(meros: &Meros, lmer: u64) -> u64 {
    let mut canonical_lmer = crate::feat::canonical_representation(lmer, meros.l_mer);
    if meros.spaced_seed_mask > 0 {
        canonical_lmer &= meros.spaced_seed_mask;
    }
    canonical_lmer ^ meros.toggle_mask
}

/// Converts an already-canonical l-mer to a candidate l-mer.
#[cfg(not(feature = "dna"))]
#[inline(always)]
fn canonical_to_candidate(meros: &Meros, mut canonical_lmer: u64) -> u64 {
    if meros.spaced_seed_mask > 0 {
        canonical_lmer &= meros.spaced_seed_mask;
    }
    canonical_lmer ^ meros.toggle_mask
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_to_candidate_lmer() {
        let meros = Meros::new(11, 3, Some(0), None, None);
        let lmer = 0b11001100110011001100u64;
        let candidate = to_candidate_lmer(&meros, lmer);
        assert_eq!(candidate, 0b11110u64);
    }

    #[cfg(feature = "dna")]
    #[test]
    fn test_rolling_rc_matches_full_revcom() {
        let meros = Meros::default();
        let seq = b"ACGTACGTNNTGCAACGTACGTACGTTTTAAACCCGGGACGTACGTACGTACGT";
        let mut cursor = Cursor::new(&meros);
        let mut full_val = 0u64;
        let mut full_pos = 0usize;

        for &ch in seq {
            let v = DNA_LUT[ch as usize];
            if v < 4 {
                full_val = ((full_val << BITS_PER_CHAR) | (v as u64)) & meros.mask;
                full_pos += 1;
                let rolling = cursor.next_canonical_lmer(v as u64);
                if full_pos >= meros.l_mer {
                    let expected = crate::feat::canonical_representation(full_val, meros.l_mer);
                    assert_eq!(rolling, Some(expected));
                } else {
                    assert_eq!(rolling, None);
                }
            } else {
                full_val = 0;
                full_pos = 0;
                cursor.clear();
            }
        }
    }
}

/// Represents data for a minimizer.
///
/// # Examples
///
/// ```
/// use seqkmer::MinimizerData;
///
/// let data = MinimizerData::new(0b1100110011u64, 5);
/// println!("Position: {}, Candidate l-mer: {:b}", data.pos, data.candidate_lmer);
/// ```
#[derive(Debug, Clone, Copy)]
pub struct MinimizerData {
    pub pos: usize,
    pub candidate_lmer: u64,
}

impl MinimizerData {
    /// Creates a new MinimizerData instance.
    #[inline(always)]
    pub fn new(candidate_lmer: u64, pos: usize) -> Self {
        Self {
            candidate_lmer,
            pos,
        }
    }
}

enum WindowQueue {
    /// Specialized 1-compare fast path + binary-tree min for Kraken2 default
    /// `capacity == 4` (window of 5). Stores only the previous 4 elements (`v[0..4]`).
    Fixed4 {
        v: [u64; 4],
        prev_min_v: u64,
        expire_at: usize,
    },
    Heap(VecDeque<MinimizerData>),
}

/// Represents a window for finding minimizers.
///
/// # Examples
///
/// ```
/// use seqkmer::MinimizerWindow;
///
/// let mut window = MinimizerWindow::new(5);
/// let minimizer = window.next(0b1100110011u64);
/// println!("Minimizer: {:?}", minimizer);
/// ```
pub struct MinimizerWindow {
    queue: WindowQueue,
    /// 窗口队列的大小
    capacity: usize,
    /// 队列计数
    count: usize,
}

impl MinimizerWindow {
    /// Creates a new MinimizerWindow with the given capacity.
    #[inline]
    pub fn new(capacity: usize) -> Self {
        let queue = if capacity == 4 {
            WindowQueue::Fixed4 {
                v: [u64::MAX; 4],
                prev_min_v: u64::MAX,
                expire_at: 4,
            }
        } else {
            WindowQueue::Heap(VecDeque::with_capacity(capacity + 1))
        };
        Self {
            queue,
            capacity,
            count: 0,
        }
    }

    #[inline(always)]
    fn min5_leftmost(v0: u64, v1: u64, v2: u64, v3: u64, v4: u64) -> (u64, usize) {
        // Binary reduction tree (depth 3 instead of 4), strictly preserving leftmost tie-break
        let (m01, i01) = if v1 < v0 { (v1, 1usize) } else { (v0, 0usize) };
        let (m23, i23) = if v3 < v2 { (v3, 3usize) } else { (v2, 2usize) };
        let (m03, i03) = if m23 < m01 { (m23, i23) } else { (m01, i01) };
        if v4 < m03 {
            (v4, 4usize)
        } else {
            (m03, i03)
        }
    }

    #[inline(always)]
    fn next_fixed4(
        v: &mut [u64; 4],
        prev_min_v: &mut u64,
        expire_at: &mut usize,
        count: &mut usize,
        candidate_lmer: u64,
    ) -> Option<u64> {
        let v0 = v[0];
        let v1 = v[1];
        let v2 = v[2];
        let v3 = v[3];
        let v4 = candidate_lmer;
        v[0] = v1;
        v[1] = v2;
        v[2] = v3;
        v[3] = v4;

        let c = *count;
        *count = c + 1;
        if c < 4 {
            return None;
        }

        if c < *expire_at {
            // Fast path (~80% of bases): previous leftmost minimum is still in window
            if candidate_lmer < *prev_min_v {
                *prev_min_v = candidate_lmer;
                *expire_at = c + 5;
                return Some(candidate_lmer);
            }
            return None;
        }

        // Slow path (~20% of bases, or c == 4): previous minimum just expired
        let (min_v, min_idx) = Self::min5_leftmost(v0, v1, v2, v3, v4);
        *prev_min_v = min_v;
        *expire_at = c + 1 + min_idx;
        Some(min_v)
    }

    /// Processes the next candidate l-mer and returns the minimizer if it has changed.
    #[inline(always)]
    pub fn next(&mut self, candidate_lmer: u64) -> Option<u64> {
        // 无需比较，直接返回
        if self.capacity == 1 {
            return Some(candidate_lmer);
        }

        let count = self.count;
        let capacity = self.capacity;
        let data = MinimizerData::new(candidate_lmer, count);

        match &mut self.queue {
            WindowQueue::Fixed4 {
                v,
                prev_min_v,
                expire_at,
            } => Self::next_fixed4(v, prev_min_v, expire_at, &mut self.count, candidate_lmer),
            WindowQueue::Heap(queue) => {
                while let Some(m_data) = queue.back() {
                    if m_data.candidate_lmer > candidate_lmer {
                        queue.pop_back();
                    } else {
                        break;
                    }
                }

                let mut changed = (queue.is_empty() && count >= capacity) || count == capacity;
                queue.push_back(data);

                if count >= capacity {
                    let min_pos = count - capacity;
                    if let Some(front) = queue.front() {
                        if front.pos < min_pos {
                            queue.pop_front();
                            changed = true;
                        }
                    }
                }

                self.count = count + 1;
                if changed {
                    queue.front().map(|front| front.candidate_lmer)
                } else {
                    None
                }
            }
        }
    }

    /// Clears the window.
    #[inline(always)]
    fn clear(&mut self) {
        self.count = 0;
        match &mut self.queue {
            WindowQueue::Fixed4 {
                v,
                prev_min_v,
                expire_at,
            } => {
                *v = [u64::MAX; 4];
                *prev_min_v = u64::MAX;
                *expire_at = 4;
            }
            WindowQueue::Heap(queue) => {
                queue.clear();
            }
        }
    }
}

/// Represents a cursor for processing l-mers.
///
/// # Examples
///
/// ```
/// use seqkmer::{Cursor, Meros};
///
/// let meros = Meros::new(11, 3, Some(0), None, None);
/// let cursor = Cursor::new(&meros);
/// ```
#[derive(Clone, Copy)]
pub struct Cursor {
    pos: usize,
    capacity: usize,
    value: u64,
    #[cfg(feature = "dna")]
    revcom: u64,
    #[cfg(feature = "dna")]
    rc_shift: usize,
    mask: u64,
}

impl Cursor {
    /// Creates a new Cursor with the given capacity and mask.
    #[inline(always)]
    pub fn new(meros: &Meros) -> Self {
        Self {
            pos: 0,
            value: 0,
            #[cfg(feature = "dna")]
            revcom: 0,
            #[cfg(feature = "dna")]
            rc_shift: meros.l_mer.saturating_sub(1) * BITS_PER_CHAR,
            capacity: meros.l_mer,
            mask: meros.mask,
        }
    }

    /// Processes the next item and returns the canonical l-mer if the capacity is reached.
    #[cfg(feature = "dna")]
    #[inline(always)]
    fn next_canonical_lmer(&mut self, item: u64) -> Option<u64> {
        self.value = ((self.value << BITS_PER_CHAR) | item) & self.mask;
        self.revcom = (self.revcom >> BITS_PER_CHAR) | ((item ^ 3) << self.rc_shift);
        self.pos += 1;
        if self.pos >= self.capacity {
            return Some(if self.value < self.revcom {
                self.value
            } else {
                self.revcom
            });
        }
        None
    }

    /// Processes the next item and returns the l-mer if the capacity is reached.
    #[cfg(not(feature = "dna"))]
    #[inline(always)]
    fn next_lmer(&mut self, item: u64) -> Option<u64> {
        self.value = ((self.value << BITS_PER_CHAR) | item) & self.mask;
        self.pos += 1;
        if self.pos >= self.capacity {
            return Some(self.value);
        }
        None
    }

    /// Clears the cursor.
    #[inline(always)]
    fn clear(&mut self) {
        self.pos = 0;
        self.value = 0;
        #[cfg(feature = "dna")]
        {
            self.revcom = 0;
        }
    }
}

/// Iterator for finding minimizers in a sequence.
///
/// # Examples
///
/// ```
/// use seqkmer::{MinimizerIterator, Meros, Cursor, MinimizerWindow};
///
/// let meros = Meros::new(11, 3, Some(0), None, None);
/// let cursor = Cursor::new(&meros);
/// let window = MinimizerWindow::new(meros.window_size());
/// let mut iter = MinimizerIterator::new(b"ATCGATCGATCG", cursor, window, &meros);
///
/// for (pos, minimizer) in iter {
///     println!("Position: {}, Minimizer: {:b}", pos, minimizer);
/// }
/// ```
pub struct MinimizerIterator<'a> {
    cursor: Cursor,
    window: MinimizerWindow,
    seq: &'a [u8],
    meros: &'a Meros,
    pos: usize,
    pub size: usize,
}

impl<'a> MinimizerIterator<'a> {
    /// Creates a new MinimizerIterator.
    #[inline]
    pub fn new(seq: &'a [u8], cursor: Cursor, window: MinimizerWindow, meros: &'a Meros) -> Self {
        MinimizerIterator {
            cursor,
            window,
            seq,
            meros,
            pos: 0,
            size: 0,
        }
    }

    /// Clears the internal state of the iterator.
    #[cfg(not(feature = "dna"))]
    #[inline(always)]
    fn clear_state(&mut self) {
        self.cursor.clear();
        self.window.clear();
    }

    /// Returns the size of the sequence being processed.
    #[inline]
    pub fn seq_size(&self) -> usize {
        self.seq.len()
    }
}

impl<'a> Iterator for MinimizerIterator<'a> {
    type Item = (usize, u64);

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        let seq = self.seq;
        let meros = self.meros;
        let mut pos = self.pos;

        #[cfg(feature = "dna")]
        {
            let seed_mask = if meros.spaced_seed_mask > 0 {
                meros.spaced_seed_mask
            } else {
                u64::MAX
            };
            let toggle_mask = meros.toggle_mask;
            let mut cursor = self.cursor;

            if let WindowQueue::Fixed4 {
                v,
                prev_min_v,
                expire_at,
            } = &mut self.window.queue
            {
                let mut v1 = v[0];
                let mut v2 = v[1];
                let mut v3 = v[2];
                let mut v4 = v[3];
                let mut p_val = *prev_min_v;
                let mut exp = *expire_at;
                let mut count = self.window.count;

                while let Some(&ch) = seq.get(pos) {
                    pos += 1;
                    let code = DNA_LUT[ch as usize];
                    if code < 4 {
                        if let Some(canonical_lmer) = cursor.next_canonical_lmer(code as u64) {
                            let candidate_lmer = (canonical_lmer & seed_mask) ^ toggle_mask;
                            let v0 = v1;
                            v1 = v2;
                            v2 = v3;
                            v3 = v4;
                            v4 = candidate_lmer;
                            let c = count;
                            count = c + 1;
                            if c >= 4 {
                                if c < exp {
                                    if candidate_lmer < p_val {
                                        *v = [v1, v2, v3, v4];
                                        *prev_min_v = candidate_lmer;
                                        *expire_at = c + 5;
                                        self.window.count = count;
                                        self.cursor = cursor;
                                        self.pos = pos;
                                        self.size += 1;
                                        return Some((
                                            self.size,
                                            murmur_hash3(candidate_lmer ^ toggle_mask),
                                        ));
                                    }
                                } else {
                                    let (min_v, min_idx) =
                                        MinimizerWindow::min5_leftmost(v0, v1, v2, v3, v4);
                                    *v = [v1, v2, v3, v4];
                                    *prev_min_v = min_v;
                                    *expire_at = c + 1 + min_idx;
                                    self.window.count = count;
                                    self.cursor = cursor;
                                    self.pos = pos;
                                    self.size += 1;
                                    return Some((self.size, murmur_hash3(min_v ^ toggle_mask)));
                                }
                            }
                        }
                    } else if code != 0xFE {
                        cursor.clear();
                        v1 = u64::MAX;
                        v2 = u64::MAX;
                        v3 = u64::MAX;
                        v4 = u64::MAX;
                        p_val = u64::MAX;
                        exp = 4;
                        count = 0;
                    }
                }
                *v = [v1, v2, v3, v4];
                *prev_min_v = p_val;
                *expire_at = exp;
                self.window.count = count;
                self.cursor = cursor;
                self.pos = pos;
                return None;
            }

            while let Some(&ch) = seq.get(pos) {
                pos += 1;
                let code = DNA_LUT[ch as usize];
                if code < 4 {
                    if let Some(canonical_lmer) = cursor.next_canonical_lmer(code as u64) {
                        let candidate_lmer = (canonical_lmer & seed_mask) ^ toggle_mask;
                        if let Some(minimizer) = self.window.next(candidate_lmer) {
                            self.cursor = cursor;
                            self.pos = pos;
                            self.size += 1;
                            return Some((self.size, murmur_hash3(minimizer ^ toggle_mask)));
                        }
                    }
                } else if code != 0xFE {
                    cursor.clear();
                    self.window.clear();
                }
            }
            self.cursor = cursor;
        }

        #[cfg(not(feature = "dna"))]
        {
            while let Some(&ch) = seq.get(pos) {
                pos += 1;
                if ch == b'\n' || ch == b'\r' {
                    continue;
                }
                match char_to_value(ch) {
                    Some(code) => {
                        if let Some(lmer) = self.cursor.next_lmer(code) {
                            let canonical_lmer = canonical_representation(lmer, meros.l_mer);
                            let candidate_lmer = canonical_to_candidate(meros, canonical_lmer);
                            if let Some(minimizer) = self.window.next(candidate_lmer) {
                                self.pos = pos;
                                self.size += 1;
                                return Some((
                                    self.size,
                                    murmur_hash3(minimizer ^ meros.toggle_mask),
                                ));
                            }
                        }
                    }
                    None => {
                        self.clear_state();
                    }
                }
            }
        }

        self.pos = pos;
        None
    }

    #[inline]
    fn fold<B, F>(mut self, mut init: B, mut f: F) -> B
    where
        F: FnMut(B, Self::Item) -> B,
    {
        #[cfg(feature = "dna")]
        if let WindowQueue::Fixed4 {
            v,
            prev_min_v,
            expire_at,
        } = &mut self.window.queue
        {
            let seq = self.seq;
            let meros = self.meros;
            let seed_mask = if meros.spaced_seed_mask > 0 {
                meros.spaced_seed_mask
            } else {
                u64::MAX
            };
            let toggle_mask = meros.toggle_mask;
            let mut cursor = self.cursor;
            let mut v1 = v[0];
            let mut v2 = v[1];
            let mut v3 = v[2];
            let mut v4 = v[3];
            let mut p_val = *prev_min_v;
            let mut exp = *expire_at;
            let mut count = self.window.count;
            let mut size = self.size;
            let mut pos = self.pos;

            while let Some(&ch) = seq.get(pos) {
                pos += 1;
                let code = DNA_LUT[ch as usize];
                if code < 4 {
                    if let Some(canonical_lmer) = cursor.next_canonical_lmer(code as u64) {
                        let candidate_lmer = (canonical_lmer & seed_mask) ^ toggle_mask;
                        let v0 = v1;
                        v1 = v2;
                        v2 = v3;
                        v3 = v4;
                        v4 = candidate_lmer;
                        let c = count;
                        count = c + 1;
                        if c >= 4 {
                            if c < exp {
                                if candidate_lmer < p_val {
                                    p_val = candidate_lmer;
                                    exp = c + 5;
                                    size += 1;
                                    init = f(init, (size, murmur_hash3(candidate_lmer ^ toggle_mask)));
                                }
                            } else {
                                let (min_v, min_idx) =
                                    MinimizerWindow::min5_leftmost(v0, v1, v2, v3, v4);
                                p_val = min_v;
                                exp = c + 1 + min_idx;
                                size += 1;
                                init = f(init, (size, murmur_hash3(min_v ^ toggle_mask)));
                            }
                        }
                    }
                } else if code != 0xFE {
                    cursor.clear();
                    v1 = u64::MAX;
                    v2 = u64::MAX;
                    v3 = u64::MAX;
                    v4 = u64::MAX;
                    p_val = u64::MAX;
                    exp = 4;
                    count = 0;
                }
            }
            return init;
        }

        while let Some(item) = self.next() {
            init = f(init, item);
        }
        init
    }
}

impl<'a> Base<MinimizerIterator<'a>> {
    /// Returns the size of the sequence as a string.
    pub fn seq_size_str(&self) -> OptionPair<String> {
        self.body.apply(|m_iter| m_iter.seq_size().to_string())
    }

    /// Formats the size of the sequence as a string.
    pub fn fmt_seq_size(&self) -> String {
        self.body
            .reduce_str("|", |m_iter| m_iter.seq_size().to_string())
    }

    /// Formats the size of the minimizer iterator as a string.
    pub fn fmt_size(&self) -> String {
        self.body.reduce_str("|", |m_iter| m_iter.size.to_string())
    }

    /// Folds the minimizer iterator into a vector of a specified type.
    pub fn fold<F, T>(&mut self, mut f: F) -> Vec<T>
    where
        F: FnMut(&mut Vec<T>, &mut MinimizerIterator<'a>, usize) -> usize,
        T: Clone,
    {
        let mut init = Vec::new();
        match &mut self.body {
            OptionPair::Single(m_iter) => {
                f(&mut init, m_iter, 0);
            }
            OptionPair::Pair(m_iter1, m_iter2) => {
                let offset = f(&mut init, m_iter1, 0);
                f(&mut init, m_iter2, offset);
            }
        }
        init
    }

    /// Returns the range of the minimizer iterator.
    #[inline]
    pub fn range(&self) -> OptionPair<(usize, usize)> {
        match &self.body {
            OptionPair::Single(m_iter) => OptionPair::Single((0, m_iter.size)),
            OptionPair::Pair(m_iter1, m_iter2) => {
                let size1 = m_iter1.size;
                OptionPair::Pair((0, size1), (size1, m_iter2.size + size1))
            }
        }
    }
}

impl<'a> crate::seq::BaseRef<'a, MinimizerIterator<'a>> {
    /// Returns the range of the minimizer iterator.
    #[inline]
    pub fn range(&self) -> OptionPair<(usize, usize)> {
        match &self.body {
            OptionPair::Single(m_iter) => OptionPair::Single((0, m_iter.size)),
            OptionPair::Pair(m_iter1, m_iter2) => {
                let size1 = m_iter1.size;
                OptionPair::Pair((0, size1), (size1, m_iter2.size + size1))
            }
        }
    }
}

/// Scans a sequence and returns a MinimizerIterator.
///
/// # Examples
///
/// ```
/// use seqkmer::{scan_sequence, Base, Meros, OptionPair, SeqHeader, SeqFormat};
///
/// let header = SeqHeader {
///     id: "test".to_string(),
///     file_index: 0,
///     reads_index: 0,
///     format: SeqFormat::Fasta,
/// };
/// let seq = Base::new(header, OptionPair::Single(b"ATCGATCGATCG".to_vec()));
/// let meros = Meros::new(11, 3, Some(0), None, None);
/// let mut minimizer_iter = scan_sequence(&seq, &meros);
///
/// if let OptionPair::Single(ref mut iter) = minimizer_iter.body {
///     for minimizer in iter {
///         println!("Minimizer: {:?}", minimizer);
///     }
/// }
/// ```
#[inline]
pub fn scan_sequence<'a>(
    sequence: &'a Base<Vec<u8>>,
    meros: &'a Meros,
) -> Base<MinimizerIterator<'a>> {
    let window_size = meros.window_size();
    let func = |seq: &'a Vec<u8>| {
        let cursor = Cursor::new(meros);
        let window = MinimizerWindow::new(window_size);
        MinimizerIterator::new(seq, cursor, window, meros)
    };

    match &sequence.body {
        OptionPair::Pair(seq1, seq2) => Base::new(
            sequence.header.clone(),
            OptionPair::Pair(func(seq1), func(seq2)),
        ),
        OptionPair::Single(seq1) => {
            Base::new(sequence.header.clone(), OptionPair::Single(func(seq1)))
        }
    }
}

/// Internal zero-clone variant used by `read_parallel`, where the caller owns `sequence`
/// and drops it right after consuming the returned iterators.
#[inline]
pub(crate) fn scan_sequence_take_header<'a>(
    sequence: &'a mut Base<Vec<u8>>,
    meros: &'a Meros,
) -> Base<MinimizerIterator<'a>> {
    let window_size = meros.window_size();
    let header = crate::SeqHeader {
        id: std::mem::take(&mut sequence.header.id),
        file_index: sequence.header.file_index,
        reads_index: sequence.header.reads_index,
        format: sequence.header.format,
    };
    let func = |seq: &'a Vec<u8>| {
        let cursor = Cursor::new(meros);
        let window = MinimizerWindow::new(window_size);
        MinimizerIterator::new(seq, cursor, window, meros)
    };

    match &sequence.body {
        OptionPair::Pair(seq1, seq2) => {
            Base::new(header, OptionPair::Pair(func(seq1), func(seq2)))
        }
        OptionPair::Single(seq1) => Base::new(header, OptionPair::Single(func(seq1))),
    }
}
