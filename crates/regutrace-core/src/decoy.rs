//! T1: dinucleotide-preserving shuffle for decoy promoters.
//!
//! `dinucleotide_shuffle` returns a sequence with the same length and exactly
//! the same dinucleotide counts as the input. Characters outside A/C/G/T are
//! treated as barriers: they keep their positions and each maximal A/C/G/T run
//! between barriers is shuffled independently. The walk uses a randomized
//! Hierholzer construction on the dinucleotide multigraph, so the result is a
//! valid Eulerian trail through exactly the same edge multiset.

/// Small deterministic SplitMix64 generator. Kept local so the crate does not
/// need an extra dependency; a given seed always yields the same shuffle.
struct SplitMix64(u64);

impl SplitMix64 {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    fn below(&mut self, n: usize) -> usize {
        debug_assert!(n > 0);
        (self.next_u64() % n as u64) as usize
    }
}

fn base_index(b: u8) -> Option<usize> {
    match b.to_ascii_uppercase() {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];

fn shuffle_run(run: &[u8], rng: &mut SplitMix64) -> Vec<u8> {
    let upper: Vec<u8> = run.iter().map(|b| b.to_ascii_uppercase()).collect();
    if upper.len() < 3 {
        return upper;
    }
    let mut counts = [[0usize; 4]; 4];
    let mut out_deg = [0usize; 4];
    let mut in_deg = [0usize; 4];
    for w in upper.windows(2) {
        let (Some(a), Some(b)) = (base_index(w[0]), base_index(w[1])) else {
            return upper;
        };
        counts[a][b] += 1;
        out_deg[a] += 1;
        in_deg[b] += 1;
    }
    // Eulerian trail start: the unique vertex with out-in == 1, otherwise a
    // random vertex with outgoing edges (Eulerian circuit).
    let mut start = None;
    let mut end_seen = false;
    for v in 0..4 {
        match out_deg[v].cmp(&in_deg[v]) {
            std::cmp::Ordering::Greater if out_deg[v] == in_deg[v] + 1 => {
                if start.is_some() {
                    return upper;
                }
                start = Some(v);
            }
            std::cmp::Ordering::Greater => return upper,
            std::cmp::Ordering::Less if in_deg[v] == out_deg[v] + 1 => {
                if end_seen {
                    return upper;
                }
                end_seen = true;
            }
            std::cmp::Ordering::Less => return upper,
            std::cmp::Ordering::Equal => {}
        }
    }
    let start = match start {
        Some(v) => v,
        None => {
            let candidates: Vec<usize> = (0..4).filter(|&v| out_deg[v] > 0).collect();
            if candidates.is_empty() {
                return upper;
            }
            candidates[rng.below(candidates.len())]
        }
    };

    // Mutable adjacency lists; picking a random remaining edge gives a
    // randomized Eulerian trail via Hierholzer's algorithm.
    let mut adj: [Vec<u8>; 4] = Default::default();
    for (a, row) in counts.iter().enumerate() {
        for (b, &c) in row.iter().enumerate() {
            adj[a].extend(std::iter::repeat_n(b as u8, c));
        }
    }
    let mut stack: Vec<u8> = vec![start as u8];
    let mut circuit: Vec<u8> = Vec::with_capacity(upper.len());
    while let Some(&v) = stack.last() {
        let vi = v as usize;
        if adj[vi].is_empty() {
            circuit.push(stack.pop().expect("stack is non-empty"));
        } else {
            let idx = rng.below(adj[vi].len());
            let nxt = adj[vi].swap_remove(idx);
            stack.push(nxt);
        }
    }
    circuit.reverse();
    if circuit.len() != upper.len() {
        return upper;
    }
    let seq: Vec<u8> = circuit.into_iter().map(|v| BASES[v as usize]).collect();
    // Defensive check: the constructed trail must reproduce the multiset.
    let mut check = [[0usize; 4]; 4];
    for w in seq.windows(2) {
        if let (Some(a), Some(b)) = (base_index(w[0]), base_index(w[1])) {
            check[a][b] += 1;
        }
    }
    if check != counts {
        return upper;
    }
    seq
}

/// Shuffle a nucleotide sequence while preserving its exact dinucleotide
/// counts and length. Non-ACGT characters (e.g. N) stay at their positions;
/// each ACGT run between them is shuffled independently.
pub fn dinucleotide_shuffle(seq: &[u8], seed: u64) -> Vec<u8> {
    let mut rng = SplitMix64(seed);
    let mut out: Vec<u8> = Vec::with_capacity(seq.len());
    let mut i = 0;
    while i < seq.len() {
        if base_index(seq[i]).is_none() {
            out.push(seq[i]);
            i += 1;
            continue;
        }
        let start = i;
        while i < seq.len() && base_index(seq[i]).is_some() {
            i += 1;
        }
        let run_seed = rng.next_u64();
        let mut run_rng = SplitMix64(run_seed);
        out.extend(shuffle_run(&seq[start..i], &mut run_rng));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;

    fn dinucleotide_counts(seq: &[u8]) -> BTreeMap<(u8, u8), usize> {
        let mut m = BTreeMap::new();
        for w in seq.windows(2) {
            *m.entry((w[0], w[1])).or_insert(0) += 1;
        }
        m
    }

    const SEQ: &[u8] = b"ACGTTGCAAACTGATCCGGTTAACGTACGTAGGCTTAACCGGTTAGCTAGCT";

    #[test]
    fn preserves_length_and_dinucleotide_counts() {
        let before = dinucleotide_counts(SEQ);
        for seed in 1..=25_u64 {
            let out = dinucleotide_shuffle(SEQ, seed);
            assert_eq!(out.len(), SEQ.len(), "length changed for seed {seed}");
            assert_eq!(dinucleotide_counts(&out), before, "dinucleotide counts changed for seed {seed}");
            assert!(out.iter().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T')));
        }
    }

    #[test]
    fn shuffling_is_deterministic_per_seed_and_varies_across_seeds() {
        let a = dinucleotide_shuffle(SEQ, 42);
        let b = dinucleotide_shuffle(SEQ, 42);
        assert_eq!(a, b);
        let c = dinucleotide_shuffle(SEQ, 43);
        assert_ne!(a, c);
        assert_ne!(a, SEQ.to_vec());
    }

    #[test]
    fn non_acgt_barriers_stay_in_place() {
        let seq = b"ACGTNACGTGGTNNA";
        let before = dinucleotide_counts(&seq[0..4]);
        for seed in 1..=10_u64 {
            let out = dinucleotide_shuffle(seq, seed);
            assert_eq!(out.len(), seq.len());
            assert_eq!(out[4], b'N');
            assert_eq!(out[12], b'N');
            assert_eq!(out[13], b'N');
            assert_eq!(dinucleotide_counts(&out[0..4]), before);
            assert_eq!(dinucleotide_counts(&out[5..12]), dinucleotide_counts(&seq[5..12]));
            assert_eq!(out[14], b'A');
        }
    }

    #[test]
    fn round_trip_all_same_base_and_short_sequences() {
        assert_eq!(dinucleotide_shuffle(b"AAAAAA", 7), b"AAAAAA");
        assert_eq!(dinucleotide_shuffle(b"AT", 7), b"AT");
        assert_eq!(dinucleotide_shuffle(b"", 7), b"");
        assert_eq!(dinucleotide_shuffle(b"N", 7), b"N");
    }
}
