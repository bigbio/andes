//! The GPU vote matches a CPU reference of `ChunkFragmentIndex::vote` bit for bit.
#![cfg(feature = "cuda")]

use gpu::{GpuVoter, VoteHit, VoteIndexView, VoteQuery, VoteSpan, VoteSpectrum};

const BLOCK_FORMS: u32 = 64;

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0 >> 33
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
    fn unit(&mut self) -> f64 {
        self.next() as f64 / (1u64 << 31) as f64
    }
}

struct Index {
    bin_width: f64,
    n_bins: usize,
    n_blocks: usize,
    bin_start: Vec<u64>,
    block_off: Vec<u32>,
    ids: Vec<u32>,
    mzs: Vec<f32>,
}

fn build_index(rng: &mut Rng, n_forms: u32, ions_per_form: u32) -> Index {
    let bin_width = 0.02;
    let n_bins = 50_000usize;
    let mut per_bin: Vec<Vec<(u32, f32)>> = vec![Vec::new(); n_bins];
    for id in 0..n_forms {
        for _ in 0..ions_per_form {
            let mz = 100.0 + rng.unit() * 900.0;
            per_bin[(mz / bin_width) as usize].push((id, mz as f32));
        }
    }
    let n_blocks = n_forms.div_ceil(BLOCK_FORMS) as usize;
    let mut bin_start = vec![0u64];
    let mut block_off = Vec::new();
    let (mut ids, mut mzs) = (Vec::new(), Vec::new());
    for bin in &per_bin {
        let mut k = 0usize;
        for blk in 0..=n_blocks {
            let bound = blk as u32 * BLOCK_FORMS;
            while k < bin.len() && bin[k].0 < bound {
                k += 1;
            }
            block_off.push(if blk == n_blocks { bin.len() } else { k } as u32);
        }
        for &(id, mz) in bin {
            ids.push(id);
            mzs.push(mz);
        }
        bin_start.push(ids.len() as u64);
    }
    Index {
        bin_width,
        n_bins,
        n_blocks,
        bin_start,
        block_off,
        ids,
        mzs,
    }
}

fn make_queries(rng: &mut Rng, ix: &Index, n: usize, tol_da: f64) -> Vec<VoteQuery> {
    (0..n)
        .map(|_| {
            let mz = 100.0 + rng.unit() * 900.0;
            let b = (mz / ix.bin_width) as usize;
            let span = ((tol_da / ix.bin_width).ceil() as usize).max(1);
            let first = (((mz - tol_da - 1e-6).max(0.0) / ix.bin_width) as usize)
                .max(b.saturating_sub(span));
            let last = (((mz + tol_da + 1e-6) / ix.bin_width) as usize)
                .min(b + span)
                .min(ix.n_bins - 1);
            VoteQuery {
                mz,
                tol_da,
                intensity: 1.0 + (rng.unit() * 1000.0) as f32 * 0.37,
                first_bin: first as u32,
                last_bin: last as u32,
                pad: 0,
            }
        })
        .collect()
}

fn make_spans(rng: &mut Rng, n_forms: u32, ix: &Index) -> Vec<VoteSpan> {
    let mut spans = Vec::new();
    let mut at = rng.below(u64::from(n_forms) / 8) as u32;
    for _ in 0..1 + rng.below(3) {
        let hi = (at + 1 + rng.below(u64::from(n_forms) / 3) as u32).min(n_forms);
        if at >= hi {
            break;
        }
        spans.push(VoteSpan {
            lo: at,
            hi,
            blk_lo: at / BLOCK_FORMS,
            blk_hi: ((hi - 1) / BLOCK_FORMS).min(ix.n_blocks as u32 - 1),
        });
        at = hi + rng.below(500) as u32;
        if at >= n_forms {
            break;
        }
    }
    spans
}

fn cpu_vote(
    ix: &Index,
    queries: &[VoteQuery],
    spans: &[VoteSpan],
    min_matched: u16,
) -> Vec<VoteHit> {
    let row_len = ix.n_blocks + 1;
    let mut counts: std::collections::BTreeMap<u32, (u16, f32)> = Default::default();
    for q in queries {
        for bb in q.first_bin as usize..=q.last_bin as usize {
            let base = ix.bin_start[bb] as usize;
            let row = &ix.block_off[bb * row_len..(bb + 1) * row_len];
            for sp in spans {
                let lo = base + row[sp.blk_lo as usize] as usize;
                let hi = base + row[sp.blk_hi as usize + 1] as usize;
                for s in lo..hi {
                    if ix.ids[s] < sp.lo {
                        continue;
                    }
                    if ix.ids[s] >= sp.hi {
                        break;
                    }
                    if (f64::from(ix.mzs[s]) - q.mz).abs() <= q.tol_da {
                        let slot = counts.entry(ix.ids[s]).or_insert((0, 0.0));
                        slot.0 += 1;
                        slot.1 += q.intensity;
                    }
                }
            }
        }
    }
    counts
        .into_iter()
        .filter(|(_, (c, _))| *c >= min_matched)
        .map(|(id, (count, intensity))| VoteHit {
            id,
            count,
            intensity,
        })
        .collect()
}

#[test]
fn gpu_vote_is_bit_identical_to_the_cpu_reference() {
    let mut rng = Rng(7);
    let n_forms = 40_000u32;
    let ix = build_index(&mut rng, n_forms, 60);
    let view = VoteIndexView {
        bin_start: &ix.bin_start,
        block_off: &ix.block_off,
        ids: &ix.ids,
        mzs: &ix.mzs,
        n_blocks: ix.n_blocks,
    };
    let Ok(voter) = GpuVoter::new(0, &view) else {
        eprintln!("no CUDA device; skipping");
        return;
    };
    let batch: Vec<(Vec<VoteQuery>, Vec<VoteSpan>, u16)> = (0..24)
        .map(|i| {
            let tol = if i % 2 == 0 { 0.02 } else { 0.05 };
            let n_q = 150 + rng.below(200) as usize;
            let queries = make_queries(&mut rng, &ix, n_q, tol);
            (
                queries,
                make_spans(&mut rng, n_forms, &ix),
                1 + (i % 3) as u16,
            )
        })
        .collect();
    let spectra: Vec<VoteSpectrum> = batch
        .iter()
        .map(|(q, s, m)| VoteSpectrum {
            queries: q,
            spans: s,
            id_lo: s.first().map_or(0, |x| x.lo),
            id_hi: s.last().map_or(0, |x| x.hi),
            min_matched: *m,
        })
        .collect();
    let gpu_hits = voter.vote_batch(&spectra).expect("gpu vote");
    for (i, (q, s, m)) in batch.iter().enumerate() {
        let want = cpu_vote(&ix, q, s, *m);
        assert!(!want.is_empty(), "spectrum {i} should match something");
        assert_eq!(want.len(), gpu_hits[i].len(), "spectrum {i} hit count");
        for (w, g) in want.iter().zip(&gpu_hits[i]) {
            assert_eq!((w.id, w.count), (g.id, g.count), "spectrum {i}");
            assert_eq!(
                w.intensity.to_bits(),
                g.intensity.to_bits(),
                "spectrum {i} form {}",
                w.id
            );
        }
    }
}
