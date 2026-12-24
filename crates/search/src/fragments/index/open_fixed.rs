//! Fixed-form builder for the mass-sliced open-search fragment index.

use rayon::prelude::*;

use model::mass::{H2O, PROTON};
use model::tolerance::Tolerance;

use super::{
    block_count, neutral_mass, ChunkFragmentIndex, ChunkPlan, VOTE_BIN_REF_MZ,
};
use crate::candidates::records::IndexRecord;
use crate::candidates::{for_each_record_form_masses_bounded, FormWalkTables};
use crate::index::SearchIndex;
use crate::params::SearchParams;

/// [`by_ions_from_masses`] into a pre-sized slice, returning the number of ions written.
fn fill_ions_into(masses: &[f64], out: &mut [f32]) -> usize {
    let n = masses.len();
    if n < 2 {
        return 0;
    }
    let mut idx = 0usize;
    let mut prefix = 0.0;
    for m in &masses[..n - 1] {
        prefix += m;
        out[idx] = (prefix + PROTON) as f32;
        idx += 1;
    }
    let mut suffix = 0.0;
    for m in masses[1..].iter().rev() {
        suffix += m;
        out[idx] = (suffix + H2O + PROTON) as f32;
        idx += 1;
    }
    idx
}



impl ChunkFragmentIndex {
    /// Like [`Self::build`] for an open-search slice whose records each have exactly one
    /// fixed-modification form and already pass `mass_lo..=mass_hi`. It skips the second
    /// sequence expansion and ion generation of `ChunkPlan::count`/`fill`, and builds each
    /// bin already ordered by form id, which is the order `sort_bin_by_block` leaves it in.
    /// Falls back to [`Self::build`] if a record does not have exactly one form.
    pub(crate) fn build_open_fixed(
        records: Vec<IndexRecord>,
        db: &SearchIndex,
        params: &SearchParams,
        fragment_tol: Tolerance,
        mass_lo: f64,
        mass_hi: f64,
    ) -> Self {
        let tables = FormWalkTables::new(params);
        let n_forms = records.len();
        let n_tasks = (rayon::current_num_threads() * 4).max(1);
        let form_group_len = n_forms.div_ceil(n_tasks).max(1);
        let mut raw_masses = vec![f64::NAN; n_forms];
        raw_masses
            .par_chunks_mut(form_group_len)
            .zip(records.par_chunks(form_group_len))
            .for_each(|(out, recs)| {
                for (slot, rec) in out.iter_mut().zip(recs) {
                    let mut count = 0usize;
                    let mut first = f64::NAN;
                    for_each_record_form_masses_bounded(
                        db,
                        params,
                        &tables,
                        rec,
                        mass_lo,
                        mass_hi,
                        |_, masses| {
                            count += 1;
                            if count == 1 {
                                first = neutral_mass(masses);
                            }
                        },
                    );
                    if count == 1 {
                        *slot = first;
                    }
                }
            });
        if raw_masses.iter().any(|m| m.is_nan()) {
            return ChunkPlan::count(records, db, params, fragment_tol, mass_lo, mass_hi)
                .fill(db, params);
        }
        let mut order: Vec<u32> = (0..n_forms as u32).collect();
        order.par_sort_unstable_by(|&a, &b| {
            raw_masses[a as usize]
                .total_cmp(&raw_masses[b as usize])
                .then_with(|| a.cmp(&b))
        });
        let form_mass: Vec<f64> = order.iter().map(|&ri| raw_masses[ri as usize]).collect();
        let form_record = order;
        let form_k = vec![0u32; n_forms];
        drop(raw_masses);

        let mut offsets: Vec<u64> = Vec::with_capacity(n_forms + 1);
        offsets.push(0);
        let mut running_entries = 0u64;
        for &ri in &form_record {
            let len = records[ri as usize].length as usize;
            running_entries += 2u64 * len.saturating_sub(1) as u64;
            offsets.push(running_entries);
        }
        let total_entries = running_entries as usize;
        let mut raw_mz: Vec<f32> = vec![0.0; total_entries];
        {
            let base = raw_mz.as_mut_ptr() as usize;
            form_record
                .par_chunks(form_group_len)
                .enumerate()
                .for_each(|(ci, chunk)| {
                    let f0 = ci * form_group_len;
                    let seg_start = offsets[f0] as usize;
                    for (j, &ri) in chunk.iter().enumerate() {
                        let fid = f0 + j;
                        let start = offsets[fid] as usize - seg_start;
                        let count = (offsets[fid + 1] - offsets[fid]) as usize;
                        // SAFETY: every form owns a disjoint range of `raw_mz`.
                        let out = unsafe {
                            std::slice::from_raw_parts_mut(
                                (base as *mut f32).add(seg_start + start),
                                count,
                            )
                        };
                        let mut written = 0usize;
                        for_each_record_form_masses_bounded(
                            db,
                            params,
                            &tables,
                            &records[ri as usize],
                            mass_lo,
                            mass_hi,
                            |k, masses| {
                                if k == 0 {
                                    written = fill_ions_into(masses, out);
                                }
                            },
                        );
                        assert_eq!(written, count, "open fixed-form ion count changed");
                    }
                });
        }

        let bin_width = fragment_tol.as_da(VOTE_BIN_REF_MZ).max(0.001);
        let n_bins = if mass_hi > 0.0 {
            ((mass_hi + PROTON + 1.0) / bin_width) as usize + 2
        } else {
            2
        };
        let n_groups = rayon::current_num_threads().clamp(1, 32);
        let group_len = n_forms.div_ceil(n_groups).max(1);
        let groups: Vec<(usize, usize)> = (0..n_forms)
            .step_by(group_len)
            .map(|a| (a, (a + group_len).min(n_forms)))
            .collect();
        let mut group_counts: Vec<Vec<u32>> = groups
            .par_iter()
            .map(|&(f0, f1)| {
                let e0 = offsets[f0] as usize;
                let e1 = offsets[f1] as usize;
                let mut counts = vec![0u32; n_bins];
                for &mz in &raw_mz[e0..e1] {
                    let b = (mz as f64 / bin_width) as usize;
                    debug_assert!(b < n_bins);
                    counts[b] += 1;
                }
                counts
            })
            .collect();
        let mut bin_start = vec![0u64; n_bins + 1];
        let mut running = 0u64;
        for b in 0..n_bins {
            bin_start[b] = running;
            let mut total = 0u64;
            for counts in &group_counts {
                total += u64::from(counts[b]);
            }
            running += total;
        }
        bin_start[n_bins] = running;
        assert_eq!(running as usize, total_entries);
        // Group cursors stay relative to their bin, as in `ChunkPlan::fill`; the
        // absolute offset is the u64 bin start added when writing an entry.
        for b in 0..n_bins {
            let mut pos = 0u32;
            for counts in &mut group_counts {
                let n = counts[b];
                counts[b] = pos;
                pos += n;
            }
        }
        let mut entries: Vec<(u32, f32)> = vec![(0, 0.0); total_entries];
        {
            let base = entries.as_mut_ptr() as usize;
            groups
                .par_iter()
                .zip(group_counts.into_par_iter())
                .for_each(|(&(f0, f1), mut cursor)| {
                    for fid in f0..f1 {
                        let e0 = offsets[fid] as usize;
                        let e1 = offsets[fid + 1] as usize;
                        for &mz in &raw_mz[e0..e1] {
                            let b = (mz as f64 / bin_width) as usize;
                            let pos = entry_position(bin_start[b], cursor[b]);
                            cursor[b] += 1;
                            // SAFETY: every entry writes to its own counted slot.
                            unsafe {
                                (base as *mut (u32, f32))
                                    .add(pos)
                                    .write((fid as u32, mz));
                            }
                        }
                    }
                });
        }
        drop(raw_mz);
        drop(offsets);

        let n_blocks = block_count(total_entries as u64, n_bins as u64) as usize;
        let block_first_id: Vec<u32> = (0..=n_blocks)
            .map(|k| {
                if k == 0 {
                    0
                } else if k == n_blocks {
                    n_forms as u32
                } else {
                    let edge = mass_lo + (mass_hi - mass_lo) * (k as f64) / (n_blocks as f64);
                    form_mass.partition_point(|&m| m < edge) as u32
                }
            })
            .collect();
        let mut block_off = vec![0u32; n_bins * (n_blocks + 1)];
        {
            let starts = &bin_start;
            let first = &block_first_id;
            block_off
                .par_chunks_mut(n_blocks + 1)
                .enumerate()
                .for_each(|(b, offs)| {
                    let seg = &entries[starts[b] as usize..starts[b + 1] as usize];
                    let mut i = 0usize;
                    for k in 0..n_blocks {
                        while i < seg.len() && seg[i].0 < first[k] {
                            i += 1;
                        }
                        offs[k] = i as u32;
                    }
                    offs[n_blocks] = seg.len() as u32;
                });
        }
        ChunkFragmentIndex {
            records,
            tables,
            mass_lo,
            mass_hi,
            form_record,
            form_k,
            form_mass,
            bin_width,
            bin_start,
            entries,
            n_blocks,
            block_first_id,
            block_off,
            form_rt_min: Vec::new(),
            rt_sigma_min: f64::NAN,
        }
    }
}

/// Absolute entry position for one bin-relative cursor; the bin start is a `u64` and may
/// exceed `u32::MAX` on a large slice.
#[inline]
fn entry_position(bin_start: u64, cursor: u32) -> usize {
    bin_start as usize + cursor as usize
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::candidates::records::base_peptide_records;
    use crate::index::SearchIndex;
    use crate::params::SearchParams;
    use model::amino_acid::set::AminoAcidSetBuilder;
    use model::protein::{Protein, ProteinDb};
    use model::tolerance::Tolerance;

    #[test]
    fn open_fixed_builder_matches_generic_builder() {
        let aa_set = match AminoAcidSetBuilder::new_standard().build() {
            Ok(set) => set,
            Err(e) => panic!("standard amino-acid set: {e}"),
        };
        let mut params = SearchParams::default_tryptic(aa_set);
        params.min_length = 3;
        params.max_length = 20;
        params.max_missed_cleavages = 0;
        params.fragment_index_top_k = 100;
        let open = crate::params::OpenSearch {
            delta_min: -100.0,
            delta_max: 300.0,
            top_k: 100,
        };
        params.precursor_tolerance = open.precursor_tolerance();
        params.open_search = Some(open);
        params.isotope_error_range = 0..=2;
        params.max_variable_mods_per_peptide = 0;
        let db = ProteinDb {
            proteins: vec![
                Protein {
                    accession: "P1".into(),
                    description: String::new(),
                    sequence: b"AAAPEPTIDEKAAAGAAAGAAA".to_vec(),
                    annotation: None,
                },
                Protein {
                    accession: "P2".into(),
                    description: String::new(),
                    sequence: b"KLLDEGHMMPQRSTVWYACDEF".to_vec(),
                    annotation: None,
                },
            ],
        };
        let idx = SearchIndex::from_target_db(&db, "XXX");
        let records = base_peptide_records(&idx, &params, "XXX");
        assert!(records.len() > 4);
        let lo = 0.0;
        let hi = 5000.0;
        let tol = Tolerance::Ppm(20.0);
        let generic = ChunkFragmentIndex::build(
            records.clone(),
            &idx,
            &params,
            tol,
            lo,
            hi,
        );
        let fixed = ChunkFragmentIndex::build_open_fixed(
            records,
            &idx,
            &params,
            tol,
            lo,
            hi,
        );
        assert_eq!(generic.form_record, fixed.form_record);
        assert_eq!(generic.form_k, fixed.form_k);
        for (a, b) in generic.form_mass.iter().zip(&fixed.form_mass) {
            assert_eq!(a.to_bits(), b.to_bits());
        }
        assert_eq!(generic.bin_start, fixed.bin_start);
        assert_eq!(generic.n_blocks, fixed.n_blocks);
        assert_eq!(generic.block_first_id, fixed.block_first_id);
        assert_eq!(generic.block_off, fixed.block_off);
        assert_eq!(generic.entries.len(), fixed.entries.len());
        for (a, b) in generic.entries.iter().zip(&fixed.entries) {
            assert_eq!(a.0, b.0);
            assert_eq!(a.1.to_bits(), b.1.to_bits());
        }
    }

    #[cfg(target_pointer_width = "64")]
    #[test]
    fn entry_position_keeps_bin_starts_above_u32() {
        let bin_start = (1u64 << 32) + 17;
        let cursor = 9u32;
        assert_eq!(entry_position(bin_start, cursor), (1usize << 32) + 26);
        assert_ne!(
            entry_position(bin_start, cursor),
            (bin_start as u32) as usize + cursor as usize
        );
    }
}
