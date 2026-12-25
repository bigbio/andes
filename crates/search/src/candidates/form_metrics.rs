//! Counts and mass-bounds the modification forms of one candidate record without allocating
//! per-form residue slices. The open-search slice planner uses it to size each 150 MiB index
//! slice before building it.

use super::{
    position_termini, record_span, step_label, variant_mass, walk_bounds, LabelState, ModBudget,
    RecordSpan, SpanSites, WalkRest, WalkSlots, WalkVariants, WALK_INLINE_LEN,
};
use crate::candidates::FormWalkTables;
use crate::index::SearchIndex;
use crate::params::SearchParams;
use model::amino_acid::AminoAcid;

#[derive(Clone, Copy, Debug)]
pub(crate) struct RecordFormMetrics {
    pub(crate) forms: u32,
    pub(crate) lo: f64,
    pub(crate) hi: f64,
}

/// Counts the forms of one record inside `mass_lo..=mass_hi` and their neutral-mass bounds,
/// walking the same enumeration as [`for_each_record_form_masses_bounded`] without building
/// the residue slices for every form.
pub(crate) fn record_form_metrics_bounded(
    db: &SearchIndex,
    params: &SearchParams,
    tables: &FormWalkTables,
    record: &crate::candidates::records::IndexRecord,
    mass_lo: f64,
    mass_hi: f64,
) -> RecordFormMetrics {
    use model::mass::H2O;
    use smallvec::SmallVec;
    let mut out = RecordFormMetrics {
        forms: 0,
        lo: f64::INFINITY,
        hi: f64::NEG_INFINITY,
    };
    let Some(RecordSpan {
        span,
        n_term,
        c_term,
        sites,
        ..
    }) = record_span(db, record)
    else {
        return out;
    };
    let mut position_variants = WalkVariants::new();
    let mut position_slots = WalkSlots::new();
    let mut min_rest = WalkRest::new();
    let mut max_rest = WalkRest::new();
    if !walk_bounds(
        span,
        params,
        tables,
        n_term,
        c_term,
        &mut position_variants,
        &mut position_slots,
        &mut min_rest,
        &mut max_rest,
    ) {
        return out;
    }
    if min_rest[0] + H2O > mass_hi || max_rest[0] + H2O < mass_lo {
        return out;
    }
    let n = span.len();
    let mut position_labels: SmallVec<[Option<&[u8]>; WALK_INLINE_LEN]> = SmallVec::new();
    let mut position_label_slots: SmallVec<[&[u8]; WALK_INLINE_LEN]> = SmallVec::new();
    if params.aa_set.has_label_channels() {
        for (i, &r) in span.iter().enumerate() {
            let (nt, ct) = position_termini(i, n, n_term, c_term);
            position_labels.push(params.aa_set.form_labels(r, nt, ct));
            position_label_slots.push(params.aa_set.form_label_slots(r, nt, ct));
        }
    }
    #[allow(clippy::too_many_arguments)]
    fn rec(
        pv: &[&[AminoAcid]],
        ps: &[&[u8]],
        pl: &[Option<&[u8]>],
        pls: &[&[u8]],
        label: LabelState,
        pos: usize,
        sum: f64,
        mods_used: ModBudget,
        max_mods: ModBudget,
        sites: SpanSites<'_>,
        min_rest: &[f64],
        max_rest: &[f64],
        lo: f64,
        hi: f64,
        out: &mut RecordFormMetrics,
    ) {
        if pos == pv.len() {
            let mass = sum + H2O;
            out.forms = out.forms.saturating_add(1);
            out.lo = out.lo.min(mass);
            out.hi = out.hi.max(mass);
            return;
        }
        for (j, (variant, &slots)) in pv[pos].iter().zip(ps[pos]).enumerate() {
            let Some(new_mods) = mods_used.take(slots, pls, pos, j, max_mods) else {
                continue;
            };
            if !sites.allows(pos, variant) {
                continue;
            }
            let Some(next_label) = step_label(pl, pos, j, label) else {
                continue;
            };
            let next = sum + variant_mass(variant);
            if next + min_rest[pos + 1] + H2O > hi || next + max_rest[pos + 1] + H2O < lo {
                continue;
            }
            rec(
                pv,
                ps,
                pl,
                pls,
                next_label,
                pos + 1,
                next,
                new_mods,
                max_mods,
                sites,
                min_rest,
                max_rest,
                lo,
                hi,
                out,
            );
        }
    }
    rec(
        &position_variants,
        &position_slots,
        &position_labels,
        &position_label_slots,
        LabelState::default(),
        0,
        0.0,
        ModBudget::default(),
        ModBudget::max_of(params),
        sites.with_forms(
            &params.aa_set,
            n,
            n_term,
            c_term,
            params.enzyme,
        ),
        &min_rest,
        &max_rest,
        mass_lo,
        mass_hi,
        &mut out,
    );
    out
}

