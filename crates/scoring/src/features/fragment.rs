use model::peptide::Peptide;

use crate::psm::ions::IonKind;

pub const FEAT_ION_TYPE: usize = 0;
pub const FEAT_PRECURSOR_CHARGE: usize = 1;
pub const FEAT_NFLANK: usize = 2;
pub const FEAT_CFLANK: usize = 3;
pub const FEAT_PROLINE_FLANK: usize = 4;
pub const FEAT_POS_FRAC: usize = 5;
pub const FEAT_PEP_LEN: usize = 6;
pub const FEAT_NFLANK_MOD: usize = 7;
pub const FEAT_CFLANK_MOD: usize = 8;
pub const FEAT_NCE: usize = 9;
pub const FEAT_N_BASIC: usize = 10;
pub const FEAT_PROTON_MOBILITY: usize = 11;
pub const FEAT_BASIC_NFLANK: usize = 12;
pub const FEAT_BASIC_CFLANK: usize = 13;
pub const FEAT_HYDRO_NFLANK: usize = 14;
pub const FEAT_HYDRO_CFLANK: usize = 15;
pub const FEAT_TOTAL_MODS: usize = 16;
pub const FEAT_NEAREST_MOD_DIST: usize = 17;
pub const FEAT_FRAG_CHARGE: usize = 18;
pub const N_FRAG_FEATURES: usize = 19;

pub const FRAG_FEATURE_NAMES: [&str; N_FRAG_FEATURES] = [
    "ion_type",
    "precursor_charge",
    "nflank",
    "cflank",
    "proline_flank",
    "pos_frac",
    "pep_len",
    "nflank_mod",
    "cflank_mod",
    "nce",
    "n_basic",
    "proton_mobility",
    "basic_nflank",
    "basic_cflank",
    "hydro_nflank",
    "hydro_cflank",
    "total_mods",
    "nearest_mod_dist",
    "frag_charge",
];

fn flank_indices(n: usize, kind: IonKind, position: u32) -> Option<(usize, usize)> {
    let i = position as usize;
    if i < 1 || i >= n {
        return None;
    }
    match kind {
        IonKind::B | IonKind::C => Some((i - 1, i)),
        IonKind::Y | IonKind::Z => {
            let left = n - i;
            Some((left - 1, left))
        }
    }
}

#[inline]
fn res_idx(b: u8) -> f32 {
    b.wrapping_sub(b'A') as f32
}

#[inline]
fn mod_delta(p: &Peptide, idx: usize) -> f32 {
    p.residues[idx].mod_.as_ref().map_or(0.0, |m| m.mass_delta) as f32
}

#[inline]
fn is_basic(b: u8) -> bool {
    matches!(b, b'R' | b'K' | b'H')
}

pub fn hydropathy(b: u8) -> f32 {
    match b {
        b'A' => 1.8,
        b'R' => -4.5,
        b'N' => -3.5,
        b'D' => -3.5,
        b'C' => 2.5,
        b'Q' => -3.5,
        b'E' => -3.5,
        b'G' => -0.4,
        b'H' => -3.2,
        b'I' => 4.5,
        b'L' => 3.8,
        b'K' => -3.9,
        b'M' => 1.9,
        b'F' => 2.8,
        b'P' => -1.6,
        b'S' => -0.8,
        b'T' => -0.7,
        b'W' => -0.9,
        b'Y' => -1.3,
        b'V' => 4.2,
        _ => 0.0,
    }
}

/// The parts of the fragment features that depend only on the peptide, computed once and
/// shared by all of its ions ([`extract_frag_features_with`]).
pub struct FragPeptideContext {
    n_basic: usize,
    mod_positions: Vec<usize>,
}

impl FragPeptideContext {
    pub fn new(p: &Peptide) -> Self {
        Self {
            n_basic: p.residues.iter().filter(|aa| is_basic(aa.residue)).count(),
            mod_positions: p
                .residues
                .iter()
                .enumerate()
                .filter(|(_, aa)| aa.mod_.is_some())
                .map(|(idx, _)| idx)
                .collect(),
        }
    }
}

pub fn extract_frag_features(
    p: &Peptide,
    kind: IonKind,
    position: u32,
    precursor_charge: u8,
    frag_charge: u8,
    nce: f32,
) -> [f32; N_FRAG_FEATURES] {
    extract_frag_features_with(
        &FragPeptideContext::new(p),
        p,
        kind,
        position,
        precursor_charge,
        frag_charge,
        nce,
    )
}

/// [`extract_frag_features`] with the per-peptide parts taken from `ctx`, which must have
/// been built from `p`.
pub fn extract_frag_features_with(
    ctx: &FragPeptideContext,
    p: &Peptide,
    kind: IonKind,
    position: u32,
    precursor_charge: u8,
    frag_charge: u8,
    nce: f32,
) -> [f32; N_FRAG_FEATURES] {
    let n = p.residues.len();
    let mut f = [0.0f32; N_FRAG_FEATURES];
    let (ni, ci) = match flank_indices(n, kind, position) {
        Some(v) => v,
        None => return f,
    };

    f[FEAT_ION_TYPE] = match kind {
        IonKind::B | IonKind::C => 0.0,
        IonKind::Y | IonKind::Z => 1.0,
    };
    f[FEAT_PRECURSOR_CHARGE] = precursor_charge as f32;
    f[FEAT_NFLANK] = res_idx(p.residues[ni].residue);
    f[FEAT_CFLANK] = res_idx(p.residues[ci].residue);
    f[FEAT_PROLINE_FLANK] = if p.residues[ni].residue == b'P' || p.residues[ci].residue == b'P' {
        1.0
    } else {
        0.0
    };
    f[FEAT_POS_FRAC] = position as f32 / n as f32;
    f[FEAT_PEP_LEN] = n as f32;
    f[FEAT_NFLANK_MOD] = mod_delta(p, ni);
    f[FEAT_CFLANK_MOD] = mod_delta(p, ci);
    f[FEAT_NCE] = nce;

    let n_basic = ctx.n_basic;
    f[FEAT_N_BASIC] = n_basic as f32;
    f[FEAT_PROTON_MOBILITY] = n_basic as f32 - precursor_charge as f32;

    let nr = p.residues[ni].residue;
    let cr = p.residues[ci].residue;
    f[FEAT_BASIC_NFLANK] = if is_basic(nr) { 1.0 } else { 0.0 };
    f[FEAT_BASIC_CFLANK] = if is_basic(cr) { 1.0 } else { 0.0 };
    f[FEAT_HYDRO_NFLANK] = hydropathy(nr);
    f[FEAT_HYDRO_CFLANK] = hydropathy(cr);

    let total_mods = ctx.mod_positions.len();
    f[FEAT_TOTAL_MODS] = total_mods as f32;

    let nearest_mod_dist = if total_mods == 0 {
        n as f32
    } else {
        ctx.mod_positions
            .iter()
            .map(|&idx| (idx as isize - ni as isize).unsigned_abs() as f32)
            .fold(f32::MAX, f32::min)
    };
    f[FEAT_NEAREST_MOD_DIST] = nearest_mod_dist;

    f[FEAT_FRAG_CHARGE] = frag_charge as f32;

    f
}

#[cfg(test)]
mod tests {
    use super::*;
    use model::amino_acid::AminoAcid;
    use model::modification::{ModLocation, Modification, ResidueSpec};
    use model::peptide::Peptide;

    use crate::psm::ions::IonKind;

    fn pep(seq: &str) -> Peptide {
        Peptide::new(
            seq.bytes()
                .map(|b| AminoAcid::standard(b).unwrap())
                .collect(),
            b'K',
            b'R',
        )
    }

    fn pep_mod(seq: &str, pos1: usize, delta: f64) -> Peptide {
        let mut r: Vec<AminoAcid> = seq
            .bytes()
            .map(|b| AminoAcid::standard(b).unwrap())
            .collect();
        let res = r[pos1 - 1].residue;
        let m = Modification {
            name: "t".into(),
            mass_delta: delta,
            residue: ResidueSpec::Specific(res),
            location: ModLocation::Anywhere,
            fixed: false,
            accession: None,
            neutral_losses: vec![],
            loss_class: 0,
            annotated_site_mass: None,
            blocks_cleavage: false,
            parts: Vec::new(),
            diagnostic_ions: Vec::new(),
        };
        r[pos1 - 1] = r[pos1 - 1].clone().with_mod(m);
        Peptide::new(r, b'K', b'R')
    }

    #[test]
    fn feature_names_follow_the_index_constants() {
        assert_eq!(FRAG_FEATURE_NAMES[FEAT_ION_TYPE], "ion_type");
        assert_eq!(FRAG_FEATURE_NAMES[FEAT_NCE], "nce");
        assert_eq!(
            FRAG_FEATURE_NAMES[FEAT_NEAREST_MOD_DIST],
            "nearest_mod_dist"
        );
        assert_eq!(FRAG_FEATURE_NAMES[FEAT_FRAG_CHARGE], "frag_charge");
        let mut sorted = FRAG_FEATURE_NAMES.to_vec();
        sorted.sort_unstable();
        sorted.dedup();
        assert_eq!(sorted.len(), N_FRAG_FEATURES, "names are distinct");
    }

    #[test]
    fn frag_features_stable_shape_and_context() {
        let p = pep("PEPTIDE");
        let f = extract_frag_features(&p, IonKind::B, 2, 2, 1, 0.0);
        assert_eq!(f.len(), N_FRAG_FEATURES);
        assert_eq!(f[FEAT_ION_TYPE], 0.0);
        assert!((f[FEAT_POS_FRAC] - 2.0 / 7.0).abs() < 1e-6);
        assert_eq!(f[FEAT_PROLINE_FLANK], 1.0);
        assert_eq!(f[FEAT_PEP_LEN], 7.0);
    }

    #[test]
    fn frag_features_reflect_modification() {
        let plain = extract_frag_features(&pep("PEACDEK"), IonKind::B, 3, 2, 1, 0.0);
        let modded =
            extract_frag_features(&pep_mod("PEACDEK", 3, 57.02146), IonKind::B, 3, 2, 1, 0.0);
        assert_ne!(plain[FEAT_NFLANK_MOD], modded[FEAT_NFLANK_MOD]);
    }

    #[test]
    fn frag_features_chemistry_and_ptm() {
        let p = pep("PEPTIDER");
        let f = extract_frag_features(&p, IonKind::B, 2, 2, 1, 0.0);
        assert_eq!(f[FEAT_PRECURSOR_CHARGE], 2.0);
        assert_eq!(f[FEAT_N_BASIC], 1.0);
        assert!((f[FEAT_PROTON_MOBILITY] - (1.0 - 2.0)).abs() < 1e-6);
        assert_eq!(f[FEAT_BASIC_NFLANK], 0.0);
        assert!((f[FEAT_HYDRO_NFLANK] - (-3.5)).abs() < 1e-6);
        assert!((f[FEAT_HYDRO_CFLANK] - (-1.6)).abs() < 1e-6);
        assert_eq!(f[FEAT_TOTAL_MODS], 0.0);
        assert!((f[FEAT_NEAREST_MOD_DIST] - p.residues.len() as f32).abs() < 1e-6);
    }

    #[test]
    fn frag_features_ptm_distance() {
        let p = pep_mod("PEPCDEK", 3, 57.02146);
        let f = extract_frag_features(&p, IonKind::B, 2, 2, 1, 0.0);
        assert_eq!(f[FEAT_TOTAL_MODS], 1.0);
        assert!((f[FEAT_NEAREST_MOD_DIST] - 1.0).abs() < 1e-6);
    }

    #[test]
    fn frag_charge_feature_distinguishes_1plus_from_2plus() {
        let p = pep("PEPTIDE");
        let f1 = extract_frag_features(&p, IonKind::B, 2, 2, 1, 0.0);
        let f2 = extract_frag_features(&p, IonKind::B, 2, 2, 2, 0.0);
        assert_eq!(f1[FEAT_FRAG_CHARGE], 1.0);
        assert_eq!(f2[FEAT_FRAG_CHARGE], 2.0);
        for i in 0..N_FRAG_FEATURES {
            if i != FEAT_FRAG_CHARGE {
                assert_eq!(f1[i], f2[i], "feature {i} should not depend on frag charge");
            }
        }
    }
}
