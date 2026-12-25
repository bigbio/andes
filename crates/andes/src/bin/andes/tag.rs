//! The isobaric tag in a labelled run's modification lists. TMT and iTRAQ reagents bind free
//! amines, lysine and the peptide N-terminus: [`missing`] is the tag that lists naming none
//! need, and [`untagged`] names the amines that lists leave without one. A linked lysine has no
//! free amine, so the lists of a cross-link search are not completed.

use input::IsobaricLabel;
use model::amino_acid::set::STANDARD_RESIDUES;
use model::modification::{spec, ModLocation, Modification, ResidueSpec};

const MASS_MATCH_DA: f64 = 5e-4;

pub(crate) const KITS: [IsobaricLabel; 4] = [
    IsobaricLabel::Tmt,
    IsobaricLabel::TmtPro,
    IsobaricLabel::Itraq,
    IsobaricLabel::Itraq8,
];

pub(crate) fn on_amines(label: IsobaricLabel) -> Vec<Modification> {
    let (name, _) = label.tag();
    crate::models::builtin_mods(&format!("{name} (K), {name} (N-term)"), true)
}

pub(crate) fn missing(label: IsobaricLabel, mods: &[Modification]) -> Vec<Modification> {
    if mods.iter().any(is_tag) {
        return Vec::new();
    }
    let mut tag = on_free_amines(label, mods.iter());
    tag.retain(|t| !mods.iter().any(|m| m.fixed && covers(m, t)));
    for t in &mut tag {
        t.fixed = !mods.iter().any(|m| covers(m, t));
    }
    tag
}

pub(crate) fn untagged<'a>(
    label: IsobaricLabel,
    mods: impl IntoIterator<Item = &'a Modification>,
) -> Option<String> {
    let mods: Vec<&Modification> = mods.into_iter().collect();
    let tags: Vec<&Modification> = mods.iter().copied().filter(|m| is_tag(m)).collect();
    let cysteine = (ResidueSpec::Specific(b'C'), ModLocation::Anywhere);
    if !tags.is_empty() && tags.iter().all(|m| (m.residue, m.location) == cysteine) {
        return None;
    }
    let listed = |kit: &IsobaricLabel| tags.iter().any(|m| has_tag_mass(*kit, m));
    let kit = KITS.into_iter().find(listed).unwrap_or(label);
    let mut left_out = on_free_amines(kit, mods.into_iter());
    left_out.retain(|t| !tags.iter().any(|m| covers(m, t)));
    let items = items(&left_out, true);
    (!items.is_empty()).then(|| items.join(", "))
}

pub(crate) fn items(tag: &[Modification], fixed: bool) -> Vec<String> {
    let of_kind: Vec<&Modification> = tag.iter().filter(|m| m.fixed == fixed).collect();
    spec::describe_list(&of_kind)
}

pub(crate) fn by_kind(tag: &[Modification]) -> String {
    let fixed = items(tag, true).into_iter().map(|i| format!("fixed {i}"));
    let variable = items(tag, false)
        .into_iter()
        .map(|i| format!("variable {i}"));
    fixed.chain(variable).collect::<Vec<_>>().join(", ")
}

pub(crate) fn has_tag_mass(kit: IsobaricLabel, m: &Modification) -> bool {
    (m.mass_delta - kit.tag().1).abs() < MASS_MATCH_DA
}

fn is_tag(m: &Modification) -> bool {
    let name = m.name.to_ascii_uppercase();
    name.contains("TMT")
        || name.contains("ITRAQ")
        || KITS.into_iter().any(|kit| has_tag_mass(kit, m))
}

fn on_free_amines<'a>(
    label: IsobaricLabel,
    mods: impl Iterator<Item = &'a Modification>,
) -> Vec<Modification> {
    let taken: Vec<ResidueSpec> = mods
        .filter(|m| (m.fixed || is_tag(m)) && m.location == ModLocation::NTerm)
        .map(|m| m.residue)
        .filter(|residue| *residue != ResidueSpec::Wildcard)
        .collect();
    if taken.is_empty() {
        return on_amines(label);
    }
    let residues = STANDARD_RESIDUES.iter().map(|&r| ResidueSpec::Specific(r));
    let free: Vec<ResidueSpec> = residues.filter(|r| !taken.contains(r)).collect();
    let on_free = |t: Modification| -> Vec<Modification> {
        let on = |&residue: &ResidueSpec| Modification {
            residue,
            ..t.clone()
        };
        match t.location {
            ModLocation::NTerm => free.iter().map(on).collect(),
            _ => vec![t],
        }
    };
    on_amines(label).into_iter().flat_map(on_free).collect()
}

fn covers(m: &Modification, t: &Modification) -> bool {
    m.location == t.location && (m.residue == t.residue || m.residue == ResidueSpec::Wildcard)
}

#[cfg(test)]
#[path = "tag/tests/tag.rs"]
mod tests;
