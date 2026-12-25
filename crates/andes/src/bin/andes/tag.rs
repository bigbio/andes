//! The isobaric tag in a labelled run's modification lists. TMT and iTRAQ reagents bind free
//! amines, lysine and the peptide N-terminus: [`missing`] is the tag that lists naming none
//! need, and [`untagged`] names the amines that lists leave without one. A linked lysine has no
//! free amine, so the lists of a cross-link search are not completed.

use input::IsobaricLabel;
use model::modification::{spec, Modification, ResidueSpec};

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
    let mut tag = on_amines(label);
    tag.retain(|t| !mods.iter().any(|m| m.fixed && same_site(m, t)));
    for t in &mut tag {
        t.fixed = !mods.iter().any(|m| same_site(m, t));
    }
    tag
}

pub(crate) fn untagged<'a>(
    label: IsobaricLabel,
    mods: impl IntoIterator<Item = &'a Modification>,
) -> Option<String> {
    let tags: Vec<&Modification> = mods.into_iter().filter(|m| is_tag(m)).collect();
    let on_cysteine = |m: &&Modification| m.residue == ResidueSpec::Specific(b'C');
    if tags.iter().any(on_cysteine) {
        return None;
    }
    let listed = |kit: &IsobaricLabel| tags.iter().any(|m| has_tag_mass(*kit, m));
    let mut left_out = on_amines(KITS.into_iter().find(listed).unwrap_or(label));
    left_out.retain(|t| !tags.iter().any(|m| same_site(m, t)));
    let items: Vec<String> = left_out.iter().map(spec::describe).collect();
    (!items.is_empty()).then(|| items.join(", "))
}

pub(crate) fn by_kind(tag: &[Modification]) -> String {
    let items: Vec<String> = tag
        .iter()
        .map(|m| {
            let kind = if m.fixed { "fixed" } else { "variable" };
            format!("{kind} {}", spec::describe(m))
        })
        .collect();
    items.join(", ")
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

fn same_site(a: &Modification, b: &Modification) -> bool {
    a.residue == b.residue && a.location == b.location
}

#[cfg(test)]
#[path = "tag/tests/tag.rs"]
mod tests;
