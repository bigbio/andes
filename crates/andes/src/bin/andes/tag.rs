//! The isobaric tag in a labelled run's modification lists. TMT and iTRAQ reagents bind free
//! amines, lysine and the peptide N-terminus: [`missing`] is the tag that lists naming none
//! need, [`untagged`] names the amines that lists leave without one, [`of_another_kit`] the listed
//! tags that the kit does not hold, and [`taken_site`] the site of the tag of a search without a
//! fixed list that a variable modification takes. A linked lysine has no free amine, so the lists
//! of a cross-link search are not completed.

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

/// Why the tag of `label` cannot be added as a fixed modification, as a search without a fixed list
/// does: a modification of the `variable` list is on one of its sites, or a variable tag is on
/// the protein N-terminus, where the fixed one would be a second tag.
pub(crate) fn taken_site(label: IsobaricLabel, variable: &[Modification]) -> Option<String> {
    let on = |t: &Modification| -> Vec<&Modification> {
        let takes = |m: &&Modification| {
            let protein_end = is_tag(m)
                && m.location == ModLocation::ProtNTerm
                && t.location == ModLocation::NTerm;
            m.residue == t.residue && (m.location == t.location || protein_end)
        };
        variable.iter().filter(takes).collect()
    };
    let tag = on_amines(label);
    let (taken, free): (Vec<_>, Vec<_>) = tag.iter().partition(|t| !on(t).is_empty());
    let by: Vec<&Modification> = taken.iter().flat_map(|t| on(t)).collect();
    if by.is_empty() {
        return None;
    }
    let default = crate::models::default_fixed_mods();
    let fixed: Vec<&Modification> = default.iter().chain(free).collect();
    let taken = spec::describe_list(&taken).join(", ");
    Some(format!(
        "the peptides are labelled and no --fixed-mods is given, so the search adds the tag \
         {taken} as a fixed modification, but the variable modifications have {} on the same \
         site. Give both lists: --fixed-mods \"{}\", and {taken} in --variable-mods",
        spec::describe_list(&by).join(", "),
        spec::describe_list(&fixed).join(", ")
    ))
}

/// What to say when `mods` list a tag that no reagent of the kit `label` has, at a site where they
/// list none of the kit's.
///
/// The channels of the smaller kits are also channels of the larger one, so a TMTpro tag beside
/// TMT labels and an iTRAQ8plex tag beside iTRAQ4plex labels are of the kit.
pub(crate) fn of_another_kit(label: IsobaricLabel, mods: &[Modification]) -> Option<String> {
    let of_kit = |m: &&Modification| kits_of(&m.name).is_some_and(|k| k.contains(&label));
    let known = mods.iter().filter(|m| kits_of(&m.name).is_some());
    let (listed, other): (Vec<&Modification>, Vec<&Modification>) = known.partition(of_kit);
    let other: Vec<&Modification> = other
        .into_iter()
        .filter(|t| !listed.iter().any(|m| covers(m, t)))
        .collect();
    let (needed, _) = label.tag();
    (!other.is_empty()).then(|| {
        format!(
            "the modification lists name {}, which is not the tag of the channels' kit \
             ({needed}): peptides that carry {needed} are not found there. List the tag of the kit \
             that was used",
            spec::describe_list(&other).join(", ")
        )
    })
}

/// The kits whose labels an amine-reactive tag can stand beside, by its UNIMOD name; `None` for
/// other modifications and for tags that say nothing about the kit: the heavy booster tags, and
/// TMT2plex, whose channels 126 and 127 look like those of a TMT6plex.
fn kits_of(name: &str) -> Option<&'static [IsobaricLabel]> {
    match name {
        "TMT6plex" => Some(&[IsobaricLabel::Tmt]),
        "TMTpro" => Some(&[IsobaricLabel::Tmt, IsobaricLabel::TmtPro]),
        "TMT" | "TMTpro_zero" => Some(&[]),
        _ if name.starts_with("iTRAQ4plex") => Some(&[IsobaricLabel::Itraq]),
        _ if name.starts_with("iTRAQ8plex") => Some(&[IsobaricLabel::Itraq, IsobaricLabel::Itraq8]),
        _ => None,
    }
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

/// The most files a message names before it counts the rest.
const NAMED_FILES: usize = 3;

/// The first [`NAMED_FILES`] of `files`, and how many more there are.
pub(crate) fn some_of(files: &[String]) -> String {
    let named = files[..files.len().min(NAMED_FILES)].join(", ");
    match files.len().saturating_sub(NAMED_FILES) {
        0 => named,
        more => format!("{named} and {more} more"),
    }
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

pub(crate) fn holds_tag(m: &Modification) -> bool {
    is_tag(m) || m.parts.iter().any(|part| is_tag(part))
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
