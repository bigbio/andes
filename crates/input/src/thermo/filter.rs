//! The scan filter of a Thermo scan as RawFileReader's documented `IScanFilter` members give it
//! (`MSOrder`, `MassPrecision`, and per reaction `GetMass`, `GetActivation` and
//! `IndexToMultipleActivationIndex`), and the three answers andes takes from it: the precursor
//! of the last reaction (the ion an MS3 scan fragments), whether that reaction is pulsed-Q
//! dissociation, and whether it combines electron and collisional activation (EThcD, ETciD).
//!
//! Each rule rests on the scan filters of 18 public .raw files from nine instrument models
//! (LTQ Orbitrap XL and Velos, Orbitrap Elite, Q Exactive Plus and HF, Orbitrap Fusion Lumos,
//! Eclipse, Ascend and Astral), read through those members and compared with the filter text
//! (`IScanFilter.ToString`); `test-fixtures/thermo/filters.tsv` holds a sample of them.

/// The scan power of a filter (`IScanFilter.MSOrder`), as the shim codes the documented
/// `MSOrderType` members: other 0, `Ms` 1, `Ms2` 2 to `Ms10` 10, `Ng` 11, `Nl` 12, `Par` 13,
/// `Any` 14.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct Order(pub u8);

impl Order {
    /// An MS2 to MS10 scan: the scan powers whose reactions are product-ion stages.
    fn is_msn(self) -> bool {
        (2..=10).contains(&self.0)
    }
}

/// The activation of one reaction (`IScanFilter.GetActivation`), as the shim codes the
/// documented `ActivationType` members: other 0, `CollisionInducedDissociation` 1,
/// `MultiPhotonDissociation` 2, `ElectronCaptureDissociation` 3, `PQD` 4,
/// `ElectronTransferDissociation` 5, `HigherEnergyCollisionalDissociation` 6, `Any` 7,
/// `SAactivation` 8, `ProtonTransferReaction` 9, `NegativeElectronTransferDissociation` 10,
/// `NegativeProtonTransferReaction` 11, `UltraVioletPhotoDissociation` 12,
/// `ElectronInducedDissociation` 13, `ElectronEnergy` 14, `Infrared` 15.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Activation(pub u8);

impl Activation {
    pub(crate) const CID: Self = Self(1);
    pub(crate) const ECD: Self = Self(3);
    pub(crate) const PQD: Self = Self(4);
    pub(crate) const ETD: Self = Self(5);
    pub(crate) const HCD: Self = Self(6);
    pub(crate) const NETD: Self = Self(10);

    /// Electron transfer, electron capture or negative electron transfer dissociation.
    fn is_electron(self) -> bool {
        matches!(self, Self::ETD | Self::ECD | Self::NETD)
    }

    /// Collision-induced or higher-energy collisional dissociation.
    fn is_collisional(self) -> bool {
        matches!(self, Self::CID | Self::HCD)
    }
}

/// One reaction of a scan filter.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Reaction {
    /// The precursor mass (`GetMass`), as stored.
    pub mass: f64,
    pub activation: Activation,
    /// The index of the reaction's unique mass (`IndexToMultipleActivationIndex`): reactions
    /// that are multiple activations of one mass share it.
    pub unique: i32,
}

/// The scan filter fields of one scan.
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct ScanFilter {
    pub order: Order,
    /// The number of decimals the filter writes masses with (`MassPrecision`).
    pub precision: i32,
    /// The reactions, in the order `GetMass` indexes them.
    pub reactions: Vec<Reaction>,
}

impl ScanFilter {
    /// The product-ion stages of the scan: its reactions when it is an MS2 to MS10 scan, none
    /// otherwise. An MS1 scan may carry a reaction (a precursor range on Q Exactive and
    /// Astral survey scans) that is not a stage.
    fn stages(&self) -> &[Reaction] {
        if self.order.is_msn() {
            &self.reactions
        } else {
            &[]
        }
    }

    /// The precursor mass of `reaction` at the filter's mass precision, as the filter writes it.
    fn precursor(&self, reaction: &Reaction) -> f64 {
        at_precision(reaction.mass, self.precision)
    }

    /// The precursor m/z of the last stage with a positive precursor at the filter's mass
    /// precision: the ion an MS3 scan fragments (its first stage is its MS2 precursor).
    pub(crate) fn last_reaction_mz(&self) -> Option<f64> {
        self.stages()
            .iter()
            .rev()
            .map(|r| self.precursor(r))
            .find(|mz| mz.is_finite() && *mz > 0.0)
    }

    /// The activations of the last reaction: the trailing stages that share the last stage's
    /// precursor at the filter's mass precision or its unique mass index. A supplemental
    /// activation (EThcD) is a second stage with the precursor of the first.
    fn last_reaction(&self) -> Vec<Activation> {
        let stages = self.stages();
        let Some(last) = stages.last() else {
            return Vec::new();
        };
        let mz = self.precursor(last);
        stages
            .iter()
            .rev()
            .take_while(|r| r.unique == last.unique || self.precursor(r) == mz)
            .map(|r| r.activation)
            .collect()
    }

    /// The last reaction is pulsed-Q dissociation.
    pub(crate) fn last_reaction_is_pqd(&self) -> bool {
        self.last_reaction().contains(&Activation::PQD)
    }

    /// The last reaction combines electron and collisional activation.
    pub(crate) fn has_supplemental_collision(&self) -> bool {
        let activations = self.last_reaction();
        activations.iter().any(|a| a.is_electron())
            && activations.iter().any(|a| a.is_collisional())
    }
}

/// `mass` rounded to `precision` decimals, as the filter text writes it: the nearest decimal
/// to the stored value, a tie going to the even last digit. A negative precision leaves the
/// mass as stored.
fn at_precision(mass: f64, precision: i32) -> f64 {
    let Ok(decimals) = usize::try_from(precision) else {
        return mass;
    };
    if !mass.is_finite() {
        return mass;
    }
    format!("{mass:.decimals$}").parse().unwrap_or(mass)
}

/// The precursor m/z of the last reaction in a scan filter text: `375.5128` in
/// `ITMS + c NSI r d Full ms3 405.5227@cid25.00 375.5128@cid35.00 [99.0000-1137.0000]`, the
/// ion an MS3 scan fragments (the first reaction is its MS2 precursor).
pub(crate) fn last_reaction_mz_text(filter: &str) -> Option<f64> {
    filter
        .split_whitespace()
        .filter_map(|t| t.split_once('@'))
        .filter_map(|(mz, _)| mz.parse::<f64>().ok())
        .rfind(|mz| mz.is_finite() && *mz > 0.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mzml::{filter_has_supplemental_collision, filter_last_reaction_is_pqd};
    use std::collections::BTreeMap;

    const FIXTURE: &str = include_str!("../../../../test-fixtures/thermo/filters.tsv");

    struct Row {
        file: String,
        instrument: String,
        scan: u32,
        filter: ScanFilter,
        text: String,
    }

    fn order(name: &str) -> Order {
        let code = match name {
            "Ms" => 1,
            "Ng" => 11,
            "Nl" => 12,
            "Par" => 13,
            "Any" => 14,
            _ => name
                .strip_prefix("Ms")
                .and_then(|n| n.parse::<u8>().ok())
                .filter(|n| (2..=10).contains(n))
                .unwrap_or(0),
        };
        Order(code)
    }

    fn activation(name: &str) -> Activation {
        Activation(match name {
            "CollisionInducedDissociation" => 1,
            "MultiPhotonDissociation" => 2,
            "ElectronCaptureDissociation" => 3,
            "PQD" => 4,
            "ElectronTransferDissociation" => 5,
            "HigherEnergyCollisionalDissociation" => 6,
            "Any" => 7,
            "SAactivation" => 8,
            "ProtonTransferReaction" => 9,
            "NegativeElectronTransferDissociation" => 10,
            "NegativeProtonTransferReaction" => 11,
            "UltraVioletPhotoDissociation" => 12,
            "ElectronInducedDissociation" => 13,
            "ElectronEnergy" => 14,
            "Infrared" => 15,
            _ => 0,
        })
    }

    fn reaction(field: &str) -> Reaction {
        let parts: Vec<&str> = field.split('|').collect();
        Reaction {
            mass: parts[0].parse().expect("reaction mass"),
            activation: activation(parts[1]),
            unique: parts[2].parse().expect("unique mass index"),
        }
    }

    fn rows() -> Vec<Row> {
        FIXTURE
            .lines()
            .skip(1)
            .filter(|l| !l.is_empty())
            .map(|line| {
                let f: Vec<&str> = line.split('\t').collect();
                assert_eq!(f.len(), 7, "{line}");
                Row {
                    file: f[0].to_string(),
                    instrument: f[1].to_string(),
                    scan: f[2].parse().expect("scan number"),
                    filter: ScanFilter {
                        order: order(f[3]),
                        precision: f[4].parse().expect("mass precision"),
                        reactions: f[5]
                            .split(';')
                            .filter(|r| !r.is_empty())
                            .map(reaction)
                            .collect(),
                    },
                    text: f[6].to_string(),
                }
            })
            .collect()
    }

    fn row(file: &str, scan: u32) -> Row {
        rows()
            .into_iter()
            .find(|r| r.file == file && r.scan == scan)
            .unwrap_or_else(|| panic!("{file} scan {scan} is not in the fixture"))
    }

    #[test]
    fn every_fixture_row_answers_as_its_filter_text() {
        let all = rows();
        let mut per_file: BTreeMap<(String, String), (usize, usize)> = BTreeMap::new();
        let mut first = Vec::new();
        for r in &all {
            let fields = (
                r.filter.last_reaction_mz(),
                r.filter.last_reaction_is_pqd(),
                r.filter.has_supplemental_collision(),
            );
            let text = (
                last_reaction_mz_text(&r.text),
                filter_last_reaction_is_pqd(&r.text),
                filter_has_supplemental_collision(&r.text),
            );
            let tally = per_file
                .entry((r.file.clone(), r.instrument.clone()))
                .or_default();
            tally.0 += 1;
            if fields != text {
                tally.1 += 1;
                if first.len() < 20 {
                    first.push(format!(
                        "{} scan {}: fields {fields:?}, text {text:?} ({})",
                        r.file, r.scan, r.text
                    ));
                }
            }
        }
        let table: Vec<String> = per_file
            .iter()
            .map(|((file, instrument), (n, bad))| format!("{file}\t{instrument}\t{n}\t{bad}"))
            .collect();
        println!("file\tinstrument\trows\tmismatches\n{}", table.join("\n"));
        assert_eq!(per_file.len(), 18);
        assert!(all.len() > 1800);
        assert!(first.is_empty(), "{}", first.join("\n"));
    }

    #[test]
    fn an_ms1_reaction_is_not_a_stage() {
        let r = row("f08", 1);
        assert_eq!(r.filter.reactions.len(), 1);
        assert_eq!(r.filter.last_reaction_mz(), None);
        assert!(!r.filter.has_supplemental_collision());
        let astral = row("f18", 1);
        assert_eq!(astral.filter.order, Order(1));
        assert_eq!(astral.filter.last_reaction_mz(), None);
    }

    #[test]
    fn an_ms2_precursor_is_its_mass_at_the_filter_precision() {
        let r = row("f08", 5);
        assert_eq!(r.filter.precision, 2);
        assert_eq!(r.filter.last_reaction_mz(), Some(392.96));
        let astral = row("f18", 2);
        assert_eq!(astral.filter.precision, 4);
        assert_eq!(astral.filter.last_reaction_mz(), Some(410.4365));
    }

    #[test]
    fn a_tie_at_the_filter_precision_goes_to_the_even_digit() {
        let ties: Vec<Row> = rows()
            .into_iter()
            .filter(|r| {
                r.filter.order.is_msn()
                    && r.filter.reactions.iter().any(|x| {
                        let scaled = x.mass * 10f64.powi(r.filter.precision + 1);
                        scaled.fract() == 0.0 && scaled % 10.0 == 5.0
                    })
            })
            .collect();
        assert!(!ties.is_empty());
        for r in ties {
            assert_eq!(
                r.filter.last_reaction_mz(),
                last_reaction_mz_text(&r.text),
                "{} scan {}",
                r.file,
                r.scan
            );
        }
    }

    #[test]
    fn an_sps_ms3_precursor_is_its_last_stage() {
        let r = row("f13", 6);
        assert_eq!(r.filter.order, Order(3));
        assert_eq!(r.filter.last_reaction_mz(), Some(505.0831));
        assert_eq!(r.filter.last_reaction(), vec![Activation::HCD]);
        assert!(!r.filter.has_supplemental_collision());
        assert!(!r.filter.last_reaction_is_pqd());
    }

    #[test]
    fn ethcd_is_a_collisional_stage_on_the_precursor_of_an_electron_stage() {
        let r = row("f05", 28);
        assert_eq!(r.filter.last_reaction_mz(), Some(551.4928));
        assert_eq!(
            r.filter.last_reaction(),
            vec![Activation::HCD, Activation::ETD]
        );
        assert!(r.filter.has_supplemental_collision());
        let ethcd: Vec<Row> = rows()
            .into_iter()
            .filter(|r| r.text.contains(" sa "))
            .collect();
        for file in ["f03", "f04", "f05"] {
            assert!(ethcd.iter().any(|r| r.file == file), "{file}");
        }
        assert!(ethcd.iter().all(|r| r.filter.has_supplemental_collision()));
    }

    #[test]
    fn etd_cid_and_hcd_alone_have_no_supplemental_collision() {
        let etd = rows()
            .into_iter()
            .filter(|r| r.filter.reactions.len() == 1 && r.filter.order.is_msn())
            .filter(|r| r.filter.reactions[0].activation == Activation::ETD)
            .collect::<Vec<_>>();
        assert!(etd.iter().any(|r| r.file == "f02") && etd.iter().any(|r| r.file == "f11"));
        assert!(etd.iter().all(|r| !r.filter.has_supplemental_collision()));
        let cid = row("f09", 2);
        assert_eq!(cid.filter.last_reaction(), vec![Activation::CID]);
        assert!(!cid.filter.has_supplemental_collision());
        assert!(!cid.filter.last_reaction_is_pqd());
    }

    #[test]
    fn a_pqd_last_reaction_is_pqd() {
        let pqd = ScanFilter {
            order: Order(2),
            precision: 2,
            reactions: vec![Reaction {
                mass: 445.1234,
                activation: Activation::PQD,
                unique: 0,
            }],
        };
        assert!(pqd.last_reaction_is_pqd());
        assert!(!ScanFilter::default().last_reaction_is_pqd());
        let ms1 = ScanFilter {
            order: Order(1),
            ..pqd.clone()
        };
        assert!(!ms1.last_reaction_is_pqd());
    }

    #[test]
    fn multiple_activations_of_one_mass_are_one_reaction() {
        let filter = ScanFilter {
            order: Order(2),
            precision: 2,
            reactions: vec![
                Reaction {
                    mass: 600.0,
                    activation: Activation::ETD,
                    unique: 0,
                },
                Reaction {
                    mass: 0.0,
                    activation: Activation::CID,
                    unique: 0,
                },
            ],
        };
        assert!(filter.has_supplemental_collision());
        assert_eq!(filter.last_reaction_mz(), Some(600.0));
    }

    #[test]
    fn a_negative_precision_keeps_the_stored_mass() {
        assert_eq!(at_precision(375.51283, -1), 375.51283);
        assert_eq!(at_precision(375.51283, 2), 375.51);
        assert_eq!(at_precision(375.51283, 4), 375.5128);
    }
}
