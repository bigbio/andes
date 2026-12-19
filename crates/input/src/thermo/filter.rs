//! The parts of a Thermo scan filter andes reads, as fields: the reactions with their precursor
//! mass and activation. They answer what the filter text was parsed for (the MS3 precursor,
//! PQD, supplemental collisional activation) without building the text for every scan.

/// The activation of one reaction of a scan filter, as the shim codes it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Activation(pub u8);

impl Activation {
    pub(crate) const CID: Self = Self(1);
    pub(crate) const HCD: Self = Self(2);
    pub(crate) const ETD: Self = Self(3);
    pub(crate) const ECD: Self = Self(4);
    pub(crate) const NETD: Self = Self(5);
    pub(crate) const PQD: Self = Self(6);
    /// A reaction with no named activation: the filter text gives only its mass.
    pub(crate) const NONE: Self = Self(7);

    fn is_electron(self) -> bool {
        matches!(self, Self::ETD | Self::ECD | Self::NETD)
    }

    fn is_collisional(self) -> bool {
        matches!(self, Self::HCD | Self::CID)
    }
}

/// One reaction of a scan filter.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Reaction {
    /// The precursor mass at the filter's mass precision, as the filter text writes it.
    pub mz: f64,
    pub activation: Activation,
    /// A further activation of the reaction before it (`600.00@etd25.00@hcd20.00`).
    pub multiple: bool,
}

/// The scan filter fields of one scan.
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct ScanFilter {
    /// The filter text names an MSn stage (`ms2`, `ms3`, ...).
    pub msn: bool,
    /// The filter text ends its reactions with an `mpd@` or `ecd@` token.
    pub trailing_activation: bool,
    /// The reactions the filter text writes, in order.
    pub reactions: Vec<Reaction>,
}

/// One `precursor@activation...` token of the filter text: its precursor mass (none when the
/// token starts with `@`) and its activations (none when the token has no `@`).
struct Token {
    mz: Option<f64>,
    activations: Vec<Activation>,
}

impl ScanFilter {
    /// The reaction tokens of the filter text: a reaction with no named activation is a bare
    /// mass, a further activation joins the token before it, any other reaction starts a token.
    fn tokens(&self) -> Vec<Token> {
        let mut tokens: Vec<Token> = Vec::new();
        for r in &self.reactions {
            if r.activation == Activation::NONE {
                tokens.push(Token {
                    mz: Some(r.mz),
                    activations: Vec::new(),
                });
            } else if r.multiple {
                match tokens.last_mut() {
                    Some(last) => last.activations.push(r.activation),
                    None => tokens.push(Token {
                        mz: None,
                        activations: vec![r.activation],
                    }),
                }
            } else {
                tokens.push(Token {
                    mz: Some(r.mz),
                    activations: vec![r.activation],
                });
            }
        }
        tokens
    }

    /// The precursor m/z of the last reaction: the ion an MS3 scan fragments (its first
    /// reaction is its MS2 precursor). The field form of [`last_reaction_mz_text`].
    pub(crate) fn last_reaction_mz(&self) -> Option<f64> {
        self.tokens()
            .iter()
            .rev()
            .filter(|t| !t.activations.is_empty())
            .filter_map(|t| t.mz)
            .find(|mz| mz.is_finite() && *mz > 0.0)
    }

    /// The activations of the last reaction: those of the trailing tokens that share the last
    /// token's precursor. None when the filter names no MSn stage; none either when the
    /// reactions end with an `mpd@`/`ecd@` token, which names no activation.
    fn last_reaction(&self) -> Vec<Activation> {
        if !self.msn || self.trailing_activation {
            return Vec::new();
        }
        let tokens = self.tokens();
        let stages: Vec<&Token> = tokens
            .iter()
            .filter(|t| !t.activations.is_empty())
            .collect();
        let Some(last) = stages.last() else {
            return Vec::new();
        };
        stages
            .iter()
            .rev()
            .take_while(|t| t.mz == last.mz)
            .flat_map(|t| t.activations.iter().copied())
            .collect()
    }

    /// The last reaction is pulsed-Q dissociation. The field form of
    /// [`crate::mzml::filter_last_reaction_is_pqd`].
    pub(crate) fn last_reaction_is_pqd(&self) -> bool {
        self.last_reaction().contains(&Activation::PQD)
    }

    /// The last reaction combines electron and collisional activation. The field form of
    /// [`crate::mzml::filter_has_supplemental_collision`].
    pub(crate) fn has_supplemental_collision(&self) -> bool {
        let activations = self.last_reaction();
        activations.iter().any(|a| a.is_electron())
            && activations.iter().any(|a| a.is_collisional())
    }
}

/// The precursor m/z of the last reaction in a scan filter text: `375.5128` in
/// `ITMS + c NSI r d Full ms3 405.5227@cid25.00 375.5128@cid35.00 [99.0000-1137.0000]`.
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

    fn reaction(mz: f64, activation: Activation) -> Reaction {
        Reaction {
            mz,
            activation,
            multiple: false,
        }
    }

    fn joined(mz: f64, activation: Activation) -> Reaction {
        Reaction {
            mz,
            activation,
            multiple: true,
        }
    }

    fn msn(reactions: Vec<Reaction>) -> ScanFilter {
        ScanFilter {
            msn: true,
            trailing_activation: false,
            reactions,
        }
    }

    /// Filter texts with the fields the shim gives for them.
    fn cases() -> Vec<(&'static str, ScanFilter)> {
        use Activation as A;
        vec![
            (
                "ITMS + c NSI cv=-75.00 r d Full ms3 405.5227@cid25.00 375.5128@cid35.00 \
                 [99.0000-1137.0000]",
                msn(vec![reaction(405.5227, A::CID), reaction(375.5128, A::CID)]),
            ),
            (
                "FTMS + p NSI d Full ms2 784.37@hcd28.00 [120.00-2000.00]",
                msn(vec![reaction(784.37, A::HCD)]),
            ),
            (
                "FTMS + p NSI Full ms [375.0000-1600.0000]",
                ScanFilter::default(),
            ),
            (
                "ITMS + c NSI d w Full ms2 445.12@pqd35.00 [110.00-1790.00]",
                msn(vec![reaction(445.12, A::PQD)]),
            ),
            (
                "ITMS + c NSI d Full ms2 445.12@cid35.00 [120.00-2000.00]",
                msn(vec![reaction(445.12, A::CID)]),
            ),
            (
                "FTMS + p NSI d Full ms2 600.00@etd25.00@hcd20.00 [120.00-2000.00]",
                msn(vec![reaction(600.0, A::ETD), joined(600.0, A::HCD)]),
            ),
            (
                "ITMS + c NSI d Full ms2 600.00@etd25.00@cid15.00 [120.00-2000.00]",
                msn(vec![reaction(600.0, A::ETD), joined(600.0, A::CID)]),
            ),
            (
                "FTMS + p NSI d Full ms2 600.00@etd25.00 [120.00-2000.00]",
                msn(vec![reaction(600.0, A::ETD)]),
            ),
            (
                "FTMS + p NSI d sa Full ms2 600.00@etd25.00 [120.00-2000.00]",
                msn(vec![reaction(600.0, A::ETD)]),
            ),
            (
                "FTMS + c NSI d Full ms3 600.00@etd25.00 650.00@hcd30.00 [120.00-2000.00]",
                msn(vec![reaction(600.0, A::ETD), reaction(650.0, A::HCD)]),
            ),
            (
                "FTMS + c NSI d Full ms3 600.00@hcd30.00 600.00@etd25.00 [120.00-2000.00]",
                msn(vec![reaction(600.0, A::HCD), reaction(600.0, A::ETD)]),
            ),
            (
                "FTMS + p NSI d Full ms2 600.00@netd25.00@hcd10.00 [120.00-2000.00]",
                msn(vec![reaction(600.0, A::NETD), joined(600.0, A::HCD)]),
            ),
            (
                "FTMS + p NSI d Full ms2 600.00@ecd25.00@cid10.00 [120.00-2000.00]",
                msn(vec![reaction(600.0, A::ECD), joined(600.0, A::CID)]),
            ),
            (
                "FTMS + p NSI d Full ms3 500.00 600.00@pqd25.00 [120.00-2000.00]",
                msn(vec![reaction(500.0, A::NONE), reaction(600.0, A::PQD)]),
            ),
            (
                "FTMS + p NSI d Full ms2 500.00@etd25.00 [120.00-2000.00]",
                msn(vec![reaction(500.0, A::NONE), joined(500.0, A::ETD)]),
            ),
            (
                "FTMS + p NSI d Full ms2 @etd25.00 [120.00-2000.00]",
                msn(vec![joined(500.0, A::ETD)]),
            ),
            (
                "FTMS + p NSI d Full ms2 600.00@etd25.00@hcd20.00 ecd@25.00 [120.00-2000.00]",
                ScanFilter {
                    trailing_activation: true,
                    ..msn(vec![reaction(600.0, A::ETD), joined(600.0, A::HCD)])
                },
            ),
            (
                "FTMS + p NSI d Full pr 600.00@pqd25.00 [120.00-2000.00]",
                ScanFilter {
                    msn: false,
                    ..msn(vec![reaction(600.0, A::PQD)])
                },
            ),
            (
                "ITMS + c NSI d Full ms3 0.00@cid25.00 375.51@cid35.00 [99.00-1137.00]",
                msn(vec![reaction(0.0, A::CID), reaction(375.51, A::CID)]),
            ),
            (
                "ITMS + c NSI d Full ms3 375.51@cid25.00 0.00@cid35.00 [99.00-1137.00]",
                msn(vec![reaction(375.51, A::CID), reaction(0.0, A::CID)]),
            ),
            (
                "FTMS + p NSI d Full ms2 600.00@uvpd25.00 [120.00-2000.00]",
                msn(vec![reaction(600.0, Activation(0))]),
            ),
        ]
    }

    #[test]
    fn the_filter_fields_answer_as_the_filter_text() {
        for (text, filter) in cases() {
            assert_eq!(
                filter.last_reaction_mz(),
                last_reaction_mz_text(text),
                "MS3 precursor of {text}"
            );
            assert_eq!(
                filter.last_reaction_is_pqd(),
                filter_last_reaction_is_pqd(text),
                "PQD of {text}"
            );
            assert_eq!(
                filter.has_supplemental_collision(),
                filter_has_supplemental_collision(text),
                "supplemental collision of {text}"
            );
        }
    }

    #[test]
    fn an_ms3_precursor_is_the_last_reaction_of_its_filter() {
        let (_, ms3) = &cases()[0];
        assert_eq!(ms3.last_reaction_mz(), Some(375.5128));
        assert_eq!(
            last_reaction_mz_text(
                "ITMS + c NSI cv=-75.00 r d Full ms3 405.5227@cid25.00 375.5128@cid35.00 \
                 [99.0000-1137.0000]"
            ),
            Some(375.5128)
        );
        assert_eq!(ScanFilter::default().last_reaction_mz(), None);
    }

    #[test]
    fn pqd_and_supplemental_collision_come_from_the_last_reaction() {
        let all = cases();
        assert!(all[3].1.last_reaction_is_pqd());
        assert!(!all[4].1.last_reaction_is_pqd());
        assert!(all[5].1.has_supplemental_collision());
        assert!(!all[7].1.has_supplemental_collision());
        assert!(!all[9].1.has_supplemental_collision());
        assert!(all[10].1.has_supplemental_collision());
        assert!(!all[16].1.has_supplemental_collision());
        assert!(!all[17].1.last_reaction_is_pqd());
    }
}
