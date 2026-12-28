pub const ISOTOPE_SPACING: f64 = model::mass::ISOTOPE;
pub const PROTON: f64 = model::mass::PROTON;

pub const MAX_STUBS: usize = model::crosslinkers::MAX_STUBS;
pub const N_FORMS: usize = MAX_STUBS + 1;

#[derive(Debug, Clone, PartialEq)]
pub struct Stub {
    pub name: String,
    pub mass: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Cleavage {
    pub stubs: Vec<Stub>,
    pub doublets: Vec<(usize, usize)>,
}

impl Cleavage {
    pub fn doublet_delta(&self, k: usize) -> f64 {
        let (l, h) = self.doublets[k];
        self.stubs[h].mass - self.stubs[l].mass
    }

    pub fn doublet_light(&self, k: usize) -> f64 {
        self.stubs[self.doublets[k].0].mass
    }

    pub fn stub_masses(&self) -> impl Iterator<Item = f64> + '_ {
        self.stubs.iter().map(|s| s.mass)
    }

    pub fn with_heavy_shift(&self, shift: f64) -> Cleavage {
        let mut c = self.clone();
        let mut heavy: Vec<usize> = c.doublets.iter().map(|d| d.1).collect();
        heavy.sort_unstable();
        heavy.dedup();
        for h in heavy {
            c.stubs[h].mass += shift;
        }
        c
    }
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct LinkEnd {
    pub residues: Vec<u8>,
    pub protein_n_term: bool,
    pub peptide_n_term: bool,
    pub protein_c_term: bool,
}

impl LinkEnd {
    pub fn reacts_with(&self, r: u8) -> bool {
        self.residues.contains(&r)
    }

    /// Whether `r` is a serine, threonine or tyrosine of an amine-selective end, which links them
    /// less readily than a lysine or an N-terminus.
    pub fn is_secondary(&self, r: u8) -> bool {
        matches!(r, b'S' | b'T' | b'Y') && self.reacts_with(b'K') && !self.reacts_with(b'G')
    }

    pub fn describe(&self) -> String {
        let mut parts: Vec<String> = self
            .residues
            .iter()
            .map(|&r| (r as char).to_string())
            .collect();
        if self.peptide_n_term {
            parts.push("N-term".into());
        }
        if self.protein_n_term {
            parts.push("Protein N-term".into());
        }
        if self.protein_c_term {
            parts.push("Protein C-term".into());
        }
        parts.join(", ")
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct Monolink {
    pub name: String,
    pub accession: Option<String>,
    pub mass: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Crosslinker {
    pub name: String,
    pub accession: Option<String>,
    pub intact: f64,
    /// The element counts of the intact link, for the isotope envelope of a cross-linked pair;
    /// `None` for a reagent that is defined by a mass alone.
    pub composition: Option<model::crosslinkers::Elements>,
    pub cleavage: Option<Cleavage>,
    pub ends: [LinkEnd; 2],
    pub monolinks: Vec<Monolink>,
    /// The reagent this one is an isotope-labelled form of (`DSS` for `DSS-d12`); `None` for a
    /// reagent that is not a labelled form. Once the linkers of a search are declared
    /// (`crate::spec::resolve_label_of`), it is the name of the declared linker it is a form
    /// of, when one is declared; otherwise it is the name the reagent table gives that reagent,
    /// or the name as written when the table does not hold it.
    pub label_of: Option<String>,
    /// The other names of the reagent (`BS3` for `DSS`), from the reagent table or the custom
    /// entry, by which a labelled form may name it.
    pub aliases: Vec<String>,
    /// The XLMOD accessions of the reagent, by which a labelled form may name it.
    pub xlmod: Vec<String>,
}

impl Crosslinker {
    pub fn dsso() -> Self {
        crate::spec::XlDecl::parse("DSSO")
            .and_then(|d| d.resolve(model::unimod::bundled()))
            .expect("DSSO resolves from the bundled UNIMOD table")
    }

    pub fn is_homobifunctional(&self) -> bool {
        self.ends[0] == self.ends[1]
    }

    pub fn reacts_with(&self, r: u8) -> bool {
        self.ends.iter().any(|e| e.reacts_with(r))
    }

    pub fn n_term(&self) -> bool {
        self.ends
            .iter()
            .any(|e| e.protein_n_term || e.peptide_n_term)
    }

    pub fn forms(&self) -> impl Iterator<Item = LinkForm> {
        let n = self.cleavage.as_ref().map_or(0, |c| c.stubs.len());
        (0..n as u8)
            .map(LinkForm::Stub)
            .chain(std::iter::once(LinkForm::Intact))
    }

    pub fn form_name(&self, form: LinkForm) -> &str {
        match form {
            LinkForm::Intact => "intact",
            LinkForm::Stub(k) => self
                .cleavage
                .as_ref()
                .and_then(|c| c.stubs.get(k as usize))
                .map_or("stub", |s| s.name.as_str()),
        }
    }

    /// Whether `name` is this linker's name, one of its aliases or one of its XLMOD
    /// accessions, ignoring case.
    pub fn answers_to(&self, name: &str) -> bool {
        let n = name.trim();
        self.identifiers().any(|a| a.eq_ignore_ascii_case(n))
    }

    /// The linker's name, its aliases and its XLMOD accessions.
    pub fn identifiers(&self) -> impl Iterator<Item = &str> {
        std::iter::once(&self.name)
            .chain(&self.aliases)
            .chain(&self.xlmod)
            .map(String::as_str)
    }

    /// The reagents of the bundled reagent table that the linker's name, one of its aliases or
    /// one of its XLMOD accessions names.
    pub fn bundled_reagents(
        &self,
    ) -> impl Iterator<Item = &'static model::crosslinkers::Reagent> + '_ {
        let table = model::crosslinkers::bundled();
        self.identifiers()
            .filter_map(move |n| table.find(n).or_else(|| table.find_xlmod(n)))
    }

    pub fn describe_sites(&self) -> String {
        if self.is_homobifunctional() {
            self.ends[0].describe()
        } else {
            format!("{} / {}", self.ends[0].describe(), self.ends[1].describe())
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum LinkForm {
    Stub(u8),
    Intact,
}

impl LinkForm {
    pub fn index(self) -> usize {
        match self {
            LinkForm::Stub(k) => k as usize,
            LinkForm::Intact => MAX_STUBS,
        }
    }

    pub fn delta(self, linker: &Crosslinker, partner_mass: f64) -> Option<f64> {
        match self {
            LinkForm::Intact => Some(partner_mass + linker.intact),
            LinkForm::Stub(k) => linker
                .cleavage
                .as_ref()
                .and_then(|c| c.stubs.get(k as usize))
                .map(|s| s.mass),
        }
    }
}

pub fn crosslink_mass(linker: &Crosslinker, a: f64, b: f64) -> f64 {
    a + b + linker.intact
}

/// The reagent family of a linker: the light reagent it is an isotope-labelled form of, else its
/// own name. On the linkers of one search it is the name of a declared linker wherever one is
/// the light form (`crate::spec::resolve_label_of`).
pub fn family(linker: &Crosslinker) -> &str {
    linker.label_of.as_deref().unwrap_or(&linker.name)
}

/// The linkers of one reagent family: indices into the declared list, lightest intact first.
#[derive(Debug, Clone, PartialEq)]
pub struct LabelFamily {
    /// The light reagent the members are forms of, as [`family`] names it for the first member.
    pub name: String,
    /// Indices into the declared linkers, sorted by intact mass ascending, ties by name.
    pub members: Vec<usize>,
}

/// Every family with two or more forms among `linkers`, matched by [`family`] ignoring case:
/// a light reagent and its isotope-labelled forms, or two labelled forms of one light reagent.
/// Families are listed in the order their first declared member appears.
pub fn label_families(linkers: &[Crosslinker]) -> Vec<LabelFamily> {
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for (i, linker) in linkers.iter().enumerate() {
        match groups
            .iter_mut()
            .find(|g| family(&linkers[g[0]]).eq_ignore_ascii_case(family(linker)))
        {
            Some(g) => g.push(i),
            None => groups.push(vec![i]),
        }
    }
    groups
        .into_iter()
        .filter(|g| g.len() >= 2)
        .map(|mut members| {
            members.sort_by(|&a, &b| {
                linkers[a]
                    .intact
                    .total_cmp(&linkers[b].intact)
                    .then_with(|| linkers[a].name.cmp(&linkers[b].name))
            });
            LabelFamily {
                name: family(&linkers[members[0]]).to_string(),
                members,
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    const H2O: f64 = 18.010_565;

    #[test]
    fn dsso_stubs_add_up_to_the_intact_linker() {
        let x = Crosslinker::dsso();
        let c = x.cleavage.as_ref().unwrap();
        let m: Vec<f64> = c.stub_masses().collect();
        assert!((m[0] + m[2] - x.intact).abs() < 1e-5);
        assert!((m[2] - H2O - m[1]).abs() < 1e-5);
        assert_eq!(c.doublets, vec![(0, 1)]);
        assert!((c.doublet_delta(0) - 31.972_07).abs() < 1e-4);
        assert!((c.doublet_light(0) - 54.010_565).abs() < 1e-9);
    }

    #[test]
    fn linkers_of_one_reagent_family_are_found_with_or_without_the_light_form() {
        let resolve = |spec: &str| -> Vec<Crosslinker> {
            spec.split(';')
                .map(|s| {
                    crate::spec::XlDecl::parse(s)
                        .and_then(|d| d.resolve(model::unimod::bundled()))
                        .unwrap()
                })
                .collect()
        };
        let named = |spec: &str| -> Vec<(String, Vec<String>)> {
            let set = resolve(spec);
            label_families(&set)
                .into_iter()
                .map(|f| {
                    let names = f.members.iter().map(|&i| set[i].name.clone()).collect();
                    (f.name, names)
                })
                .collect()
        };
        let one = |name: &str, members: &[&str]| -> Vec<(String, Vec<String>)> {
            vec![(
                name.to_string(),
                members.iter().map(|m| m.to_string()).collect(),
            )]
        };
        assert_eq!(named("BS3; BS3-d4"), one("DSS", &["DSS", "DSS-d4"]));
        assert_eq!(named("BS3-d12; BS3"), one("DSS", &["DSS", "DSS-d12"]));
        assert_eq!(named("BS3-d4; BS3-d12"), one("DSS", &["DSS-d4", "DSS-d12"]));
        assert_eq!(named("DSSO; BS3-d12; BS3"), one("DSS", &["DSS", "DSS-d12"]));
        assert_eq!(named("DSS; DSS-d4; DSSO"), one("DSS", &["DSS", "DSS-d4"]));
        assert_eq!(
            named("BS2G-d4; DSS; BS2G; DSS-d4"),
            [
                one("BS2G", &["BS2G", "BS2G-d4"]),
                one("DSS", &["DSS", "DSS-d4"])
            ]
            .concat()
        );
        assert_eq!(
            label_families(&resolve("DSS; DSS-d4; BS2G; BS2G-d4"))
                .iter()
                .map(|f| (f.name.as_str(), f.members.clone()))
                .collect::<Vec<_>>(),
            [("DSS", vec![0, 1]), ("BS2G", vec![2, 3])]
        );
        assert_eq!(
            label_families(&resolve("DSS; DSS-d4; DSSO"))[0].members,
            vec![0, 1]
        );
        assert_eq!(
            label_families(&resolve("BS3-d12; BS3"))[0].members,
            vec![1, 0]
        );
        assert!(named("DSSO; DSBU").is_empty());
        assert!(named("DSS-d4; BS2G").is_empty());
        assert!(named("BS2G-d4; DSS").is_empty());
        assert!(named("DSS-d12").is_empty());
        assert_eq!(named("DSA-13C6; DSA"), one("DSA", &["DSA", "DSA-13C6"]));
        assert_eq!(named("DSA; DSA-13C6"), one("DSA", &["DSA", "DSA-13C6"]));
        let heavy = resolve("DSS-d4").remove(0);
        let light = resolve("DSS").remove(0);
        assert!((heavy.intact - light.intact - 4.025_107).abs() < 1e-5);
        assert_eq!(
            heavy.composition.map(|e| e.natural()),
            light.composition.map(|e| e.natural())
        );
    }

    #[test]
    fn family_members_of_equal_mass_sort_by_name_and_family_names_ignore_case() {
        let light = crate::spec::XlDecl::parse("DSS")
            .and_then(|d| d.resolve(model::unimod::bundled()))
            .unwrap();
        let heavy = crate::spec::XlDecl::parse("DSS-d4")
            .and_then(|d| d.resolve(model::unimod::bundled()))
            .unwrap();
        let twin = Crosslinker {
            name: "DSS-a".to_string(),
            label_of: Some("dss".to_string()),
            ..heavy.clone()
        };
        let set = vec![heavy, twin, light];
        assert_eq!(
            label_families(&set),
            vec![LabelFamily {
                name: "DSS".to_string(),
                members: vec![2, 1, 0],
            }]
        );
    }

    #[test]
    fn dsso_keeps_the_constants_of_the_first_search() {
        let x = Crosslinker::dsso();
        let c = x.cleavage.as_ref().unwrap();
        assert_eq!(x.intact, 158.003_765);
        let m: Vec<f64> = c.stub_masses().collect();
        assert_eq!(m, vec![54.010_565, 85.982_635, 103.993_200]);
        let names: Vec<&str> = c.stubs.iter().map(|s| s.name.as_str()).collect();
        assert_eq!(names, ["alkene", "thiol", "sulfenic"]);
        assert_eq!(x.ends[0].residues, b"K");
        assert!(x.ends[0].protein_n_term && !x.ends[0].protein_c_term);
        assert!(!x.ends[0].peptide_n_term);
        assert!(x.is_homobifunctional());
    }

    #[test]
    fn forms_are_the_stubs_then_intact() {
        let x = Crosslinker::dsso();
        let f: Vec<LinkForm> = x.forms().collect();
        assert_eq!(
            f,
            vec![
                LinkForm::Stub(0),
                LinkForm::Stub(1),
                LinkForm::Stub(2),
                LinkForm::Intact
            ]
        );
        assert_eq!(x.form_name(LinkForm::Stub(1)), "thiol");
        assert_eq!(LinkForm::Intact.index(), MAX_STUBS);
        let mut y = x.clone();
        y.cleavage = None;
        assert_eq!(y.forms().collect::<Vec<_>>(), vec![LinkForm::Intact]);
        assert_eq!(LinkForm::Stub(0).delta(&y, 0.0), None);
    }

    #[test]
    fn intact_form_carries_the_partner() {
        let x = Crosslinker::dsso();
        assert!((LinkForm::Intact.delta(&x, 1000.0).unwrap() - 1_158.003_765).abs() < 1e-9);
        assert!((LinkForm::Stub(0).delta(&x, 1000.0).unwrap() - 54.010_565).abs() < 1e-9);
        assert!((crosslink_mass(&x, 1000.0, 2000.0) - 3_158.003_765).abs() < 1e-9);
    }

    #[test]
    fn heavy_shift_moves_only_the_heavy_doublet_stub() {
        let c = Crosslinker::dsso().cleavage.unwrap();
        let s = c.with_heavy_shift(5.0);
        assert_eq!(s.stubs[0].mass, c.stubs[0].mass);
        assert!((s.stubs[1].mass - c.stubs[1].mass - 5.0).abs() < 1e-12);
        assert_eq!(s.stubs[2].mass, c.stubs[2].mass);
    }
}
