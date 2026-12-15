//! Activation methods: the EThcD/ETciD policy (label as EThcD, or as ETD with
//! `--ethcd-activation etd`) and the Thermo filter-string checks for supplemental activation
//! and PQD.

use super::cv::{CV_CID, CV_ETD, CV_HCD};

pub(crate) fn log_ethcd_once() {
    use std::sync::atomic::{AtomicBool, Ordering};
    static WARNED: AtomicBool = AtomicBool::new(false);
    if WARNED
        .compare_exchange(false, true, Ordering::Relaxed, Ordering::Relaxed)
        .is_ok()
    {
        if ethcd_as_etd() {
            log::info!(
                "EThcD/ETciD detected; --ethcd-activation etd is set, so these spectra \
                 stay classified as ETD (c/z stack active)."
            );
        } else {
            log::info!(
                "EThcD/ETciD detected (electron transfer + supplemental collisional \
                 activation); these spectra are labelled EThcD and scored with b/y and c/z \
                 ions. IN --glyco the c/z stack (c/z generation and scoring, the c/z \
                 truncation gate, the ETD DB fallback, --glyco-hcd-pair) runs only on ETD \
                 spectra; pass --ethcd-activation etd to label these spectra ETD."
            );
        }
    }
}

pub(super) fn activation_user_param_accession(name: &str) -> Option<&'static str> {
    match name.trim().to_ascii_lowercase().as_str() {
        "cid" | "collision-induced dissociation" => Some(CV_CID),
        "hcd" | "beam-type collision-induced dissociation" => Some(CV_HCD),
        "etd" | "electron transfer dissociation" => Some(CV_ETD),
        _ => None,
    }
}

pub fn filter_has_supplemental_collision(filter: &str) -> bool {
    let methods = last_reaction_methods(filter);
    let electron = methods
        .iter()
        .any(|m| matches!(m.as_str(), "etd" | "ecd" | "netd"));
    let collisional = methods.iter().any(|m| matches!(m.as_str(), "hcd" | "cid"));
    electron && collisional
}

/// Whether the last reaction of a Thermo scan filter (`ITMS + c NSI d Full ms2 445.12@pqd35.00
/// [110.00-1790.00]`) is pulsed-Q dissociation. The RawFileReader bridge reports such scans as
/// an unknown dissociation, so the filter is the only record of PQD in a .raw file.
pub fn filter_last_reaction_is_pqd(filter: &str) -> bool {
    last_reaction_methods(filter).iter().any(|m| m == "pqd")
}

/// The normalized collision energy of the last reaction of a Thermo scan filter
/// (`ITMS + c NSI d Full ms2 445.12@cid35.00 [120.00-2000.00]` gives 35). Thermo filters give
/// CID and HCD energies as normalized collision energy. None when the last reaction is not a
/// single `@cid` or `@hcd` activation (electron or supplemental activation, PQD) or names no
/// positive energy.
pub fn filter_collision_energy(filter: &str) -> Option<f64> {
    let reactions = last_reaction(filter);
    let [(method, energy)] = reactions.as_slice() else {
        return None;
    };
    if !matches!(method.as_str(), "cid" | "hcd") {
        return None;
    }
    energy.filter(|e| e.is_finite() && *e > 0.0)
}

/// The activation names, in lower case, of the last reaction of a Thermo scan filter: every
/// `@method` of the trailing `precursor@method...` tokens that share the last precursor; none
/// when the filter names no MSn stage or no reaction.
fn last_reaction_methods(filter: &str) -> Vec<String> {
    last_reaction(filter).into_iter().map(|(m, _)| m).collect()
}

/// The `(method, energy)` pairs of the last reaction of a Thermo scan filter, as
/// [`last_reaction_methods`] selects them; the energy is the number after the method name
/// (`cid35.00` gives 35), None when there is none.
fn last_reaction(filter: &str) -> Vec<(String, Option<f64>)> {
    let head = filter.split('[').next().unwrap_or("");
    let mut tokens = head.split_whitespace();
    if !tokens.any(|t| {
        let t = t.to_ascii_lowercase();
        t.len() > 2 && t.starts_with("ms") && t[2..].bytes().all(|b| b.is_ascii_digit())
    }) {
        return Vec::new();
    }
    let stages: Vec<&str> = tokens.filter(|t| t.contains('@')).collect();
    let Some(last) = stages.last() else {
        return Vec::new();
    };
    let precursor = |t: &str| t.split('@').next().unwrap_or("").to_string();
    let last_precursor = precursor(last);
    stages
        .iter()
        .rev()
        .take_while(|t| precursor(t) == last_precursor)
        .flat_map(|t| t.split('@').skip(1))
        .map(|a| {
            let name: String = a.chars().take_while(char::is_ascii_alphabetic).collect();
            let energy = a[name.len()..].parse::<f64>().ok();
            (name.to_ascii_lowercase(), energy)
        })
        .collect()
}

static ETHCD_AS_ETD: std::sync::OnceLock<bool> = std::sync::OnceLock::new();

static ETHCD_POLICY_READ: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

pub fn init_ethcd_as_etd(as_etd: bool) {
    debug_assert!(
        !ETHCD_POLICY_READ.load(std::sync::atomic::Ordering::Relaxed) || !as_etd,
        "init_ethcd_as_etd(true) called after the policy was already read: every \
         spectrum read before this point was labelled under the default (EThcD)"
    );
    let _ = ETHCD_AS_ETD.set(as_etd);
}

#[inline]
pub fn ethcd_as_etd_policy() -> bool {
    ethcd_as_etd()
}

#[inline]
pub(super) fn ethcd_as_etd() -> bool {
    ETHCD_POLICY_READ.store(true, std::sync::atomic::Ordering::Relaxed);
    *ETHCD_AS_ETD.get().unwrap_or(&false)
}
