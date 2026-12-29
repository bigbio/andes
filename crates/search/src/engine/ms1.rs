//! The DIA MS1 scans a `PreparedSearch` keeps for its MS1 gate, and the precursor checks on them.

use std::cell::Cell;

use model::mass::PROTON;
use smallvec::SmallVec;

use super::{DIA_MS1_GATE_SCANS, PreparedSearch};

/// Mean number of peaks per bin of [`Ms1MzBins`]: a lookup then searches about two cache
/// lines of peaks. It sets only speed and the index size (4 bytes per bin).
const PEAKS_PER_BIN: usize = 16;

/// Equal-width m/z bins over one MS1 scan's sorted peaks with the first peak index at or above
/// each bin's lower edge, so a lookup searches only the peaks of one bin. The width follows
/// the scan's own peak density. `starts` is empty when the peaks are not finite and sorted, or
/// too few to bin. `sorted` records whether the peaks are sorted by finite m/z, which the
/// per-spectrum gate needs (it holds for scans too small to bin).
#[derive(Debug, Default)]
pub(super) struct Ms1MzBins {
    first: f64,
    width: f64,
    starts: Vec<u32>,
    sorted: bool,
}

impl Ms1MzBins {
    pub(super) fn new(peaks: &[(f64, f32)]) -> Self {
        let sorted =
            peaks.iter().all(|p| p.0.is_finite()) && peaks.windows(2).all(|w| w[0].0 <= w[1].0);
        let mut bins = Self {
            sorted,
            ..Self::default()
        };
        let (Some(a), Some(b)) = (peaks.first(), peaks.last()) else {
            return bins;
        };
        let n = peaks.len() / PEAKS_PER_BIN;
        let width = (b.0 - a.0) / n as f64;
        if !sorted
            || u32::try_from(peaks.len()).is_err()
            || n < 2
            || !width.is_finite()
            || width <= 0.0
        {
            return bins;
        }
        bins.first = a.0;
        bins.width = width;
        bins.starts = (0..=n + 1)
            .map(|k| peaks.partition_point(|p| p.0 < bins.edge(k)) as u32)
            .collect();
        bins
    }

    /// Whether the scan's peaks are sorted by finite m/z.
    pub(super) fn sorted(&self) -> bool {
        self.sorted
    }

    #[inline]
    fn edge(&self, k: usize) -> f64 {
        self.first + k as f64 * self.width
    }

    /// `peaks.partition_point(|p| p.0 < x)`, for the `peaks` this index was built from.
    #[inline]
    pub(super) fn lower_bound(&self, peaks: &[(f64, f32)], x: f64) -> usize {
        let Some(last) = self.starts.len().checked_sub(1) else {
            return peaks.partition_point(|p| p.0 < x);
        };
        if x.is_nan() || x <= self.first {
            return 0;
        }
        if x >= self.edge(last) {
            let lo = self.starts[last] as usize;
            return lo + peaks[lo..].partition_point(|p| p.0 < x);
        }
        let mut k = (((x - self.first) / self.width) as usize).min(last - 1);
        while k > 0 && self.edge(k) > x {
            k -= 1;
        }
        while self.edge(k + 1) <= x {
            k += 1;
        }
        let (lo, hi) = (self.starts[k] as usize, self.starts[k + 1] as usize);
        lo + peaks[lo..hi].partition_point(|p| p.0 < x)
    }
}

thread_local! {
    static GATE_MZ: Cell<Vec<f64>> = const { Cell::new(Vec::new()) };
}

/// The DIA MS1 gate of one spectrum. `Peaks` holds, sorted, the m/z of the gate-scan peaks that
/// a candidate of the spectrum can match: the peaks inside the m/z range of its isolation
/// windows widened by twice the gate tolerance, and, when the spectrum has a mobility slice, on
/// scans with per-peak mobility only the peaks inside the slice. A query is then one binary
/// search over these few peaks instead of one search per gate scan over the whole scan.
/// `Scans` keeps the per-scan search for gate scans whose peaks are not sorted by finite m/z.
pub(super) enum DiaMs1Gate {
    Peaks(Vec<f64>),
    Scans(std::ops::Range<usize>, Option<(f32, f32)>),
}

impl Drop for DiaMs1Gate {
    fn drop(&mut self) {
        if let Self::Peaks(mz) = self {
            let mz = std::mem::take(mz);
            let _ = GATE_MZ.try_with(|buffer| buffer.set(mz));
        }
    }
}

impl<'a> PreparedSearch<'a> {
    pub fn set_dia_ms1(&mut self, mut scans: Vec<model::scan::Ms1Scan>) {
        scans.retain(|s| s.rt.is_finite());
        scans.sort_by(|a, b| a.rt.total_cmp(&b.rt));
        self.dia_ms1_by_voltage.clear();
        for (k, s) in scans.iter().enumerate() {
            let Some(cv) = s.faims_cv else { continue };
            match self.dia_ms1_by_voltage.iter_mut().find(|(v, _)| *v == cv) {
                Some((_, at_voltage)) => at_voltage.push(k),
                None => self.dia_ms1_by_voltage.push((cv, vec![k])),
            }
        }
        self.dia_ms1 = scans;
        self.index_dia_ms1();
    }

    fn index_dia_ms1(&mut self) {
        self.dia_ms1_bins = self
            .dia_ms1
            .iter()
            .map(|s| Ms1MzBins::new(&s.peaks))
            .collect();
    }

    /// The index of the first peak of scan `k` at or above m/z `x`.
    #[inline]
    fn ms1_lower_bound(&self, k: usize, x: f64) -> usize {
        let peaks = &self.dia_ms1[k].peaks;
        match self.dia_ms1_bins.get(k) {
            Some(bins) => bins.lower_bound(peaks, x),
            None => peaks.partition_point(|p| p.0 < x),
        }
    }

    /// The MS1 gate of `spec`, whose candidates are matched at charge `z` within neutral masses
    /// `lo..=hi` for each `(z, lo, hi)` of `windows`, at `tol_ppm` and in mobility slice `k0`;
    /// `None` when the spectrum has no gate scans.
    pub(super) fn dia_ms1_gate(
        &self,
        rt: Option<f64>,
        windows: &[(u8, f64, f64)],
        tol_ppm: f64,
        k0: Option<(f32, f32)>,
    ) -> Option<DiaMs1Gate> {
        let scans = self.dia_ms1_scans(rt)?;
        if !self
            .dia_ms1_bins
            .get(scans.clone())
            .is_some_and(|bins| bins.iter().all(Ms1MzBins::sorted))
        {
            return Some(DiaMs1Gate::Scans(scans, k0));
        }
        let (lo, hi) = windows.iter().fold(
            (f64::INFINITY, f64::NEG_INFINITY),
            |(a, b), &(z, lo, hi)| {
                let z = f64::from(z);
                (a.min(lo / z + PROTON), b.max(hi / z + PROTON))
            },
        );
        let widen = 2.0 * tol_ppm * 1e-6;
        let (lo, hi) = (lo * (1.0 - widen), hi * (1.0 + widen));
        let mut mz = GATE_MZ.take();
        mz.clear();
        for k in scans {
            let s = &self.dia_ms1[k];
            let a = self.ms1_lower_bound(k, lo);
            let b = a + s.peaks[a..].partition_point(|p| p.0 <= hi);
            match k0 {
                Some((klo, khi)) if s.mobility.len() == s.peaks.len() => mz.extend(
                    s.peaks[a..b]
                        .iter()
                        .zip(&s.mobility[a..b])
                        .filter(|(_, &m)| m >= klo && m <= khi)
                        .map(|(p, _)| p.0),
                ),
                _ => mz.extend(s.peaks[a..b].iter().map(|p| p.0)),
            }
        }
        mz.sort_unstable_by(f64::total_cmp);
        Some(DiaMs1Gate::Peaks(mz))
    }

    /// Whether `gate` has a peak within `tol_ppm` of m/z `mz`: [`Self::dia_ms1_has_at`] on the
    /// gate's scans and mobility slice, for an `mz` whose isolation window built the gate.
    #[inline]
    pub(super) fn dia_ms1_gate_has(&self, gate: &DiaMs1Gate, mz: f64, tol_ppm: f64) -> bool {
        match gate {
            DiaMs1Gate::Peaks(peaks) => {
                let tol = mz * tol_ppm * 1e-6;
                let i = peaks.partition_point(|&p| p < mz - tol);
                peaks.get(i).is_some_and(|&p| p <= mz + tol)
            }
            DiaMs1Gate::Scans(scans, k0) => self.dia_ms1_has_at(scans.clone(), mz, tol_ppm, *k0),
        }
    }

    /// The m/z of the survey peak that gives a candidate at m/z `mz` its MS1 evidence: among the
    /// gate scans of `rt` at the FAIMS voltage `faims_cv`, the scan nearest in time (the earlier
    /// of two equally near) with a peak within `tol_ppm`, and its most intense such peak (the
    /// lower m/z of two equally intense). `None` when no gate scan has a peak at `mz`, and when
    /// the run has no survey scan at `faims_cv`. Every survey scan counts when the spectrum or
    /// the run records no voltage.
    pub(super) fn dia_ms1_peak(
        &self,
        rt: Option<f64>,
        faims_cv: Option<f32>,
        mz: f64,
        tol_ppm: f64,
    ) -> Option<f64> {
        let time = rt?;
        let tol = mz * tol_ppm * 1e-6;
        let away = |k: usize| (self.dia_ms1[k].rt - time).abs();
        let mut scans: SmallVec<[usize; 2 * DIA_MS1_GATE_SCANS + 1]> = match faims_cv {
            Some(cv) if !self.dia_ms1_by_voltage.is_empty() => {
                let (_, at_voltage) = self.dia_ms1_by_voltage.iter().find(|(v, _)| *v == cv)?;
                let gate = gate_scans(at_voltage, |&k| self.dia_ms1[k].rt, time)?;
                at_voltage[gate].iter().copied().collect()
            }
            _ => self.dia_ms1_scans(rt)?.collect(),
        };
        scans.sort_by(|&a, &b| away(a).total_cmp(&away(b)).then(a.cmp(&b)));
        scans.into_iter().find_map(|k| {
            let from = self.ms1_lower_bound(k, mz - tol);
            self.dia_ms1[k].peaks[from..]
                .iter()
                .take_while(|p| p.0 <= mz + tol)
                .max_by(|a, b| a.1.total_cmp(&b.1).then(b.0.total_cmp(&a.0)))
                .map(|p| p.0)
        })
    }

    /// Installs per-DIA-window 1/K0 tables for the mobility term of the MS1 gate.
    pub fn set_dia_scan_mobility(&mut self, k0: input::DiaScanMobility) {
        self.dia_scan_mobility = k0;
    }

    /// The DIA MS1 gate's ppm tolerance, for learning the gate's mobility margin (`None`
    /// outside DIA).
    pub fn dia_ms1_gate_tol_ppm(&self) -> Option<f64> {
        self.params.dia.then_some(self.params.dia_ms1_tol_ppm)
    }

    /// Installs the mobility margin learned from the calibration anchors; `None` keeps the
    /// MS1 gate on m/z alone.
    pub fn set_dia_mobility_margin(&self, margin: Option<f32>) {
        if let Ok(mut m) = self.dia_mobility_margin.write() {
            *m = margin;
        }
    }

    /// The 1/K0 range of `spec`'s mobility slice (no margin), when the run has a mobility table.
    fn slice_k0(&self, spec: &model::Spectrum) -> Option<(f32, f32)> {
        dia_scan_mobility_range(&self.dia_scan_mobility, spec)
    }

    /// For a calibration anchor at precursor m/z `mz` in `spec`: the 1/K0 distance between
    /// `spec`'s mobility slice and the nearest MS1 peak within `tol_ppm` of `mz` in the gate
    /// scans (0 inside the slice); `None` without a slice, mobility data or matching peak.
    pub fn dia_ms1_mobility_excess(
        &self,
        spec: &model::Spectrum,
        mz: f64,
        tol_ppm: f64,
    ) -> Option<f32> {
        let (lo, hi) = self.slice_k0(spec)?;
        let scans = self.dia_ms1_scans(spec.rt_seconds)?;
        let tol = mz * tol_ppm * 1e-6;
        scans
            .map(|k| (k, &self.dia_ms1[k]))
            .filter(|(_, s)| s.mobility.len() == s.peaks.len())
            .flat_map(|(k, s)| {
                let i = self.ms1_lower_bound(k, mz - tol);
                s.peaks[i..]
                    .iter()
                    .zip(&s.mobility[i..])
                    .take_while(move |(p, _)| p.0 <= mz + tol)
                    .map(|(_, &m)| (lo - m).max(m - hi).max(0.0))
            })
            .min_by(f32::total_cmp)
    }

    /// The 1/K0 range of `spec`'s mobility slice widened on each side by the learned margin,
    /// once a margin is learned and when the run has a mobility table.
    pub(super) fn dia_slice_mobility(&self, spec: &model::Spectrum) -> Option<(f32, f32)> {
        let margin = self.dia_mobility_margin.read().ok().and_then(|g| *g)?;
        let (lo, hi) = dia_scan_mobility_range(&self.dia_scan_mobility, spec)?;
        Some((lo - margin, hi + margin))
    }

    /// [`Self::dia_ms1_has`] with the matching peak's mobility inside `k0` when given (scans
    /// without per-peak mobility pass on m/z alone).
    pub(super) fn dia_ms1_has_at(
        &self,
        scans: std::ops::Range<usize>,
        mz: f64,
        tol_ppm: f64,
        k0: Option<(f32, f32)>,
    ) -> bool {
        let Some((lo, hi)) = k0 else {
            return self.dia_ms1_has(scans, mz, tol_ppm);
        };
        let tol = mz * tol_ppm * 1e-6;
        let mut scans = scans;
        scans.any(|k| {
            let s = &self.dia_ms1[k];
            let i = self.ms1_lower_bound(k, mz - tol);
            if s.mobility.len() != s.peaks.len() {
                return s.peaks.get(i).is_some_and(|p| p.0 <= mz + tol);
            }
            s.peaks[i..]
                .iter()
                .zip(&s.mobility[i..])
                .take_while(|(p, _)| p.0 <= mz + tol)
                .any(|(_, &m)| m >= lo && m <= hi)
        })
    }

    /// Takes the run's DIA scan 1/K0 tables, leaving none.
    pub fn take_dia_scan_mobility(&mut self) -> input::DiaScanMobility {
        std::mem::take(&mut self.dia_scan_mobility)
    }

    pub fn take_dia_ms1(&mut self) -> Vec<model::scan::Ms1Scan> {
        self.dia_ms1_bins = Vec::new();
        self.dia_ms1_by_voltage = Vec::new();
        std::mem::take(&mut self.dia_ms1)
    }

    /// Recentres the DIA survey peaks by a measured MS1 m/z offset of `ppm`, through
    /// [`model::scan::recentre_ms1_ppm`] (the formula the study transfer applies to its re-read
    /// MS1), and rebuilds the MS1 lookup.
    pub fn shift_dia_ms1_ppm(&mut self, ppm: f64) {
        model::scan::recentre_ms1_ppm(&mut self.dia_ms1, ppm);
        self.index_dia_ms1();
    }

    pub fn dia_ms1_error_ppm(&self, rt: Option<f64>, mz: f64, window_ppm: f64) -> Option<f64> {
        let tol = mz * window_ppm * 1e-6;
        self.dia_ms1_scans(rt)?
            .filter_map(|k| {
                let s = &self.dia_ms1[k];
                let i = self.ms1_lower_bound(k, mz - tol);
                s.peaks[i..]
                    .iter()
                    .take_while(|p| p.0 <= mz + tol)
                    .max_by(|a, b| a.1.total_cmp(&b.1))
                    .copied()
            })
            .max_by(|a, b| a.1.total_cmp(&b.1))
            .map(|p| (p.0 - mz) / mz * 1e6)
    }

    pub(super) fn dia_ms1_has(&self, scans: std::ops::Range<usize>, mz: f64, tol_ppm: f64) -> bool {
        let tol = mz * tol_ppm * 1e-6;
        let mut scans = scans;
        scans.any(|k| {
            let s = &self.dia_ms1[k];
            let i = self.ms1_lower_bound(k, mz - tol);
            s.peaks.get(i).is_some_and(|p| p.0 <= mz + tol)
        })
    }

    pub(super) fn dia_ms1_scans(&self, rt: Option<f64>) -> Option<std::ops::Range<usize>> {
        gate_scans(&self.dia_ms1, |s| s.rt, rt?)
    }
}

/// The scan of `scans`, sorted by their retention time `at`, nearest to `rt` (the earlier of two
/// equally near) and [`DIA_MS1_GATE_SCANS`] either side; `None` without scans.
fn gate_scans<T>(
    scans: &[T],
    at: impl Fn(&T) -> f64,
    rt: f64,
) -> Option<std::ops::Range<usize>> {
    let i = scans.partition_point(|s| at(s) < rt);
    let near = match (i.checked_sub(1), (i < scans.len()).then_some(i)) {
        (Some(a), Some(b)) => {
            if rt - at(&scans[a]) <= at(&scans[b]) - rt {
                a
            } else {
                b
            }
        }
        (Some(a), None) => a,
        (None, Some(b)) => b,
        (None, None) => return None,
    };
    Some(near.saturating_sub(DIA_MS1_GATE_SCANS)..(near + DIA_MS1_GATE_SCANS + 1).min(scans.len()))
}

fn dia_scan_mobility_range(
    mobility: &input::DiaScanMobility,
    spec: &model::Spectrum,
) -> Option<(f32, f32)> {
    let window = spec.mobility_window?;
    mobility.k0_range(usize::try_from(spec.scan?).ok()?, window)
}

#[cfg(test)]
mod tests {
    use super::dia_scan_mobility_range;
    use model::Spectrum;

    fn spectrum(scan: i32) -> Spectrum {
        Spectrum {
            scan: Some(scan),
            mobility_window: Some((1, 3)),
            ..Spectrum::default()
        }
    }

    #[test]
    fn dia_mobility_uses_the_spectrum_scan_table() {
        let mobility = input::DiaScanMobility {
            tables: vec![vec![0.0, 1.0, 2.0, 3.0], vec![0.0, 10.0, 20.0, 30.0]],
            table_for_scan: vec![None, Some(0), Some(1)],
        };
        assert_eq!(
            dia_scan_mobility_range(&mobility, &spectrum(1)),
            Some((1.0, 3.0))
        );
        assert_eq!(
            dia_scan_mobility_range(&mobility, &spectrum(2)),
            Some((10.0, 30.0))
        );
        assert_eq!(dia_scan_mobility_range(&mobility, &spectrum(0)), None);
        assert_eq!(dia_scan_mobility_range(&mobility, &spectrum(3)), None);
    }
}
