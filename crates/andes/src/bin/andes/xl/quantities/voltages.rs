//! The MS1 scans a cross-link ion is traced in. On a run with several FAIMS compensation voltages
//! the survey scans of each voltage are a chromatographic series of their own, and an ion is
//! traced in the series of the voltage its spectrum was acquired at: interleaved, the voltages at
//! which the ion does not pass put scans without it between those that hold it.

use quant::ms1::Ms1RunIndex;

use crate::quant::run::{faims_groups, RunMs1};

/// The MS1 series of a run by the FAIMS voltage of a spectrum.
pub(super) trait Series: Sync {
    /// The series an ion identified at `voltage` is traced in; `None` when a run of several
    /// voltages has no scans at it.
    fn at(&self, voltage: Option<f32>) -> Option<&Ms1RunIndex>;

    /// The median time between the scans of one series, in seconds.
    fn step_s(&self) -> Option<f64>;
}

/// A run taken as one series, whatever the voltage.
impl Series for Ms1RunIndex {
    fn at(&self, _: Option<f32>) -> Option<&Ms1RunIndex> {
        Some(self)
    }

    fn step_s(&self) -> Option<f64> {
        self.median_scan_spacing()
    }
}

/// A run split by FAIMS voltage; one series when it has at most one voltage.
pub(super) struct Voltages {
    series: Vec<(Option<f32>, Ms1RunIndex)>,
    step_s: Option<f64>,
}

impl Voltages {
    pub(super) fn of(ms1: Ms1RunIndex) -> Self {
        Self {
            step_s: ms1.median_scan_spacing(),
            series: faims_groups(ms1),
        }
    }

    pub(super) fn load(run: &RunMs1<'_>) -> Result<Self, String> {
        run.load().map(Self::of)
    }
}

impl Series for Voltages {
    fn at(&self, voltage: Option<f32>) -> Option<&Ms1RunIndex> {
        self.series
            .iter()
            .find(|(cv, _)| cv.is_none() || *cv == voltage)
            .map(|(_, ms1)| ms1)
    }

    fn step_s(&self) -> Option<f64> {
        self.step_s
    }
}

#[cfg(test)]
#[path = "tests/voltages.rs"]
mod tests;
