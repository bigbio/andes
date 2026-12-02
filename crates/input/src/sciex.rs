//! Native SCIEX TripleTOF `.wiff` / `.wiff.scan` reader.
//!
//! Parses Compound File Binary Format (CFBF) `.wiff` metadata (`Idx`, `TOFCalibrationData`,
//! `TDCInfo`, `PeriodStream`, `SWATHMethod`, `ExperimentHeader`, `ExperimentHeaderEx`,
//! `MassRangeEx`) and the paired `.wiff.scan` block stream.
//!
//! Container, index, and self-synchronizing scan-block framing follow the format documented
//! cleanly by Sigilweaver's OpenSXRaw project (Apache-2.0), extended and corrected from binary
//! observations on SCIEX TripleTOF SWATH acquisitions (64-bit millisecond RTs in `Idx`, quadratic
//! `m/z = (a * (t * dt_bin - b))^2` time-of-flight calibration, 48-byte `.wiff.scan` file header
//! with per-block `u32` base tick, symmetric bit-7 intensity/gap opcodes, and SWATH experiment
//! metadata).

pub mod reader;
pub mod scan;
pub mod wiff;

pub use reader::{SciexParseError, SciexReader};
