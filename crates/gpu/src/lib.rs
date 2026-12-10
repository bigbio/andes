//! Optional GPU kernels for the search hot paths.
//!
//! Everything that touches a device is behind the `cuda` cargo feature; without it the
//! crate only holds the plain data types and [`GpuError::Unavailable`] is the one outcome.

mod error;
mod vote;

pub use error::GpuError;
pub use vote::{VoteHit, VoteIndexView, VoteQuery, VoteSpan, VoteSpectrum};

#[cfg(feature = "cuda")]
pub use vote::GpuVoter;

/// Opens CUDA device `ordinal`. Fails when the device is missing or the driver cannot start it.
#[cfg(feature = "cuda")]
pub fn open_device(ordinal: usize) -> Result<(), GpuError> {
    let _ctx = cudarc::driver::CudaContext::new(ordinal)?;
    Ok(())
}
