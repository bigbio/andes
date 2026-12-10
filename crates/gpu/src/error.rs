//! Errors of the GPU paths.

/// Why a GPU call could not run; the caller falls back to the CPU path.
#[derive(Debug, thiserror::Error)]
pub enum GpuError {
    #[error("the crate was built without the `cuda` feature")]
    Unavailable,
    #[cfg(feature = "cuda")]
    #[error("CUDA driver error: {0}")]
    Driver(#[from] cudarc::driver::DriverError),
    #[cfg(feature = "cuda")]
    #[error("NVRTC compile error: {0}")]
    Compile(#[from] cudarc::nvrtc::CompileError),
    #[error("kernel function `{0}` not found")]
    MissingKernel(&'static str),
}
