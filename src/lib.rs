//! # embedded-fourier-fixed
//!
//! Fourier analysis in **Q16.16 fixed-point** for `no_std` targets *without an
//! FPU* (Cortex-M0/M0+ such as the RP2040, AVR, RISC-V without the F
//! extension…). Integer arithmetic only, no allocation, no `unsafe`.
//!
//! Built on [`embedded-trig-fixed`](https://crates.io/crates/embedded-trig-fixed):
//! the FFT twiddle factors come straight from its BAM sine/cosine, so there is
//! **no twiddle table in RAM** and no angle reduction.
//!
//! | Item | Purpose |
//! |------|---------|
//! | [`fft`], [`ifft`], [`fft_real`] | In-place radix-2 FFT / inverse FFT |
//! | [`Scaling`] | Overflow strategy (`None` / `PerStage` = ÷2 per stage) |
//! | [`Window`] | Rectangular, Hann, Hamming, Blackman |
//! | [`Goertzel`] | Streaming single-frequency detector, O(1) memory |
//! | [`magnitudes`], [`power_spectrum`] | Spectrum post-processing |
//! | [`peak_bin`], [`peak_frequency_hz`] | Dominant frequency (sub-bin accuracy) |
//! | [`remove_dc`] | DC offset removal |
//!
//! ## Example
//!
//! ```
//! use embedded_fourier_fixed::embedded_trig_fixed::sin_bam;
//! use embedded_fourier_fixed::{fft_real, peak_bin, Complex, Fixed, Scaling, Window};
//!
//! // 64 samples of a tone exactly on bin 5, amplitude 0.5 (BAM phase: 2^32 = 1 turn).
//! let mut samples = [Fixed::ZERO; 64];
//! for (n, s) in samples.iter_mut().enumerate() {
//!     let phase = ((5 * n) as u32) << 26; // 5·n/64 turns
//!     *s = sin_bam(phase) * Fixed::from_raw(32768);
//! }
//! Window::Hann.apply(&mut samples);
//!
//! let mut spectrum = [Complex::ZERO; 64];
//! fft_real(&samples, &mut spectrum, Scaling::PerStage).unwrap();
//! assert_eq!(peak_bin(&spectrum), Some(5));
//! ```
//!
//! ## Q16.16 and scaling
//!
//! A [`Fixed`] is an `i32` with `real = raw / 65536`. A forward FFT without
//! scaling can reach `N × max|x|`; use [`Scaling::PerStage`] (output `X/N`) as
//! soon as that may exceed ±32768.

#![no_std]
#![forbid(unsafe_code)]
#![warn(missing_docs)]

mod complex;
mod error;
mod fft;
mod goertzel;
mod math;
mod spectrum;
mod window;

pub use complex::Complex;
pub use error::FourierError;
pub use fft::{fft, fft_real, ifft, Scaling};
pub use goertzel::Goertzel;
pub use spectrum::{
    bin_frequency_hz, magnitudes, peak_bin, peak_frequency_hz, power_spectrum, remove_dc,
};
pub use window::Window;

/// Re-export of the Q16.16 type and trig functions this crate builds on.
pub use embedded_trig_fixed::{self, Fixed};

// Compile (and run) the code blocks of the README as doctests.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct ReadmeDoctests;
