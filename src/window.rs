use embedded_trig_fixed::{cos_bam, Fixed};

/// Analysis windows (periodic form, suited to FFT analysis).
///
/// Apply a window before [`fft`](crate::fft) to reduce spectral leakage when
/// the signal is not an exact number of periods in the buffer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Window {
    /// No windowing (all coefficients = 1.0).
    Rectangular,
    /// Hann: `0.5 − 0.5·cos(2πn/N)`. Good general-purpose choice.
    Hann,
    /// Hamming: `0.54 − 0.46·cos(2πn/N)`.
    Hamming,
    /// Blackman: `0.42 − 0.5·cos(2πn/N) + 0.08·cos(4πn/N)`. Lowest leakage.
    Blackman,
}

/// BAM phase (2^32 = one turn) of sample `index` out of `len`.
#[inline]
fn phase_of(index: usize, len: usize) -> u32 {
    if len > 1 && len.is_power_of_two() {
        (index as u32) << (32 - len.trailing_zeros())
    } else {
        (((index as u64) << 32) / len as u64) as u32
    }
}

impl Window {
    /// Coefficient of sample `index` for a window of `len` samples, in Q16.16.
    /// Returns `Fixed::ZERO` if `len == 0` or `index >= len`.
    pub fn coefficient(self, index: usize, len: usize) -> Fixed {
        if len == 0 || index >= len {
            return Fixed::ZERO;
        }
        let one: i64 = 1 << 16;
        let phase = phase_of(index, len);
        let w: i64 = match self {
            Window::Rectangular => one,
            Window::Hann => {
                let c1 = cos_bam(phase).to_raw() as i64;
                (one - c1) >> 1
            }
            Window::Hamming => {
                let c1 = cos_bam(phase).to_raw() as i64;
                // 0.54 = 35389/65536, 0.46 = 30147/65536
                35_389 - ((30_147 * c1 + (1 << 15)) >> 16)
            }
            Window::Blackman => {
                let c1 = cos_bam(phase).to_raw() as i64;
                let c2 = cos_bam(phase.wrapping_mul(2)).to_raw() as i64;
                // 0.42 = 27525/65536, 0.5 = 32768/65536, 0.08 = 5243/65536
                27_525 - (c1 >> 1) + ((5_243 * c2 + (1 << 15)) >> 16)
            }
        };
        Fixed::from_raw(w.clamp(0, one) as i32)
    }

    /// Multiplies `samples` in place by the window.
    pub fn apply(self, samples: &mut [Fixed]) {
        if self == Window::Rectangular {
            return;
        }
        let len = samples.len();
        for (i, s) in samples.iter_mut().enumerate() {
            *s = *s * self.coefficient(i, len);
        }
    }
}
