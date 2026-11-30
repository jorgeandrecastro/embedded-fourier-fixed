use crate::complex::Complex;
use crate::math::isqrt_u128;
use embedded_trig_fixed::Fixed;

/// Writes `|spectrum[i]|` into `out` for `i < min(len)`. Returns the number of
/// values written.
pub fn magnitudes(spectrum: &[Complex], out: &mut [Fixed]) -> usize {
    let n = spectrum.len().min(out.len());
    for i in 0..n {
        out[i] = spectrum[i].magnitude();
    }
    n
}

/// Writes `|spectrum[i]|²` (saturated) into `out`. Returns the number written.
pub fn power_spectrum(spectrum: &[Complex], out: &mut [Fixed]) -> usize {
    let n = spectrum.len().min(out.len());
    for i in 0..n {
        out[i] = spectrum[i].norm_sqr();
    }
    n
}

/// Index of the strongest bin in `1..=N/2` (DC excluded, Nyquist included).
/// Returns `None` if the spectrum is shorter than 2 or entirely zero.
pub fn peak_bin(spectrum: &[Complex]) -> Option<usize> {
    let n = spectrum.len();
    if n < 2 {
        return None;
    }
    let mut best = 0usize;
    let mut best_p = 0u64;
    for k in 1..=(n / 2) {
        let p = spectrum[k].norm_sqr_q32();
        if p > best_p {
            best_p = p;
            best = k;
        }
    }
    if best_p == 0 {
        None
    } else {
        Some(best)
    }
}

/// Frequency of `bin` in Hz: `bin · fs / fft_len` (integer, truncated).
/// Returns 0 if `fft_len == 0`.
pub fn bin_frequency_hz(bin: usize, sample_rate_hz: u32, fft_len: usize) -> u32 {
    if fft_len == 0 {
        return 0;
    }
    ((bin as u64 * sample_rate_hz as u64) / fft_len as u64) as u32
}

/// Frequency of the strongest peak in Hz, refined by parabolic interpolation
/// of the three magnitudes around the peak bin (sub-bin accuracy).
///
/// Works best on a windowed signal (see [`Window`](crate::Window)). Returns
/// `None` for a silent or too-short spectrum.
pub fn peak_frequency_hz(spectrum: &[Complex], sample_rate_hz: u32) -> Option<u32> {
    let n = spectrum.len();
    let k = peak_bin(spectrum)?;
    let mag = |i: usize| -> i64 { isqrt_u128(spectrum[i].norm_sqr_q32() as u128) as i64 };

    // Fractional offset delta in Q16 (−0.5..0.5); 0 if the peak is on an edge.
    let delta_q16: i64 = if k >= 1 && k + 1 < n && k < n / 2 {
        let (a, b, c) = (mag(k - 1), mag(k), mag(k + 1));
        let denom = a - 2 * b + c;
        if denom == 0 {
            0
        } else {
            (((a - c) << 16) / (2 * denom)).clamp(-(1 << 15), 1 << 15)
        }
    } else {
        0
    };

    let pos_q16 = ((k as i128) << 16) + delta_q16 as i128;
    let hz = (pos_q16 * sample_rate_hz as i128) / ((n as i128) << 16);
    Some(hz.max(0) as u32)
}

/// Removes the mean (DC offset) of `samples` in place.
pub fn remove_dc(samples: &mut [Fixed]) {
    if samples.is_empty() {
        return;
    }
    let sum: i64 = samples.iter().map(|s| s.to_raw() as i64).sum();
    let mean = sum / samples.len() as i64;
    for s in samples.iter_mut() {
        *s = Fixed::from_raw((s.to_raw() as i64 - mean) as i32);
    }
}
