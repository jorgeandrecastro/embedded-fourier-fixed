use crate::complex::Complex;
use crate::error::FourierError;
use crate::math::{rshift_round, sat_i32};
use embedded_trig_fixed::{cos_bam, sin_bam, Fixed};

/// Overflow strategy for the butterflies.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Scaling {
    /// No scaling. Fastest and most precise, but the output can reach
    /// `N × max|input|` and **saturates** beyond the Q16.16 range.
    None,
    /// Divide by 2 after every stage (total factor `1/N`). Overflow-free for
    /// inputs within ±1.0 (and in general as long as the *input* fits).
    PerStage,
}

impl Scaling {
    #[inline]
    fn shift(self) -> u32 {
        match self {
            Scaling::None => 0,
            Scaling::PerStage => 1,
        }
    }
}

/// In-place forward FFT (kernel `e^{-2πi·nk/N}`), radix-2 decimation-in-time.
///
/// `buf.len()` must be a non-zero power of two. The twiddle factors come from
/// [`embedded_trig_fixed::sin_bam`] / [`cos_bam`]: no angle reduction, no
/// floating point, no allocation, no precomputed table to store in RAM.
///
/// With [`Scaling::PerStage`] the result is `X[k] / N`.
///
/// # Errors
/// [`FourierError::InvalidLength`] if the length is not a power of two.
pub fn fft(buf: &mut [Complex], scaling: Scaling) -> Result<(), FourierError> {
    transform(buf, false, scaling)
}

/// In-place inverse FFT (kernel `e^{+2πi·nk/N}`).
///
/// No `1/N` factor is applied with [`Scaling::None`]; with
/// [`Scaling::PerStage`] the total factor is `1/N` (the usual definition).
///
/// # Round trip and precision
///
/// * `fft(.., None)` then `ifft(.., PerStage)` → original signal, error of a
///   few LSB (≈ 2⁻¹⁵). **Preferred** whenever the unscaled spectrum fits in
///   ±32768 (it reaches `N × max|x|`).
/// * `fft(.., PerStage)` then `ifft(.., None)` → original signal, but the
///   forward `X/N` is rounded to 2⁻¹⁶ and the inverse multiplies that
///   rounding error by `N`: expect an error of about `N/2` LSB
///   (≈ 0.002 for `N = 256`). Fine for analysis, lossy for resynthesis.
pub fn ifft(buf: &mut [Complex], scaling: Scaling) -> Result<(), FourierError> {
    transform(buf, true, scaling)
}

/// FFT of a real signal: copies `input` into `out` (imaginary part = 0), then
/// runs [`fft`] on `out`. `input.len()` must equal `out.len()` and be a power
/// of two. Bins `1..N/2` carry the useful spectrum; bins above `N/2` mirror
/// them (conjugate symmetry).
pub fn fft_real(
    input: &[Fixed],
    out: &mut [Complex],
    scaling: Scaling,
) -> Result<(), FourierError> {
    if input.len() != out.len() {
        return Err(FourierError::LengthMismatch);
    }
    check_len(input.len())?;
    for (o, &x) in out.iter_mut().zip(input.iter()) {
        *o = Complex::from_real(x);
    }
    fft(out, scaling)
}

#[inline]
fn check_len(n: usize) -> Result<(), FourierError> {
    if n == 0 || !n.is_power_of_two() || n.trailing_zeros() > 31 {
        Err(FourierError::InvalidLength)
    } else {
        Ok(())
    }
}

fn bit_reverse_permute(buf: &mut [Complex], bits: u32) {
    let n = buf.len();
    let shift = usize::BITS - bits;
    for i in 0..n {
        let j = i.reverse_bits() >> shift;
        if j > i {
            buf.swap(i, j);
        }
    }
}

fn transform(buf: &mut [Complex], inverse: bool, scaling: Scaling) -> Result<(), FourierError> {
    let n = buf.len();
    check_len(n)?;
    if n == 1 {
        return Ok(());
    }
    let bits = n.trailing_zeros();
    bit_reverse_permute(buf, bits);

    let shift = scaling.shift();
    let mut len = 2usize;
    while len <= n {
        let half = len >> 1;
        // Angle 2π·j/len expressed in BAM (2^32 = one turn).
        let phase_shift = 32 - len.trailing_zeros();
        for j in 0..half {
            let phase = (j as u32) << phase_shift;
            let c = cos_bam(phase).to_raw() as i64;
            let s = sin_bam(phase).to_raw() as i64;
            let (w_re, w_im) = if inverse { (c, s) } else { (c, -s) };
            let mut i = j;
            while i < n {
                butterfly(buf, i, i + half, w_re, w_im, shift);
                i += len;
            }
        }
        len <<= 1;
    }
    Ok(())
}

#[inline(always)]
fn butterfly(buf: &mut [Complex], i: usize, k: usize, w_re: i64, w_im: i64, shift: u32) {
    let ur = buf[i].re.to_raw() as i64;
    let ui = buf[i].im.to_raw() as i64;
    let xr = buf[k].re.to_raw() as i64;
    let xi = buf[k].im.to_raw() as i64;

    // t = w · x  (Q16.16 × Q16.16 → Q16.16, rounded). |w| ≤ 2^16, |x| ≤ 2^31.
    let tr = (w_re * xr - w_im * xi + (1 << 15)) >> 16;
    let ti = (w_re * xi + w_im * xr + (1 << 15)) >> 16;

    buf[i] = Complex::new(
        Fixed::from_raw(sat_i32(rshift_round(ur + tr, shift))),
        Fixed::from_raw(sat_i32(rshift_round(ui + ti, shift))),
    );
    buf[k] = Complex::new(
        Fixed::from_raw(sat_i32(rshift_round(ur - tr, shift))),
        Fixed::from_raw(sat_i32(rshift_round(ui - ti, shift))),
    );
}
