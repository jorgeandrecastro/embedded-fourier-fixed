use crate::error::FourierError;
use crate::math::{isqrt_u128, sat_i32};
use embedded_trig_fixed::{cos_bam, Fixed};

/// Goertzel detector: amplitude of **one** frequency, streaming, O(1) memory.
///
/// Much cheaper than a full FFT when you only care about a few tones (DTMF,
/// carrier detection, mains hum, vibration at a known frequency…). Feed samples
/// with [`push`](Goertzel::push), then read [`amplitude`](Goertzel::amplitude).
///
/// For best results choose a block length `N` such that the target is close to
/// an integer bin `k = f·N / fs` (use [`Goertzel::with_bin`] to be exact).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Goertzel {
    /// `2·cos(2π·f/fs)` in Q16.16.
    coeff: i64,
    s1: i64,
    s2: i64,
    count: u32,
}

impl Goertzel {
    /// Detector for `target_hz` at a sampling rate of `sample_rate_hz`.
    ///
    /// # Errors
    /// [`FourierError::InvalidParameter`] if `sample_rate_hz == 0` or
    /// `target_hz > sample_rate_hz / 2` (above Nyquist).
    pub fn new(sample_rate_hz: u32, target_hz: u32) -> Result<Self, FourierError> {
        if sample_rate_hz == 0 || (target_hz as u64) * 2 > sample_rate_hz as u64 {
            return Err(FourierError::InvalidParameter);
        }
        let phase = (((target_hz as u64) << 32) / sample_rate_hz as u64) as u32;
        Ok(Self::from_phase(phase))
    }

    /// Detector for DFT bin `bin` of a block of `block_len` samples
    /// (frequency `bin·fs/block_len`, exact).
    ///
    /// # Errors
    /// [`FourierError::InvalidParameter`] if `block_len == 0` or
    /// `bin > block_len / 2`.
    pub fn with_bin(bin: u32, block_len: u32) -> Result<Self, FourierError> {
        if block_len == 0 || (bin as u64) * 2 > block_len as u64 {
            return Err(FourierError::InvalidParameter);
        }
        let phase = (((bin as u64) << 32) / block_len as u64) as u32;
        Ok(Self::from_phase(phase))
    }

    fn from_phase(phase: u32) -> Self {
        let c = cos_bam(phase).to_raw() as i64;
        Goertzel {
            coeff: 2 * c,
            s1: 0,
            s2: 0,
            count: 0,
        }
    }

    /// Clears the state to start a new block (keeps the target frequency).
    pub fn reset(&mut self) {
        self.s1 = 0;
        self.s2 = 0;
        self.count = 0;
    }

    /// Number of samples pushed since the last reset.
    pub fn len(&self) -> u32 {
        self.count
    }

    /// `true` if no sample has been pushed since the last reset.
    pub fn is_empty(&self) -> bool {
        self.count == 0
    }

    /// Processes one sample.
    #[inline]
    pub fn push(&mut self, x: Fixed) {
        let s0 = x.to_raw() as i64 + ((self.coeff * self.s1) >> 16) - self.s2;
        self.s2 = self.s1;
        self.s1 = s0;
        self.count = self.count.saturating_add(1);
    }

    /// Processes a whole block, then returns [`amplitude`](Self::amplitude).
    pub fn process(&mut self, samples: &[Fixed]) -> Fixed {
        for &x in samples {
            self.push(x);
        }
        self.amplitude()
    }

    /// Raw DFT magnitude `|X(k)|` of the pushed samples (saturated to Q16.16).
    pub fn magnitude(&self) -> Fixed {
        Fixed::from_raw(sat_i32(self.magnitude_raw().min(i64::MAX as u64) as i64))
    }

    /// Estimated amplitude of a sinusoid at the target frequency:
    /// `2·|X(k)| / N`. A pure `A·sin(…)` returns ≈ `A`.
    pub fn amplitude(&self) -> Fixed {
        if self.count == 0 {
            return Fixed::ZERO;
        }
        let a = (self.magnitude_raw() as u128 * 2 / self.count as u128).min(i64::MAX as u128);
        Fixed::from_raw(sat_i32(a as i64))
    }

    /// `|X(k)|` in raw Q16.16 units, unsaturated.
    fn magnitude_raw(&self) -> u64 {
        let (s1, s2) = (self.s1 as i128, self.s2 as i128);
        let p = s1 * s1 + s2 * s2 - ((self.coeff as i128 * s1 * s2) >> 16);
        if p <= 0 {
            0
        } else {
            isqrt_u128(p as u128)
        }
    }
}
