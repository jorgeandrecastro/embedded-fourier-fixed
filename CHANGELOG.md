# Changelog

## 0.1.0

- Initial release.
- In-place radix-2 `fft` / `ifft` / `fft_real` in Q16.16 with `Scaling::{None, PerStage}`.
- Twiddle factors from `embedded-trig-fixed` BAM `sin_bam` / `cos_bam` (no RAM table).
- `Window`: Rectangular, Hann, Hamming, Blackman.
- `Goertzel` streaming single-frequency detector.
- `magnitudes`, `power_spectrum`, `peak_bin`, `peak_frequency_hz` (parabolic
  interpolation), `bin_frequency_hz`, `remove_dc`.
