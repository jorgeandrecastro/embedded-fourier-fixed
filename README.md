# embedded-fourier-fixed

[![Crates.io](https://img.shields.io/crates/v/embedded-fourier-fixed.svg)](https://crates.io/crates/embedded-fourier-fixed)
[![Docs.rs](https://docs.rs/embedded-fourier-fixed/badge.svg)](https://docs.rs/embedded-fourier-fixed)
[![License: MIT OR Apache-2.0](https://img.shields.io/badge/license-MIT%20OR%20Apache--2.0-blue.svg)](#license)
![no_std](https://img.shields.io/badge/no__std-yes-green.svg)

> Q16.16 fixed-point **FFT, IFFT, windows and Goertzel** for `no_std` embedded systems, for targets without an FPU.

Pure Rust, `#![no_std]`, `#![forbid(unsafe_code)]`, integer arithmetic only, no allocation. Its only dependency is [embedded-trig-fixed](https://crates.io/crates/embedded-trig-fixed) 0.2: the FFT twiddle factors come straight from its BAM `sin_bam` / `cos_bam`, so there is **no twiddle table stored in RAM** and no angle reduction. Built for FPU-less MCUs (Cortex-M0/M0+ such as the RP2040, AVR, RISC-V without the F extension…).

Fourier-analysis sibling of [embedded-trig-fixed](https://crates.io/crates/embedded-trig-fixed) and [embedded-maths-fixed](https://crates.io/crates/embedded-maths-fixed).

## Features

- **In-place radix-2 FFT / IFFT** (`fft`, `ifft`, `fft_real`) on `&mut [Complex]`, any power-of-two length, no allocation.
- **Overflow control**: `Scaling::None` (max precision) or `Scaling::PerStage` (÷2 per stage, output `X/N`).
- **Windows**: Rectangular, Hann, Hamming, Blackman.
- **Goertzel** detector: amplitude of a single frequency, streaming, O(1) memory (DTMF, tone detection, mains hum, vibration at a known frequency…).
- **Spectrum tools**: `magnitudes`, `power_spectrum`, `peak_bin`, `peak_frequency_hz` (parabolic interpolation, sub-bin accuracy), `bin_frequency_hz`, `remove_dc`.
- `Complex` type with saturating `+ - *` and exact integer `magnitude()`.
- Fallible functions return `Result<_, FourierError>`.

## Installation

```toml
[dependencies]
embedded-fourier-fixed = "0.1"
```

The crate re-exports `Fixed` and `embedded_trig_fixed`, so you don't need to add the latter yourself.

## Q16.16 format

A `Fixed` wraps an `i32`: `real_value = raw / 65536.0` (range ≈ ±32768, resolution ≈ 1.5·10⁻⁵). Build values with `Fixed::from_raw`, `Fixed::from_int` (or `from_f32` on a host).

## Usage

```rust
use embedded_fourier_fixed::{
    fft_real, peak_frequency_hz, remove_dc, Complex, Fixed, Scaling, Window,
};

const N: usize = 256;
const FS: u32 = 8_000;

// `samples` comes from your ADC, scaled to Q16.16 (e.g. ±1.0 full scale).
fn dominant_frequency(samples: &mut [Fixed; N]) -> Option<u32> {
    remove_dc(samples);                   // drop the DC offset
    Window::Hann.apply(samples);          // reduce spectral leakage

    let mut spectrum = [Complex::ZERO; N];
    fft_real(samples, &mut spectrum, Scaling::PerStage).ok()?;

    peak_frequency_hz(&spectrum, FS)      // Hz, sub-bin accuracy
}
```

Only interested in one tone? Skip the FFT:

```rust
use embedded_fourier_fixed::{Fixed, Goertzel};

let mut g = Goertzel::new(8_000, 1_000).unwrap(); // detect 1 kHz at fs = 8 kHz
# let block: [Fixed; 256] = [Fixed::ZERO; 256];
for &x in &block {
    g.push(x);
}
let amplitude = g.amplitude();   // ≈ A for A·sin(2π·1000·t)
g.reset();                       // next block
```

A runnable host-side demo is in [`examples/spectrum_demo.rs`](examples/spectrum_demo.rs): `cargo run --example spectrum_demo`.

## API

| Item | Description |
|------|-------------|
| `fft(buf, scaling)` | In-place forward FFT, kernel `e^{-2πi·nk/N}` |
| `ifft(buf, scaling)` | In-place inverse FFT, kernel `e^{+2πi·nk/N}` |
| `fft_real(input, out, scaling)` | Copies a real signal into a complex buffer and runs `fft` |
| `Scaling::{None, PerStage}` | No scaling / ÷2 at every stage (total `1/N`) |
| `Window::{Rectangular, Hann, Hamming, Blackman}` | `.apply(&mut [Fixed])`, `.coefficient(i, len)` |
| `Goertzel` | `new(fs, hz)`, `with_bin(k, n)`, `push`, `process`, `amplitude`, `magnitude`, `reset` |
| `magnitudes`, `power_spectrum` | Spectrum → `&mut [Fixed]` |
| `peak_bin`, `peak_frequency_hz` | Dominant bin (DC excluded) / refined frequency in Hz |
| `bin_frequency_hz(bin, fs, n)` | Bin → Hz |
| `remove_dc` | Subtract the mean in place |
| `Complex` | `re`, `im`, `conj`, `magnitude`, `norm_sqr`, `+ - * neg` (saturating) |
| `FourierError` | `InvalidLength`, `LengthMismatch`, `InvalidParameter` |

## Scaling and precision

A forward FFT **without** scaling reaches `N × max|x|`; once that exceeds ±32768 the output saturates (it never wraps around). Use `Scaling::PerStage` for large buffers or full-scale inputs: the output is then `X[k] / N`.

Measured against an `f64` reference DFT on a pseudo-random signal in ±0.5 (see `tests/fft.rs`):

| N | `PerStage`: max abs. error on `X/N` | `None`: max relative error (vs. largest bin) |
|-----:|:----:|:----:|
| 64   | 2.5·10⁻⁵ | 1.4·10⁻⁵ |
| 256  | 3.5·10⁻⁵ | 1.8·10⁻⁵ |
| 1024 | 4.6·10⁻⁵ | 1.1·10⁻⁵ |
| 4096 | 5.3·10⁻⁵ | 2.0·10⁻⁵ |

That is a few LSB of Q16.16. Note that `PerStage` keeps a constant *absolute* error on a spectrum that shrinks by `1/N`, so very weak bins of a large FFT are noisier in relative terms; use `None` (if it fits) when you need the best precision.

**Round trip.** `fft(None)` then `ifft(PerStage)` returns the original signal to within a few LSB. The reverse order (`fft(PerStage)` then `ifft(None)`) works but is lossy: the `X/N` rounding is multiplied by `N` on the way back (≈ `N/2` LSB).

Goertzel keeps its state in `i64` and its final power in `i128`, so long blocks cannot overflow; on a 256-sample block a 0.6-amplitude tone is measured at 0.60001.

## Memory

A complex buffer of `N` points costs `8·N` bytes (256 points → 2 KB, 1024 points → 8 KB). The FFT is in place and needs no extra table. Check your chip's RAM before picking `N`.

## Compatibility

The crate uses no `std` and no `alloc` (`#![no_std]`), so it is not tied to any target; the CI workflow builds it for `thumbv6m-none-eabi` (RP2040 / Cortex-M0+), `thumbv7em-none-eabihf` and `riscv32i-unknown-none-elf`. 64-bit intermediates are plain `i64`/`u64`; `i128` appears only in the Goertzel final step and in `peak_frequency_hz`, once per call. The minimum Rust version is that of `embedded-trig-fixed` 0.2 (edition 2024).

## Roadmap

- Real-input FFT packed in an `N/2` complex transform (half the RAM and time).
- Optional Q15 (`i16`) variant for 8-bit/16-bit-friendly targets.
- Mel/band-energy helpers.

## License

Licensed under either of:

- MIT license ([LICENSE-MIT](LICENSE-MIT) or <http://opensource.org/licenses/MIT>)
- Apache License, Version 2.0 ([LICENSE-APACHE](LICENSE-APACHE) or <http://www.apache.org/licenses/LICENSE-2.0>)

at your option.

## About

Developed by Jorge Andre Castro.
