//! Host-side demo: two tones + DC offset → window → FFT → dominant frequency.
//! Run with: `cargo run --example spectrum_demo`
//!
//! The library itself is `no_std` and float-free; only this demo (std) uses
//! `println!`. The signal is generated with `sin_bam`, i.e. integers only.

use embedded_fourier_fixed::embedded_trig_fixed::sin_bam;
use embedded_fourier_fixed::{
    bin_frequency_hz, fft_real, magnitudes, peak_bin, peak_frequency_hz, remove_dc, Complex, Fixed,
    Goertzel, Scaling, Window,
};

const N: usize = 512;
const FS: u32 = 8_000;

/// Phase (BAM) of sample `n` for a tone at `hz`.
fn phase(n: usize, hz: u32) -> u32 {
    (((n as u64 * hz as u64) << 32) / FS as u64) as u32
}

fn main() {
    let mut samples = [Fixed::ZERO; N];
    for (n, s) in samples.iter_mut().enumerate() {
        let a = sin_bam(phase(n, 1_000)) * Fixed::from_raw(19_661); // 0.30 @ 1000 Hz
        let b = sin_bam(phase(n, 2_503)) * Fixed::from_raw(13_107); // 0.20 @ 2503 Hz
        *s = a + b + Fixed::from_raw(9_830); // + 0.15 DC
    }

    remove_dc(&mut samples);
    Window::Hann.apply(&mut samples);

    let mut spectrum = [Complex::ZERO; N];
    fft_real(&samples, &mut spectrum, Scaling::PerStage).unwrap();

    let bin = peak_bin(&spectrum).unwrap();
    println!(
        "peak bin       : {bin} (≈ {} Hz, resolution {} Hz)",
        bin_frequency_hz(bin, FS, N),
        FS / N as u32
    );
    println!(
        "refined peak   : {} Hz",
        peak_frequency_hz(&spectrum, FS).unwrap()
    );

    let mut mags = [Fixed::ZERO; N];
    magnitudes(&spectrum, &mut mags);
    println!("|X[{bin}]|        : {:.4}", mags[bin].to_f32());

    // Goertzel: look for 2503 Hz only, without any FFT (streaming, O(1) memory).
    let mut g = Goertzel::new(FS, 2_503).unwrap();
    for n in 0..N {
        let a = sin_bam(phase(n, 1_000)) * Fixed::from_raw(19_661);
        let b = sin_bam(phase(n, 2_503)) * Fixed::from_raw(13_107);
        g.push(a + b);
    }
    println!(
        "goertzel 2503  : amplitude ≈ {:.3} (expected 0.20)",
        g.amplitude().to_f32()
    );
}
